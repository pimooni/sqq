"""Periodic solid boundaries and cell-volume quadrature."""

from __future__ import annotations

from collections.abc import Mapping
from dataclasses import dataclass
from math import ceil, isfinite, prod

import numpy as np

from .atomic_radii import atom_radii, normalized_radii


def normalize_boundary(section):
    boundary = section["boundary"]
    method = str(boundary["method"]).strip().lower()
    walls = boundary["wall_nm"]
    selectors = boundary["wall"]
    if method == "auto":
        method = "plane" if walls or selectors else "atomic"
    if method not in {"plane", "atomic"}:
        raise ValueError("pore_analysis.boundary.method must be auto, plane, or atomic.")
    axis = str(boundary["axis"]).strip().lower()
    if axis not in {"x", "y", "z"}:
        raise ValueError("pore_analysis.boundary.axis must be x, y, or z.")
    if method == "plane":
        if section["media_type"] != "platelet" or bool(walls) == bool(selectors):
            raise ValueError("Plane boundaries require platelet and either two wall_nm values or two wall selectors.")
        if walls:
            try:
                walls = np.asarray(walls, dtype=float)
            except (TypeError, ValueError, OverflowError) as exc:
                raise ValueError("wall_nm requires two finite coordinates in nm.") from exc
            if walls.shape != (2,) or not np.all(np.isfinite(walls)):
                raise ValueError("wall_nm requires two finite coordinates in nm.")
            boundary["wall_nm"] = walls.tolist()
        else:
            if not isinstance(selectors, list) or len(selectors) != 2:
                raise ValueError("boundary.wall requires two atom selection mappings.")
            for selection in selectors:
                if (not isinstance(selection, dict) or not selection.get("atomname")
                        or set(selection) - {"resname", "atomname", "resid", "offset_nm"}):
                    raise ValueError("Each wall requires atomname and accepts resname, resid, offset_nm.")
                try:
                    offset = float(selection.get("offset_nm", 0))
                    if "resid" in selection and float(selection["resid"]) != int(selection["resid"]):
                        raise ValueError
                except (TypeError, ValueError, OverflowError) as exc:
                    raise ValueError("Wall offsets must be numeric and resid must be an integer.") from exc
                if not isfinite(offset):
                    raise ValueError("Wall offsets must be finite in nm.")
    else:
        if walls or selectors:
            raise ValueError("wall_nm and wall are only valid for plane boundaries.")
        boundary["radius_nm"] = normalized_radii(boundary)
    boundary.update(method=method, axis=axis)


def box_lengths(frame):
    box = np.asarray(frame.box, dtype=float)
    if box.shape != (3,) or not np.all(np.isfinite(box)) or np.any(box <= 0):
        raise ValueError("Spatial analysis requires a positive orthorhombic periodic box in nm.")
    return box


def _wrap_positions(positions, box):
    wrapped = np.remainder(positions, box)
    # A tiny negative coordinate can round up to the exclusive box edge.
    return np.where(wrapped >= box, 0., wrapped)


@dataclass
class Domain:
    box: np.ndarray
    edges: tuple[np.ndarray, ...]
    points: tuple[np.ndarray, ...]
    weights: np.ndarray
    pore: np.ndarray
    clearance: np.ndarray | None = None
    slit: tuple[int, float, float] | None = None
    wall_scale_nm: float = 0.

    def center_index(self, center):
        return tuple(int(np.searchsorted(edge, x, side="right") - 1)
                     for edge, x in zip(self.edges, _wrap_positions(center, self.box)))


def _wall_coordinate(atoms, selector, axis, length):
    values = np.asarray([a.xyz[axis] for a in atoms if a.atomname == selector["atomname"]
                         and ("resname" not in selector or a.resname == selector["resname"])
                         and ("resid" not in selector or a.resid == int(selector["resid"]))])
    if not values.size:
        raise ValueError(f"Wall selector matched no medium atoms: {selector}.")
    delta = values - values[0]
    unwrapped = values[0] + delta - length * np.round(delta / length)
    if np.ptp(unwrapped) > .1:
        raise ValueError("Wall selector spans more than 0.1 nm along its normal; select a single plane or use atomic boundaries.")
    return float(np.mean(unwrapped)) + float(selector.get("offset_nm", 0))


def medium_atoms(frame, names):
    atoms = frame.atoms.values() if isinstance(frame.atoms, Mapping) else frame.atoms
    return [a for a in atoms if a.resname in names] if names else []


def build_domain(frame, section, *, selected_atoms=None):
    box = box_lengths(frame)
    medium = section["media_type"]
    boundary = section["boundary"]
    atoms = []
    slit = None
    if medium != "bulk":
        requested = set(section["media_resname"])
        atoms = selected_atoms if selected_atoms is not None else medium_atoms(frame, requested)
        missing = requested - {a.resname for a in atoms}
        if missing:
            raise ValueError("Unmatched media_resname: " + ", ".join(sorted(missing)))
        if boundary["method"] == "plane":
            axis = "xyz".index(boundary["axis"])
            length = box[axis]
            left, right = boundary["wall_nm"] or [
                _wall_coordinate(atoms, selector, axis, length) for selector in boundary["wall"]
            ]
            width = (right - left) % length
            wall_scale = max(abs(left), abs(right), length)
            if min(width, length - width) <= 1e-10:
                raise ValueError("Effective periodic walls coincide.")
            slit = axis, float(_wrap_positions(left, length)), width
    ratios = [float(length) / section["grid_spacing_nm"] for length in box]
    if not all(map(isfinite, ratios)):
        raise ValueError("Spatial grid resolution is too fine; increase grid_spacing_nm.")
    count = tuple(max(1, ceil(ratio)) for ratio in ratios)
    total = prod(count)
    if total > section["max_grid_points"]:
        raise ValueError(f"Spatial grid needs {total:,} cells; increase max_grid_points or grid_spacing_nm.")
    edges = [np.linspace(0., length, n + 1) for length, n in zip(box, count)]
    if slit is not None:
        axis, left, width = slit
        length = box[axis]
        for wall in (left, (left + width) % length):
            if not np.any(np.isclose(edges[axis], wall, atol=1e-12, rtol=0)):
                edges[axis] = np.sort(np.append(edges[axis], wall))
    points = tuple((edge[1:] + edge[:-1]) * .5 for edge in edges)
    sizes = [np.diff(edge) for edge in edges]
    if prod(map(len, sizes)) > section["max_grid_points"]:
        raise ValueError("Spatial grid including wall cuts exceeds max_grid_points.")
    weights = sizes[0][:, None, None] * sizes[1][None, :, None] * sizes[2][None, None, :]
    if slit is not None:
        axis, left, width = slit
        shape = [1, 1, 1]
        shape[axis] = len(points[axis])
        pore = np.broadcast_to(((points[axis] - left) % box[axis] < width).reshape(shape), weights.shape)
        return Domain(box, tuple(edges), points, weights, pore, slit=slit, wall_scale_nm=wall_scale)
    if medium == "bulk":
        return Domain(box, tuple(edges), points, weights, np.broadcast_to(True, weights.shape))
    clearance = _solid_clearance(atoms, atom_radii(atoms, boundary), box, points, weights.shape)
    return Domain(box, tuple(edges), points, weights, clearance > 0, clearance)


def _solid_clearance(atoms, radii, box, points, shape):
    from scipy.spatial import cKDTree

    coords = _wrap_positions(np.asarray([a.xyz for a in atoms]), box)
    trees = [(float(r), cKDTree(coords[radii == r], boxsize=box)) for r in np.unique(radii)]
    values = np.full(prod(shape), np.inf)
    for start in range(0, len(values), 65536):
        stop = min(start + 65536, len(values))
        indices = np.unravel_index(np.arange(start, stop), shape)
        query = np.column_stack([axis[index] for axis, index in zip(points, indices)])
        for r, tree in trees:
            np.minimum(values[start:stop], tree.query(query)[0] - r, out=values[start:stop])
    return values.reshape(shape)
