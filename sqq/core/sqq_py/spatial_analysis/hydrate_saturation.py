"""Frame-local pore histograms and periodic cage-union quadrature."""

from __future__ import annotations

from itertools import product
import json
from math import prod
from threading import local

import numpy as np

from ....config.validation import pore_output_types
from ....models.spatial_analysis import SpatialFrameResult
from ..cage import points_in_polyhedron
from .cage_volume import cage_mesh
from .geometry import box_lengths, build_domain, medium_atoms
from .psd import bin_ids, pore_sizes
from .snapshot import capture_geometry


_cache = local()


def _domain_fields(frame, section, solid_resnames, *, with_sizes):
    """Keep one unchanged pore field per worker thread, never per frame."""
    atoms = medium_atoms(frame, solid_resnames)
    key = (
        tuple(box_lengths(frame)), section["media_type"], tuple(sorted(solid_resnames)),
        section["grid_spacing_nm"], section["max_grid_points"], section["bin_width_nm"], with_sizes,
        json.dumps(section["boundary"], sort_keys=True),
        tuple((a.resid, a.resname, a.atomname) for a in atoms),
        np.asarray([a.xyz for a in atoms], dtype=float).tobytes(),
    )
    if getattr(_cache, "key", None) == key:
        return _cache.fields
    _cache.key = _cache.fields = None
    domain = build_domain(frame, section, selected_atoms=atoms)
    sizes = pore_sizes(domain, section) if with_sizes else None
    ids = bin_ids(sizes, section["bin_width_nm"], domain.wall_scale_nm).ravel() if with_sizes else None
    bins = _bins(ids[domain.pore.ravel()], domain.weights[domain.pore]) if ids is not None else {}
    _cache.fields = domain, sizes, ids, bins
    _cache.key = key
    return _cache.fields


def _mesh_cells(mesh, domain):
    triangles = mesh.triangles
    low, high = triangles.min(axis=(0, 1)), triangles.max(axis=(0, 1))
    base = np.floor((low + high) * .5 / domain.box)
    # A consistent half-open convention for samples exactly on shared faces.
    epsilon = 1e-8 * min(float(np.min(np.diff(edge))) for edge in domain.edges)
    sample_axes = tuple(axis + epsilon * factor for axis, factor in zip(domain.points, (1., 1.414, 1.732)))
    hits = []
    for image in product((-1, 0, 1), repeat=3):
        shift = (np.asarray(image) - base) * domain.box
        indices = [np.flatnonzero((axis >= lo) & (axis <= hi))
                   for axis, lo, hi in zip(sample_axes, low + shift, high + shift)]
        if any(not len(index) for index in indices):
            continue
        shape = tuple(map(len, indices))
        for start in range(0, prod(shape), 65536):
            sub = np.unravel_index(np.arange(start, min(start + 65536, prod(shape))), shape)
            ix = tuple(index[i] for index, i in zip(indices, sub))
            points = np.column_stack([axis[index] for axis, index in zip(sample_axes, ix)])
            inside = points_in_polyhedron(points - shift, triangles)
            hits.extend(np.ravel_multi_index(tuple(index[inside] for index in ix), domain.pore.shape))
    return np.unique(np.asarray(hits, dtype=np.intp))


def _bins(ids, weights):
    if not ids.size:
        return {}
    labels, inverse = np.unique(ids, return_inverse=True)
    return dict(zip(labels.tolist(), np.bincount(inverse, weights=weights).tolist()))


def _percent(numerator, denominator):
    return 100 * numerator / denominator if denominator > 0 else "NA"


def analyze_spatial(result, section, frame_index, *, include_cages=False):
    return analyze_geometry(capture_geometry(result, frame_index), section, include_cages=include_cages)


def analyze_geometry(frame, section, *, include_cages=False):
    bulk = section["media_type"] == "bulk"
    outputs = pore_output_types(section)
    with_sizes = "psd" in outputs or "hydrate-psd" in outputs
    hydrate = "hydrate-saturation" in outputs or "hydrate-psd" in outputs
    solid_resnames = set(section["media_resname"])
    if solid_resnames.intersection(frame.excluded_resnames):
        raise ValueError("media_resname overlaps the selected water or guest residues.")
    volume = float(np.prod(box_lengths(frame)))
    key = {"frame_index": frame.frame_index, "frame": frame.name, "time_ps": frame.time_ps}
    domain, sizes, ids, bins = _domain_fields(frame, section, solid_resnames, with_sizes=with_sizes)
    pore = domain.pore.ravel()
    weights = domain.weights.ravel()
    pore_volume = volume if bulk else float(weights[pore].sum())
    method = "none" if not with_sizes else ("aperture" if section["media_type"] == "platelet" else "local_thickness")
    width = section["bin_width_nm"]
    porosity = dict(key, media_type=section["media_type"], pore_size_method=method,
                    boundary_method="none" if bulk else section["boundary"]["method"],
                    region_volume_nm3=volume, pore_volume_nm3="NA" if bulk else pore_volume,
                    porosity_pct="NA" if bulk else _percent(pore_volume, volume),
                    unassigned_volume_nm3="NA" if not with_sizes else bins.get(-1, 0.))
    psd = tuple(dict(key, bin_id=b, diameter_min_nm=b * width if b >= 0 else "NA",
                     diameter_max_nm=(b + 1) * width if b >= 0 else "NA",
                     pore_volume_nm3=v, pore_volume_pct=_percent(v, pore_volume))
                for b, v in sorted(bins.items()))
    if not hydrate:
        return SpatialFrameResult(porosity, psd)

    rings = frame.rings
    occupied = np.zeros(weights.shape, dtype=bool)
    cages = {} if include_cages else None
    invalid = 0
    inside_sum = mesh_sum = 0.
    closed_cages = frame.cages
    for cage in closed_cages:
        values = dict(cage_volume_nm3="NA", cage_volume_in_pore_nm3="NA",
                      pore_size_at_center_nm="NA", pore_size_method=method, geometry_status="valid")
        try:
            if any(frame.atoms[i].resname in solid_resnames for i in cage.waters):
                raise ValueError("cage_vertices_selected_as_medium")
            mesh = cage_mesh(frame, cage, rings)
        except (KeyError, ValueError) as exc:
            invalid += 1
            values["geometry_status"] = str(exc)
        else:
            cells = _mesh_cells(mesh, domain)
            occupied[cells] = True
            inside = float(weights[cells[pore[cells]]].sum())
            inside_sum += inside
            mesh_sum += mesh.volume
            diameter = "NA"
            if sizes is not None:
                size = sizes[domain.center_index(cage.center)]
                if np.isfinite(size):
                    diameter = float(size)
            values.update(cage_volume_nm3=mesh.volume, cage_volume_in_pore_nm3=inside,
                          pore_size_at_center_nm=diameter)
        if cages is not None:
            cages[cage.object_id] = values

    covered = occupied & pore
    inside = float(weights[covered].sum())
    outside = float(weights[occupied & ~pore].sum())
    valid = len(closed_cages) - invalid
    usable = valid > 0 or invalid == 0
    saturation = dict(key, valid_cages=valid, invalid_cages=invalid,
                      status="partial" if invalid else "ok", cage_mesh_sum_nm3=mesh_sum,
                      covered_volume_nm3=inside, overlap_in_region_nm3=max(0., inside_sum - inside),
                      solid_overlap_nm3=outside,
                      saturation_pct=_percent(inside, pore_volume) if not bulk and usable else "NA",
                      region_fraction_pct=_percent(inside + outside, volume) if usable else "NA",
                      grid_spacing_nm=section["grid_spacing_nm"], grid_points=weights.size)
    hydrate_psd = ()
    if "hydrate-psd" in outputs:
        occupied_bins = _bins(ids[covered], weights[covered])
        hydrate_psd = tuple(dict(key, bin_id=b, covered_volume_nm3=occupied_bins.get(b, 0.),
                                 saturation_pct=_percent(occupied_bins.get(b, 0.), v) if usable else "NA")
                            for b, v in sorted(bins.items()))
    return SpatialFrameResult(porosity, psd, saturation, hydrate_psd, cages)
