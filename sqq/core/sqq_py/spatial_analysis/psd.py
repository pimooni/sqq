"""Pore apertures and maximum covering sphere diameters on a periodic grid."""

from __future__ import annotations

import numpy as np


def pore_sizes(domain, section):
    if domain.slit is not None:
        return np.where(domain.pore, domain.slit[2], np.nan)
    if section["media_type"] == "platelet":
        axis = "xyz".index(section["boundary"]["axis"])
        mask = np.moveaxis(domain.pore, axis, -1)
        width = np.full(mask.shape, np.nan)
        step = domain.box[axis] / mask.shape[-1]
        for index in np.ndindex(mask.shape[:-1]):
            column = mask[index]
            for start in np.flatnonzero(column & ~np.roll(column, 1)):
                end = int(start) + 1
                while column[end % len(column)]:
                    end += 1
                width[index][np.arange(start, end) % len(column)] = (end - start) * step
        return np.moveaxis(width, -1, axis)
    return maximum_covering_diameters(domain)


def maximum_covering_diameters(domain):
    from scipy.spatial import cKDTree

    clearance = domain.clearance
    sizes = np.full(clearance.shape, np.nan)
    cells = np.flatnonzero(domain.pore)
    if not cells.size:
        return sizes
    points = np.column_stack([axis[index] for axis, index in
                              zip(domain.points, np.unravel_index(cells, clearance.shape))])
    radii = clearance.ravel()[cells]
    diameters = np.zeros(cells.size)
    order = np.argsort(radii, kind="stable")[::-1]
    pending = np.arange(cells.size)
    tree = cKDTree(points, boxsize=domain.box)
    remaining = cells.size
    half_box = .5 * domain.box
    slack = 8 * np.finfo(float).eps * float(np.max(domain.box))
    # The first covering sphere in descending radius order is already the
    # largest. Rebuild the point index as cells are assigned, not per sphere.
    for center in order:
        radius = radii[center]
        if radius <= 0:
            break
        hits = pending[np.asarray(tree.query_ball_point(points[center], radius + slack), dtype=np.intp)]
        hits = hits[diameters[hits] == 0]
        if not hits.size:
            continue
        # The widened tree query cannot miss floating-point edge contacts;
        # the exact same minimum-image comparison decides final membership.
        dx, dy, dz = ((points[hits] - points[center] + half_box) % domain.box - half_box).T
        hits = hits[np.sqrt(dx**2 + dy**2 + dz**2) <= radius]
        diameters[hits] = 2 * radius
        remaining -= hits.size
        if not remaining:
            break
        if remaining * 2 < pending.size:
            pending = np.flatnonzero(diameters == 0)
            tree = cKDTree(points[pending], boxsize=domain.box)
    sizes.flat[cells] = diameters
    return sizes


def bin_ids(sizes, width, wall_scale_nm=0.):
    ids = np.full(sizes.shape, -1, dtype=np.int64)
    valid = np.isfinite(sizes) & (sizes > 0)
    with np.errstate(over="ignore"):
        scaled = sizes[valid] / width
    if np.any(~np.isfinite(scaled) | (scaled >= float(2**63))):
        raise ValueError("PSD bin IDs exceed the supported range; increase bin_width_nm.")
    # Subtracting distant wall coordinates can lose precision relative to the aperture.
    nearest = np.rint(scaled)
    tolerance = 8 * np.finfo(scaled.dtype).eps * np.maximum(max(1., wall_scale_nm / width), nearest)
    scaled = np.where(np.abs(scaled - nearest) <= tolerance, nearest, scaled)
    ids[valid] = np.floor(scaled).astype(np.int64)
    return ids
