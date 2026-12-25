"""Closed cage geometry using the detected ring boundary, never a convex hull."""

from __future__ import annotations

from collections import defaultdict
from dataclasses import dataclass

import numpy as np

from ..cage import cage_unwrapped_nodes
from ...common.pbc import minimum_image


@dataclass(frozen=True)
class CageMesh:
    triangles: np.ndarray
    volume: float


def cage_mesh(frame, cage, rings):
    faces = [rings[face] for face in cage.rings]
    nodes = cage_unwrapped_nodes(frame, faces)
    if not nodes or set(nodes) != set(cage.waters):
        raise ValueError("inconsistent_cage_vertices")
    # Canonical ring order keeps the shared surface independent of the cage.
    cycles = []
    edge_faces = defaultdict(list)
    for i, ring in enumerate(faces):
        seq = tuple(ring.nodes)
        if len(seq) < 3 or len(set(seq)) != len(seq):
            raise ValueError("invalid_ring")
        start = seq.index(min(seq))
        seq = seq[start:] + seq[:start]
        seq = min(seq, seq[:1] + seq[:0:-1])
        cycles.append(seq)
        for u, v in zip(seq, seq[1:] + seq[:1]):
            edge = (min(u, v), max(u, v))
            delta = frame.atoms[v].xyz - frame.atoms[u].xyz
            if not np.allclose(nodes[v] - nodes[u], minimum_image(delta, frame.box), atol=1e-8, rtol=0):
                raise ValueError("inconsistent_periodic_shell")
            edge_faces[edge].append((i, 1 if u < v else -1))
    if not cycles or any(len(pair) != 2 for pair in edge_faces.values()):
        raise ValueError("open_or_nonmanifold_shell")
    neighbors = defaultdict(list)
    for (a, da), (b, db) in edge_faces.values():
        neighbors[a].append((b, -da * db))
        neighbors[b].append((a, -da * db))
    signs = {0: 1}
    stack = [0]
    while stack:
        i = stack.pop()
        for j, sign in neighbors[i]:
            expected = signs[i] * sign
            if j in signs and signs[j] != expected:
                raise ValueError("nonorientable_shell")
            if j not in signs:
                signs[j] = expected
                stack.append(j)
    if len(signs) != len(faces):
        raise ValueError("disconnected_shell")
    triangles, vertex_ids = [], []
    for i, seq in enumerate(cycles):
        points = np.asarray([nodes[v] for v in seq])
        center = points.mean(axis=0)
        axes = np.cross(points - center, np.roll(points, -1, axis=0) - center)
        normal = axes.sum(axis=0)
        if not np.all(axes @ normal > 1e-16):
            raise ValueError("invalid_ring_fan")
        for u, v in zip(seq, seq[1:] + seq[:1]):
            if signs[i] < 0:
                u, v = v, u
            triangles.append((center, nodes[u], nodes[v]))
            vertex_ids.append((-i - 1, u, v))
    mesh = np.asarray(triangles)
    if not np.all(np.isfinite(mesh)) or np.any(np.ptp(mesh.reshape(-1, 3), axis=0) >= frame.box):
        raise ValueError("invalid_periodic_mesh")
    _check_intersections(mesh, np.asarray(vertex_ids))
    local = mesh - mesh.mean(axis=(0, 1))
    volume = np.einsum("ij,ij->", local[:, 0], np.cross(local[:, 1], local[:, 2])) / 6
    if not np.isfinite(volume) or abs(volume) <= 1e-12:
        raise ValueError("degenerate_shell_volume")
    return CageMesh(mesh if volume > 0 else mesh[:, ::-1], abs(float(volume)))


def _check_intersections(triangles, ids):
    """Triangle separating axes; allow prescribed shared vertices and edges."""
    low, high = triangles.min(axis=1), triangles.max(axis=1)
    i, j = np.triu_indices(len(triangles), 1)
    near = np.all((low[i] <= high[j]) & (low[j] <= high[i]), axis=1)
    i, j = i[near], j[near]
    if not i.size:
        return
    a, b = triangles[i].copy(), triangles[j].copy()
    shared = (ids[i, :, None] == ids[j, None, :]).any(axis=(1, 2))
    for t in (a, b):
        # Move adjacent faces off their legitimate common boundary.
        t[shared] += 1e-7 * (t[shared].mean(axis=1, keepdims=True) - t[shared])
    ea, eb = np.roll(a, -1, axis=1) - a, np.roll(b, -1, axis=1) - b
    na, nb = np.cross(ea[:, 0], ea[:, 1]), np.cross(eb[:, 0], eb[:, 1])
    axes = np.concatenate((na[:, None], nb[:, None],
                           np.cross(ea[:, :, None], eb[:, None, :]).reshape(-1, 9, 3),
                           np.cross(na[:, None], ea), np.cross(nb[:, None], eb)), axis=1)
    norms = np.linalg.norm(axes, axis=2)
    pa = np.einsum("nvi,nki->nvk", a, axes)
    pb = np.einsum("nvi,nki->nvk", b, axes)
    tol = norms * 1e-12
    separate = (pa.max(axis=1) < pb.min(axis=1) - tol) | (pb.max(axis=1) < pa.min(axis=1) - tol)
    if np.any(~separate.any(axis=1)):
        raise ValueError("self_intersecting_shell")
