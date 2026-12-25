"""Select the exact geometry needed to replay a pore analysis."""

from ....models.spatial_analysis import SpatialFrameGeometry


def capture_geometry(result, frame_index):
    frame = result.frame
    excluded = frozenset(
        frame.atoms[i].resname
        for molecules in (result.waters, result.guests)
        for molecule in molecules for i in molecule.atoms
    )
    cages = tuple(result.all_cages or result.cages)
    used_rings = {key for cage in cages for key in cage.rings}
    rings = {
        ring.object_id: ring for group in result.rings.values()
        for ring in group if ring.object_id in used_rings
    }
    vertices = {i for cage in cages for i in cage.waters}
    vertices.update(i for ring in rings.values() for i in ring.nodes)
    atoms = {
        atom.index: atom for atom in frame.atoms
        if atom.resname not in excluded or atom.index in vertices
    }
    return SpatialFrameGeometry(frame_index, frame.name, frame.time_ps, frame.box,
                                atoms, excluded, rings, cages)
