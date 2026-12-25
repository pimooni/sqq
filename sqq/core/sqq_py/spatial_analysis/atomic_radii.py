"""Explicit effective solid radii in nm, not guest or probe radii."""

from __future__ import annotations

from collections.abc import Mapping
from math import isfinite

import numpy as np

# Underwood & Bourg, JPCC 2020, 9b11197 SI p. 13 (montmorillonite TPI).
PRESETS = {"montmorillonite-tpi": {"Al": .300, "Mg": .300, "H": .120, "Si": .210, "O": .156}}


def normalized_radii(boundary):
    preset = boundary.get("radius_preset")
    if preset is not None and (not isinstance(preset, str) or preset not in PRESETS):
        raise ValueError("Unknown pore_analysis.boundary.radius_preset.")
    values = boundary.get("radius_nm", {})
    if not isinstance(values, Mapping):
        raise ValueError("pore_analysis.boundary.radius_nm must map atom names to radii.")
    try:
        result = {str(key).casefold(): float(value) for key, value in values.items()}
    except (TypeError, ValueError, OverflowError) as exc:
        raise ValueError("Solid atomic radii must be positive finite values in nm.") from exc
    if any(not key or not isfinite(r) or r <= 0 for key, r in result.items()):
        raise ValueError("Solid atomic radii must be positive finite values in nm.")
    if not result and preset is None:
        raise ValueError("Atomic boundaries require radius_nm or an explicit radius_preset.")
    return result


def atom_radii(atoms, boundary):
    custom = boundary["radius_nm"]
    preset = PRESETS.get(boundary.get("radius_preset"), {})
    elements = sorted(preset, key=len, reverse=True)
    values = []
    for atom in atoms:
        key = atom.atomname.casefold()
        qualified = f"{atom.resname.casefold()}:{key}"
        value = custom.get(qualified, custom.get(key))
        if value is None:
            name = key.lstrip("0123456789")
            value = next((preset[e] for e in elements if name.startswith(e.casefold())), None)
        if value is None:
            raise ValueError(f"No solid atomic radius for {atom.resname}:{atom.atomname}.")
        values.append(value)
    return np.asarray(values, dtype=float)
