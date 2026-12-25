"""Frame geometry and results shared by the spatial workflows."""

from collections.abc import Mapping
from dataclasses import dataclass
from typing import Any

import numpy as np

from .structure import Atom
from .topology import Cage, Ring


@dataclass(frozen=True, slots=True)
class SpatialFrameGeometry:
    frame_index: int
    name: str
    time_ps: float | None
    box: np.ndarray | None
    atoms: Mapping[int, Atom]
    excluded_resnames: frozenset[str]
    rings: Mapping[str, Ring]
    cages: tuple[Cage, ...]


@dataclass(frozen=True, slots=True)
class SpatialFrameResult:
    porosity: dict[str, Any]
    psd: tuple[dict[str, Any], ...] = ()
    saturation: dict[str, Any] | None = None
    hydrate_psd: tuple[dict[str, Any], ...] = ()
    cages: dict[str, dict[str, Any]] | None = None
