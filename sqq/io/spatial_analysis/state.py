"""Lossless, frame-addressable storage for Analyze geometry."""

from __future__ import annotations

from collections.abc import Iterator
import json
import os
from pathlib import Path
import shutil
from zipfile import BadZipFile, ZIP_DEFLATED, ZipFile

import numpy as np

from ...models.spatial_analysis import SpatialFrameGeometry
from ...models.structure import Atom
from ...models.topology import Cage, Ring


STATE_NAME = "psd_state.json"
STATE_VERSION = 1
_FRAMES_PER_CHUNK = 16
_ARRAYS = ("metadata", "box", "xyz", "centers")


def write_geometry_fragment(path: Path, frame: SpatialFrameGeometry) -> None:
    atoms = tuple(frame.atoms.values())
    metadata = {
        "frame_index": frame.frame_index,
        "name": frame.name,
        "time_ps": frame.time_ps,
        "excluded_resnames": sorted(frame.excluded_resnames),
        "atoms": [(a.index, a.resid, a.resname, a.atomname, a.atomid) for a in atoms],
        "rings": [(r.object_id, r.nodes) for r in frame.rings.values()],
        "cages": [(c.object_id, c.cage_type, c.rings, c.waters) for c in frame.cages],
    }
    # Stage uncompressed arrays; packing streams and compresses them once.
    np.savez(
        path,
        metadata=np.asarray(json.dumps(metadata, separators=(",", ":")).encode("utf-8")),
        box=np.asarray([]) if frame.box is None else np.asarray(frame.box),
        xyz=np.asarray([a.xyz for a in atoms]).reshape(-1, 3),
        centers=np.asarray([c.center for c in frame.cages]).reshape(-1, 3),
    )


class GeometryStateWriter:
    """Pack ordered worker fragments as they arrive, retaining only chunk indexes."""

    def __init__(self, directory: Path) -> None:
        self.directory = directory
        self.directory.mkdir()
        self.chunks: list[dict] = []
        self.failed_frames: list[int] = []

    def add(self, index: int, fragment: Path) -> None:
        if not self.chunks or len(self.chunks[-1]["frames"]) == _FRAMES_PER_CHUNK:
            self.chunks.append({"file": f"geometry_{len(self.chunks):04d}.npz", "frames": []})
        chunk = self.chunks[-1]
        with ZipFile(self.directory / chunk["file"], "a", ZIP_DEFLATED, compresslevel=3) as archive:
            with ZipFile(fragment) as source:
                for key in _ARRAYS:
                    member = f"{key}.npy"
                    with source.open(member) as read, archive.open(
                        f"f{index}_{member}", "w", force_zip64=True
                    ) as write:
                        shutil.copyfileobj(read, write, length=1024 * 1024)
        chunk["frames"].append(index)
        fragment.unlink()

    def finish(self, config: dict) -> Path | None:
        if not self.chunks:
            return None
        manifest = {
            "format": "sqq-psd-state",
            "version": STATE_VERSION,
            "config": config,
            "chunks": self.chunks,
            "failed_frames": self.failed_frames,
        }
        target = self.directory / STATE_NAME
        target.write_text(json.dumps(manifest, ensure_ascii=False, indent=2) + "\n", encoding="utf-8")
        return target


def discover_state(source: Path) -> Path:
    source = source.expanduser().resolve()
    if source.is_file() and source.name == STATE_NAME:
        return source
    paths = (source / "psd" / STATE_NAME, source / STATE_NAME)
    found = [path for path in paths if path.is_file()]
    if not found:
        found = sorted(path for path in source.glob(f"result_*/psd/{STATE_NAME}") if path.is_file())
    if len(found) > 1:
        raise ValueError("Multiple PSD states found; select one Analyze system with --source.")
    if not found:
        raise FileNotFoundError(
            f"No PSD geometry state in {source}. Run SQQ-Py Analyze with pore_analysis.save_state on."
        )
    return found[0]


def read_manifest(path: Path) -> dict:
    manifest = json.loads(path.read_text(encoding="utf-8"))
    if (not isinstance(manifest, dict) or manifest.get("format") != "sqq-psd-state"
            or type(manifest.get("version")) is not int or manifest["version"] != STATE_VERSION):
        raise ValueError(f"Unsupported PSD state format or version: {path}")
    chunks = manifest.get("chunks")
    config = manifest.get("config")
    failed = manifest.get("failed_frames")
    if (not isinstance(config, dict) or not isinstance(config.get("pore_analysis"), dict)
            or not isinstance(config.get("cage_enabled"), bool)
            or not isinstance(config.get("summary_csv_dir"), str)
            or not isinstance(failed, list) or any(type(index) is not int or index < 0 for index in failed)
            or not isinstance(chunks, list) or not chunks):
        raise ValueError(f"Incomplete PSD state: {path}")
    last = -1
    for number, chunk in enumerate(chunks):
        keys = chunk.get("frames") if isinstance(chunk, dict) else None
        if (not isinstance(keys, list) or not keys
                or chunk.get("file") != f"geometry_{number:04d}.npz"):
            raise ValueError(f"Invalid PSD geometry chunk index: {path}")
        for index in keys:
            if type(index) is not int or index <= last:
                raise ValueError(f"Invalid PSD frame ordering: {path}")
            last = index
    successful = {index for chunk in chunks for index in chunk["frames"]}
    if len(set(failed)) != len(failed) or successful.intersection(failed):
        raise ValueError(f"PSD successful and failed frame indexes must be distinct: {path}")
    return manifest


def iter_geometry(path: Path, manifest: dict) -> Iterator[SpatialFrameGeometry]:
    for chunk in manifest["chunks"]:
        filename = path.parent / chunk["file"]
        try:
            with np.load(filename, allow_pickle=False) as archive:
                for index in chunk["frames"]:
                    yield _read_frame(archive, index)
        except (BadZipFile, EOFError, IndexError, KeyError, OSError, TypeError, ValueError) as exc:
            raise ValueError(f"Cannot read PSD geometry {filename}: {exc}") from exc


def publish_state(manifest: Path, result_root: Path) -> Path:
    target = result_root / "psd"
    os.replace(manifest.parent, target)
    return target / STATE_NAME


def _read_frame(archive, index: int) -> SpatialFrameGeometry:
    prefix = f"f{index}_"
    meta = json.loads(archive[prefix + "metadata"].item())
    box = archive[prefix + "box"]
    xyz = archive[prefix + "xyz"]
    centers = archive[prefix + "centers"]
    if (not isinstance(meta, dict) or type(meta.get("frame_index")) is not int
            or meta["frame_index"] != index
            or not isinstance(meta.get("name"), str)
            or not isinstance(meta.get("atoms"), list)
            or not isinstance(meta.get("rings"), list)
            or not isinstance(meta.get("cages"), list)
            or not isinstance(meta.get("excluded_resnames"), list)
            or any(not isinstance(name, str) for name in meta["excluded_resnames"])
            or xyz.shape != (len(meta["atoms"]), 3)
            or centers.shape != (len(meta["cages"]), 3)):
        raise ValueError(f"Invalid geometry for frame {index}.")
    for array in (box, xyz, centers):
        if (not np.issubdtype(array.dtype, np.number) or not np.isrealobj(array)
                or not np.all(np.isfinite(array))):
            raise ValueError(f"Non-finite or non-numeric geometry for frame {index}.")
    if box.shape not in {(0,), (3,)} or (box.size and np.any(box <= 0)):
        raise ValueError(f"Invalid periodic box for frame {index}.")
    time = meta.get("time_ps")
    if time is not None and (type(time) not in (int, float) or not np.isfinite(time)):
        raise ValueError(f"Invalid time for frame {index}.")
    for atom in meta["atoms"]:
        if (not isinstance(atom, list) or len(atom) != 5
                or any(type(atom[i]) is not int for i in (0, 1, 4)) or atom[0] < 0
                or any(not isinstance(atom[i], str) for i in (2, 3))):
            raise ValueError(f"Invalid atom record for frame {index}.")
    atoms = {
        key: Atom(key, resid, resname, name, atomid, coords)
        for (key, resid, resname, name, atomid), coords in zip(meta["atoms"], xyz, strict=True)
    }
    rings = {}
    for record in meta["rings"]:
        if (not isinstance(record, list) or len(record) != 2 or not isinstance(record[0], str)
                or not isinstance(record[1], list)):
            raise ValueError(f"Invalid ring record for frame {index}.")
        key, nodes = record
        if (key in rings or not nodes
                or any(type(node) is not int or node not in atoms for node in nodes)):
            raise ValueError(f"Duplicate ring or missing ring vertices for frame {index}.")
        rings[key] = Ring(key, tuple(nodes))
    for record in meta["cages"]:
        if (not isinstance(record, list) or len(record) != 4
                or any(not isinstance(record[i], str) for i in (0, 1))
                or not isinstance(record[2], list) or not record[2]
                or any(not isinstance(face, str) or face not in rings for face in record[2])
                or not isinstance(record[3], list) or not record[3]
                or any(type(node) is not int or node not in atoms for node in record[3])):
            raise ValueError(f"Invalid cage or missing cage geometry for frame {index}.")
    cages = tuple(Cage(key, kind, tuple(faces), tuple(waters), center)
                  for (key, kind, faces, waters), center in zip(meta["cages"], centers, strict=True))
    if len(atoms) != len(meta["atoms"]) or len({c.object_id for c in cages}) != len(cages):
        raise ValueError(f"Duplicate atom or cage IDs for frame {index}.")
    return SpatialFrameGeometry(index, meta["name"], meta["time_ps"], box if box.size else None,
                                atoms, frozenset(meta["excluded_resnames"]), rings, cages)
