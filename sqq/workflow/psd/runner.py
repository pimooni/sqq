"""Replay Analyze geometry through the shared pore-analysis pipeline."""

from dataclasses import asdict, replace
import json
from pathlib import Path
from tempfile import TemporaryDirectory

from ...config.validation import pore_output_types
from ...core.sqq_py.spatial_analysis.hydrate_saturation import analyze_geometry
from ...io.reporting.spatial_analysis import write_spatial_reports
from ...io.spatial_analysis.state import iter_geometry
from ...models.spatial_analysis import SpatialFrameResult


def run_psd(
    state: Path, manifest: dict, config: dict, root: Path, *,
    include_cages=False, cage_spool_dir: Path | None = None,
):
    section = config["pore_analysis"]
    outputs = pore_output_types(section)
    if not outputs:
        return None
    include_cages = include_cages and any(name.startswith("hydrate-") for name in outputs)
    directory = root / config["output"]["summary_csv_dir"]
    bin_ids = set()
    if include_cages and cage_spool_dir is None:
        raise ValueError("Per-cage spatial results require a caller-owned spool directory.")
    if include_cages:
        cage_spool_dir.mkdir()
    with TemporaryDirectory(prefix=".sqq-psd-results-", dir=root) as workspace:
        spool = Path(workspace) / "frames.jsonl"
        with spool.open("w", encoding="utf-8") as stream:
            for frame in iter_geometry(state, manifest):
                try:
                    result = analyze_geometry(frame, section, include_cages=include_cages)
                except ValueError as exc:
                    raise ValueError(f"PSD frame {frame.frame_index} ({frame.name}): {exc}") from exc
                bin_ids.update(row["bin_id"] for row in result.psd)
                if result.cages is not None:
                    path = cage_spool_dir / f"frame_{frame.frame_index}.json"
                    path.write_text(json.dumps(result.cages, separators=(",", ":")), encoding="utf-8")
                stream.write(json.dumps(asdict(replace(result, cages=None)), separators=(",", ":")) + "\n")

        def frames():
            with spool.open(encoding="utf-8") as stream:
                for line in stream:
                    yield SpatialFrameResult(**json.loads(line))

        write_spatial_reports(directory, section, frames, bin_ids)
    return cage_spool_dir if include_cages else None
