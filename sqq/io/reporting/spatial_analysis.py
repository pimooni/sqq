"""Write per-group spatial analysis CSVs after frame processing."""

import csv
from decimal import Decimal
from pathlib import Path

from ...config.validation import pore_output_types
from .transaction import commit_output_bundle, temporary_output_path


_FRAME_FIELDS = ("frame_index", "frame", "time_ps")
_SATURATION_DROP = {"status", "grid_spacing_nm", "grid_points"}
_SATURATION_RENAME = {
    "saturation_pct": "hydrate_pore_saturation%",
    "region_fraction_pct": "hydrate_box_fraction%",
}


def _saturation_row(row):
    return {_SATURATION_RENAME.get(field, field): value for field, value in row.items()
            if field not in _SATURATION_DROP}


def _bin_columns(bin_ids, width):
    width = Decimal(str(width))
    return {bin_id: (f"{bin_id * width:f}-{(bin_id + 1) * width:f}" if bin_id >= 0 else "unassigned")
            for bin_id in sorted(bin_ids)}


def _wide_rows(frames, columns, source, field, missing):
    for frame in frames:
        values = {row["bin_id"]: row[field] for row in getattr(frame, source)}
        row = {key: frame.porosity[key] for key in _FRAME_FIELDS}
        row.update((label, values.get(bin_id, missing)) for bin_id, label in columns.items())
        yield row


def write_spatial_reports(directory: Path, section, frames, bin_ids) -> None:
    """Write selected CSVs from a repeatable, disk-backed frame iterator."""
    outputs = pore_output_types(section)
    tables = {}
    if "hydrate-saturation" in outputs:
        tables["hydrate_saturation.csv"] = (
            (_saturation_row(item.saturation) for item in frames() if item.saturation is not None), (),
        )
    if "psd" in outputs or "hydrate-psd" in outputs:
        columns = _bin_columns(bin_ids, section["bin_width_nm"])
        fields = (*_FRAME_FIELDS, *columns.values())
        if "psd" in outputs:
            tables["psd.csv"] = (_wide_rows(frames(), columns, "psd", "pore_volume_nm3", 0), fields)
        if "hydrate-psd" in outputs:
            tables["hydrate_psd.csv"] = (
                _wide_rows(frames(), columns, "hydrate_psd", "saturation_pct", "NA"), fields,
            )
    pending = []
    try:
        for name, (rows, fields) in tables.items():
            first = next(rows, None)
            if first is None and not fields:
                continue
            target = directory / name
            temp = temporary_output_path(target)
            pending.append((temp, target))
            with temp.open("w", encoding="utf-8-sig", newline="") as stream:
                writer = csv.DictWriter(stream, fieldnames=fields or tuple(first))
                writer.writeheader()
                if first is not None:
                    writer.writerow(first)
                writer.writerows(rows)
        commit_output_bundle(pending)
    finally:
        for temp, _ in pending:
            temp.unlink(missing_ok=True)
