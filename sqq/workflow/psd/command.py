"""CLI entry point for replaying a saved Analyze pore-geometry state."""

from pathlib import Path
import warnings

from ...config.defaults import default_config_copy
from ...config.loading import _read_user_config
from ...config.migrate import migrate_yaml_keys
from ...config.overrides import merge_config
from ...config.scopes import normalize_pore_analysis
from ...config.validation import validate_user_config_keys
from ...io.reporting import write_run_config
from ...io.spatial_analysis.state import discover_state, read_manifest
from ...runtime.output_lock import reserve_output_directory
from .runner import run_psd


def _replay_config(saved: dict, args) -> dict:
    config = default_config_copy()
    stored = saved.get("pore_analysis")
    validate_user_config_keys({"pore_analysis": stored})
    section = merge_config(config["pore_analysis"], stored)
    if section["output"] == ["off"]:
        section["output"] = ["all"]
    config["cage"]["enabled"] = saved["cage_enabled"]
    folder = saved["summary_csv_dir"]
    summary = Path(folder)
    if summary.anchor or ".." in summary.parts or not folder:
        raise ValueError("Invalid summary directory in PSD state.")
    config["output"]["summary_csv_dir"] = folder
    if args.config:
        override = migrate_yaml_keys(_read_user_config(Path(args.config).expanduser()))
        validate_user_config_keys(override)
        merge_config(section, override.get("pore_analysis", {}))
    for field, value in (
        ("output", args.pore_analysis), ("media_type", args.media_type),
        ("media_resname", args.media_resname),
    ):
        if value is not None:
            section[field] = value
    section["save_state"] = False  # Offline replay does not copy geometry.
    normalize_pore_analysis(config)
    return config


def psd(args) -> int:
    source = Path(args.source).expanduser().resolve()
    state = discover_state(source)
    manifest = read_manifest(state)
    config = _replay_config(manifest["config"], args)
    if config["pore_analysis"]["output"] == ["off"]:
        print("Pore analysis is off; no CSVs written.")
        return 0
    system = state.parent.parent if state.parent.name == "psd" else state.parent
    protected = source if source.is_dir() and system.is_relative_to(source) else system
    requested = Path(args.output).expanduser().resolve() if args.output else protected.parent / "result_psd"
    if requested.is_relative_to(protected):
        raise ValueError("Choose a PSD output directory outside the Analyze source.")
    failed = manifest.get("failed_frames", [])
    if failed:
        warnings.warn(f"PSD source excludes {len(failed)} failed Analyze frame(s).", stacklevel=2)
    with reserve_output_directory(requested) as selection:
        root = selection.resolved
        selection.apply_to_config(config)
        config["run"]["input_source"] = str(state)
        run_psd(state, manifest, config, root)
        write_run_config(root, config, {
            "command": "psd",
            "status": "completed",
            "frames_ok": sum(len(chunk["frames"]) for chunk in manifest["chunks"]),
            "frames_failed": len(failed),
            "output_requested_path": str(selection.requested),
            "output_resolved_path": str(root),
            "output_auto_renamed": selection.auto_renamed,
        })
    print(f"SQQ PSD reports: {root / config['output']['summary_csv_dir']}")
    return 0
