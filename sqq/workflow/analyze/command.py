"""Analyze workflow built on the shared typed runtime."""

from __future__ import annotations

from argparse import Namespace
from contextlib import ExitStack
from copy import deepcopy
from dataclasses import dataclass, replace
from datetime import datetime
from pathlib import Path
from tempfile import TemporaryDirectory
from time import perf_counter
from typing import Any, Iterable, Mapping, Sequence
import warnings

from ...config import (
    DEFAULT_MODE,
    apply_cli_overrides,
    is_cpp_mode,
    load_config,
    normalize_analysis_scopes,
    normalize_output_types,
    output_enabled,
    refresh_resolution_report,
    validate_cpp_cli,
)
from ...core.sqq_cpp import require_native
from ...io.input.gro_grouping import (
    GroGroupingResult,
    GroTopologyGroup,
    gro_topology_descriptor,
    scan_and_group_gro_inputs,
)
from ...presentation.citation import completed_citation_evidence
from ...io.input.lammps import inspect_lammps_topology_mapping
from ...io.output.cleanup import (
    OutputOwnershipSession,
    cleanup_previous_analyze_outputs,
)
from ...io.render import (
    RenderSession,
    RenderSpec,
    build_tracking_source_provenance,
)
from ...io.reporting import (
    failed_row,
    write_run_config,
    write_summary,
)
from ...io.input.trajectory import expand_inputs, read_gro
from ...runtime.contracts import InputKind, RunPlan, TaskOutcome
from ...runtime.parallel.policy import worker_policy_text
from ...models.tracking import TrackingResult
from ...runtime.dispatcher import analyze_frame
from ...runtime.output_lock import (
    OutputDirectorySelection,
    reserve_output_directory,
)
from ...ui.diagnostics import RunDiagnostics, capture_run_warnings
from ...ui.final_results import print_final_results, refresh_terminal
from ...ui.progress import (
    ParallelRunProgressDisplay,
    RunProgressDisplay,
    compact_worker_policy,
    print_output_directory_notice,
    print_output_write_status,
)
from ...ui.run_header import (
    build_run_info,
    input_format_label,
    print_run_banner,
    print_run_header,
)
from ...ui.run_statistics import completed_run_statistics
from ...runtime.session import AnalysisEvent, AnalysisRunner, AnalysisSink
from .plan import build_run_plan
from .tracking import (
    prepare_tracking_sink as _prepare_tracking_sink,
    write_analyze_tracking_outputs as _write_analyze_tracking_outputs,
)


ALL_FRAMES_FAILED_EXIT_STATUS = 1


def analyze(args: Namespace) -> int:
    """Run Analyze while exclusively owning its output root.

    Returns ``0`` when at least one frame succeeded (partial failures are
    reported in the result files) and ``ALL_FRAMES_FAILED_EXIT_STATUS`` when
    every requested frame failed, so scripts cannot mistake an empty result
    for a successful analysis.
    """
    print_run_banner(getattr(args, "engine", None))
    run_started_at = datetime.now().astimezone()
    started_at = perf_counter()
    requested_outdir = Path(args.output)
    if requested_outdir.exists() and not requested_outdir.is_dir():
        raise NotADirectoryError(
            f"Output path is not a directory: {requested_outdir}"
        )
    diagnostics = RunDiagnostics()
    try:
        with capture_run_warnings(diagnostics):
            prepared = _prepare_analyze(args)
            with reserve_output_directory(requested_outdir) as output_selection:
                prepared = _activate_analyze_output(prepared, output_selection)
                args.output = str(output_selection.resolved)
                args.output_requested = str(output_selection.requested)
                args.output_auto_renamed = output_selection.auto_renamed
                print_output_directory_notice(
                    output_selection.requested,
                    output_selection.resolved,
                    auto_renamed=output_selection.auto_renamed,
                )
                cleanup_previous_analyze_outputs(
                    output_selection.resolved,
                    prepared.execution_config,
                )
                with OutputOwnershipSession(output_selection.resolved), ExitStack() as cleanup:
                    for root in prepared.plan.output_roots:
                        root.mkdir(parents=True, exist_ok=True)
                    config = prepared.execution_config
                    pore = config["pore_analysis"]
                    if (
                        not is_cpp_mode(config["mode"])
                        and (pore["save_state"] or pore["output"] != ["off"])
                        and not (prepared.grouping and prepared.grouping.info_only_fallback_required)
                    ):
                        spool = cleanup.enter_context(TemporaryDirectory(
                            prefix=".sqq-psd-geometry-", dir=output_selection.resolved
                        ))
                        plan = prepared.plan
                        prepared = replace(prepared, plan=replace(
                            plan, context=replace(plan.context, spatial_spool_dir=Path(spool), stream_results=True)
                        ))
                    return _analyze_locked(
                        args,
                        diagnostics,
                        prepared,
                        run_started_at=run_started_at,
                        started_at=started_at,
                    )
    except BaseException:
        diagnostics.consume()
        raise
    finally:
        diagnostics.emit()


def _completion_status(rows: Sequence[Mapping[str, Any]]) -> tuple[str, str]:
    """Return the persisted run status and error text for finished frame rows."""
    total = len(rows)
    successful = sum(
        str(row.get("status", "")).strip().casefold() == "ok" for row in rows
    )
    if total and successful == 0:
        return (
            "failed",
            f"All {total} requested frame(s) failed analysis; see run.failures in "
            "sqq_config_resolved.yaml.",
        )
    return "completed", ""


@dataclass(frozen=True, slots=True)
class _AnalyzePreparation:
    input_path: Path
    paths: tuple[Path, ...]
    topology: Path | None
    grouping: GroGroupingResult | None
    requested_output_types: tuple[str, ...]
    grouping_warnings: tuple[str, ...]
    plan: RunPlan
    execution_config: dict[str, Any]
    group_configs: dict[int, dict[str, Any]]


def _activate_analyze_output(
    prepared: _AnalyzePreparation,
    selection: OutputDirectorySelection,
) -> _AnalyzePreparation:
    """Move a side-effect-free plan to its exclusively reserved output root."""
    plan = prepared.plan
    old_root = Path(plan.context.output_root)

    def relocated(path: Path | None) -> Path | None:
        if path is None:
            return None
        candidate = Path(path)
        try:
            relative = candidate.relative_to(old_root)
        except ValueError as exc:
            raise RuntimeError(
                f"Planned output path escapes the requested root: {candidate}"
            ) from exc
        return selection.resolved / relative

    selection.apply_to_config(prepared.execution_config)
    for group_config in prepared.group_configs.values():
        selection.apply_to_config(group_config)

    group_roots = {
        key: relocated(Path(path))
        for key, path in plan.context.group_output_roots.items()
    }
    context = replace(
        plan.context,
        config=prepared.execution_config,
        output_root=selection.resolved,
        fragment_dir=relocated(plan.context.fragment_dir),
        group_configs=prepared.group_configs,
        group_output_roots=group_roots,
        group_fragment_dirs={
            key: relocated(Path(path))
            for key, path in plan.context.group_fragment_dirs.items()
        },
    )
    moved_plan = replace(
        plan,
        tasks=tuple(
            replace(task, output_root=relocated(task.output_root))
            for task in plan.tasks
        ),
        context=context,
        output_roots=tuple(
            relocated(Path(path)) for path in plan.output_roots
        ),
    )
    return replace(prepared, plan=moved_plan)


def _prepare_analyze(args: Namespace) -> _AnalyzePreparation:
    """Resolve all read-only inputs before creating the output directory."""
    config = load_config(
        Path(args.config) if args.config else None,
        mode=getattr(args, "engine", None),
    )
    apply_cli_overrides(config, args)
    validate_cpp_cli(args, config)
    normalize_analysis_scopes(config)
    if is_cpp_mode(config.get("mode", DEFAULT_MODE)):
        # Fail once here instead of failing every frame in the worker.
        require_native()
    refresh_resolution_report(config)

    input_path = Path(args.input)
    paths = tuple(
        Path(item)
        for item in expand_inputs(
            input_path,
            pattern=str(config["input"]["pattern"]),
            recursive=bool(config["input"]["recursive"]),
        )
    )
    topology = Path(args.topology) if args.topology else None
    if topology is not None and not topology.is_file():
        raise FileNotFoundError(f"Topology file does not exist: {topology}")
    config["input"]["format"] = input_format_label(paths)
    config["input"]["topology"] = str(topology.resolve()) if topology else None
    _resolve_lammps_mapping(config, args, topology)

    strict = bool(config.get("run", {}).get("strict", False))
    grouping = (
        scan_and_group_gro_inputs(paths, strict=strict)
        if _is_multi_gro(paths)
        else None
    )
    if grouping is not None:
        _validate_shared_gro_topology(topology, grouping)
    requested_output_types = tuple(config.get("output", {}).get("types", ()))
    grouping_warnings = tuple(_grouping_warnings(grouping))
    plan = build_run_plan(
        paths,
        config,
        Path(args.output),
        topology=topology,
        grouping=grouping,
    )
    plan, execution_config, group_configs = _resolve_plan_metadata(plan, grouping)
    return _AnalyzePreparation(
        input_path=input_path,
        paths=paths,
        topology=topology,
        grouping=grouping,
        requested_output_types=requested_output_types,
        grouping_warnings=grouping_warnings,
        plan=plan,
        execution_config=execution_config,
        group_configs=group_configs,
    )


def _analyze_locked(
    args: Namespace,
    diagnostics: RunDiagnostics,
    prepared: _AnalyzePreparation,
    *,
    run_started_at: datetime,
    started_at: float,
) -> int:
    input_path = prepared.input_path
    paths = prepared.paths
    topology = prepared.topology
    grouping = prepared.grouping
    requested_output_types = list(prepared.requested_output_types)
    grouping_warnings = list(prepared.grouping_warnings)
    plan = prepared.plan
    execution_config = prepared.execution_config
    group_configs = prepared.group_configs

    render_sessions, plan = _prepare_render_sessions(plan, execution_config, group_configs)
    tracking_sink, plan = _prepare_tracking_sink(
        plan,
        execution_config,
        group_configs,
        enabled=not bool(
            grouping is not None and grouping.info_only_fallback_required
        ),
    )
    workers = plan.policy.workers
    backend = plan.policy.backend
    extra_fields = None
    if grouping is not None:
        extra_fields = [
            (
                "Topology groups",
                f"{grouping.group_count} [{_grouping_policy(grouping)}]",
            ),
        ]
    print_run_header(
        args,
        execution_config,
        input_path,
        Path(args.output),
        paths,
        topology,
        workers,
        backend,
        run_started_at,
        extra_configuration_fields=extra_fields,
    )

    initial_info = build_run_info(
        args,
        execution_config,
        input_path,
        Path(args.output),
        paths,
        topology,
        workers,
        backend,
        0.0,
        run_started_at,
        run_started_at,
        [],
    )
    if grouping is not None:
        _add_grouping_metadata(
            initial_info,
            grouping,
            plan,
            group_configs,
            requested_output_types,
            grouping_warnings,
        )
    initial_info.update(status="running", error="")
    write_run_config(Path(args.output), execution_config, initial_info)
    _write_initial_group_configs(
        args,
        input_path,
        topology,
        grouping,
        plan,
        group_configs,
        requested_output_types,
        grouping_warnings,
        workers,
        backend,
        run_started_at,
    )

    rows_by_index: dict[int, dict[str, Any]] = {}
    published_render_scripts: list[str] = []
    progress = _ProgressBridge(plan, execution_config, group_configs, started_at)
    sinks: list[AnalysisSink] = [tracking_sink] if tracking_sink is not None else []
    spatial_sink = None
    if plan.context.spatial_spool_dir is not None:
        from .spatial import AnalyzeSpatialSink

        spatial_sink = AnalyzeSpatialSink(plan.context.spatial_spool_dir)
        sinks.append(spatial_sink)
    try:
        outcomes = AnalysisRunner(
            plan,
            event_sink=progress,
            sinks=sinks,
        ).run()
        progress.close()
        rows_by_index = _rows_by_input_index(outcomes, grouping)
        analysis_completed_at = perf_counter()
        print_output_write_status()
        tracking_results = dict(
            tracking_sink.results if tracking_sink is not None else {}
        )
        for key, session in render_sessions.items():
            tracking_result = tracking_results.get(key)
            bundle = session.finalize(tracking=tracking_result)
            if bundle.complete and bundle.script_path is not None:
                published_render_scripts.append(str(bundle.script_path.resolve()))
                if tracking_result is not None:
                    tracking_results[key] = replace(
                        tracking_result,
                        source_provenance=build_tracking_source_provenance(
                            bundle,
                            tracking_result,
                        ),
                    )
        spatial_cages = None
        if spatial_sink is not None:
            spatial_cages = spatial_sink.publish(plan)
        _write_analyze_tracking_outputs(plan, tracking_results, spatial_cages=spatial_cages)
    except Exception as exc:
        progress.close()
        for session in render_sessions.values():
            session.abort()
        _write_failed_run_configs(
            args,
            execution_config,
            input_path,
            paths,
            Path(args.output),
            topology,
            workers,
            backend,
            run_started_at,
            started_at,
            grouping,
            plan,
            group_configs,
            requested_output_types,
            grouping_warnings,
            rows_by_index,
            exc,
        )
        if tracking_sink is not None:
            tracking_sink.close()
        raise

    rows = [rows_by_index[index] for index in sorted(rows_by_index)]
    finished_at = datetime.now().astimezone()
    root_info = build_run_info(
        args,
        execution_config,
        input_path,
        Path(args.output),
        paths,
        topology,
        workers,
        backend,
        perf_counter() - started_at,
        run_started_at,
        finished_at,
        rows,
    )
    if grouping is not None:
        _add_grouping_metadata(
            root_info,
            grouping,
            plan,
            group_configs,
            requested_output_types,
            grouping_warnings,
        )
    run_status, run_error = _completion_status(rows)
    root_info.update(status=run_status, error=run_error)
    citation_evidence_by_group = _analyze_citation_evidence_by_group(
        grouping,
        execution_config,
        group_configs,
        rows_by_index,
        tracking_results,
    )
    root_info.update(_merge_citation_evidence(citation_evidence_by_group.values()))
    try:
        _write_completed_reports(
            args,
            root_info,
            execution_config,
            input_path,
            topology,
            grouping,
            plan,
            group_configs,
            requested_output_types,
            grouping_warnings,
            rows_by_index,
            workers,
            backend,
            run_started_at,
            finished_at,
            perf_counter() - started_at,
            citation_evidence_by_group,
        )
    except Exception as exc:
        root_info.update(status="failed", error=str(exc))
        write_run_config(Path(args.output), execution_config, root_info)
        if tracking_sink is not None:
            tracking_sink.close()
        raise

    final_finished_at = datetime.now().astimezone()
    total_seconds = perf_counter() - started_at
    analysis_seconds = max(0.0, analysis_completed_at - started_at)
    write_seconds = max(0.0, total_seconds - analysis_seconds)
    root_info.update(
        elapsed_seconds=round(total_seconds, 3),
        analysis_seconds=round(analysis_seconds, 3),
        write_seconds=round(write_seconds, 3),
        finish_time=final_finished_at.strftime("%H:%M:%S"),
        finished_at=final_finished_at.isoformat(timespec="seconds"),
    )
    final_config = _final_root_config(grouping, execution_config, group_configs)
    write_run_config(Path(args.output), final_config, root_info)
    # ``requested_frames`` has one input-independent meaning: frames selected
    # for analysis, including GRO files that failed during topology pre-scan.
    requested_frames = int(
        plan.sampling.get(
            "requested_frames",
            int(plan.sampling.get("selected_frames", len(paths)))
            + int(plan.sampling.get("failed_sources", 0) or 0),
        )
    )
    statistics = completed_run_statistics(
        root_info,
        final_config,
        result_path=Path(args.output),
        requested_frames=requested_frames,
        analysis_seconds=analysis_seconds,
        write_seconds=write_seconds,
        total_seconds=total_seconds,
        track=bool(
            root_info.get("executed_features", {}).get("cage_tracking", False)
        ),
    )
    statistics["render_script_paths"] = tuple(published_render_scripts)
    statistics["diagnostic_messages"] = diagnostics.consume()
    refresh_terminal()
    print_final_results(root_info, final_config, statistics)
    if tracking_sink is not None:
        tracking_sink.close()
    return ALL_FRAMES_FAILED_EXIT_STATUS if run_status == "failed" else 0


class _ProgressBridge:
    """Translate workflow events into the established terminal display."""

    def __init__(
        self,
        plan: RunPlan,
        config: Mapping[str, Any],
        group_configs: Mapping[int, Mapping[str, Any]],
        started_at: float,
    ) -> None:
        configs = tuple(group_configs.values()) or (config,)
        include_cluster = any(
            bool(item.get("hydrate_cluster", {}).get("enabled", False))
            for item in configs
        )
        include_patch = any(
            bool(item.get("half_cage", {}).get("enabled", False))
            or bool(item.get("quasi_cage", {}).get("enabled", False))
            for item in configs
        )
        cpp = all(is_cpp_mode(item.get("mode")) for item in configs)
        unit = "Files" if plan.input_kind in {
            InputKind.GRO_BATCH,
        } else "Frames"
        multiple_tasks = len(plan.tasks) > 1
        if (
            multiple_tasks
            and plan.policy.backend != "serial"
            and plan.policy.workers > 1
        ):
            self._display: RunProgressDisplay | ParallelRunProgressDisplay = (
                ParallelRunProgressDisplay(
                    len(plan.tasks),
                    plan.policy.workers,
                    started_at,
                    include_cluster,
                    cpp_mode=cpp,
                    include_patch_stage=include_patch,
                    math_threads=plan.policy.math_threads,
                    policy=compact_worker_policy(worker_policy_text(dict(config))),
                    unit=unit,
                    backend=plan.policy.backend,
                )
            )
            self._parallel = True
        else:
            thread_word = "thread" if plan.policy.math_threads == 1 else "threads"
            serial_execution = (
                f"1 process x {plan.policy.math_threads} {thread_word} "
                f"[{compact_worker_policy(worker_policy_text(dict(config)))}]"
                if unit == "Files" and multiple_tasks
                else None
            )
            self._display = RunProgressDisplay(
                len(plan.tasks),
                started_at,
                include_cluster,
                cpp_mode=cpp,
                include_patch_stage=include_patch,
                unit=unit,
                execution=serial_execution,
            )
            self._parallel = False
        self._closed = False

    def __call__(self, event: AnalysisEvent) -> None:
        task = event.task
        if task is None:
            return
        if event.kind == "task-start":
            if self._parallel:
                self._display.start_file(task.task_index, task.display_name)  # type: ignore[union-attr]
            else:
                self._display.start_frame(task.task_index, task.display_name)  # type: ignore[union-attr]
        elif event.kind == "stage" and event.stage:
            if self._parallel:
                self._display.update_stage(task.task_index, event.stage)  # type: ignore[union-attr]
            else:
                self._display.update_stage(event.stage)  # type: ignore[union-attr]
        elif event.kind in {"task-complete", "task-cancelled"}:
            success = event.kind == "task-complete" and event.status == "ok"
            if self._parallel:
                self._display.complete_file(task.task_index, success)  # type: ignore[union-attr]
            else:
                self._display.complete_frame(success)  # type: ignore[union-attr]

    def close(self) -> None:
        if not self._closed:
            self._display.close()
            self._closed = True


def _resolve_lammps_mapping(
    config: dict[str, Any],
    args: Namespace,
    topology: Path | None,
) -> None:
    if not str(config["input"]["format"]).startswith("lammps-"):
        return
    lammps = config["input"]["lammps"]
    explicit = bool(lammps.get("type_map"))
    resolved = {}
    rebuilt = False
    if topology is not None:
        resolved, rebuilt = inspect_lammps_topology_mapping(topology, lammps)
    lammps["resolved_type_map"] = {
        type_id: (
            {"ignore": True}
            if entry.ignore
            else {"resname": entry.resname, "atomname": entry.atomname}
        )
        for type_id, entry in sorted(resolved.items(), key=lambda item: int(item[0]))
    }
    mapping = ", ".join(
        f"{type_id}=ignore"
        if entry.ignore
        else f"{type_id}={entry.resname}/{entry.atomname}"
        for type_id, entry in sorted(resolved.items(), key=lambda item: int(item[0]))
    )
    if explicit:
        source = str(Path(args.config).resolve()) if args.config else "<configuration>"
    else:
        source = "auto (DATA topology)"
        if rebuilt:
            source += "; molecule IDs rebuilt from Bonds"
    lammps["type_map_source"] = f"{source}: {mapping}" if mapping else source


def _resolve_plan_metadata(
    plan: RunPlan,
    grouping: GroGroupingResult | None,
) -> tuple[RunPlan, dict[str, Any], dict[int, dict[str, Any]]]:
    config = deepcopy(dict(plan.context.config))
    groups = {
        int(key): deepcopy(dict(value))
        for key, value in plan.context.group_configs.items()
    }
    if grouping is not None and groups:
        modes: dict[str, str] = {}
        reasons: dict[str, str] = {}
        for group in grouping.groups:
            label = "result" if grouping.group_count == 1 else f"result_{group.label}"
            graph = groups[group.group_index]["graph"]
            modes[label] = str(graph["effective_bond_mode"])
            reason = str(graph.get("effective_bond_mode_reason", ""))
            if reason:
                reasons[label] = reason
        config["graph"]["effective_bond_mode_by_group"] = modes
        config["graph"]["effective_bond_mode_reason_by_group"] = reasons
        unique_modes = set(modes.values())
        if len(unique_modes) == 1:
            config["graph"]["effective_bond_mode"] = next(iter(unique_modes))
            unique_reasons = set(reasons.values())
            if len(unique_reasons) == 1:
                config["graph"]["effective_bond_mode_reason"] = next(iter(unique_reasons))
        else:
            config["graph"].pop("effective_bond_mode", None)
            config["graph"].pop("effective_bond_mode_reason", None)
    context = replace(plan.context, config=config, group_configs=groups)
    return replace(plan, context=context), config, groups


def _prepare_render_sessions(
    plan: RunPlan,
    config: dict[str, Any],
    group_configs: Mapping[int, dict[str, Any]],
) -> tuple[dict[int | str, RenderSession], RunPlan]:
    sessions: dict[int | str, RenderSession] = {}
    group_fragment_dirs: dict[int, Path] = {}
    if group_configs:
        for key, group_config in group_configs.items():
            root = Path(plan.context.group_output_roots[key])
            if not output_enabled(group_config, "sqq-render"):
                continue
            graph = group_config["graph"]
            session = RenderSession.create(
                root,
                RenderSpec(
                    component_roles=group_config,
                    requested_graph_mode=graph.get("bond_mode"),
                    effective_graph_mode=graph.get("effective_bond_mode"),
                    atom_scope=group_config.get("render", {}).get("atom_scope", "full"),
                ),
            )
            sessions[key] = session
            group_fragment_dirs[key] = session.fragment_dir
        context = replace(plan.context, group_fragment_dirs=group_fragment_dirs)
    else:
        root = plan.context.output_root
        if output_enabled(config, "sqq-render"):
            graph = config["graph"]
            session = RenderSession.create(
                root,
                RenderSpec(
                    component_roles=config,
                    requested_graph_mode=graph.get("bond_mode"),
                    effective_graph_mode=graph.get("effective_bond_mode"),
                    atom_scope=config.get("render", {}).get("atom_scope", "full"),
                ),
            )
            sessions["run"] = session
            context = replace(plan.context, fragment_dir=session.fragment_dir)
        else:
            context = plan.context
    return sessions, replace(plan, context=context)


def _rows_by_input_index(
    outcomes: tuple[TaskOutcome, ...],
    grouping: GroGroupingResult | None,
) -> dict[int, dict[str, Any]]:
    rows = {outcome.task_index: dict(outcome.row) for outcome in outcomes}
    if grouping is not None:
        for failure in grouping.failures:
            rows[failure.source_index] = failed_row(
                failure.path.stem,
                str(failure.path),
                failure.error,
            )
    return rows


def _analyze_citation_evidence_by_group(
    grouping: GroGroupingResult | None,
    config: Mapping[str, Any],
    group_configs: Mapping[int, Mapping[str, Any]],
    rows_by_index: Mapping[int, Mapping[str, Any]],
    tracking_results: Mapping[int | str, TrackingResult],
) -> dict[int | str, dict[str, Any]]:
    """Freeze the citation evidence used by reports and the final terminal."""
    if grouping is None or not grouping.groups:
        rows = [rows_by_index[index] for index in sorted(rows_by_index)]
        return {
            "run": _completed_analyze_citation_evidence(
                config,
                rows,
                tracking_results.get("run"),
            )
        }

    evidence: dict[int | str, dict[str, Any]] = {}
    for group in grouping.groups:
        rows = [
            rows_by_index[index]
            for index in group.source_indices
            if index in rows_by_index
        ]
        evidence[group.group_index] = _completed_analyze_citation_evidence(
            group_configs[group.group_index],
            rows,
            tracking_results.get(group.group_index),
        )
    return evidence


def _completed_analyze_citation_evidence(
    config: Mapping[str, Any],
    rows: Sequence[Mapping[str, Any]],
    tracking: TrackingResult | None,
) -> dict[str, Any]:
    successful = sum(
        str(row.get("status", "")).strip().casefold() == "ok" for row in rows
    )
    track_completed = tracking is not None and len(tracking.frames) >= 2
    guest_residence_evaluated = bool(
        track_completed
        and tracking is not None
        and any(observation.guest_ids for observation in tracking.observations)
    )
    return completed_citation_evidence(
        config,
        successful_frames=successful,
        completed_outputs=normalize_output_types(
            config.get("output", {}).get("types")  # type: ignore[union-attr]
        ),
        track=track_completed,
        occupancy_evaluated=any(
            int(row.get("n_guests", 0) or 0) > 0
            for row in rows
            if str(row.get("status", "")).strip().casefold() == "ok"
        ),
        guest_residence_evaluated=guest_residence_evaluated,
    )


def _merge_citation_evidence(
    values: Iterable[Mapping[str, Any]],
) -> dict[str, Any]:
    """Merge independently executed topology-group evidence for the run root."""
    items = list(values)
    features: dict[str, bool] = {}
    order_parameters: list[str] = []
    completed_outputs: list[str] = []
    successful_frames = 0
    occupancy_evaluated = False
    guest_residence_evaluated = False
    for item in items:
        successful_frames += int(item.get("successful_frames", 0) or 0)
        raw_features = item.get("executed_features", {})
        if isinstance(raw_features, Mapping):
            for name, enabled in raw_features.items():
                features[str(name)] = features.get(str(name), False) or bool(enabled)
        for target, values_key in (
            (order_parameters, "executed_order_parameters"),
            (completed_outputs, "completed_outputs"),
        ):
            for value in item.get(values_key, ()) or ():
                text = str(value)
                if text not in target:
                    target.append(text)
        occupancy_evaluated = occupancy_evaluated or bool(
            item.get("occupancy_evaluated", False)
        )
        guest_residence_evaluated = guest_residence_evaluated or bool(
            item.get("guest_residence_evaluated", False)
        )
    return {
        "successful_frames": successful_frames,
        "executed_features": features,
        "executed_order_parameters": tuple(order_parameters),
        "completed_outputs": tuple(completed_outputs),
        "occupancy_evaluated": occupancy_evaluated,
        "guest_residence_evaluated": guest_residence_evaluated,
    }


def _write_completed_reports(
    args: Namespace,
    root_info: dict[str, Any],
    config: dict[str, Any],
    input_path: Path,
    topology: Path | None,
    grouping: GroGroupingResult | None,
    plan: RunPlan,
    group_configs: Mapping[int, dict[str, Any]],
    requested_output_types: list[str],
    grouping_warnings: list[str],
    rows_by_index: Mapping[int, dict[str, Any]],
    workers: int,
    backend: str,
    started_at: datetime,
    finished_at: datetime,
    elapsed: float,
    citation_evidence_by_group: Mapping[int | str, Mapping[str, Any]],
) -> None:
    root = plan.context.output_root
    all_rows = [rows_by_index[index] for index in sorted(rows_by_index)]
    if grouping is None:
        root_info["summary_write"] = write_summary(
            all_rows,
            root,
            config,
            write_xlsx=output_enabled(config, "summary-xlsx"),
            run_info=root_info,
        )
        write_run_config(root, config, root_info)
        return
    if grouping.info_only_fallback_required or not grouping.groups:
        write_run_config(root, config, root_info)
        return
    if grouping.group_count == 1:
        group = grouping.groups[0]
        group_config = group_configs[group.group_index]
        root_info["topology_group"] = "single"
        root_info["topology_fingerprint"] = group.fingerprint
        root_info["summary_write"] = write_summary(
            all_rows,
            root,
            group_config,
            write_xlsx=output_enabled(group_config, "summary-xlsx"),
            run_info=root_info,
        )
        write_run_config(root, group_config, root_info)
        return

    metrics: dict[str, Any] = {}
    for group in grouping.groups:
        group_rows = [
            rows_by_index[index]
            for index in group.source_indices
            if index in rows_by_index
        ]
        group_info = _group_run_info(
            args,
            input_path,
            topology,
            group,
            group_configs[group.group_index],
            Path(plan.context.group_output_roots[group.group_index]),
            workers,
            backend,
            started_at,
            finished_at,
            elapsed,
            group_rows,
            grouping,
            requested_output_types,
            grouping_warnings,
        )
        group_status, group_error = _completion_status(group_rows)
        group_info.update(status=group_status, error=group_error)
        group_info.update(citation_evidence_by_group.get(group.group_index, {}))
        metric = write_summary(
            group_rows,
            Path(plan.context.group_output_roots[group.group_index]),
            group_configs[group.group_index],
            write_xlsx=output_enabled(group_configs[group.group_index], "summary-xlsx"),
            run_info=group_info,
        )
        group_info["summary_write"] = metric
        write_run_config(
            Path(plan.context.group_output_roots[group.group_index]),
            group_configs[group.group_index],
            group_info,
        )
        metrics[str(group.label)] = metric
    root_info["summary_write"] = {"groups": metrics}
    write_run_config(root, config, root_info)


def _write_initial_group_configs(
    args: Namespace,
    input_path: Path,
    topology: Path | None,
    grouping: GroGroupingResult | None,
    plan: RunPlan,
    group_configs: Mapping[int, dict[str, Any]],
    requested_output_types: list[str],
    grouping_warnings: list[str],
    workers: int,
    backend: str,
    started_at: datetime,
) -> None:
    if grouping is None or grouping.group_count <= 1 or grouping.info_only_fallback_required:
        return
    for group in grouping.groups:
        info = _group_run_info(
            args,
            input_path,
            topology,
            group,
            group_configs[group.group_index],
            Path(plan.context.group_output_roots[group.group_index]),
            workers,
            backend,
            started_at,
            started_at,
            0.0,
            [],
            grouping,
            requested_output_types,
            grouping_warnings,
        )
        info.update(status="running", error="")
        write_run_config(
            Path(plan.context.group_output_roots[group.group_index]),
            group_configs[group.group_index],
            info,
        )


def _write_failed_run_configs(
    args: Namespace,
    config: dict[str, Any],
    input_path: Path,
    paths: list[Path],
    root: Path,
    topology: Path | None,
    workers: int,
    backend: str,
    started_at_wall: datetime,
    started_at: float,
    grouping: GroGroupingResult | None,
    plan: RunPlan,
    group_configs: Mapping[int, dict[str, Any]],
    requested_output_types: list[str],
    grouping_warnings: list[str],
    rows_by_index: Mapping[int, dict[str, Any]],
    error: Exception,
) -> None:
    failed_at = datetime.now().astimezone()
    rows = [rows_by_index[index] for index in sorted(rows_by_index)]
    info = build_run_info(
        args,
        config,
        input_path,
        root,
        paths,
        topology,
        workers,
        backend,
        perf_counter() - started_at,
        started_at_wall,
        failed_at,
        rows,
    )
    if grouping is not None:
        _add_grouping_metadata(
            info,
            grouping,
            plan,
            group_configs,
            requested_output_types,
            grouping_warnings,
        )
    info.update(status="failed", error=str(error))
    try:
        write_run_config(root, config, info)
    except Exception:
        pass
    if grouping is None or grouping.group_count <= 1 or grouping.info_only_fallback_required:
        return
    for group in grouping.groups:
        group_rows = [rows_by_index[i] for i in group.source_indices if i in rows_by_index]
        group_info = _group_run_info(
            args,
            input_path,
            topology,
            group,
            group_configs[group.group_index],
            Path(plan.context.group_output_roots[group.group_index]),
            workers,
            backend,
            started_at_wall,
            failed_at,
            perf_counter() - started_at,
            group_rows,
            grouping,
            requested_output_types,
            grouping_warnings,
        )
        group_info.update(status="failed", error=str(error))
        try:
            write_run_config(
                Path(plan.context.group_output_roots[group.group_index]),
                group_configs[group.group_index],
                group_info,
            )
        except Exception:
            pass


def _group_run_info(
    args: Namespace,
    input_path: Path,
    topology: Path | None,
    group: GroTopologyGroup,
    config: dict[str, Any],
    outdir: Path,
    workers: int,
    backend: str,
    started_at: datetime,
    finished_at: datetime,
    elapsed: float,
    rows: list[dict[str, Any]],
    grouping: GroGroupingResult,
    requested_output_types: list[str],
    grouping_warnings: list[str],
) -> dict[str, Any]:
    info = build_run_info(
        args,
        config,
        input_path,
        outdir,
        list(group.paths),
        topology,
        workers,
        backend,
        elapsed,
        started_at,
        finished_at,
        rows,
    )
    info.update(grouping.limit_metadata())
    info.update(
        topology_grouping=_grouping_policy(grouping),
        topology_group=group.label,
        topology_fingerprint=group.fingerprint,
        topology_source_mapping=[
            item
            for item in grouping.source_mapping()
            if item.get("group_index") == group.group_index
        ],
        requested_output_types=list(requested_output_types),
        output_policy="mode/configured outputs",
        warnings=list(grouping_warnings),
    )
    return info


def _add_grouping_metadata(
    info: dict[str, Any],
    grouping: GroGroupingResult,
    plan: RunPlan,
    group_configs: Mapping[int, dict[str, Any]],
    requested_output_types: list[str],
    grouping_warnings: list[str],
) -> None:
    info.update(grouping.limit_metadata())
    info["topology_grouping"] = _grouping_policy(grouping)
    info["topology_groups"] = [
        {
            "group_index": group.group_index,
            "group_label": group.label,
            "fingerprint": group.fingerprint,
            "source_count": len(group.inputs),
            "output_dir": str(
                Path(plan.context.group_output_roots[group.group_index]).resolve()
            ),
            "effective_graph_mode": group_configs[group.group_index]["graph"].get(
                "effective_bond_mode",
                group_configs[group.group_index]["graph"]["bond_mode"],
            ),
            "effective_graph_mode_reason": group_configs[group.group_index]["graph"].get(
                "effective_bond_mode_reason", ""
            ),
            "sources": [str(path.resolve()) for path in group.paths],
        }
        for group in grouping.groups
    ]
    info["topology_source_mapping"] = list(grouping.source_mapping())
    info["requested_output_types"] = list(requested_output_types)
    info["output_policy"] = (
        "forced info-only"
        if grouping.info_only_fallback_required
        else "mode/configured outputs"
    )
    info["warnings"] = list(grouping_warnings)


def _grouping_warnings(grouping: GroGroupingResult | None) -> list[str]:
    if grouping is None or not grouping.info_only_fallback_required:
        return []
    message = (
        f"Detected {grouping.group_count} independent GRO topology groups, above "
        f"the supported A-Z limit ({grouping.group_limit}). All readable files "
        "will be analyzed with info-only output; summaries, GRO output, and VMD "
        "output are disabled for this run."
    )
    warnings.warn(message, UserWarning, stacklevel=3)
    return [message]


def _grouping_policy(grouping: GroGroupingResult) -> str:
    if grouping.info_only_fallback_required:
        return "info-only (>26 topology groups)"
    if grouping.group_count <= 1:
        return "single result root"
    return "separate result_A ... result_Z roots"


def _validate_shared_gro_topology(
    topology: Path | None,
    grouping: GroGroupingResult,
) -> None:
    if topology is None:
        return
    if topology.suffix.lower() != ".gro":
        raise ValueError(
            "Multiple independent GRO inputs require a GRO file for --top/-t "
            "so SQQ can validate every source topology."
        )
    descriptor = gro_topology_descriptor(read_gro(topology))
    mismatches = [
        str(item.path)
        for item in grouping.assignments
        if item.descriptor != descriptor
    ]
    if mismatches:
        raise ValueError(
            f"Shared topology {topology} does not match these GRO source(s):\n  - "
            + "\n  - ".join(mismatches)
        )


def _final_root_config(
    grouping: GroGroupingResult | None,
    config: dict[str, Any],
    group_configs: Mapping[int, dict[str, Any]],
) -> dict[str, Any]:
    if grouping is not None and grouping.group_count == 1 and grouping.groups:
        return group_configs[grouping.groups[0].group_index]
    return config


def _is_multi_gro(paths: list[Path]) -> bool:
    return len(paths) > 1 and all(path.suffix.lower() == ".gro" for path in paths)


__all__ = [
    "AnalysisEvent",
    "AnalysisRunner",
    "AnalysisSink",
    "analyze",
    "analyze_frame",
    "build_run_plan",
]
