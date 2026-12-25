"""Stream geometry fragments and finish each system's optional PSD reports."""

from pathlib import Path

from ...config import output_enabled
from ...io.spatial_analysis.state import GeometryStateWriter, publish_state, read_manifest
from ...runtime.contracts import FrameTask, RunPlan, TaskOutcome
from ..psd.runner import run_psd


class AnalyzeSpatialSink:
    def __init__(self, workspace: Path):
        self.workspace = workspace
        self.groups: dict[int | str | None, tuple[FrameTask, GeometryStateWriter]] = {}

    def start(self, plan: RunPlan) -> None:
        self.groups.clear()

    def consume(self, task: FrameTask, outcome: TaskOutcome) -> None:
        key = task.group_key
        if key not in self.groups:
            writer = GeometryStateWriter(self.workspace / f"state_{len(self.groups)}")
            self.groups[key] = task, writer
        _, writer = self.groups[key]
        fragment = self.workspace / f"frame_{task.task_index}.npz"
        if outcome.ok:
            writer.add(task.frame_index, fragment)
        else:
            writer.failed_frames.append(task.frame_index)
            fragment.unlink(missing_ok=True)

    def finish(self, plan, outcomes):
        # Publication and optional computation happen with the other output writers.
        pass

    def publish(self, plan: RunPlan) -> dict:
        context = plan.context
        cages = {}
        for key, (example, writer) in self.groups.items():
            config = context.config_for(example)
            section = config["pore_analysis"]
            root = context.output_root_for(example)
            state = writer.finish({
                "pore_analysis": section,
                "cage_enabled": config["cage"]["enabled"],
                "summary_csv_dir": config["output"]["summary_csv_dir"],
            })
            if state is None:
                continue
            if section["save_state"]:
                state = publish_state(state, root)
            if section["output"] != ["off"]:
                cages[key if key is not None else "run"] = run_psd(
                    state, read_manifest(state), config, root,
                    include_cages=output_enabled(config, "cage-info"),
                    cage_spool_dir=self.workspace / f"cages_{len(cages)}",
                )
        return cages
