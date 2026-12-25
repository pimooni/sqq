"""Command-line interface for SQQ."""

from __future__ import annotations

import argparse
import os
import sys
from pathlib import Path

from . import __release_date__, __version__
from .config import ORDER_PARAMETER_CHOICES
from .exceptions import SQQError
from .ui.banner import HELP_BANNER
from .ui.update_check import start_update_check
from .workflow.analyze import analyze
from .workflow.init import initialize_config
from .workflow.track import track
from .workflow.vmd import run_vmd_command
from .workflow.vmd import VMD_COMMAND_HELP


ROOT_EPILOG = """
Quick start:
  sqq init
  sqq analyze -i test.gro -o ./result_sqq
  sqq analyze -i traj.xtc -t topol.gro -c sqq_config.yaml -o ./result_sqq
  sqq track --source ./result_sqq --target 512,sI -o ./result_track
  sqq psd --source ./result_sqq
  sqq vmd ./result_sqq

Use `sqq <command> -h` for command options.
""".strip()


VERSION_LINE = f"SQQ version: {__version__}   Release date: {__release_date__}"
ROOT_HELP_HEADER = f"{HELP_BANNER}\n\n{VERSION_LINE}"
ENGINE_CHOICES = ("00", "py", "99", "cpp")


class DescriptionFirstArgumentParser(argparse.ArgumentParser):
    """Place the root description before argparse's usage line."""

    def _print_message(self, message: str, file=None) -> None:
        """Write help safely on legacy Windows code pages."""
        if not message:
            return
        target = file or sys.stderr
        encoding = getattr(target, "encoding", None) or "utf-8"
        safe_message = message.encode(encoding, errors="replace").decode(
            encoding,
            errors="replace",
        )
        target.write(safe_message)

    def parse_args(
        self,
        args: list[str] | None = None,
        namespace: argparse.Namespace | None = None,
    ) -> argparse.Namespace:
        """Reject renamed options with an actionable migration error."""
        arguments = list(sys.argv[1:] if args is None else args)
        for index, option in enumerate(arguments):
            if (
                option == "-m"
                or option.startswith("-m=")
                or option in {f"-m{engine}" for engine in ENGINE_CHOICES}
            ):
                self.error(
                    "-m has been replaced by -e.\nUse: -e py"
                )
            if option == "--mode" or option.startswith("--mode="):
                self.error(
                    "--mode has been replaced by --engine.\nUse: --engine py"
                )
            if option == "--pairs" or option.startswith("--pairs="):
                self.error(
                    "--pairs has been replaced by --pair.\nUse: --pair PAIRS.txt"
                )
            pore_flag = option.split("=", 1)[0]
            if pore_flag == "--hydrate-psd":
                self.error("--hydrate-psd has been replaced by --pore-analysis.\n"
                           "Use: --pore-analysis hydrate-psd")
            if pore_flag == "--psd":
                value = option.partition("=")[2] if "=" in option else (
                    arguments[index + 1] if index + 1 < len(arguments) else ""
                )
                if value.strip().lower() == "on":
                    self.error("--psd on has been replaced by --pore-analysis psd. "
                               "--psd also accepts the same output list, e.g. --psd all.")
        return super().parse_args(arguments, namespace)

    def format_help(self) -> str:
        formatter = self._get_formatter()
        formatter.add_usage(self.usage, self._actions, self._mutually_exclusive_groups)
        for action_group in self._action_groups:
            formatter.start_section(action_group.title)
            formatter.add_text(action_group.description)
            formatter.add_arguments(action_group._group_actions)
            formatter.end_section()
        formatter.add_text(self.epilog)
        body = formatter.format_help().lstrip()
        if self.description:
            return f"{self.description.rstrip()}\n{body}"
        return body


ANALYZE_EPILOG = """
Examples:
  sqq analyze -i test.gro -o ./result_sqq
  sqq analyze -i traj.xtc --top topol.gro -c sqq_config.yaml -o ./result_sqq
  sqq analyze -i ./gro -e py -b hbond -w 4 --order-parameter f3,f4,q6
  sqq analyze -i traj.lammpstrj -t system.data -o ./result_sqq
  sqq analyze -i md.gro -b pairs --pair water_pairs.txt
  sqq analyze -e cpp -i md.gro -s 4,5,6 -o ./result_sqq_cpp

Accepted engine values are 00, py, 99, and cpp. The default is py.
""".strip()


TRACK_EPILOG = """
Examples:
  sqq track --source ./result_sqq -o ./result_track
  sqq track --source ./result_sqq --target 512,51264,sI,t133 -o ./result_track
  sqq track -i traj.xtc -t topol.gro -dt 100 --target all -o ./result_track
  sqq track -i traj.lammpstrj -t system.data -e cpp -o ./result_track

Targets may be all, cage types, hydrate phases, or persistent IDs (t1, t2, ...).
Comma-separated targets are written to independent result directories.
Without -i or --source, Track searches the current directory for Analyze state.
""".strip()



def _add_analysis_arguments(
    command_parser: argparse.ArgumentParser,
    *,
    input_required: bool,
) -> None:
    """Add the intentionally small public analysis option surface."""
    command_parser.add_argument(
        "-i",
        "--input",
        metavar="INPUT",
        required=input_required,
        help=(
            "Input file or directory "
            "(.gro/.xyz/.xtc/.trr/.dump/.lammpstrj/.dcd)."
        ),
    )
    command_parser.add_argument(
        "-t",
        "--top",
        dest="topology",
        metavar="TOPOLOGY",
        help="GRO or LAMMPS DATA topology for trajectory input.",
    )
    command_parser.add_argument(
        "-c",
        "--config",
        metavar="CONFIG.yaml",
        help="YAML/JSON configuration file, e.g. sqq_config.yaml.",
    )
    command_parser.add_argument(
        "-o",
        "--output",
        metavar="RESULT_DIR",
        default="result_sqq",
        help="Output directory; default result_sqq.",
    )
    command_parser.add_argument(
        "-e",
        "--engine",
        choices=ENGINE_CHOICES,
        help="Analysis engine: py or cpp; compatibility presets 00/99 are accepted.",
    )
    command_parser.add_argument(
        "-w",
        "--worker",
        metavar="N|auto",
        default=None,
        help=(
            "Worker count or physical-core fraction, e.g. 4, 0.5, or 50%%; "
            "raw Track links frame results in order."
        ),
    )
    command_parser.add_argument(
        "-dt",
        "--delta-time",
        metavar="PS",
        type=float,
        help="Physical sampling interval in ps; default all stored frames.",
    )
    command_parser.add_argument(
        "-b",
        "--bond-mode",
        choices=("auto", "hbond", "oo", "pairs"),
        help="Water-graph connection mode.",
    )
    command_parser.add_argument(
        "-s",
        "--size",
        metavar="4,5,6,7",
        help="Ring and quasi-cage search sizes.",
    )
    command_parser.add_argument(
        "--find-half",
        choices=("on", "off"),
        help="Enable or disable standard half-cage search.",
    )
    command_parser.add_argument(
        "--find-quasi",
        choices=("on", "off"),
        help="Enable or disable layered quasi-cage search.",
    )
    command_parser.add_argument(
        "--find-cluster",
        choices=("on", "off"),
        help="Enable or disable hydrate-cluster search.",
    )
    command_parser.add_argument(
        "--phase-ratio",
        type=float,
        metavar="FRACTION",
        help="Phase-compatible neighbor fraction threshold (default 0.5; strict >).",
    )
    command_parser.add_argument(
        "--order-parameter",
        metavar="NAME[,NAME...]",
        help=(
            "Select order parameters. Choices: "
            + ", ".join(ORDER_PARAMETER_CHOICES)
            + "."
        ),
    )
    command_parser.add_argument(
        "--output-type",
        metavar="TYPE[,TYPE...]",
        help=(
            "Replace the output list; use default with extra types to extend "
            "the Analyze engine defaults. Track uses its fixed Track output set."
        ),
    )
    command_parser.add_argument(
        "--pair",
        dest="pair",
        metavar="PAIRS.txt",
        help="Pair file used with --bond-mode pairs.",
    )


def _add_pore_arguments(parser, *, analyze=False):
    names = ("--pore-analysis", "--psd") if analyze else ("--pore-analysis",)
    parser.add_argument(*names, metavar="OUTPUTS",
                        help="Select off, all, or a comma-separated list of "
                             "psd, hydrate-psd, hydrate-saturation (SQQ-Py).")
    parser.add_argument("--media-type", choices=("bulk", "platelet", "ball", "mix"),
                        help="Medium geometry; Analyze defaults to bulk.")
    parser.add_argument("--media-resname", metavar="NAME[,NAME...]",
                        help="Residue names of the solid pore skeleton.")


def build_parser() -> argparse.ArgumentParser:
    """Create the SQQ command-line interface."""
    parser = DescriptionFirstArgumentParser(
        prog="sqq",
        description=ROOT_HELP_HEADER,
        epilog=ROOT_EPILOG,
        formatter_class=argparse.RawDescriptionHelpFormatter,
    )
    parser.add_argument("-v", "--version", action="version", version=VERSION_LINE)
    subparsers = parser.add_subparsers(dest="command", required=True)

    init_parser = subparsers.add_parser(
        "init",
        help="Write a default sqq_config.yaml file.",
    )
    init_parser.add_argument(
        "-o",
        "--output",
        metavar="CONFIG.yaml",
        default="sqq_config.yaml",
        help="Output config path; default sqq_config.yaml.",
    )

    analyze_parser = subparsers.add_parser(
        "analyze",
        help="Analyze MD frames.",
        epilog=ANALYZE_EPILOG,
        formatter_class=argparse.RawDescriptionHelpFormatter,
    )
    _add_analysis_arguments(analyze_parser, input_required=True)
    _add_pore_arguments(analyze_parser, analyze=True)

    track_parser = subparsers.add_parser(
        "track",
        help="Track cages across analyzed frames.",
        epilog=TRACK_EPILOG,
        formatter_class=argparse.RawDescriptionHelpFormatter,
    )
    _add_analysis_arguments(track_parser, input_required=False)
    track_parser.add_argument(
        "--source",
        metavar="ANALYZE_RESULT",
        help="Import persistent Track state from an Analyze result directory.",
    )
    track_parser.add_argument(
        "--target",
        metavar="TARGET[,TARGET...]",
        default=None,
        help="Track all cages, cage types, phases, or persistent IDs; default all.",
    )

    psd_parser = subparsers.add_parser("psd", help="Compute pore reports from saved Analyze geometry.")
    psd_parser.add_argument("--source", required=True, metavar="ANALYZE_RESULT",
                            help="SQQ-Py Analyze result directory.")
    psd_parser.add_argument("-c", "--config", metavar="YAML", help="Override saved pore-analysis settings.")
    psd_parser.add_argument("-o", "--output", metavar="DIRECTORY",
                            help="Output directory; defaults to result_psd beside the source.")
    _add_pore_arguments(psd_parser)

    vmd_parser = subparsers.add_parser(
        "vmd",
        help="Locate and validate SQQ VMD render packages.",
        epilog=VMD_COMMAND_HELP,
        formatter_class=argparse.RawDescriptionHelpFormatter,
    )
    vmd_parser.add_argument(
        "path",
        nargs="?",
        default=".",
        metavar="PATH",
        help="Result directory, render directory, or SQQ .vmd.tcl file.",
    )

    return parser


def main(argv: list[str] | None = None) -> int:
    """Dispatch the selected SQQ subcommand."""
    parser = build_parser()
    argv = sys.argv[1:] if argv is None else argv
    if not argv:
        parser.print_help()
        return 0
    args = parser.parse_args(argv)
    if args.command == "init":
        out = Path(args.output)
        try:
            initialize_config(out)
        except FileExistsError as exc:
            print(f"Error: {exc}", file=sys.stderr)
            return 2
        print(f"Wrote default SQQ config: {out}")
        return 0
    if args.command == "analyze":
        start_update_check()
        return _run_user_command(analyze, args)
    if args.command == "track":
        start_update_check()
        return _run_user_command(track, args)
    if args.command == "psd":
        from .workflow.psd.command import psd

        return _run_user_command(psd, args)
    if args.command == "vmd":
        return run_vmd_command(args.path)
    raise AssertionError(f"Unhandled command: {args.command}")


def _run_user_command(command, args: argparse.Namespace) -> int:
    """Render expected user errors as one line unless debugging is enabled.

    A command may return its own non-zero status (Analyze does so when every
    requested frame failed); ``None`` means success.
    """
    try:
        status = command(args)
    except (
        SQQError,
        OSError,
        ValueError,
        RuntimeError,
    ) as exc:
        if _debug_enabled():
            raise
        message = " ".join(str(exc).split()) or type(exc).__name__
        _write_cli_error(f"Error: {message}\n")
        return 2
    return int(status or 0)


def _debug_enabled() -> bool:
    return os.environ.get("SQQ_DEBUG", "").strip().casefold() in {
        "1",
        "true",
        "yes",
        "on",
    }


def _write_cli_error(message: str) -> None:
    encoding = getattr(sys.stderr, "encoding", None) or "utf-8"
    safe = message.encode(encoding, errors="replace").decode(
        encoding,
        errors="replace",
    )
    sys.stderr.write(safe)
