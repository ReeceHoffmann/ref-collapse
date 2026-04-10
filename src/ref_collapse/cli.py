"""CLI entry point for ref-collapse."""

import argparse
import sys
from pathlib import Path

from ref_collapse import __version__
from ref_collapse.collapse import run_collapse
from ref_collapse.summarize import summarize_validation
from ref_collapse.utils import load_file
from ref_collapse.validate import validate_reference


def _positive_int(value: str) -> int:
    """Argparse type: positive integer."""
    try:
        n = int(value)
    except ValueError:
        raise argparse.ArgumentTypeError(f"{value!r} is not an integer")
    if n < 1:
        raise argparse.ArgumentTypeError(f"threads must be >= 1, got {n}")
    return n


def _json_gz_path(value: str) -> str:
    """Argparse type: path must end with .json.gz."""
    if not value.endswith(".json.gz"):
        raise argparse.ArgumentTypeError(f"path must end with .json.gz, got {value!r}")
    return value


def _dir_path(value: str) -> str:
    """Argparse type: must be a directory (or a creatable path)."""
    p = Path(value)
    if p.exists() and not p.is_dir():
        raise argparse.ArgumentTypeError(f"{value!r} exists but is not a directory")
    return value


def _identity_float(value: str) -> float:
    """Argparse type: float in [0.8, 1.0]."""
    try:
        f = float(value)
    except ValueError:
        raise argparse.ArgumentTypeError(f"{value!r} is not a float")
    if not (0.8 <= f <= 1.0):
        raise argparse.ArgumentTypeError(
            f"identity must be between 0.8 and 1.0, got {f}"
        )
    return f


def build_parser() -> argparse.ArgumentParser:
    parser = argparse.ArgumentParser(
        prog="ref",
        description="ref-collapse: collapse and validate reference structures.",
    )
    parser.add_argument(
        "--version", action="version", version=f"%(prog)s {__version__}"
    )

    threads_parent = argparse.ArgumentParser(add_help=False)
    threads_parent.add_argument(
        "-t",
        "--threads",
        type=_positive_int,
        default=1,
        metavar="N",
        help="number of threads (default: 1)",
    )

    subparsers = parser.add_subparsers(dest="mode", metavar="<mode>")
    subparsers.required = True

    # --- collapse ---
    collapse = subparsers.add_parser(
        "collapse",
        help="Collapse a reference file and print statistics.",
        parents=[threads_parent],
    )
    collapse.add_argument(
        "-i",
        "--identity",
        type=_identity_float,
        default=0.99,
        metavar="F",
        help="identity threshold 0.8-1.0 (default: 0.99)",
    )
    collapse.add_argument(
        "--source-ref",
        required=True,
        type=_json_gz_path,
        metavar="PATH",
        help="path to reference.json.gz file",
    )
    collapse.add_argument(
        "-r",
        "--results-dir",
        default="./results",
        type=_dir_path,
        metavar="DIR",
        help="directory to write output files (default: ./results)",
    )
    collapse.add_argument(
        "-o",
        "--output",
        default="collapsed_reference.json.gz",
        type=_json_gz_path,
        metavar="FILE",
        help="output filename within results-dir (default: collapsed_reference.json.gz)",  # noqa: E501
    )
    collapse.add_argument(
        "-w",
        "--work-dir",
        default="./work",
        metavar="DIR",
        help="working directory for intermediate files (default: ./work)",
    )
    collapse.add_argument(
        "--validate",
        action="store_true",
        default=False,
        help="run validation pipeline on collapsed OTUs after collapse",
    )

    # --- validate ---
    validate = subparsers.add_parser(
        "validate",
        help="Identify OTUs where collapse reduced isolate count.",
        parents=[threads_parent],
    )
    validate.add_argument(
        "-s",
        "--source-ref",
        required=True,
        type=_json_gz_path,
        metavar="PATH",
        help="path to the original reference.json.gz file",
    )
    validate.add_argument(
        "-c",
        "--collapsed",
        required=True,
        type=_json_gz_path,
        metavar="PATH",
        help="path to the collapsed reference.json.gz file",
    )
    validate.add_argument(
        "-r",
        "--results-dir",
        default="./results",
        type=_dir_path,
        metavar="DIR",
        help="directory to write validation output files (default: ./results)",
    )
    validate.add_argument(
        "-w",
        "--work-dir",
        default="./work",
        metavar="DIR",
        help="working directory for intermediate files (default: ./work)",
    )

    # --- summarize ---
    summarize = subparsers.add_parser(
        "summarize",
        help="Print alignment rate summary from a previous validation run.",
    )
    summarize.add_argument(
        "-r",
        "--results-dir",
        default="./results",
        type=_dir_path,
        metavar="DIR",
        help="directory from a previous validation run (default: ./results)",
    )
    summarize.add_argument(
        "-w",
        "--work-dir",
        default="./work",
        metavar="DIR",
        help="working directory from a previous validation run (default: ./work)",
    )

    return parser


def parse_args(args=None) -> argparse.Namespace:
    return build_parser().parse_args(args)


def _make_dirs(*dirs: str | Path) -> None:
    for d in dirs:
        try:
            Path(d).mkdir(parents=True, exist_ok=True)
        except PermissionError as exc:
            sys.exit(f"error: cannot create {d}: {exc}")


def main() -> None:
    ns = parse_args()
    if ns.mode == "collapse":
        _make_dirs(ns.work_dir, ns.results_dir)
        run_collapse(
            path=ns.source_ref,
            results_dir=ns.results_dir,
            output=ns.output,
            threads=ns.threads,
            identity=ns.identity,
            work_dir=ns.work_dir,
            validate=ns.validate,
        )
    elif ns.mode == "validate":
        _make_dirs(ns.work_dir, ns.results_dir)
        validate_reference(
            load_file(ns.source_ref),
            load_file(ns.collapsed),
            work_dir=Path(ns.work_dir),
            results_dir=Path(ns.results_dir),
            threads=ns.threads,
        )
    elif ns.mode == "summarize":
        _make_dirs(ns.work_dir, ns.results_dir)
        summarize_validation(Path(ns.work_dir), Path(ns.results_dir))


if __name__ == "__main__":
    main()
