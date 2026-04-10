"""Tests for the ref CLI argument parsing and dispatch."""

import pytest

from ref_collapse.cli import parse_args

# ---------------------------------------------------------------------------
# Happy-path parsing
# ---------------------------------------------------------------------------


def test_collapse_defaults():
    ns = parse_args(["collapse", "--source-ref", "ref.json.gz"])
    assert ns.mode == "collapse"
    assert ns.source_ref == "ref.json.gz"
    assert ns.results_dir == "./results"
    assert ns.output == "collapsed_reference.json.gz"
    assert ns.threads == 1
    assert ns.identity == 0.99
    assert ns.work_dir == "./work"


def test_collapse_results_dir_long():
    ns = parse_args(
        ["collapse", "--source-ref", "ref.json.gz", "--results-dir", "/out"]
    )
    assert ns.results_dir == "/out"


def test_collapse_results_dir_short():
    ns = parse_args(["collapse", "--source-ref", "ref.json.gz", "-r", "/out"])
    assert ns.results_dir == "/out"


def test_collapse_output_long():
    ns = parse_args(
        ["collapse", "--source-ref", "ref.json.gz", "--output", "my_ref.json.gz"]
    )
    assert ns.output == "my_ref.json.gz"


def test_collapse_output_short():
    ns = parse_args(["collapse", "--source-ref", "ref.json.gz", "-o", "my_ref.json.gz"])
    assert ns.output == "my_ref.json.gz"


def test_collapse_work_dir_long():
    ns = parse_args(
        ["collapse", "--source-ref", "ref.json.gz", "--work-dir", "/tmp/out"]
    )
    assert ns.work_dir == "/tmp/out"


def test_collapse_work_dir_short():
    ns = parse_args(["collapse", "--source-ref", "ref.json.gz", "-w", "/tmp/out"])
    assert ns.work_dir == "/tmp/out"


def test_collapse_all_args_long():
    ns = parse_args(
        [
            "collapse",
            "--threads",
            "4",
            "--identity",
            "0.95",
            "--source-ref",
            "ref.json.gz",
            "--results-dir",
            "/out",
            "--output",
            "out.json.gz",
        ]
    )
    assert ns.threads == 4
    assert ns.identity == 0.95
    assert ns.source_ref == "ref.json.gz"
    assert ns.results_dir == "/out"
    assert ns.output == "out.json.gz"


def test_collapse_all_args_short():
    ns = parse_args(
        [
            "collapse",
            "-t",
            "8",
            "-i",
            "0.80",
            "--source-ref",
            "ref.json.gz",
            "-r",
            "/out",
            "-o",
            "out.json.gz",
        ]
    )
    assert ns.threads == 8
    assert ns.identity == 0.80
    assert ns.source_ref == "ref.json.gz"


def test_collapse_identity_boundary_low():
    ns = parse_args(["collapse", "--source-ref", "f.json.gz", "--identity", "0.8"])
    assert ns.identity == 0.8


def test_collapse_identity_boundary_high():
    ns = parse_args(["collapse", "--source-ref", "f.json.gz", "--identity", "1.0"])
    assert ns.identity == 1.0


def test_collapse_identity_short():
    ns = parse_args(["collapse", "--source-ref", "f.json.gz", "-i", "0.95"])
    assert ns.identity == 0.95


def test_validate_subcommand():
    ns = parse_args(["validate", "-s", "ref.json.gz", "-c", "col.json.gz"])
    assert ns.mode == "validate"
    assert ns.results_dir == "./results"


def test_validate_results_dir():
    ns = parse_args(
        ["validate", "-s", "ref.json.gz", "-c", "col.json.gz", "-r", "/out"]
    )
    assert ns.results_dir == "/out"


def test_summarize_defaults():
    ns = parse_args(["summarize"])
    assert ns.results_dir == "./results"


def test_summarize_results_dir():
    ns = parse_args(["summarize", "-r", "/out"])
    assert ns.results_dir == "/out"


# ---------------------------------------------------------------------------
# Invalid params — all must exit with code 2 and print an error message
# ---------------------------------------------------------------------------


def test_collapse_missing_path(capsys):
    with pytest.raises(SystemExit) as exc:
        parse_args(["collapse"])
    assert exc.value.code == 2
    assert capsys.readouterr().err.strip()


def test_collapse_output_bad_extension(capsys):
    with pytest.raises(SystemExit) as exc:
        parse_args(["collapse", "--source-ref", "ref.json.gz", "-o", "out.json"])
    assert exc.value.code == 2
    assert capsys.readouterr().err.strip()


def test_collapse_threads_zero(capsys):
    with pytest.raises(SystemExit) as exc:
        parse_args(["collapse", "--source-ref", "f.json.gz", "--threads", "0"])
    assert exc.value.code == 2
    assert capsys.readouterr().err.strip()


def test_collapse_threads_negative(capsys):
    with pytest.raises(SystemExit) as exc:
        parse_args(["collapse", "--source-ref", "f.json.gz", "--threads", "-1"])
    assert exc.value.code == 2
    assert capsys.readouterr().err.strip()


def test_collapse_threads_not_integer(capsys):
    with pytest.raises(SystemExit) as exc:
        parse_args(["collapse", "--source-ref", "f.json.gz", "--threads", "abc"])
    assert exc.value.code == 2
    assert capsys.readouterr().err.strip()


def test_collapse_identity_too_low(capsys):
    with pytest.raises(SystemExit) as exc:
        parse_args(["collapse", "--source-ref", "f.json.gz", "--identity", "0.79"])
    assert exc.value.code == 2
    assert capsys.readouterr().err.strip()


def test_collapse_identity_too_high(capsys):
    with pytest.raises(SystemExit) as exc:
        parse_args(["collapse", "--source-ref", "f.json.gz", "--identity", "1.01"])
    assert exc.value.code == 2
    assert capsys.readouterr().err.strip()


def test_collapse_identity_not_float(capsys):
    with pytest.raises(SystemExit) as exc:
        parse_args(["collapse", "--source-ref", "f.json.gz", "--identity", "xyz"])
    assert exc.value.code == 2
    assert capsys.readouterr().err.strip()


def test_no_subcommand(capsys):
    with pytest.raises(SystemExit) as exc:
        parse_args([])
    assert exc.value.code == 2
    assert capsys.readouterr().err.strip()


def test_unknown_subcommand(capsys):
    with pytest.raises(SystemExit) as exc:
        parse_args(["compress"])
    assert exc.value.code == 2
    assert capsys.readouterr().err.strip()


# ---------------------------------------------------------------------------
# Help flags exit cleanly (code 0)
# ---------------------------------------------------------------------------


def test_top_level_help(capsys):
    with pytest.raises(SystemExit) as exc:
        parse_args(["--help"])
    assert exc.value.code == 0
    assert capsys.readouterr().out.strip()


def test_collapse_help(capsys):
    with pytest.raises(SystemExit) as exc:
        parse_args(["collapse", "--help"])
    assert exc.value.code == 0
    assert capsys.readouterr().out.strip()
