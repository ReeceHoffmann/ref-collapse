"""Smoke test to verify the project scaffold is wired correctly."""

from ref_collapse import __version__


def test_version_is_string() -> None:
    assert isinstance(__version__, str)


def test_version_is_not_empty() -> None:
    assert len(__version__) > 0
