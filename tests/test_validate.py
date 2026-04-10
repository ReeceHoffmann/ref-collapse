"""Tests for validate.get_collapsed_otu_ids."""

from ref_collapse.validate import _get_collapsed_otu_ids as get_collapsed_otu_ids


def _make_otu(otu_id: str, num_isolates: int) -> dict:
    return {
        "_id": otu_id,
        "isolates": [{"id": f"iso-{i}"} for i in range(num_isolates)],
    }


def _make_ref(otus: list[dict]) -> dict:
    return {"otus": otus}


def test_collapsed_otu_included(capsys):
    original = _make_ref([_make_otu("otu1", 3)])
    collapsed = _make_ref([_make_otu("otu1", 1)])

    result = get_collapsed_otu_ids(original, collapsed)

    assert result == {"otu1"}
    assert "1 / 1" in capsys.readouterr().out


def test_unchanged_otu_excluded(capsys):
    original = _make_ref([_make_otu("otu1", 2)])
    collapsed = _make_ref([_make_otu("otu1", 2)])

    result = get_collapsed_otu_ids(original, collapsed)

    assert result == set()
    assert "0 / 1" in capsys.readouterr().out


def test_mixed_otus(capsys):
    original = _make_ref([_make_otu("otu1", 3), _make_otu("otu2", 2)])
    collapsed = _make_ref([_make_otu("otu1", 1), _make_otu("otu2", 2)])

    result = get_collapsed_otu_ids(original, collapsed)

    assert result == {"otu1"}
    assert "1 / 2" in capsys.readouterr().out


def test_otu_missing_from_collapsed_is_skipped(capsys):
    original = _make_ref([_make_otu("otu1", 2), _make_otu("otu2", 3)])
    collapsed = _make_ref([_make_otu("otu2", 1)])

    result = get_collapsed_otu_ids(original, collapsed)

    assert result == {"otu2"}
    assert "1 / 2" in capsys.readouterr().out
