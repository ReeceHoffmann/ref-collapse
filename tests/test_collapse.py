"""Tests for collapse module."""

import gzip
import json

import pytest

from ref_collapse.collapse import (
    collapse_sequences,
    load_file,
    parse_collapsed_ids,
    reduce_otu,
    write_otu_fastas,
)


def _write_gz(path, data):
    with gzip.open(path, "wb") as f:
        f.write(json.dumps(data).encode())


def test_load_file_dict(tmp_path):
    p = tmp_path / "ref.json.gz"
    payload = {"key": "value", "n": 42}
    _write_gz(p, payload)
    assert load_file(str(p)) == payload


def test_load_file_list(tmp_path):
    p = tmp_path / "ref.json.gz"
    payload = [1, 2, 3]
    _write_gz(p, payload)
    assert load_file(str(p)) == payload


def test_load_file_nested(tmp_path):
    p = tmp_path / "ref.json.gz"
    payload = {"a": {"b": [{"c": True}]}}
    _write_gz(p, payload)
    assert load_file(str(p)) == payload


def test_load_file_not_found(tmp_path):
    with pytest.raises(FileNotFoundError):
        load_file(str(tmp_path / "missing.json.gz"))


def test_load_file_bad_gzip(tmp_path):
    p = tmp_path / "bad.json.gz"
    p.write_bytes(b"not gzip data")
    with pytest.raises(gzip.BadGzipFile):
        load_file(str(p))


# ---------------------------------------------------------------------------
# Fixtures
# ---------------------------------------------------------------------------


def _make_otu(otu_id="otu1", schema_names=("DNA A", "DNA B"), isolates=None):
    if isolates is None:
        isolates = [
            {
                "id": "iso1",
                "default": True,
                "source_name": "s1",
                "source_type": "isolate",
                "sequences": [
                    {
                        "_id": "seq1",
                        "accession": "A1",
                        "definition": "",
                        "sequence": "ATCG",
                        "segment": "DNA A",
                        "host": "",
                    },
                    {
                        "_id": "seq2",
                        "accession": "A2",
                        "definition": "",
                        "sequence": "GGTT",
                        "segment": "DNA B",
                        "host": "",
                    },
                ],
            }
        ]
    return {
        "_id": otu_id,
        "name": "Test virus",
        "abbreviation": "TV",
        "taxid": 1,
        "schema": [
            {"name": n, "molecule": "ssDNA", "required": True} for n in schema_names
        ],
        "isolates": isolates,
    }


# ---------------------------------------------------------------------------
# write_otu_fastas tests
# ---------------------------------------------------------------------------


def test_creates_expected_directory_structure(tmp_path):
    otu = _make_otu()
    write_otu_fastas(otu, tmp_path)
    assert (tmp_path / "otu1" / "DNA A" / "sequences.fa").is_file()
    assert (tmp_path / "otu1" / "DNA B" / "sequences.fa").is_file()


def test_fasta_content_correct(tmp_path):
    otu = _make_otu()
    write_otu_fastas(otu, tmp_path)
    content = (tmp_path / "otu1" / "DNA A" / "sequences.fa").read_text()
    assert content == ">seq1\nATCG\n"
    content_b = (tmp_path / "otu1" / "DNA B" / "sequences.fa").read_text()
    assert content_b == ">seq2\nGGTT\n"


def test_multiple_sequences_in_same_segment(tmp_path):
    otu = _make_otu(
        schema_names=("RNA",),
        isolates=[
            {
                "id": "iso1",
                "default": True,
                "source_name": "s1",
                "source_type": "isolate",
                "sequences": [
                    {
                        "_id": "seq1",
                        "accession": "A1",
                        "definition": "",
                        "sequence": "AAAA",
                        "segment": "RNA",
                        "host": "",
                    },
                    {
                        "_id": "seq2",
                        "accession": "A2",
                        "definition": "",
                        "sequence": "CCCC",
                        "segment": "RNA",
                        "host": "",
                    },
                ],
            }
        ],
    )
    write_otu_fastas(otu, tmp_path)
    content = (tmp_path / "otu1" / "RNA" / "sequences.fa").read_text()
    assert ">seq1\nAAAA\n" in content
    assert ">seq2\nCCCC\n" in content


def test_sequences_across_multiple_isolates(tmp_path):
    otu = _make_otu(
        schema_names=("DNA A",),
        isolates=[
            {
                "id": "iso1",
                "default": True,
                "source_name": "s1",
                "source_type": "isolate",
                "sequences": [
                    {
                        "_id": "seq1",
                        "accession": "A1",
                        "definition": "",
                        "sequence": "AAAA",
                        "segment": "DNA A",
                        "host": "",
                    },
                ],
            },
            {
                "id": "iso2",
                "default": False,
                "source_name": "s2",
                "source_type": "isolate",
                "sequences": [
                    {
                        "_id": "seq2",
                        "accession": "A2",
                        "definition": "",
                        "sequence": "TTTT",
                        "segment": "DNA A",
                        "host": "",
                    },
                ],
            },
        ],
    )
    write_otu_fastas(otu, tmp_path)
    content = (tmp_path / "otu1" / "DNA A" / "sequences.fa").read_text()
    assert ">seq1\nAAAA\n" in content
    assert ">seq2\nTTTT\n" in content


def test_raises_on_segment_not_in_schema(tmp_path):
    otu = _make_otu(
        schema_names=("DNA A",),
        isolates=[
            {
                "id": "iso1",
                "default": True,
                "source_name": "s1",
                "source_type": "isolate",
                "sequences": [
                    {
                        "_id": "seq1",
                        "accession": "A1",
                        "definition": "",
                        "sequence": "AAAA",
                        "segment": "DNA B",
                        "host": "",
                    },
                ],
            }
        ],
    )
    with pytest.raises(ValueError, match="not in the schema"):
        write_otu_fastas(otu, tmp_path)


def test_raises_when_schema_segment_has_no_sequences(tmp_path):
    otu = _make_otu(
        schema_names=("DNA A", "DNA B"),
        isolates=[
            {
                "id": "iso1",
                "default": True,
                "source_name": "s1",
                "source_type": "isolate",
                "sequences": [
                    {
                        "_id": "seq1",
                        "accession": "A1",
                        "definition": "",
                        "sequence": "AAAA",
                        "segment": "DNA A",
                        "host": "",
                    },
                ],
            }
        ],
    )
    with pytest.raises(ValueError, match="no sequences assigned"):
        write_otu_fastas(otu, tmp_path)


def test_otu_id_used_as_top_level_directory(tmp_path):
    otu = _make_otu(otu_id="abc123")
    write_otu_fastas(otu, tmp_path)
    assert (tmp_path / "abc123").is_dir()


def test_collapse_sequences_deduplicates(tmp_path):
    # Two identical sequences + one distinct → two clusters at 100% identity
    seq_a = "ATGCTAGCTAGCTAGCTAGCTAGCTAGCTAGCTAGCTAGCTAGCTAGCTAGCTAGCTAGCTAGCTAGCTAGCTAGCTAGCTAGCTAGCTAGCTAGCTAGC"  # noqa: E501
    seq_c = "GCATCGATCGATCGATCGATCGATCGATCGATCGATCGATCGATCGATCGATCGATCGATCGATCGATCGATCGATCGATCGATCGATCGATCGATCGAT"  # noqa: E501

    folder = tmp_path / "seg"
    folder.mkdir()
    (folder / "sequences.fa").write_text(
        f">seq1\n{seq_a}\n>seq2\n{seq_a}\n>seq3\n{seq_c}\n"
    )

    output = tmp_path / "collapsed"
    collapse_sequences(folder, identity=1.0, output_path=output, threads=1)

    headers = [line for line in output.read_text().splitlines() if line.startswith(">")]
    assert len(headers) == 2


# ---------------------------------------------------------------------------
# parse_collapsed_ids tests
# ---------------------------------------------------------------------------


def test_parse_collapsed_ids_returns_ids(tmp_path):
    fasta = tmp_path / "collapsed"
    fasta.write_text(">seq1\nATCG\n>seq2\nGGTT\n")
    assert parse_collapsed_ids(fasta) == ["seq1", "seq2"]


def test_parse_collapsed_ids_empty_file(tmp_path):
    fasta = tmp_path / "collapsed"
    fasta.write_text("")
    assert parse_collapsed_ids(fasta) == []


# ---------------------------------------------------------------------------
# reduce_otu tests
# ---------------------------------------------------------------------------


def _make_reduce_otu(isolates):
    return {
        "_id": "otu1",
        "name": "Test virus",
        "abbreviation": "TV",
        "taxid": 1,
        "schema": [{"name": "RNA", "molecule": "ssRNA", "required": True}],
        "isolates": isolates,
    }


def test_reduce_otu_keeps_default_isolate_without_match():
    otu = _make_reduce_otu(
        [
            {
                "id": "iso1",
                "default": True,
                "source_name": "s1",
                "source_type": "isolate",
                "sequences": [
                    {
                        "_id": "seq1",
                        "accession": "A1",
                        "definition": "",
                        "sequence": "AAAA",
                        "segment": "RNA",
                        "host": "",
                    }
                ],
            },
        ]
    )
    result = reduce_otu([], otu)
    assert len(result["isolates"]) == 1
    assert result["isolates"][0]["id"] == "iso1"


def test_reduce_otu_keeps_non_default_with_matching_sequence():
    otu = _make_reduce_otu(
        [
            {
                "id": "iso1",
                "default": False,
                "source_name": "s1",
                "source_type": "isolate",
                "sequences": [
                    {
                        "_id": "seq2",
                        "accession": "A2",
                        "definition": "",
                        "sequence": "TTTT",
                        "segment": "RNA",
                        "host": "",
                    }
                ],
            },
        ]
    )
    result = reduce_otu(["seq2"], otu)
    assert len(result["isolates"]) == 1
    assert result["isolates"][0]["id"] == "iso1"


def test_reduce_otu_drops_non_default_without_match():
    otu = _make_reduce_otu(
        [
            {
                "id": "iso1",
                "default": False,
                "source_name": "s1",
                "source_type": "isolate",
                "sequences": [
                    {
                        "_id": "seq1",
                        "accession": "A1",
                        "definition": "",
                        "sequence": "AAAA",
                        "segment": "RNA",
                        "host": "",
                    }
                ],
            },
        ]
    )
    result = reduce_otu(["seq_other"], otu)
    assert result["isolates"] == []


def test_reduce_otu_keeps_both_conditions_satisfied():
    otu = _make_reduce_otu(
        [
            {
                "id": "iso1",
                "default": True,
                "source_name": "s1",
                "source_type": "isolate",
                "sequences": [
                    {
                        "_id": "seq1",
                        "accession": "A1",
                        "definition": "",
                        "sequence": "AAAA",
                        "segment": "RNA",
                        "host": "",
                    }
                ],
            },
        ]
    )
    result = reduce_otu(["seq1"], otu)
    assert len(result["isolates"]) == 1


def test_reduce_otu_preserves_other_fields():
    otu = _make_reduce_otu([])
    result = reduce_otu([], otu)
    assert result["_id"] == "otu1"
    assert result["name"] == "Test virus"
    assert result["schema"] == otu["schema"]


def test_no_extra_directories_created(tmp_path):
    otu = _make_otu(
        schema_names=("DNA A",),
        isolates=[
            {
                "id": "iso1",
                "default": True,
                "source_name": "s1",
                "source_type": "isolate",
                "sequences": [
                    {
                        "_id": "seq1",
                        "accession": "A1",
                        "definition": "",
                        "sequence": "AAAA",
                        "segment": "DNA A",
                        "host": "",
                    },
                ],
            }
        ],
    )
    write_otu_fastas(otu, tmp_path)
    seg_dirs = list((tmp_path / "otu1").iterdir())
    assert [d.name for d in seg_dirs] == ["DNA A"]
