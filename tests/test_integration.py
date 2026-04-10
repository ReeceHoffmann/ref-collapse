"""End-to-end integration test: collapse → validate → summarise."""

import gzip
import hashlib
import json
from pathlib import Path

from ref_collapse.align import collect_alignment_rates
from ref_collapse.collapse import run_collapse

# ---------------------------------------------------------------------------
# Sequence constants
# ---------------------------------------------------------------------------


def _make_seq(seed: str, length: int = 500) -> str:
    """Deterministic, non-low-complexity DNA sequence from a seed string."""
    bases = "ATCG"
    digest = hashlib.sha256(seed.encode()).digest()
    extended = (digest * (length // len(digest) + 1))[:length]
    return "".join(bases[b % 4] for b in extended)


# Four clearly distinct sequences (~25% pairwise identity — far below 0.99)
SEQ_A = _make_seq("integration-A")  # otu-c1: all 3 isolates share this
SEQ_B = _make_seq("integration-B")  # otu-c2: both isolates share this
SEQ_C = _make_seq("integration-C")  # otu-stable: default isolate
SEQ_D = _make_seq("integration-D")  # otu-stable: distinct non-default isolate


# ---------------------------------------------------------------------------
# Reference builder
# ---------------------------------------------------------------------------


def _make_seq_entry(seq_id: str, sequence: str, segment: str) -> dict:
    return {
        "_id": seq_id,
        "accession": seq_id,
        "definition": "",
        "sequence": sequence,
        "segment": segment,
        "host": "",
    }


def _make_isolate(
    iso_id: str, default: bool, seq_id: str, sequence: str, segment: str
) -> dict:
    return {
        "id": iso_id,
        "default": default,
        "source_name": iso_id,
        "source_type": "isolate",
        "sequences": [_make_seq_entry(seq_id, sequence, segment)],
    }


def _make_reference() -> dict:
    """Three-OTU reference with known collapse behaviour.

    otu-c1  (DNA):  3 identical isolates → 2 removed after collapse
    otu-c2  (RNA):  2 identical isolates → 1 removed after collapse
    otu-stable (Seg): 2 distinct isolates → 0 removed
    """
    otu_c1 = {
        "_id": "otu-c1",
        "name": "Collapse Virus 1",
        "abbreviation": "CV1",
        "taxid": 1,
        "schema": [{"name": "DNA", "molecule": "ssDNA", "required": True}],
        "isolates": [
            _make_isolate("iso-c1-ref", True, "seq-c1-1", SEQ_A, "DNA"),
            _make_isolate("iso-c1-dup1", False, "seq-c1-2", SEQ_A, "DNA"),
            _make_isolate("iso-c1-dup2", False, "seq-c1-3", SEQ_A, "DNA"),
        ],
    }

    otu_c2 = {
        "_id": "otu-c2",
        "name": "Collapse Virus 2",
        "abbreviation": "CV2",
        "taxid": 2,
        "schema": [{"name": "RNA", "molecule": "ssRNA", "required": True}],
        "isolates": [
            _make_isolate("iso-c2-ref", True, "seq-c2-1", SEQ_B, "RNA"),
            _make_isolate("iso-c2-dup1", False, "seq-c2-2", SEQ_B, "RNA"),
        ],
    }

    otu_stable = {
        "_id": "otu-stable",
        "name": "Stable Virus",
        "abbreviation": "SV",
        "taxid": 3,
        "schema": [{"name": "Seg", "molecule": "ssDNA", "required": True}],
        "isolates": [
            _make_isolate("iso-s-ref", True, "seq-s-1", SEQ_C, "Seg"),
            _make_isolate("iso-s-distinct", False, "seq-s-2", SEQ_D, "Seg"),
        ],
    }

    return {
        "created_at": "2026-01-01",
        "data_type": "genome",
        "name": "Test Reference",
        "organism": "Test",
        "otus": [otu_c1, otu_c2, otu_stable],
    }


# ---------------------------------------------------------------------------
# Helpers
# ---------------------------------------------------------------------------


def _write_gz(path: Path, data: dict) -> None:
    with gzip.open(path, "wb") as f:
        f.write(json.dumps(data).encode())


def _parse_total_reads(summary_path: Path) -> int:
    """Parse total read count from the first line of a bowtie2 stderr file.

    bowtie2 format:  ``N reads; of these:``
    """
    return int(summary_path.read_text().splitlines()[0].split()[0])


def _expected_fragments(n_seqs: int, seq_len: int = 500) -> int:
    """Expected fragment count using art_illumina's formula: floor(seq_len / read_len) ×
    fold.
    """
    return (seq_len // 75) * 20 * n_seqs


# ---------------------------------------------------------------------------
# Integration test
# ---------------------------------------------------------------------------


def test_full_pipeline(tmp_path):
    ref = _make_reference()
    ref_path = tmp_path / "reference.json.gz"
    _write_gz(ref_path, ref)

    work_dir = tmp_path / "work"
    results_dir = tmp_path / "results"
    work_dir.mkdir()
    results_dir.mkdir()

    run_collapse(
        path=str(ref_path),
        results_dir=str(results_dir),
        output="collapsed_reference.json.gz",
        work_dir=str(work_dir),
        threads=1,
        identity=0.99,
        validate=True,
    )

    # ── 1. Output files ──────────────────────────────────────────────────────
    assert (results_dir / "collapsed_reference.json.gz").exists()
    assert (results_dir / "validation_summary.txt").exists()
    assert (results_dir / "comparison_plot.png").exists()

    # ── 2. Collapsed OTU IDs (static) ────────────────────────────────────────
    with gzip.open(results_dir / "collapsed_reference.json.gz") as f:
        collapsed_ref = json.load(f)

    orig_counts = {o["_id"]: len(o["isolates"]) for o in ref["otus"]}
    coll_counts = {o["_id"]: len(o["isolates"]) for o in collapsed_ref["otus"]}
    collapsed_otu_ids = {
        otu_id for otu_id, n in coll_counts.items() if n < orig_counts[otu_id]
    }
    assert collapsed_otu_ids == {"otu-c1", "otu-c2"}

    # ── 3. Removed isolate count (static) ────────────────────────────────────
    total_removed = sum(
        orig_counts[otu_id] - coll_counts[otu_id] for otu_id in collapsed_otu_ids
    )
    assert total_removed == 3  # otu-c1: 2 removed, otu-c2: 1 removed

    # ── 4. Alignment rates (±1%) ─────────────────────────────────────────────
    # Reads come from complete.fa (identical sequences), so collapsed index
    # captures everything — both rates should be ≥99%.
    rates = collect_alignment_rates(work_dir / "validate")

    for otu_id, segments in rates.items():
        for seg_name, seg_rates in segments.items():
            assert seg_rates["collapsed"] >= 99.0, (
                f"{otu_id}/{seg_name} collapsed rate"
                f" {seg_rates['collapsed']:.2f}% < 99%"
            )
            assert seg_rates["complete"] >= 99.0, (
                f"{otu_id}/{seg_name} complete rate {seg_rates['complete']:.2f}% < 99%"
            )

    # ── 5. Fragments mapped (±5%) ─────────────────────────────────────────────
    # Sequence counts in complete.fa (= isolate count before collapse)
    complete_seq_counts = {"otu-c1": 3, "otu-c2": 2}

    for otu_id, segments in rates.items():
        n_seqs = complete_seq_counts[otu_id]
        expected = _expected_fragments(n_seqs)
        lo = round(expected * 0.95)
        hi = round(expected * 1.05)

        for seg_name, seg_rates in segments.items():
            summary = (
                work_dir / "validate" / otu_id / seg_name / "summary_collapsed.txt"
            )
            total_reads = _parse_total_reads(summary)
            mapped = round(total_reads * seg_rates["collapsed"] / 100)
            assert lo <= mapped <= hi, (
                f"{otu_id}/{seg_name}: {mapped} fragments mapped, expected {lo}–{hi}"
            )
