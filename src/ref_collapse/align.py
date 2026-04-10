"""Bowtie2 alignment pipeline for OTU validation."""

import subprocess
from pathlib import Path


def collect_alignment_rates(
    validate_dir: Path,
) -> dict[str, dict[str, dict[str, float]]]:
    """Return alignment rates keyed by OTU ID, segment name, and index type.

    Walks ``<validate_dir>/<otu_id>/<segment>/summary_collapsed.txt`` and
    ``summary_complete.txt``, parsing the overall alignment rate from bowtie2's
    last output line, e.g. ``95.00% overall alignment rate``.

    Returns:
        ``{otu_id: {segment_name: {"collapsed": rate, "complete": rate}}}``
    """
    results: dict[str, dict[str, dict[str, float]]] = {}

    for otu_dir in sorted(validate_dir.iterdir()):
        if not otu_dir.is_dir():
            continue
        for segment_dir in sorted(otu_dir.iterdir()):
            if not segment_dir.is_dir():
                continue
            segment_rates: dict[str, float] = {}
            for index_type in ("collapsed", "complete"):
                summary_path = segment_dir / f"summary_{index_type}.txt"
                if not summary_path.exists():
                    raise FileNotFoundError(
                        f"Missing summary_{index_type}.txt for OTU {otu_dir.name}"
                        f" segment {segment_dir.name}"
                    )
                lines = summary_path.read_text().splitlines()
                last_line = lines[-1].strip() if lines else ""
                if "overall alignment rate" not in last_line:
                    raise ValueError(
                        f"Could not find alignment rate in {summary_path}:"
                        f" last line was {last_line!r}"
                    )
                segment_rates[index_type] = float(last_line.split("%")[0])
            results.setdefault(otu_dir.name, {})[segment_dir.name] = segment_rates

    return results


def _get_segment_sequences(otu: dict, segment_name: str) -> list[dict]:
    return [
        seq
        for isolate in otu["isolates"]
        for seq in isolate["sequences"]
        if seq["segment"] == segment_name
    ]


def _write_fasta(sequences: list[dict], path: Path) -> None:
    with path.open("w") as f:
        for seq in sequences:
            f.write(f">{seq['_id']}\n{seq['sequence']}\n")


def _validate_otu(
    original_otu: dict, collapsed_otu: dict, work_dir: Path, threads: int
) -> None:
    """Run per-segment read generation and alignment for an OTU."""
    otu_id = original_otu["_id"]

    for segment in original_otu["schema"]:
        segment_name = segment["name"]
        folder = work_dir / otu_id / segment_name
        folder.mkdir(parents=True, exist_ok=True)

        collapsed_seqs = _get_segment_sequences(collapsed_otu, segment_name)
        complete_seqs = _get_segment_sequences(original_otu, segment_name)

        _write_fasta(collapsed_seqs, folder / "collapsed.fa")
        _write_fasta(complete_seqs, folder / "complete.fa")

        # Build bowtie2 index from collapsed sequences
        subprocess.run(
            ["bowtie2-build", "collapsed.fa", "collapsed"],
            check=True,
            cwd=folder,
            stdout=subprocess.DEVNULL,
            stderr=subprocess.DEVNULL,
        )

        # Build bowtie2 index from complete sequences
        subprocess.run(
            ["bowtie2-build", "complete.fa", "complete"],
            check=True,
            cwd=folder,
            stdout=subprocess.DEVNULL,
            stderr=subprocess.DEVNULL,
        )

        # Generate reads from complete sequences
        subprocess.run(
            [
                "art_illumina",
                "-ss",
                "HS25",
                "-sam",
                "-ef",
                "-i",
                "complete.fa",
                "-l",
                "75",
                "-f",
                "20",
                "-o",
                segment_name,
            ],
            check=True,
            cwd=folder,
            stdout=subprocess.DEVNULL,
            stderr=subprocess.DEVNULL,
        )

        sam_file = f"{segment_name}_errFree.sam"
        reads_file = f"{segment_name}_errfree.fastq"

        # Convert error-free SAM to FASTQ
        with (folder / reads_file).open("w") as fastq_out:
            subprocess.run(
                ["samtools", "fastq", sam_file],
                check=True,
                cwd=folder,
                stdout=fastq_out,
                stderr=subprocess.DEVNULL,
            )

        # Align reads to collapsed index
        with (
            open("/dev/null", "w") as sam_out,
            (folder / "summary_collapsed.txt").open("w") as summary_out,
        ):
            subprocess.run(
                [
                    "bowtie2",
                    "-p",
                    str(threads),
                    "-x",
                    "collapsed",
                    "-U",
                    reads_file,
                ],
                check=True,
                cwd=folder,
                stdout=sam_out,
                stderr=summary_out,
            )

        # Align reads to complete index
        with (
            open("/dev/null", "w") as sam_out,
            (folder / "summary_complete.txt").open("w") as summary_out,
        ):
            subprocess.run(
                [
                    "bowtie2",
                    "-p",
                    str(threads),
                    "-x",
                    "complete",
                    "-U",
                    reads_file,
                ],
                check=True,
                cwd=folder,
                stdout=sam_out,
                stderr=summary_out,
            )

        # Remove intermediate files
        for f in [
            folder / "Unnamed.aln",
            folder / "collapsed.fa",
            folder / "complete.fa",
            folder / f"{segment_name}_errFree.sam",
            folder / f"{segment_name}_errfree.fastq",
            folder / f"{segment_name}.sam",
            folder / f"{segment_name}.fq",
        ]:
            f.unlink(missing_ok=True)

        for bt2 in folder.glob("collapsed*.bt2"):
            bt2.unlink()

        for bt2 in folder.glob("complete*.bt2"):
            bt2.unlink()
