"""Collapse mode: collapse a reference and print basic statistics."""

import gzip
import json
import subprocess
from concurrent.futures import ThreadPoolExecutor, as_completed
from pathlib import Path

from ref_collapse.utils import load_file, print_progress
from ref_collapse.validate import validate_reference


def write_otu_fastas(otu: dict, work_dir: Path) -> None:
    """Write per-segment FASTA files for a single OTU under work_dir.

    Directory structure: <work_dir>/<otu_id>/<segment_name>/sequences.fa

    Raises
    ------
    ValueError
        If any sequence's segment field does not match a name in the OTU schema,
        or if any schema segment has no sequences assigned to it.
    """
    otu_id: str = otu["_id"]
    schema_names: list[str] = [s["name"] for s in otu.get("schema", [])]

    # Collect all sequences, validating segment membership
    segment_sequences: dict[str, list[tuple[str, str]]] = {
        name: [] for name in schema_names
    }

    for isolate in otu.get("isolates", []):
        for seq in isolate.get("sequences", []):
            seg = seq["segment"]
            if seg not in segment_sequences:
                raise ValueError(
                    f"OTU '{otu_id}': sequence '{seq['_id']}' has segment "
                    f"'{seg}' which is not in the schema {schema_names}"
                )
            segment_sequences[seg].append((seq["_id"], seq["sequence"]))

    # Ensure every schema segment has at least one sequence
    empty = [name for name, seqs in segment_sequences.items() if not seqs]
    if empty:
        raise ValueError(
            f"OTU '{otu_id}': schema segment(s) {empty} have no sequences assigned"
        )

    # Write FASTA files
    for seg_name, seqs in segment_sequences.items():
        out_dir = work_dir / otu_id / seg_name
        out_dir.mkdir(parents=True, exist_ok=True)
        fasta_path = out_dir / "sequences.fa"
        with fasta_path.open("w") as fh:
            for seq_id, sequence in seqs:
                fh.write(f">{seq_id}\n{sequence}\n")


def collapse_sequences(
    folder: Path,
    identity: float,
    output_path: Path,
    threads: int,
) -> None:
    """Run cd-hit-est on sequences.fa inside folder, writing output to output_path."""
    genome_fasta_path = folder / "sequences.fa"
    subprocess.run(
        [
            "cd-hit-est",
            "-T",
            str(threads),
            "-d",
            "0",
            "-c",
            str(identity),
            "-M",
            "10000",
            "-i",
            str(genome_fasta_path),
            "-o",
            str(output_path),
        ],
        check=True,
        stdout=subprocess.DEVNULL,
        stderr=subprocess.DEVNULL,
    )


def parse_collapsed_ids(collapsed_path: Path) -> list[str]:
    """Return the sequence IDs from a collapsed FASTA file."""
    with collapsed_path.open() as fh:
        return [line[1:].strip() for line in fh if line.startswith(">")]


def reduce_otu(collapsed_ids: list[str], otu: dict) -> dict:
    """Return a copy of otu with isolates filtered to those that are default or
    have a sequence ID present in collapsed_ids.

    Parameters
    ----------
    collapsed_ids:
        Sequence IDs that survived collapse.
    otu:
        The full OTU document.
    """
    id_set = set(collapsed_ids)

    def _keep(isolate: dict) -> bool:
        if isolate.get("default"):
            return True
        return any(seq["_id"] in id_set for seq in isolate.get("sequences", []))

    return {**otu, "isolates": [iso for iso in otu.get("isolates", []) if _keep(iso)]}


def run_collapse(
    *,
    path: str,
    results_dir: str,
    output: str,
    threads: int,
    identity: float,
    work_dir: str = ".",
    validate: bool = False,
) -> None:
    work_dir_path = Path(work_dir) / "collapse"
    reference = load_file(path)
    otus = reference["otus"]

    for otu in otus:
        write_otu_fastas(otu, work_dir_path)

    # Build flat list of all segment jobs across all OTUs
    jobs: list[tuple[str, Path]] = []
    for otu in otus:
        otu_id = otu["_id"]
        for segment in otu.get("schema", []):
            folder = work_dir_path / otu_id / segment["name"]
            output_path = folder / "collapsed"
            jobs.append((otu_id, folder, output_path))

    total = len(jobs)
    collapsed_ids_by_otu: dict[str, list[str]] = {otu["_id"]: [] for otu in otus}

    print_progress(0, total, "Collapsing")
    with ThreadPoolExecutor(max_workers=threads) as pool:
        future_to_otu = {
            pool.submit(collapse_sequences, folder, identity, output_path, 1): (
                otu_id,
                output_path,
            )
            for otu_id, folder, output_path in jobs
        }
        for i, future in enumerate(as_completed(future_to_otu), 1):
            future.result()
            otu_id, output_path = future_to_otu[future]
            collapsed_ids_by_otu[otu_id].extend(parse_collapsed_ids(output_path))
            print_progress(i, total, "Collapsing")

    print()

    reduced_otus = []
    removed = 0
    total_isolates = 0
    for otu in otus:
        reduced = reduce_otu(collapsed_ids_by_otu[otu["_id"]], otu)
        total_isolates += len(otu["isolates"])
        removed += len(otu["isolates"]) - len(reduced["isolates"])
        reduced_otus.append(reduced)

    print(f"Removed {removed}/{total_isolates} isolate(s).")

    out_path = Path(results_dir)
    out_path.mkdir(parents=True, exist_ok=True)
    with gzip.open(out_path / output, "wt") as fh:
        json.dump({**reference, "otus": reduced_otus}, fh)

    if validate:
        validate_reference(
            reference,
            {**reference, "otus": reduced_otus},
            work_dir=Path(work_dir),
            results_dir=Path(results_dir),
            threads=threads,
        )
