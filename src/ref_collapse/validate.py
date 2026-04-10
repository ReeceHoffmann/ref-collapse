"""Validate mode: compare original and collapsed references."""

from concurrent.futures import ThreadPoolExecutor, as_completed
from pathlib import Path

from ref_collapse.align import _validate_otu
from ref_collapse.summarize import summarize_validation
from ref_collapse.utils import print_progress


def _get_collapsed_otu_ids(original: dict, collapsed: dict) -> set[str]:
    """Return OTU IDs where collapse reduced the number of isolates."""
    original_by_id = {otu["_id"]: otu for otu in original["otus"]}
    collapsed_by_id = {otu["_id"]: otu for otu in collapsed["otus"]}

    result = set()
    for otu_id, orig_otu in original_by_id.items():
        if otu_id not in collapsed_by_id:
            continue
        if len(collapsed_by_id[otu_id]["isolates"]) < len(orig_otu["isolates"]):
            result.add(otu_id)

    total = len(original_by_id)
    print(f"Collapsed OTUs: {len(result)} / {total}")

    return result


def validate_reference(
    original: dict, collapsed: dict, work_dir: Path, results_dir: Path, threads: int
) -> None:
    """Validate a collapsed reference against the original.

    Identifies OTUs where collapse reduced the isolate count, then runs the
    per-segment alignment pipeline for each of those OTUs.
    """
    collapsed_ids = _get_collapsed_otu_ids(original, collapsed)

    if not collapsed_ids:
        print("No OTUs were collapsed. Nothing to validate.")
        return

    original_by_id = {otu["_id"]: otu for otu in original["otus"]}
    collapsed_by_id = {otu["_id"]: otu for otu in collapsed["otus"]}
    validate_dir = work_dir / "validate"
    total = len(collapsed_ids)
    print_progress(0, total, "Validating")
    with ThreadPoolExecutor(max_workers=threads) as pool:
        future_to_otu = {
            pool.submit(
                _validate_otu,
                original_by_id[otu_id],
                collapsed_by_id[otu_id],
                validate_dir,
                1,
            ): otu_id
            for otu_id in collapsed_ids
        }
        for i, future in enumerate(as_completed(future_to_otu), 1):
            future.result()
            print_progress(i, total, "Validating")
    print()

    results_dir.mkdir(parents=True, exist_ok=True)
    summarize_validation(work_dir, results_dir)
