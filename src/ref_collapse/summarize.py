"""Summarization and plotting of alignment validation results."""

from pathlib import Path

import matplotlib.pyplot as plt
import numpy as np

from ref_collapse.align import collect_alignment_rates


def _build_alignment_summary(rates: dict[str, dict[str, dict[str, float]]]) -> str:
    """Return the alignment results summary as a string."""
    thresholds = [99, 98, 95, 90, 80]
    total_segments = sum(len(segs) for segs in rates.values())

    plural = "s" if total_segments != 1 else ""
    n_otus = len(rates)
    lines = [
        f"\nAlignment Results ({total_segments} segment{plural} across {n_otus} OTUs)"
    ]

    for index_type in ("collapsed", "complete"):
        values = [
            seg[index_type] for segments in rates.values() for seg in segments.values()
        ]
        total = len(values)
        avg = sum(values) / total if total else 0.0

        lines.append(f"\n  [{index_type}]")
        lines.append(f"  Average: {avg:.2f}%")
        lines.append(f"  {'Threshold':<12} {'Above':>6} / Total")
        for t in thresholds:
            above = sum(1 for v in values if v >= t)
            lines.append(f"  {t:>3}%         {above:>6} / {total}")

    return "\n".join(lines)


def print_alignment_results(rates: dict[str, dict[str, dict[str, float]]]) -> None:
    """Print aggregated alignment rate summary across all OTUs."""
    print(_build_alignment_summary(rates))


def save_alignment_summary(
    rates: dict[str, dict[str, dict[str, float]]], results_dir: Path
) -> None:
    """Write the alignment results summary to validation_summary.txt in results_dir."""
    (results_dir / "validation_summary.txt").write_text(_build_alignment_summary(rates))


def plot_alignment_comparison(
    rates: dict[str, dict[str, dict[str, float]]], results_dir: Path
) -> None:
    """Save a line plot of Original vs Collapsed read mapping performance to
    results_dir."""
    otu_rates: dict[str, list[float]] = {"collapsed": [], "complete": []}
    for segments in rates.values():
        for index_type in ("collapsed", "complete"):
            vals = [seg[index_type] for seg in segments.values()]
            otu_rates[index_type].append(sum(vals) / len(vals))

    x = np.linspace(80, 100, 201)
    fig, ax = plt.subplots()
    for index_type, label in [("complete", "Original"), ("collapsed", "Collapsed")]:
        y = [sum(1 for r in otu_rates[index_type] if r >= xi) for xi in x]
        ax.plot(x, y, label=label)

    ax.set_xlabel("Read Mapped Percentage (%)")
    ax.set_ylabel("OTU Count (≥ threshold)")
    ax.set_title("Original vs Collapsed: Read Mapping Performance")
    ax.legend()
    fig.savefig(results_dir / "comparison_plot.png", dpi=150, bbox_inches="tight")
    plt.close(fig)


def summarize_validation(work_dir: Path, results_dir: Path) -> None:
    """Collect alignment rates and write summary + plot to results_dir."""
    rates = collect_alignment_rates(work_dir / "validate")
    print_alignment_results(rates)
    save_alignment_summary(rates, results_dir)
    plot_alignment_comparison(rates, results_dir)
