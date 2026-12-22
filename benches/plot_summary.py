#!/usr/bin/env python3
"""Plot the benchmarks of the README in one figure, from the numbers in docs/benchmarks.md.

    uv run --no-project --with matplotlib python benches/plot_summary.py
"""

import argparse
from pathlib import Path

import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt  # noqa: E402

ROOT = Path(__file__).resolve().parent.parent
# Each tool keeps its colour in every panel. MKC and FastK are never in the same one,
# so their orange and red need only differ from the green and the blue.
COLORS = {"merkat": "#1b9e77", "KMC 3": "#257de0", "MKC": "#f47230", "FastK": "#d62728"}
INK = "#222222"
MUTED = "#666666"

# Counting 31-mers: (title, [(tool, wall seconds, peak GiB)]), from docs/benchmarks.md.
COUNTING = [
    ("C. elegans reads (6.76 Gbp) on an AMD EPYC 9B14, 44 threads",
     [("merkat", 5.1, 6.9), ("MKC", 14.3, 1.3), ("KMC 3", 22.5, 11.2)]),
    ("C. elegans reads (6.76 Gbp) on an Intel Xeon (Broadwell), 8 threads",
     [("merkat", 30.4, 5.8), ("MKC", 58.0, 0.8), ("KMC 3", 100.3, 11.2)]),
    ("C. elegans reads (6.76 Gbp) on an Apple M5, 8 threads",
     [("merkat", 7.1, 5.7), ("KMC 3", 33.6, 11.0), ("FastK", 44.1, 9.9)]),
    ("Human reads (28.8 Gbp) within 4 GiB on an Apple M5, 8 threads",
     [("merkat", 35.4, 3.3), ("KMC 3", 161.8, 3.8), ("FastK", 317.3, 5.9)]),
    ("Human reads (33.6 Gbp) in a CRAM file, as above; for KMC 3, samtools first makes FASTA of it",
     [("merkat", 10.5, 2.4), ("FastK", 147.3, 6.6), ("KMC 3", 241.4, 3.8)]),
]

# Other tasks on the C. elegans databases on the Apple M5: (task, merkat, KMC).
TASKS = [
    ("Lookup", 108e-9, 247e-9),
    ("Filter reads", 6.4, 20.5),
    ("Union", 1.53, 6.47),
    ("KMC to KFF", 0.70, 2.03),
]


def bars(ax, names, values, colors, labels, xmax, named=True):
    """Horizontal bars, the first on top, with a label at each tip."""
    rows = range(len(values))
    ax.barh(rows, values, height=0.6, color=colors)
    for row, value, label in zip(rows, values, labels):
        ax.text(value + xmax * 0.015, row, label, va="center_baseline", color=INK)
    ax.set_xlim(0, xmax)
    ax.set_ylim(len(values) - 0.5, -0.5)
    ax.set_xticks([])
    ax.set_yticks(list(rows), names if named else [])
    ax.tick_params(axis="y", length=0, pad=8, labelcolor=INK)
    for side in ("top", "right", "bottom"):
        ax.spines[side].set_visible(False)
    ax.spines["left"].set_color("#bbbbbb")


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--output", type=Path, default=ROOT / "docs/benchmarks.png")
    args = parser.parse_args()

    plt.rcParams.update({"font.size": 11})
    fig = plt.figure(figsize=(10, 10.6))
    heights = [0.25] + [1.0] * len(COUNTING) + [1.15]
    top, *counting, other = fig.subfigures(len(heights), 1, height_ratios=heights)
    memory_max = max(gib for _, tools in COUNTING for _, _, gib in tools) * 1.2
    margins = {"left": 0.13, "right": 0.98, "top": 0.76, "bottom": 0.04}

    for x, header in ((0.13, "Wall time"), (0.565, "Peak memory")):
        top.text(x, 0.2, header, fontsize=12, color=INK)
    for section, (title, tools) in zip(counting, COUNTING):
        names = [tool for tool, _, _ in tools]
        colors = [COLORS[tool] for tool in names]
        wall = [seconds for _, seconds, _ in tools]
        memory = [gib for _, _, gib in tools]
        section.text(0.015, 0.93, title, color=MUTED, va="top")
        left, right = section.subplots(1, 2, gridspec_kw={"wspace": 0.1})
        section.subplots_adjust(**margins)
        bars(left, names, wall, colors, [f"{seconds:.1f} s" for seconds in wall],
             max(wall) * 1.2)
        bars(right, names, memory, colors, [f"{gib:.1f} GiB" for gib in memory], memory_max,
             named=False)

    other.text(0.015, 0.93, "Other tasks on an Apple M5: how many times faster merkat is "
               "than KMC 3", color=MUTED, va="top")
    ax, unused = other.subplots(1, 2, gridspec_kw={"wspace": 0.1})
    unused.remove()
    other.subplots_adjust(**{**margins, "top": 0.8})
    speedups = [kmc / ours for _, ours, kmc in TASKS]
    bars(ax, [task for task, _, _ in TASKS], speedups, [COLORS["merkat"]] * len(TASKS),
         [f"{speedup:.1f}×" for speedup in speedups], max(speedups) * 1.2)

    args.output.parent.mkdir(parents=True, exist_ok=True)
    fig.savefig(args.output, dpi=200, facecolor="white")
    print(args.output)


if __name__ == "__main__":
    main()
