"""Figure for RQ4 - proteins co-targeted by multiple drugs.

Usage (from the python/ directory):

    .venv/bin/python -m rq4.visualize
"""
from __future__ import annotations

import argparse
from pathlib import Path

import matplotlib.cm as cm
import matplotlib.colors as mcolors
import matplotlib.pyplot as plt

from cancer_network.paths import DEFAULT_COMPOUND_TARGET_PATH, DEFAULT_MAPPING_PATH
from rq4.analysis import co_targeted, load_edges


def plot_co_targeted(co_targeted_df, output_path: Path) -> None:
    ranked = co_targeted_df.iloc[::-1]  # reverse so the most co-targeted protein ends up on top

    norm = mcolors.Normalize(vmin=0, vmax=len(ranked) - 1)
    colors = cm.Blues(norm(range(len(ranked)))[::-1])

    fig, ax = plt.subplots(figsize=(8, 0.28 * len(ranked) + 1.5))
    bars = ax.barh(ranked["Protein"], ranked["Num_Drugs"], color=colors, edgecolor="#333333", linewidth=0.5)
    for bar, n in zip(bars, ranked["Num_Drugs"]):
        ax.text(bar.get_width() + max(ranked["Num_Drugs"]) * 0.01, bar.get_y() + bar.get_height() / 2,
                 f"{n:,}", va="center", fontsize=8)

    ax.set_xlabel("Number of distinct drugs targeting this protein")
    ax.set_title(f"Proteins co-targeted by multiple drugs — RQ4 ({len(ranked)} targets)")
    ax.spines[["top", "right"]].set_visible(False)

    fig.tight_layout()
    fig.savefig(output_path, dpi=150)
    plt.close(fig)


def run(input_csv: Path, mapping_csv: Path, output_dir: Path) -> None:
    drug_target_edges, _merged = load_edges(input_csv, mapping_csv)
    co_targeted_df = co_targeted(drug_target_edges)
    output_dir.mkdir(parents=True, exist_ok=True)
    plot_co_targeted(co_targeted_df, output_dir / "co_targeted.png")


if __name__ == "__main__":
    p = argparse.ArgumentParser()
    p.add_argument("--input", type=Path, default=DEFAULT_COMPOUND_TARGET_PATH)
    p.add_argument("--mapping", type=Path, default=DEFAULT_MAPPING_PATH)
    p.add_argument("--output", type=Path, default=Path("rq4/results"))
    args = p.parse_args()
    run(args.input, args.mapping, args.output)
    print(f"Wrote figure to {args.output}")
