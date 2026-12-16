"""Reproduce the three-scenario case study from the bundled observation table."""
from hashlib import sha256
from pathlib import Path
import sys

import pandas as pd
from matplotlib.figure import Figure

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT))
from marker_gene_finder._sensitivity import sensitivity


def main():
    path = ROOT / "data/pbmc_quality.csv"
    if sha256(path.read_bytes()).hexdigest() != "ac4a15a4bc72957eb5b1afa2edfeccef42f4ff3f598ba9e560e6988e754bce29":
        raise ValueError("Bundled quality table differs from the case study.")
    study = sensitivity(pd.read_csv(path))
    study.to_csv(ROOT / "docs/pbmc-sensitivity.csv", index=False, float_format="%.10g")
    print(study.groupby("max_mito_pct")[["cells", "flagged", "retained", "mito_only"]].sum())
    fig = Figure(figsize=(11, 5.8), facecolor="#f6f9fc")
    axis = fig.subplots()
    fig.subplots_adjust(left=.26, right=.96, top=.74, bottom=.18)
    fig.text(.04, .9, "Which groups change share after quality flags?", fontsize=21, weight="bold", color="#172b46")
    fig.text(.04, .83, "PBMC3k    /    2,638 cells    /    Minimum 500 genes and 1,000 counts", fontsize=12, color="#486079")
    axis.set_facecolor("#f6f9fc")
    axis.spines[:].set_visible(False)
    axis.grid(axis="x", color="#dbe3eb")
    axis.axvline(0, color="#708399", lw=1.4)
    labels = study.query("max_mito_pct == 3").sort_values("shift_pp").cluster
    for (limit, frame), color, shape in zip(study.groupby("max_mito_pct"),
                                             ["#c44923", "#007e86", "#694bad"], ["o", "s", "^"]):
        group = frame.set_index("cluster").loc[labels]
        axis.scatter(group.shift_pp, range(len(labels)), color=color, marker=shape, s=70,
                     label=f"{limit}% limit", zorder=4, edgecolor="white", linewidth=.7)
    axis.set_yticks(range(len(labels)), [f"{k}  ({n:,})" for k,n in group.cells.items()])
    axis.set_ylim(-.6, len(labels)-.4)
    axis.tick_params(length=0, colors="#193453", pad=8)
    axis.legend(loc="lower right", frameon=False, fontsize=10)
    axis.set_xlabel("Change from original share (percentage points)", labelpad=9)
    fig.text(.04, .025, "Parentheses show original group sizes. Each limit applies to mitochondrial share.", color="#486079")
    fig.savefig(ROOT / "docs/images/pbmc-sensitivity.png", dpi=145)


if __name__ == "__main__":
    main()
