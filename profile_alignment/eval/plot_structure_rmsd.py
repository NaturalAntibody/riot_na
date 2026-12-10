"""
Bar chart of the CA RMSD per IMGT position, SSW vs HMM (output of structure_rmsd.py).

Two bars per position (SSW, HMM). The part of the longer bar above the shorter one is the difference and is
coloured separately (same scale as the bars). Positions with fewer than --min-n structures are left out.

    python -m profile_alignment.eval.plot_structure_rmsd [--stat mean|median]
"""

import re
from pathlib import Path

import click
import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt  # noqa: E402
import numpy as np  # noqa: E402
import pandas as pd  # noqa: E402

REPO = Path(__file__).resolve().parents[2]
TSV = REPO / "profile_alignment/eval/out/structure_rmsd/rmsd_per_position.tsv"
FIGURES = REPO / "profile_alignment/docs/analysis/figures"
SSW, HMM, SSW_EXCESS, HMM_EXCESS = "#2a6fbb", "#e08a1e", "#7b3294", "#1b9e77"
REGIONS = (
    ("FR1", 1, 26),
    ("CDR1", 27, 38),
    ("FR2", 39, 55),
    ("CDR2", 56, 65),
    ("FR3", 66, 104),
    ("CDR3", 105, 117),
    ("FR4", 118, 128),
)


def order(position: str) -> tuple:
    m = re.fullmatch(r"[HL](\d+)([A-Z]*)", position)
    return int(m.group(1)), m.group(2)


@click.command()
@click.option("--stat", type=click.Choice(["mean", "median"]), default="mean")
@click.option("--min-n", type=int, default=10)
@click.option("--tsv", type=click.Path(path_type=Path), default=TSV)
def main(stat: str, min_n: int, tsv: Path) -> None:
    d = pd.read_csv(tsv, sep="\t")
    wide = d[d.n >= min_n].pivot_table(index="position", columns="aligner", values=stat).dropna()
    FIGURES.mkdir(parents=True, exist_ok=True)
    for chain in "HL":
        w = wide[wide.index.str[0] == chain]
        w = w.loc[sorted(w.index, key=order)]
        diff = (w.profile - w.ssw).to_numpy()
        x = np.arange(len(w))
        fig, top = plt.subplots(figsize=(max(14, len(w) * 0.17), 5.5))
        low = np.minimum(w.ssw, w.profile).to_numpy()
        # same scale for the bars and the difference: the part of the longer bar above the shorter one is coloured
        top.bar(x - 0.2, low, 0.4, color=SSW)
        top.bar(x + 0.2, low, 0.4, color=HMM)
        top.bar(x - 0.2, np.where(diff < 0, -diff, 0), 0.4, bottom=low, color=SSW_EXCESS)
        top.bar(x + 0.2, np.where(diff > 0, diff, 0), 0.4, bottom=low, color=HMM_EXCESS)
        numbers = np.array([order(q)[0] for q in w.index])
        for name, lo, hi in REGIONS:
            inside = np.where((numbers >= lo) & (numbers <= hi))[0]
            if len(inside):
                if name.startswith("CDR"):
                    top.axvspan(inside[0] - 0.5, inside[-1] + 0.5, color="#999", alpha=0.10)
                top.text(
                    (inside[0] + inside[-1]) / 2,
                    1.01,
                    name,
                    transform=top.get_xaxis_transform(),
                    ha="center",
                    fontsize=9,
                )
        top.set_ylabel(f"{stat} CA RMSD to position centroid (Å)")
        top.set_title(
            f"CA spread per IMGT position, chain {chain} (n >= {min_n} structures, {len(w)} positions)", pad=22
        )
        top.legend(
            handles=[plt.Rectangle((0, 0), 1, 1, color=c) for c in (SSW, HMM, SSW_EXCESS, HMM_EXCESS)],
            labels=["SSW", "HMM v9", "HMM better", "SSW better"],
            loc="upper right",
        )
        top.set_xticks(x)
        top.set_xticklabels([q[1:] for q in w.index], rotation=90, fontsize=7)
        top.spines[["top", "right"]].set_visible(False)
        top.margins(x=0.005)
        fig.tight_layout()
        path = FIGURES / f"structural_rmsd_{chain}_{stat}.png"
        fig.savefig(path, dpi=130)
        print(
            path,
            "max |diff|",
            float(np.abs(diff).max()),
            "positions with |diff|>0.01:",
            int((np.abs(diff) > 0.01).sum()),
        )


if __name__ == "__main__":
    main()  # pylint: disable=no-value-for-parameter
