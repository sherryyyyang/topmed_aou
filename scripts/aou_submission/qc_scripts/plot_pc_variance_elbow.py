#!/usr/bin/env python3
"""Elbow (scree) + cumulative-variance plot for the genome-wide genotype PCs.

Input : variance_explained.tsv from gavish_donoho_genotype.sh
        (pc, eigenval_snprelate, sdev2_pcatools, variance_explained_pct, cumulative_pct).
Output: <out>.png and <out>.pdf; two panels (per-PC % variance, cumulative %), first --n-show PCs,
        with the chosen covariate count (--chosen, default 5) and the Gavish–Donoho cutoff (--gd, default 34) marked.
Usage : python3 plot_genotype_pc_variance.py --tsv <variance_explained.tsv> --out <prefix>
Also used for the expression PCA (2026-11-26) via --xlabel/--suptitle/--chosen 0 (no chosen line); defaults
reproduce the genotype figure unchanged.
"""
import argparse, csv
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt

BLUE, INK, INK2, GRID = "#257de0", "#191919", "#666666", "#e6e6e6"


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--tsv", required=True)
    ap.add_argument("--out", required=True)
    ap.add_argument("--n-show", type=int, default=50)
    ap.add_argument("--chosen", type=int, default=5)
    ap.add_argument("--gd", type=int, default=34)
    ap.add_argument("--chosen-label", default="chosen")
    ap.add_argument("--xlabel", default="Genotype PC")
    ap.add_argument("--suptitle", default="AoU v9 genome-wide genotype PCA: 8,977 samples × 377,473 LD-pruned SNPs")
    a = ap.parse_args()

    rows = list(csv.DictReader(open(a.tsv), delimiter="\t"))
    n_total = len(rows)
    rows = rows[: a.n_show]
    x = list(range(1, len(rows) + 1))
    var = [float(r["variance_explained_pct"]) for r in rows]
    cum = [float(r["cumulative_pct"]) for r in rows]

    plt.rcParams.update({"font.size": 10, "axes.edgecolor": INK2, "axes.labelcolor": INK,
                         "xtick.color": INK2, "ytick.color": INK2})
    fig, (ax1, ax2) = plt.subplots(1, 2, figsize=(11, 4.2))
    for ax, y, ylab, title in (
        (ax1, var, "Variance explained (%)", "Variance explained per PC (elbow)"),
        (ax2, cum, "Cumulative variance explained (%)", "Cumulative variance explained"),
    ):
        ax.plot(x, y, color=BLUE, lw=2, marker="o", ms=4, zorder=3)
        ax.grid(axis="y", color=GRID, lw=0.8); ax.set_axisbelow(True)
        for s in ("top", "right"):
            ax.spines[s].set_visible(False)
        ax.set_xlabel(a.xlabel); ax.set_ylabel(ylab)
        ax.set_title(title, loc="left", color=INK, fontsize=11)
        ax.set_xlim(0, len(x) + 1); ax.set_ylim(bottom=0)
        for k, lab, ls in ((a.chosen, f"{a.chosen} PCs ({a.chosen_label})", "-"), (a.gd, f"{a.gd} PCs (Gavish–Donoho)", "--")):
            if 0 < k <= len(x):
                ax.axvline(k, color=INK2, lw=1, ls=ls, zorder=2)
                yk = y[k - 1]
                ax.annotate(f"{lab}\n{yk:.2f}%", xy=(k, yk), xytext=(6, 14 if ax is ax1 else -34), textcoords="offset points",
                            fontsize=8.5, color=INK)
    fig.suptitle(f"{a.suptitle} "
                 f"(first {len(x)} of {n_total} PCs)", x=0.01, ha="left", fontsize=10, color=INK2)
    fig.tight_layout(rect=(0, 0, 1, 0.94))
    for ext in ("png", "pdf"):
        fig.savefig(f"{a.out}.{ext}", dpi=200)
    msg = f"wrote {a.out}.png/.pdf; PC1 {var[0]:.2f}%"
    for k in (a.chosen, a.gd):
        if 0 < k <= len(cum):
            msg += f", cum@{k} {cum[k-1]:.2f}%"
    print(msg)


if __name__ == "__main__":
    main()
