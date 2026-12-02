#!/usr/bin/env python3
"""Variance explained vs k (genotype PCs + first k expression PCs) for an rve_robust sweep, with OR vs k.

Inputs (all small, local; produced by watch_rve_robust.sh):
  --variance-by-pc  variance_by_pc.tsv (RobustOutliers task; per k: joint fit intercept + 5 genotype PCs + first k
                    expression PCs; frac_var_explained_total = 1 - sum resid var / sum expr var over genes,
                    median_gene_r2 / mean_gene_r2 over genes). k = 0 is the genotype-PC-only model.
  --pca-variance    phase4_topmed_ft/gavish_donoho/variance_explained.tsv (PCAtools pca(scale=TRUE) eigenvalues of
                    the 8,540-gene F-T matrix; cumulative % of expression PCs alone)
  --enrichment      lof_pc_enrichment.tsv (optional; OR vs k panel, --carrier, z thresholds -3..-6)
  --selection       lof_pc_selection.json (optional; marks the selected k)
  --gd              expression Gavish–Donoho PC count to mark (default 74, gavish_donoho_topmed_ft.sh, noise = 1)
  --panel           variance | lof | both (default both). Submission package: variance -> variance explained vs k,
                    lof -> LoF enrichment vs k (separate figures).
Output: <out>.png, <out>.pdf
Usage : python3 plot_variance_by_pc.py --variance-by-pc P/variance_by_pc.tsv --pca-variance V --out P/variance_by_pc
"""
import argparse, csv, json, math, os
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt

INK, INK2, GRID = "#191919", "#666666", "#e6e6e6"
C_JOINT, C_MED, C_PCA = "#257de0", "#7aa9e6", "#d9822b"
Z_COLORS = {-3.0: "#9ecae1", -4.0: "#4292c6", -5.0: "#2171b5", -6.0: "#08306b"}


def read_tsv(p):
    with open(p) as h:
        return list(csv.DictReader(h, delimiter="\t"))


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--variance-by-pc", required=True)
    ap.add_argument("--pca-variance", required=True)
    ap.add_argument("--enrichment")
    ap.add_argument("--selection")
    ap.add_argument("--carrier", default="HC_or_LC")
    ap.add_argument("--gd", type=int, default=74)
    ap.add_argument("--n-geno-pcs", type=int, default=5)
    ap.add_argument("--panel", choices=("variance", "lof", "both"), default="both")
    ap.add_argument("--out", required=True)
    a = ap.parse_args()

    v = sorted(read_tsv(a.variance_by_pc), key=lambda r: int(r["pc_count"]))
    k = [int(r["pc_count"]) for r in v]
    joint = [100 * float(r["frac_var_explained_total"]) for r in v]
    med = [100 * float(r["median_gene_r2"]) for r in v]
    pca = read_tsv(a.pca_variance)
    pca_cum = [0.0] + [float(r["cumulative_pct"]) for r in pca]          # index = number of expression PCs
    pk = [x for x in k if x < len(pca_cum)]

    sel = None
    if a.selection and os.path.exists(a.selection):
        sel = json.load(open(a.selection))["selection"]["selected_pc_count"]

    have_enr = bool(a.enrichment and os.path.exists(a.enrichment)) and a.panel != "variance"
    show_var = a.panel != "lof"
    if a.panel == "lof" and not have_enr:
        raise SystemExit("--panel lof needs --enrichment")
    plt.rcParams.update({"font.size": 10, "axes.edgecolor": INK2, "axes.labelcolor": INK,
                         "xtick.color": INK2, "ytick.color": INK2})
    npan = int(show_var) + int(have_enr)
    fig, axes = plt.subplots(1, npan, figsize=(6 * npan + 0.5, 4.4), squeeze=False)
    ax = axes[0][0] if show_var else None
    def marks(axx, sel_y=0.90):
        bb = dict(facecolor="white", edgecolor="none", pad=1.0, alpha=0.9)
        axx.axvline(a.gd, color=INK2, ls=":", lw=1)
        axx.text(a.gd, 0.98, f" GD={a.gd}", transform=axx.get_xaxis_transform(), va="top", fontsize=8, color=INK2, bbox=bb)
        if sel is not None:
            axx.axvline(sel, color="#c0392b", ls="--", lw=1)
            axx.text(sel, sel_y, f" selected k={sel} (95% plateau)", transform=axx.get_xaxis_transform(), va="top",
                     fontsize=8, color="#c0392b", bbox=bb)

    if show_var:
        ax.plot(k, joint, "-o", ms=3, color=C_JOINT, label=f"{a.n_geno_pcs} genotype PCs + first k expr PCs (total)")
        ax.plot(k, med, "--", color=C_MED, label="same model, median per-gene R²")
        ax.plot(pk, [pca_cum[x] for x in pk], "-", color=C_PCA, label="first k expr PCs alone (PCA cumulative)")
        ax.annotate(f"k=0 (genotype PCs only): {joint[0]:.2f}%", (k[0], joint[0]), xytext=(8, 10),
                    textcoords="offset points", fontsize=8, color=INK2)
        ax.set_xlabel("k (expression PCs)"); ax.set_ylabel("Variance explained (%)")
        ax.set_title("Variance explained vs k")
        ax.set_ylim(0, 100)

        marks(ax)
        ax.legend(frameon=False, fontsize=8, loc="lower right")

    if have_enr:
        ax2 = axes[0][npan - 1]
        e = [r for r in read_tsv(a.enrichment) if r["carrier_definition"] == a.carrier]
        for z, col in Z_COLORS.items():
            rows = sorted((r for r in e if float(r["z_threshold"]) == z), key=lambda r: int(r["pc_count"]))
            xs, ys = [], []
            for r in rows:
                try:
                    o = float(r["odds_ratio"])
                except ValueError:
                    continue
                if math.isfinite(o) and o > 0:
                    xs.append(int(r["pc_count"])); ys.append(o)
            if xs:
                ax2.plot(xs, ys, "-o", ms=3, color=col, label=f"z ≤ {z:g}")
        ax2.set_yscale("log")
        ax2.set_xlabel("k (expression PCs)"); ax2.set_ylabel(f"LoF odds ratio ({a.carrier})")
        ax2.set_title("LoF enrichment vs k")
        marks(ax2, sel_y=0.12)
        ax2.legend(frameon=False, fontsize=8)

    for row in axes:
        for axx in row:
            axx.grid(True, color=GRID, lw=0.6); axx.set_axisbelow(True)
            for s in ("top", "right"):
                axx.spines[s].set_visible(False)
    fig.tight_layout()
    for ext in ("png", "pdf"):
        fig.savefig(f"{a.out}.{ext}", dpi=150)
    print(f"wrote {a.out}.png/.pdf")


if __name__ == "__main__":
    main()
