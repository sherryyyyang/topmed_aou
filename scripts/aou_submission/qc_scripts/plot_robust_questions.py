#!/usr/bin/env python3
"""Figure for the two rve_robust questions (user 2026-11-26), one sweep.
 Q1 (A, B): are some (sample, gene) pairs outliers regardless of k?
   A  pairs (log) with z <= t at >= x of the K k values, x = 50..100%, one line per t; HC_or_LC carrier OR of
      the >= 90% and 100% sets annotated from robust_fraction_enrichment.tsv
   B  z vs k for the always-outlier pairs (z <= -3 at all k) + the top near-always pairs at z <= -6; gene labels only
 Q1 (C): gene-centric counts: per threshold t, number of GENES (and pairs) with z <= t at ALL k and at >= 90% of k
      (log bars; gene names written on the all-k bars)  [v2 2026-11-26, user: "all k bars should be gene centric"]
 Q2 (E, D): does z <= d at SOME k imply z <= -3 at ALL k?
   E  for d = -3..-8: number of GENES (and pairs) discovered, with z <= -3 at >= 90% of k, and at all k (log counts)
   D  pairs with z <= -6 at some k: histogram of the share of k with z <= -3
Inputs: --pairs pair_z_by_pc.tsv.gz, --q2 robust_pairs_q2.tsv, --fraction robust_fraction_enrichment.tsv,
        --lists-dir robust_pairs_lists (for gene names of B)
Output: <out>.png/.pdf.  No participant IDs are drawn.  Local, matplotlib.
Usage : python3 plot_robust_questions.py --pairs ... --q2 ... --fraction ... --lists-dir ... --out P/robust_questions
"""
import argparse, csv, gzip
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt

INK, INK2, GRID = "#191919", "#666666", "#e6e6e6"
TC = {-3: "#9ecae1", -4: "#4292c6", -5: "#2171b5", -6: "#08306b"}
PAIR_C = ["#c0392b", "#d9822b", "#8e44ad", "#16a085", "#7f8c8d", "#2c3e50", "#b7950b", "#1f618d"]


def main():
    ap = argparse.ArgumentParser()
    for x in ("pairs", "q2", "fraction", "lists_dir", "out"):
        ap.add_argument("--" + x.replace("_", "-"), required=True)
    ap.add_argument("--n-near", type=int, default=3)
    a = ap.parse_args()

    # gene names + which pairs to trace (always_le3, then top near-always at -6)
    def read(p):
        return list(csv.DictReader(open(p), delimiter="\t"))
    always = read(f"{a.lists_dir}/always_le3.tsv")
    near = [r for r in read(f"{a.lists_dir}/ge90pct_le6.tsv") if r["always_le3"] != "1"][: a.n_near]
    trace = {(r["sample_id"], r["gene_id"]): (r["gene_name"], "always z≤−3" if r in always else "≥90% k at z≤−6")
             for r in always + near}

    hist = {t: {} for t in TC}; disc6 = {}; traj = {}
    DS = (-3, -4, -5, -6, -7, -8)
    g_all = {t: set() for t in TC}; g_90 = {t: set() for t in TC}; p_all = {t: 0 for t in TC}; p_90 = {t: 0 for t in TC}
    q2g = {d: [set(), set(), set()] for d in DS}; q2p = {d: [0, 0, 0] for d in DS}   # discovered, >=90% k, all k
    with gzip.open(a.pairs, "rt") as h:
        hdr = h.readline().rstrip("\n").split("\t")
        zi = [i for i, c in enumerate(hdr) if c.startswith("z_k")]
        grid = [int(hdr[i][3:]) for i in zi]; K = len(zi)
        nki = {t: hdr.index(f"n_k_le{-t}") for t in TC}; mzi = hdr.index("min_z")
        for line in h:
            x = line.rstrip("\n").split("\t")
            gene = x[1].split(".")[0]
            for t in TC:
                n = int(x[nki[t]]); hist[t][n] = hist[t].get(n, 0) + 1
                if n == K:
                    g_all[t].add(gene); p_all[t] += 1
                if n >= -(-0.9 * K // 1):
                    g_90[t].add(gene); p_90[t] += 1
            mz = float(x[mzi]); n3 = int(x[nki[-3]])
            for d in DS:
                if mz <= d:
                    for i, ok in enumerate((True, n3 >= -(-0.9 * K // 1), n3 == K)):
                        if ok:
                            q2g[d][i].add(gene); q2p[d][i] += 1
            if float(x[mzi]) <= -6:
                n3 = int(x[nki[-3]]); disc6[n3] = disc6.get(n3, 0) + 1
            key = (x[0], x[1])
            if key in trace:
                traj[key] = [float(x[i]) if x[i] != "NA" else float("nan") for i in zi]

    plt.rcParams.update({"font.size": 9.5, "axes.edgecolor": INK2, "axes.labelcolor": INK,
                         "xtick.color": INK2, "ytick.color": INK2})
    fig = plt.figure(figsize=(18, 10.5)); gs = fig.add_gridspec(2, 6)
    A = fig.add_subplot(gs[0, 0:2]); B = fig.add_subplot(gs[0, 2:4]); C = fig.add_subplot(gs[0, 4:6])
    E = fig.add_subplot(gs[1, 0:3]); D = fig.add_subplot(gs[1, 3:6])
    sym = {}
    for f in ("always_le3", "ge90pct_le3"):
        for r in read(f"{a.lists_dir}/{f}.tsv"):
            sym[r["gene_id"].split(".")[0]] = r["gene_name"]

    # A: survival of share-of-k
    fr = {(r["z_threshold"], r["min_frac_k"]): r for r in read(a.fraction)
          if r["k_range"] == "all" and r["carrier_definition"] == "HC_or_LC"}
    xs = [i / 100 for i in range(50, 101)]
    for t, col in TC.items():
        ys = []
        for f in xs:
            need = -(-f * K // 1) if f < 1 else K
            ys.append(sum(c for n, c in hist[t].items() if n >= need))
        A.plot([100 * f for f in xs], [max(y, 0.8) for y in ys], color=col, lw=2, label=f"z ≤ {t}")
        for f in (0.9, 1.0):
            r = fr.get((f"{float(t)}", f"{f}"))
            if r and int(r["n_pairs"]) > 0 and int(r["n11_set_carrier"]) > 0:
                y = int(r["n_pairs"])
                A.annotate(f"OR {float(r['odds_ratio']):.0f}", (100 * f, y), xytext=(-34 if f == 1 else 3, 4),
                           textcoords="offset points", fontsize=7.5, color=col)
    A.set_yscale("log"); A.set_xlabel(f"share of the {K} k values with z ≤ t (%)")
    A.set_ylabel("pairs (log)"); A.axvline(90, color=INK2, ls=":", lw=1); A.axvline(100, color=INK2, ls="--", lw=1)
    A.set_title("A   Q1  How many pairs stay outliers across k?", loc="left")
    A.legend(frameon=False, fontsize=8); A.text(99, A.get_ylim()[1] * 0.5, "all k", ha="right", fontsize=8, color=INK2)

    # B: trajectories
    for j, (key, (g, kind)) in enumerate(trace.items()):
        z = traj.get(key)
        if z is None:
            continue
        B.plot(grid, z, color=PAIR_C[j % len(PAIR_C)], lw=1.4, ls="-" if kind.startswith("always") else "--",
               label=f"{g} ({kind})")
    for t, col in TC.items():
        B.axhline(t, color=col, lw=0.8, ls=":")
    B.set_xlabel("k (expression PCs)"); B.set_ylabel("residual z")
    B.set_title("B   Q1  z across k: always-outlier pairs (solid), near-always (dashed)", loc="left")
    B.legend(frameon=False, fontsize=7.5, loc="lower right"); B.text(grid[-1], -3, "  gaps = z > −3", fontsize=7,
                                                                       color=INK2, va="bottom", ha="right")

    # C: gene-centric counts per threshold (Q1)
    ts = list(TC); w = 0.38; xi = list(range(len(ts)))
    def bar_lbl(ax, xs, vals, pvals, col):
        bars = ax.bar(xs, [v if v > 0 else 0 for v in vals], w, color=col)
        for b, v, pv in zip(bars, vals, pvals):
            ax.text(b.get_x() + w / 2, max(v, 0.6) * 1.15, f"{v:,} gene{'s' if v != 1 else ''}\n({pv:,} pair{'s' if pv != 1 else ''})",
                    ha="center", va="bottom", fontsize=7, color=INK)
        return bars
    h90 = bar_lbl(C, [i - w / 2 for i in xi], [len(g_90[t]) for t in ts], [p_90[t] for t in ts], "#9ecae1")
    hall = bar_lbl(C, [i + w / 2 for i in xi], [len(g_all[t]) for t in ts], [p_all[t] for t in ts], "#08306b")
    for i, t in zip(xi, ts):
        if g_all[t]:
            C.text(i + w / 2, 0.75, "\n".join(sorted(sym.get(g, g) for g in g_all[t])), ha="center", va="bottom",
                   fontsize=7, color="white", fontweight="bold")
    C.set_yscale("log"); C.set_ylim(0.5, max(len(g_90[t]) for t in ts) * 8)
    C.set_xticks(xi); C.set_xticklabels([f"z ≤ {t}" for t in ts])
    C.set_ylabel("genes (log)"); C.set_title("C   Q1  Genes that are outliers at all k / ≥ 90% of k", loc="left")
    C.legend([h90, hall], ["≥ 90% of k", "ALL k"], frameon=False, fontsize=8, loc="upper right")

    # E: Q2 gene-centric counts by discovery threshold
    xi = list(range(len(DS))); w3 = 0.27
    for j, (lab, col) in enumerate((("discovered (z ≤ d at some k)", "#c6dbef"), ("…and z ≤ −3 at ≥ 90% of k", "#4292c6"),
                                    ("…and z ≤ −3 at ALL k", "#08306b"))):
        vals = [len(q2g[d][j]) for d in DS]; pv = [q2p[d][j] for d in DS]
        bars = E.bar([i + (j - 1) * w3 for i in xi], [max(v, 0.6) for v in vals], w3, color=col, label=lab)
        for b, v, p_ in zip(bars, vals, pv):
            E.text(b.get_x() + w3 / 2, max(v, 0.6) * 1.12, f"{v:,}\n({p_:,})", ha="center", va="bottom", fontsize=6.3,
                   color=INK)
    E.set_yscale("log"); E.set_ylim(0.5, max(len(q2g[d][0]) for d in DS) * 10)
    E.set_xticks(xi); E.set_xticklabels([f"d = {d}" for d in DS])
    E.set_xlabel("discovery threshold d"); E.set_ylabel("genes (log); label = genes (pairs)")
    E.set_title("D   Q2  Does z ≤ d at some k ⇒ z ≤ −3 at all k?  (genes; pairs in parentheses)", loc="left")
    E.legend(frameon=False, fontsize=8, loc="upper right", ncol=3)

    # D: distribution for d = -6
    ns = sorted(disc6); tot = sum(disc6.values())
    bins = list(range(0, 101, 5)); cnt = [0] * (len(bins) - 1)
    for n, c in disc6.items():
        p = 100 * n / K; cnt[min(int(p // 5), len(cnt) - 1)] += c
    D.bar([b + 2.5 for b in bins[:-1]], cnt, 4.6, color="#4292c6")
    D.set_xlabel(f"share of the {K} k values with z ≤ −3 (%)"); D.set_ylabel("pairs")
    D.set_title(f"E   Q2  The {tot:,} pairs with z ≤ −6 at some k", loc="left")
    a100 = disc6.get(K, 0); a90 = sum(c for n, c in disc6.items() if n >= -(-0.9 * K // 1))
    D.text(0.98, 0.95, f"all k: {a100} ({100 * a100 / tot:.2f}%)\n≥ 90% of k: {a90:,} ({100 * a90 / tot:.1f}%)",
           transform=D.transAxes, ha="right", va="top", fontsize=8.5, color=INK)

    for ax in (A, B, C, D, E):
        ax.grid(True, color=GRID, lw=0.6); ax.set_axisbelow(True)
        for s in ("top", "right"):
            ax.spines[s].set_visible(False)
    fig.suptitle(f"Outlier robustness to the PC correction: AoU v9 TOPMed F-T, 5 genotype PCs + k expression PCs, "
                 f"{K} k ({grid[0]}–{grid[-1]})", x=0.01, ha="left", fontsize=10.5, color=INK2)
    fig.tight_layout(rect=(0, 0, 1, 0.965))
    for ext in ("png", "pdf"):
        fig.savefig(f"{a.out}.{ext}", dpi=170)
    print(f"wrote {a.out}.png/.pdf")


if __name__ == "__main__":
    main()
