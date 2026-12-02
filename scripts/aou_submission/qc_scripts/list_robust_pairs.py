#!/usr/bin/env python3
"""Answer the two rve_robust questions (user 2026-11-26) from pair_z_by_pc.tsv.gz of one sweep:
 Q1. Which (sample, gene) pairs are outliers regardless of the PC correction: z <= t at EVERY k of the grid
     (and, as a looser list, at >= --min-frac of k)?
 Q2. Does discovery at z <= d at SOME k imply z <= r at ALL k?  (d = -3..-8, r = -2..-4; collaborator's idea,
     d = -6 -> r = -3.)
Inputs : --pairs pair_z_by_pc.tsv.gz (pairs with min z <= -3 at some k; z_k<k>, NA = z > dump_z / gene excluded)
         --gtf   GENCODE v48 GTF (gene_id -> gene_name, gene_type)
Outputs: <out>_pairs.tsv  pairs with z <= -3 at >= min_frac of k: sample, gene, symbol, n_k at each t,
                          always_le<t>, min/median/max z (NA counted as > dump_z), k at min, carrier flags
         <out>_q2.tsv     discovery d, robust r, n pairs with min z <= d, n (frac) with z <= r at all k,
                          and at >= 90% of k
Local, stdlib only.  Usage: python3 list_robust_pairs.py --pairs P/pair_z_by_pc.tsv.gz --gtf G --out P/robust_pairs
"""
import argparse, gzip, statistics

T = (-3, -4, -5, -6)
D = (-3, -4, -5, -6, -7, -8)
R = (-2, -3, -4)


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--pairs", required=True)
    ap.add_argument("--gtf", required=True)
    ap.add_argument("--out", required=True)
    ap.add_argument("--min-frac", type=float, default=0.9)
    a = ap.parse_args()

    sym = {}
    with gzip.open(a.gtf, "rt") as h:
        for line in h:
            if line.startswith("#"):
                continue
            f = line.split("\t", 9)
            if f[2] != "gene":
                continue
            at = dict(x.strip().split(" ", 1) for x in f[8].strip().rstrip(";").split(";") if x.strip())
            gid = at["gene_id"].strip('"').split(".")[0]
            sym[gid] = (at.get("gene_name", '""').strip('"'), at.get("gene_type", '""').strip('"'))

    q2 = {(d, r): [0, 0, 0] for d in D for r in R}
    rows = []
    with gzip.open(a.pairs, "rt") as h:
        hdr = h.readline().rstrip("\n").split("\t")
        zi = [i for i, c in enumerate(hdr) if c.startswith("z_k")]
        grid = [int(hdr[i][3:]) for i in zi]
        K = len(zi)
        ci = {c: hdr.index(c) for c in ("carrier_any_lof", "carrier_HC", "carrier_HC_or_LC")}
        for line in h:
            x = line.rstrip("\n").split("\t")
            z = [float(x[i]) if x[i] != "NA" else float("inf") for i in zi]
            mz = min(z)
            nk = {t: sum(v <= t for v in z) for t in T + (-2,)}
            for d in D:
                if mz <= d:
                    for r in R:
                        c = q2[(d, r)]; c[0] += 1; c[1] += nk[r] == K; c[2] += nk[r] >= 0.9 * K
            if nk[-3] >= a.min_frac * K:
                g = x[1].split(".")[0]
                fin = sorted(z)
                rows.append([x[0], x[1], *sym.get(g, ("NA", "NA"))] + [str(nk[t]) for t in T]
                            + [str(int(nk[t] == K)) for t in T]
                            + [f"{mz:.3f}", f"{statistics.median(fin):.3f}", f"{max(fin):.3f}", str(grid[z.index(mz)])]
                            + [x[ci[c]] for c in ci])
    rows.sort(key=lambda r: (-int(r[4]), float(r[12])))
    with open(f"{a.out}_pairs.tsv", "w") as w:
        w.write("\t".join(["sample_id", "gene_id", "gene_name", "gene_type"] + [f"n_k_le{-t}" for t in T]
                          + [f"always_le{-t}" for t in T] + ["min_z", "median_z", "max_z", "k_at_min",
                          "carrier_any_lof", "carrier_HC", "carrier_HC_or_LC"]) + f"\t# n_k of {K} (k {grid[0]}..{grid[-1]})\n")
        for r in rows:
            w.write("\t".join(r) + "\n")
    with open(f"{a.out}_q2.tsv", "w") as w:
        w.write("discovery_z_some_k\trobust_z\tn_discovered\tn_le_r_all_k\tfrac_all_k\tn_le_r_ge90pct_k\tfrac_ge90pct_k\n")
        for (d, r), (n, al, f9) in q2.items():
            w.write(f"{d}\t{r}\t{n}\t{al}\t{al / n if n else float('nan'):.6f}\t{f9}\t{f9 / n if n else float('nan'):.6f}\n")
    print(f"wrote {a.out}_pairs.tsv ({len(rows)} pairs, z<=-3 at >= {a.min_frac:.0%} of {K} k) and {a.out}_q2.tsv")


if __name__ == "__main__":
    main()
