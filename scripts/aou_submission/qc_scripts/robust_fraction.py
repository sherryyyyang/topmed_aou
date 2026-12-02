#!/usr/bin/env python3
"""Fractional robustness of (sample, gene) outliers across the k grid of an rve_robust sweep (user 2026-11-26).

"Always an outlier at all k" is empty for every t (z <= t at k = 0 AND k = 8,500 never co-occur), so this asks:
which pairs have z <= t at >= f of the k values (f = 0.8, 0.9, 1.0), optionally over k <= --k-max only, and is
that set enriched for LoF carriers. Also recomputes the always-outlier rows with OR = NA for empty sets
(robust_outliers.py bug fixed 2026-11-26, not in image robust-645228870a).

Inputs : --pairs       pair_z_by_pc.tsv.gz (RobustOutliers; every pair with min z <= -3 at some k; z_k<k> columns,
                       NA = z > dump_z or gene excluded), so thresholds t <= -3 are complete; t = -2 is not.
         --enrichment  merged lof_pc_enrichment.tsv (universe = total_observations and carrier_observations at k = 0,
                       as robust_outliers.py)
Output : --out TSV: k_range, n_k, z_threshold, min_frac_k, carrier_definition, n_pairs, n11..n00, carrier rate,
         OR (Wald 95% CI, p; 0.5-corrected if a cell is 0, NA if the set is empty)
Local, stdlib only.  Usage: python3 robust_fraction.py --pairs P/pair_z_by_pc.tsv.gz --enrichment P/lof_pc_enrichment.tsv
                            --out P/robust_fraction_enrichment.tsv [--k-max 7000 ...]
"""
import argparse, csv, gzip, math, sys

THRESH = (-3.0, -4.0, -5.0, -6.0)
FRACS = (0.8, 0.9, 1.0)
DEFS = ("any_lof", "HC", "HC_or_LC")


def odds(n11, n10, n01, n00):
    nan = float("nan")
    if n11 + n10 == 0 or n01 + n00 == 0:
        return nan, nan, nan, nan
    if min(n11, n10, n01, n00) == 0:
        a, b, c, d = n11 + .5, n10 + .5, n01 + .5, n00 + .5
    else:
        a, b, c, d = n11, n10, n01, n00
    orr = (a * d) / (b * c); se = math.sqrt(1 / a + 1 / b + 1 / c + 1 / d)
    p = math.erfc(abs(math.log(orr) / se) / math.sqrt(2))
    return orr, math.exp(math.log(orr) - 1.96 * se), math.exp(math.log(orr) + 1.96 * se), p


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--pairs", required=True)
    ap.add_argument("--enrichment", required=True)
    ap.add_argument("--out", required=True)
    ap.add_argument("--k-max", type=int, nargs="*", default=[], help="extra k ranges [0, K] besides the full grid")
    a = ap.parse_args()

    res = list(csv.DictReader(open(a.enrichment), delimiter="\t"))
    k0 = min(int(r["pc_count"]) for r in res)
    N = next(int(r["total_observations"]) for r in res if int(r["pc_count"]) == k0)
    ct = {r["carrier_definition"]: int(r["carrier_observations"]) for r in res if int(r["pc_count"]) == k0}

    with gzip.open(a.pairs, "rt") as h:
        hdr = h.readline().rstrip("\n").split("\t")
        zcols = [(i, int(c[3:])) for i, c in enumerate(hdr) if c.startswith("z_k")]
        grid = [k for _, k in zcols]
        ranges = [("all", grid[-1])] + [(f"k<={K}", K) for K in a.k_max]
        idx = {lab: [i for i, k in zcols if k <= K] for lab, K in ranges}
        cix = {d: hdr.index(f"carrier_{d}") for d in DEFS}
        # counts[(range, t, f, d)] = [n_set, n_set_carrier]
        cnt = {(lab, t, f, d): [0, 0] for lab, _ in ranges for t in THRESH for f in FRACS for d in DEFS}
        n = 0
        for line in h:
            x = line.rstrip("\n").split("\t"); n += 1
            car = {d: x[cix[d]] == "1" for d in DEFS}
            for lab, _ in ranges:
                cols = idx[lab]; zs = [float(x[i]) for i in cols if x[i] != "NA"]
                for t in THRESH:
                    fr = sum(z <= t for z in zs) / len(cols)
                    for f in FRACS:
                        if fr >= f - 1e-12:
                            for d in DEFS:
                                c = cnt[(lab, t, f, d)]; c[0] += 1; c[1] += car[d]
            if n % 500000 == 0:
                print(f"{n:,} pairs", file=sys.stderr, flush=True)

    with open(a.out, "w") as w:
        w.write("k_range\tn_k\tz_threshold\tmin_frac_k\tcarrier_definition\tn_pairs\tn11_set_carrier\t"
                "n10_set_noncarrier\tn01_other_carrier\tn00_other_noncarrier\tcarrier_rate_in_set\todds_ratio\t"
                "or_ci95_lo\tor_ci95_hi\twald_p\n")
        for lab, _ in ranges:
            for t in THRESH:
                for f in FRACS:
                    for d in DEFS:
                        ns, n11 = cnt[(lab, t, f, d)]; n10 = ns - n11; n01 = ct[d] - n11; n00 = N - n11 - n10 - n01
                        orr, lo, hi, p = odds(n11, n10, n01, n00)
                        rate = n11 / ns if ns else float("nan")
                        w.write(f"{lab}\t{len(idx[lab])}\t{t}\t{f}\t{d}\t{ns}\t{n11}\t{n10}\t{n01}\t{n00}\t{rate:.6g}\t"
                                f"{orr:.6g}\t{lo:.6g}\t{hi:.6g}\t{p:.6g}\n")
    print(f"wrote {a.out} ({n:,} pairs; grid {len(grid)} k {grid[0]}..{grid[-1]}; universe {N:,})")


if __name__ == "__main__":
    main()
