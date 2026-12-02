#!/usr/bin/env python3
"""Split list_robust_pairs.py output into one list per question/threshold (user 2026-11-26).
Input : <prefix>_pairs.tsv (pairs with z <= -3 at >= 90% of k; has n_k_le3..6 and always_le3..6)
Output: <prefix>_lists/always_le{3,4,5,6}.tsv  z <= -t at EVERY k (Q1, strict)
        <prefix>_lists/ge90pct_le{3,4,5,6}.tsv z <= -t at >= 90% of k (Q1, near-always)
        <prefix>_lists/README.txt              counts per list
Each list keeps all columns of the input, sorted by n_k at that threshold (desc) then min z.
Local, stdlib only.  Usage: python3 split_robust_lists.py --prefix P/robust_pairs
"""
import argparse, csv, math, os


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--prefix", required=True)
    a = ap.parse_args()
    src = f"{a.prefix}_pairs.tsv"; out = f"{a.prefix}_lists"; os.makedirs(out, exist_ok=True)
    with open(src) as h:
        first = h.readline().rstrip("\n").split("\t")
        note = [c for c in first if c.startswith("#")]
        cols = [c for c in first if not c.startswith("#")]
        rows = [dict(zip(cols, line.rstrip("\n").split("\t"))) for line in h]
    K = int(note[0].split("of ")[1].split()[0]) if note else None
    lines = [f"source {src}; n_k out of K = {K} k values ({note[0] if note else ''})"]
    for t in (3, 4, 5, 6):
        for name, keep in ((f"always_le{t}", lambda r: r[f"always_le{t}"] == "1"),
                           (f"ge90pct_le{t}", lambda r: int(r[f"n_k_le{t}"]) >= math.ceil(0.9 * K))):
            sel = sorted((r for r in rows if keep(r)), key=lambda r: (-int(r[f"n_k_le{t}"]), float(r["min_z"])))
            with open(f"{out}/{name}.tsv", "w") as w:
                wr = csv.DictWriter(w, fieldnames=cols, delimiter="\t", lineterminator="\n")
                wr.writeheader(); wr.writerows(sel)
            car = sum(r["carrier_HC_or_LC"] == "1" for r in sel)
            lines.append(f"{name}.tsv\t{len(sel)} pairs\t{car} HC_or_LC carriers\t"
                         f"genes: {', '.join(r['gene_name'] for r in sel[:10])}{' ...' if len(sel) > 10 else ''}")
    open(f"{out}/README.txt", "w").write("\n".join(lines) + "\n")
    print("\n".join(lines))


if __name__ == "__main__":
    main()
