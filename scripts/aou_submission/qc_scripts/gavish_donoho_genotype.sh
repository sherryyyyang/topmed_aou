#!/usr/bin/env bash
# Gavish–Donoho genotype-PC count (topmed_aou scripts/analysis/run_underlier_pipeline.R @099568b L53:
# "the number of PCs to regress out should be OPTIMIZED ... e.g. via Gavish-Donoho").
#
# Usage: bash gavish_donoho_genotype.sh <gs:// dir with genotype_pcs.eigenval.tsv + pruned_snp_ids.txt> <out_dir>
# Inputs (streamed): genotype_pcs.eigenval.tsv (SNPRelate snpgdsPCA eigenval, written by geno_pca_step9.R),
#                    pruned_snp_ids.txt (M = number of LD-pruned SNPs the PCA used).
# Matrix dims for GD = the genotype matrix the PCA was run on = M SNPs x n samples.
# Scale: snpgdsPCA eigenvalues sum to n-1 (GRM of per-SNP standardized genotypes). In the PCAtools layout
#   (variables = SNPs, observations = samples, scaled) total variance = M, so sdev^2 = eigval * M / (n-1).
# GD rule = PCAtools::chooseGavishDonoho(.dim = c(M, n), var.explained = sdev^2, noise = 1):
#   m = min(dim), N = max(dim), beta = m/N,
#   lambda = sqrt(2(beta+1) + 8 beta / (beta + 1 + sqrt(beta^2 + 14 beta + 1))),
#   limit = lambda^2 * noise * N / (dim[2] - 1);  keep = max(1, #sdev^2 > limit).
# noise = 1 because every SNP is standardized to unit variance; lower-half median shown for comparison.
set -euo pipefail
SRC=${1:?gs:// pca output dir}; OUT=${2:?out dir}; mkdir -p "$OUT"
# Workspace-specific settings (bucket paths, billing project, image) come from workspace.env (not in git;
# template: workspace.env.example in the package root).
ENV_FILE=${WORKSPACE_ENV:-$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)/../workspace.env}
[ -f "$ENV_FILE" ] && . "$ENV_FILE"
GS="gsutil ${AOU_BILLING_PROJECT:+-u $AOU_BILLING_PROJECT}"
[ -s "$OUT/genotype_pcs.eigenval.tsv" ] || $GS cp "$SRC/genotype_pcs.eigenval.tsv" "$OUT/"
[ -s "$OUT/n_pruned_snps.txt" ] || $GS cat "$SRC/pruned_snp_ids.txt" | wc -l > "$OUT/n_pruned_snps.txt"
echo "$SRC" > "$OUT/source.txt"
python3 -I - "$OUT/genotype_pcs.eigenval.tsv" "$(cat "$OUT/n_pruned_snps.txt")" "$OUT" <<'PY'
import sys, csv, math, statistics
rows = list(csv.DictReader(open(sys.argv[1]), delimiter="\t"))
ev = [float(r["eigenval"]) for r in rows if r["eigenval"] not in ("NA", "NaN")]
M, out = int(sys.argv[2]), sys.argv[3]
n = len(rows)                                   # snpgdsPCA eigen.cnt = -1 -> one eigenvalue per sample
sdev2 = [x * M / (n - 1) for x in ev]
tot = sum(sdev2)
with open(f"{out}/variance_explained.tsv", "w") as f:
    f.write("pc\teigenval_snprelate\tsdev2_pcatools\tvariance_explained_pct\tcumulative_pct\n")
    c = 0.0
    for i, (e, s) in enumerate(zip(ev, sdev2), 1):
        c += s; f.write(f"PC{i}\t{e:.12g}\t{s:.12g}\t{100*s/tot:.8g}\t{100*c/tot:.8g}\n")
d1, d2 = M, n
m, N = min(d1, d2), max(d1, d2); beta = m / N
lam = math.sqrt(2*(beta+1) + 8*beta/(beta+1+math.sqrt(beta**2+14*beta+1)))
lhm = statistics.median(sdev2[len(sdev2)//2:])
with open(f"{out}/gavish_donoho.tsv", "w") as f:
    f.write("noise_source\tnoise\tlimit_sdev2\tlimit_eigval_snprelate\tselected_pcs\tcum_var_pct_selected\tdim_snps\tdim_samples\tsum_eigval\n")
    for lab, noise in (("fixed_1 (standardized SNPs)", 1.0), ("lower_half_median", lhm)):
        limit = lam**2 * noise * N / (d2 - 1)
        k = max(1, sum(s > limit for s in sdev2))
        f.write(f"{lab}\t{noise:.6g}\t{limit:.6g}\t{limit*(n-1)/M:.6g}\t{k}\t{100*sum(sdev2[:k])/tot:.4f}\t{d1}\t{d2}\t{sum(ev):.6g}\n")
print(open(f"{out}/gavish_donoho.tsv").read(), end="")
PY
