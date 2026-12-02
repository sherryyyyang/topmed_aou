#!/usr/bin/env bash
# Gavish–Donoho expression-PC count for the Phase 4 TOPMed-method PCA
# (topmed_aou scripts/analysis/run_underlier_pipeline.R @099568b, step 7: PCAtools::pca(qc_normalized, scale = TRUE)).
#
# Inputs : prep run (EXPR_PREP_GS_DIR), aou_ft.expression_PCs.tsv = pca_res$rotated (samples x 8,540 PCs), streamed.
# Eigenvalues = column variances (n-1) of the rotated scores == pca_res$sdev^2.
# Matrix dims passed to GD = dim(qc_normalized) = genes x samples = 8,540 x 8,979.
# GD rule = PCAtools::chooseGavishDonoho(.dim, var.explained = sdev^2, noise):
#   m = min(dim), n = max(dim), beta = m/n,
#   lambda = sqrt(2(beta+1) + 8 beta / (beta + 1 + sqrt(beta^2 + 14 beta + 1))),
#   limit = lambda^2 * noise * n / (dim[2] - 1);  keep = max(1, #eigenvalues > limit).
#   (Same port as rare_variant_enrichment/gavish_donoho_check.sh, validated there against calculate_PCs.R.)
# noise = 1 (scale = TRUE, so each gene has unit variance) is reported first; lower-half-median (old UnderlierPrevelance) is shown for comparison.
set -euo pipefail
# Workspace-specific settings (bucket paths, billing project, image) come from workspace.env (not in git;
# template: workspace.env.example in the package root).
ENV_FILE=${WORKSPACE_ENV:-$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)/../workspace.env}
[ -f "$ENV_FILE" ] && . "$ENV_FILE"
P=${EXPR_PREP_GS_DIR:?set EXPR_PREP_GS_DIR in workspace.env (prep run results dir with aou_ft.expression_PCs.tsv)}
OUT=${OUT:-$HOME/intermediary_data/phase4_topmed_ft/gavish_donoho}; mkdir -p "$OUT"
NGENES=${NGENES:-8540}; NSAMP=${NSAMP:-8979}
if [ ! -s "$OUT/eigenvalues.tsv" ]; then
  gsutil ${AOU_BILLING_PROJECT:+-u $AOU_BILLING_PROJECT} cat "$P/aou_ft.expression_PCs.tsv" | awk -F'\t' '
    NR==1 {for (i=2;i<=NF;i++) h[i]=$i; nf=NF; next}
    {n++; for (i=2;i<=nf;i++) {s[i]+=$i; q[i]+=$i*$i}}
    END {print "pc\teigenvalue"; for (i=2;i<=nf;i++) printf "%s\t%.12g\n", h[i], (q[i]-s[i]*s[i]/n)/(n-1)
         print n > "/dev/stderr"}' > "$OUT/eigenvalues.tsv.tmp" 2> "$OUT/n_samples_seen.txt"
  mv "$OUT/eigenvalues.tsv.tmp" "$OUT/eigenvalues.tsv"
fi
# Per-PC variance table: eigenvalue (= PCAtools sdev^2), percent variance explained (= PCAtools pca()$variance), cumulative %.
awk -F'\t' 'NR==FNR {if (FNR>1) t+=$2; next}
  FNR==1 {print "pc\teigenvalue\tvariance_explained_pct\tcumulative_pct"; next}
  {c+=$2; printf "%s\t%.12g\t%.8g\t%.8g\n", $1, $2, 100*$2/t, 100*c/t}' \
  "$OUT/eigenvalues.tsv" "$OUT/eigenvalues.tsv" > "$OUT/variance_explained.tsv"
python3 -I - "$OUT/eigenvalues.tsv" "$NGENES" "$NSAMP" <<'PY' | tee "$OUT/gavish_donoho.tsv"
import sys, csv, math, statistics
v = [float(r["eigenvalue"]) for r in csv.DictReader(open(sys.argv[1]), delimiter="\t")]
g, s = int(sys.argv[2]), int(sys.argv[3])
m, n = min(g, s), max(g, s); beta = m / n
lam = math.sqrt(2*(beta+1) + 8*beta/(beta+1+math.sqrt(beta**2+14*beta+1)))
lhm = statistics.median(v[len(v)//2:])
print("noise_source\tnoise\tlimit\tselected_pcs\tn_eigenvalues\ttotal_variance\tdim_genes\tdim_samples")
for lab, noise in (("fixed_1 (scale=TRUE)", 1.0), ("lower_half_median", lhm)):
    limit = lam**2 * noise * n / (s - 1)
    print(f"{lab}\t{noise:.6g}\t{limit:.6g}\t{max(1, sum(x > limit for x in v))}\t{len(v)}\t{sum(v):.6g}\t{g}\t{s}")
PY
