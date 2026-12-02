#!/usr/bin/env bash
# Regenerate the 5 QC figures of the AoU v9 RNA-underlier submission package (TOPMed F-T method, k = 4,350
# expression PCs + 5 genotype PCs).  Local, matplotlib, $0 (default).  Output: ../qc_figures/
#
#   01_genotype_pc_variance_elbow    genotype PCs: % variance per PC (elbow) + cumulative %   (5 chosen, GD 34 marked)
#   02_expression_pc_variance_elbow  expression PCs: same two panels                          (GD 74 marked)
#   03_variance_explained_vs_k       variance explained vs k (5 genotype PCs + first k expression PCs)
#   04_lof_enrichment_vs_k           rare-LoF (HC_or_LC) odds ratio vs k, z <= -3..-6, selected k marked
#   05_robust_outlier_pairs_5panel   pairs with z <= t in at least a given share of the k values (A-E)
#
# Usage:  bash make_qc_figures.sh                  # figures from the existing input tables
#         REBUILD_TABLES=1 bash make_qc_figures.sh # first recompute the derived tables (see below), then figures
# Inputs (override with env vars):
#   GENO_VAR  variance_explained.tsv of the genome-wide genotype PCA (gavish_donoho_genotype.sh on the genome-wide genotype PCA)
#   EXPR_VAR  variance_explained.tsv of the expression PCA (gavish_donoho_topmed_ft.sh on the expression-PCA prep run)
#   SWEEP     rve_robust fine sweep dir (191 k, 0-7,000): variance_by_pc.tsv, lof_pc_enrichment.tsv,
#             lof_pc_selection.json, pair_z_by_pc.tsv.gz (+ derived robust_fraction_enrichment.tsv, robust_pairs_*)
#   GTF       GENCODE v48 GTF (gene symbols for the robust-pair lists)
# REBUILD_TABLES=1 needs GENO_PCA_GS_DIR, EXPR_PREP_GS_DIR (and AOU_BILLING_PROJECT) in workspace.env, and recomputes: genotype + expression variance tables (streams eigenvalues from the bucket, needs gsutil),
#   robust_fraction_enrichment.tsv (robust_fraction.py), robust_pairs_{pairs,q2}.tsv (list_robust_pairs.py),
#   robust_pairs_lists/ (split_robust_lists.py).  The lists contain participant IDs: they stay in the workspace;
#   figure 05 draws gene names only.
set -euo pipefail
D=$(cd "$(dirname "$0")" && pwd)
# Workspace-specific settings (bucket paths, billing project, image) come from workspace.env (not in git;
# template: workspace.env.example in the package root).
ENV_FILE=${WORKSPACE_ENV:-$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)/../workspace.env}
[ -f "$ENV_FILE" ] && . "$ENV_FILE"
OUT=${OUT:-$D/../qc_figures}; mkdir -p "$OUT"
I=$HOME/intermediary_data
GENO_VAR=${GENO_VAR:-$I/genotype_pcs/gavish_donoho/variance_explained.tsv}
EXPR_VAR=${EXPR_VAR:-$I/phase4_topmed_ft/gavish_donoho/variance_explained.tsv}
SWEEP=${SWEEP:-$I/phase4_topmed_ft/rve-robust-v9-topmed-ft-gpc5-fine}
GTF=${GTF:-$HOME/normalization_pipeline/aou_rna/ref/gencode.v48.annotation.gtf.gz}
GENO_GD=${GENO_GD:-34}; GENO_CHOSEN=${GENO_CHOSEN:-5}; EXPR_GD=${EXPR_GD:-74}

if [ "${REBUILD_TABLES:-0}" = 1 ]; then
  bash "$D/gavish_donoho_genotype.sh" "${GENO_PCA_GS_DIR:?set GENO_PCA_GS_DIR in workspace.env}" \
    "$(dirname "$GENO_VAR")"
  OUT="$(dirname "$EXPR_VAR")" bash "$D/gavish_donoho_topmed_ft.sh"
  python3 "$D/robust_fraction.py" --pairs "$SWEEP/pair_z_by_pc.tsv.gz" --enrichment "$SWEEP/lof_pc_enrichment.tsv" \
    --out "$SWEEP/robust_fraction_enrichment.tsv" --k-max 2500 5000
  python3 "$D/list_robust_pairs.py" --pairs "$SWEEP/pair_z_by_pc.tsv.gz" --gtf "$GTF" --out "$SWEEP/robust_pairs"
  python3 "$D/split_robust_lists.py" --prefix "$SWEEP/robust_pairs"
fi

python3 "$D/plot_pc_variance_elbow.py" --tsv "$GENO_VAR" --out "$OUT/01_genotype_pc_variance_elbow" \
  --n-show 50 --chosen "$GENO_CHOSEN" --gd "$GENO_GD"
python3 "$D/plot_pc_variance_elbow.py" --tsv "$EXPR_VAR" --out "$OUT/02_expression_pc_variance_elbow" \
  --n-show 100 --gd "$EXPR_GD" --chosen 0 --xlabel "Expression PC" \
  --suptitle "AoU v9 expression PCA (TOPMed F-T method): 8,979 samples × 8,540 HVG genes, scale=TRUE"
python3 "$D/plot_variance_and_lof_vs_k.py" --panel variance --variance-by-pc "$SWEEP/variance_by_pc.tsv" \
  --pca-variance "$EXPR_VAR" --selection "$SWEEP/lof_pc_selection.json" --gd "$EXPR_GD" --out "$OUT/03_variance_explained_vs_k"
python3 "$D/plot_variance_and_lof_vs_k.py" --panel lof --variance-by-pc "$SWEEP/variance_by_pc.tsv" \
  --pca-variance "$EXPR_VAR" --enrichment "$SWEEP/lof_pc_enrichment.tsv" --selection "$SWEEP/lof_pc_selection.json" \
  --gd "$EXPR_GD" --out "$OUT/04_lof_enrichment_vs_k"
python3 "$D/plot_robust_questions.py" --pairs "$SWEEP/pair_z_by_pc.tsv.gz" --q2 "$SWEEP/robust_pairs_q2.tsv" \
  --fraction "$SWEEP/robust_fraction_enrichment.tsv" --lists-dir "$SWEEP/robust_pairs_lists" --out "$OUT/05_robust_outlier_pairs_5panel"
ls -la "$OUT"
