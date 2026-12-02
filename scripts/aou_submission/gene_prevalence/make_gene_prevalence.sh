#!/usr/bin/env bash
# Fetch the final-run matrices (in-region bucket copy; AOU_BUCKET, PIPELINE_IMAGE from workspace.env, ~1.2 GB, deleted after) and build both gene-prevalence tables
# with make_gene_prevalence.R in the pipeline image.  Output: ../ (submission_package/gene_prevalence/).
#   bash make_gene_prevalence.sh                 # defaults: run topmed-ft-final-k4350-gpc5, tag 4350pc, z <= -3
#   JOB=<topmed_ft final job> TAG=<tag> bash make_gene_prevalence.sh
set -euo pipefail
D=$(cd "$(dirname "$0")" && pwd)
# Workspace-specific settings (bucket paths, billing project, image) come from workspace.env (not in git;
# template: workspace.env.example in the package root).
ENV_FILE=${WORKSPACE_ENV:-$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)/../workspace.env}
[ -f "$ENV_FILE" ] && . "$ENV_FILE"
OUT=${OUT:-$D/..}
JOB=${JOB:-topmed-ft-final-k4350-gpc5}; TAG=${TAG:-4350pc}; CUT=${CUT:--3}; DROP=${DROP:-1}
B=${AOU_BUCKET:?set AOU_BUCKET in workspace.env (gs:// bucket holding runs/topmed_ft/)}
GENE_MAP=${GENE_MAP:-$HOME/intermediary_data/rna_underliers_z_-3_matrix_4350pc.gene_map.tsv}
IMG=${PIPELINE_IMAGE:?set PIPELINE_IMAGE in workspace.env (underlierprevelance image)}
W=$(mktemp -d); trap 'rm -rf "$W"' EXIT
for f in expr_zscore.rds expr_cpm_adj.rds; do gsutil -q cp "$(gsutil ls "$B/runs/topmed_ft/$JOB/**/glob-*/$f" | head -1)" "$W/"; done
cp "$GENE_MAP" "$W/gene_map.tsv"; mkdir -p "$W/out"
docker run --rm -u "$(id -u):$(id -g)" -v "$D:/code:ro" -v "$W:/d" "$IMG" \
  Rscript /code/make_gene_prevalence.R /d/expr_zscore.rds /d/expr_cpm_adj.rds /d/gene_map.tsv /d/out "$TAG" "$CUT" "$DROP"
cp "$W"/out/*.tsv "$OUT/"
