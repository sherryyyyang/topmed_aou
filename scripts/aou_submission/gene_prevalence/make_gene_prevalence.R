#!/usr/bin/env Rscript
# Gene-level RNA underlier prevalence, AoU v9 (TOPMed F-T method), two definitions, every tested gene (0s included),
# no participant IDs.
#   <prefix>_zonly_prevalence_<tag>.tsv : underlier = z <= cutoff
#   <prefix>_prevalence_<tag>.tsv       : underlier = z <= cutoff AND PC-adjusted log2CPM < gene mean - logcpm_drop ("haplo")
# Columns: gene_id, gene_nv, symbol, n_underlier_subjects, n_subjects_tested, rna_outlier_prevalence (desc, then gene_id).
#
# Inputs = outputs of run_underlier_pipeline_aou.R mode=final (aou_rna/topmed_ft; submission run topmed-ft-final-k4350-gpc5,
#   4,350 expression PCs + 5 genotype PCs):
#   expr_zscore.rds  genes x subjects residual z (limma removeBatchEffect on expression + genotype PCs, per-gene scaled)
#   expr_cpm_adj.rds genes x samples edgeR log2-CPM with the expression PCs regressed out
#   gene_map.tsv     gene_id, gene_nv, symbol (GENCODE v48)
# Subjects tested = columns of expr_zscore.rds (8,977: QC-passing samples with genotype PCs). Gene mean of log2CPM is
# over those subjects (TOPMed call_underliers). No subject filter (the topmed_aou >= 60 genes at |z| > 5 filter
# removes nobody at k = 4,350; max 9).
# Low memory: one matrix in memory at a time, row chunks.
# Usage: Rscript make_gene_prevalence.R expr_zscore.rds expr_cpm_adj.rds gene_map.tsv out_dir [tag=4350pc] [cutoff=-3] [logcpm_drop=1]
a <- commandArgs(TRUE)
tag <- if (length(a) >= 5) a[5] else "4350pc"; cut <- if (length(a) >= 6) as.numeric(a[6]) else -3
drop <- if (length(a) >= 7) as.numeric(a[7]) else 1
z <- readRDS(a[1]); genes <- rownames(z); subj <- colnames(z); n <- length(subj)
zc <- integer(length(genes)); zi <- vector("list", length(genes))
for (s in seq(1, length(genes), by = 500)) {
  i <- s:min(s + 499, length(genes)); m <- z[i, , drop = FALSE] <= cut
  zc[i] <- rowSums(m); zi[i] <- lapply(seq_along(i), function(j) which(m[j, ]))
}
rm(z); invisible(gc())
cpm <- readRDS(a[2]); r <- match(genes, rownames(cpm)); cc <- match(subj, colnames(cpm)); stopifnot(!anyNA(r), !anyNA(cc))
hc <- integer(length(genes))
for (g in seq_along(genes)) {
  v <- cpm[r[g], cc]; hc[g] <- sum(v[zi[[g]]] < mean(v) - drop)
}
gm <- read.delim(a[3], colClasses = "character"); stopifnot(setequal(gm$gene_id, genes))
write_one <- function(cnt, file) {
  d <- data.frame(gene_id = genes, n_underlier_subjects = cnt)
  d <- merge(gm[, c("gene_id", "gene_nv", "symbol")], d, by = "gene_id")
  d$n_subjects_tested <- n; d$rna_outlier_prevalence <- d$n_underlier_subjects / n
  d <- d[order(-d$n_underlier_subjects, d$gene_id), c("gene_id", "gene_nv", "symbol", "n_underlier_subjects", "n_subjects_tested", "rna_outlier_prevalence")]
  write.table(d, file.path(a[4], file), sep = "\t", quote = FALSE, row.names = FALSE)
  cat(sprintf("%s: %d genes, n_subjects_tested %d, genes with >=1 %d, total calls %d\n", file, nrow(d), n, sum(cnt > 0), sum(cnt)))
}
write_one(zc, sprintf("rna_underliers_z_%g_zonly_prevalence_%s.tsv", cut, tag))
write_one(hc, sprintf("rna_underliers_z_%g_prevalence_%s.tsv", cut, tag))
