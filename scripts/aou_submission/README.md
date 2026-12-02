# AoU v9 RNA underliers — submission QC figures and gene prevalence

Scripts that regenerate the QC figures and the gene-level prevalence tables for the All of Us v9 RNA-underlier
analysis (TOPMed Freeman–Tukey method). Final configuration: **k = 4,350 expression PCs** (RareVariantEnrichment
95%-plateau rule on rare-LoF enrichment) and **5 genotype PCs** (genome-wide genotype PCA; elbow ≈ 5,
Gavish–Donoho 34); 8,540 HVG genes.

Only scripts are tracked here. Figures and tables are produced inside the All of Us Researcher Workbench and stay
there; no participant-level data or workspace identifiers are in this folder.

| Folder | Produces | Run |
|---|---|---|
| `qc_scripts/` | 01 genotype-PC elbow + cumulative variance · 02 expression-PC elbow + cumulative · 03 variance explained vs k · 04 LoF enrichment vs k · 05 robust outlier pairs (pairs with z ≤ t in ≥ a given share of k, 5 panels); PNG + PDF | `bash qc_scripts/make_qc_figures.sh` (`REBUILD_TABLES=1` first recomputes the input tables: `gavish_donoho_*.sh`, `robust_fraction.py`, `list_robust_pairs.py`, `split_robust_lists.py`) |
| `gene_prevalence/` | per-gene tables for every tested gene: z ≤ −3 only, and z ≤ −3 AND PC-adjusted log2CPM < gene mean − 1 ("haplo"); columns gene_id, gene_nv, symbol, n_underlier_subjects, n_subjects_tested, rna_outlier_prevalence | `bash gene_prevalence/make_gene_prevalence.sh` (wraps `make_gene_prevalence.R`) |

**Workspace settings:** bucket paths, billing project and container image are read from `workspace.env` in this
folder, which is not committed. Copy `workspace.env.example` to `workspace.env` and fill it in. Input-table paths
are documented in the header of each driver and can be overridden with environment variables.

**All of Us dissemination:** prevalence counts of 1–20 (and values that let them be derived) must be suppressed or
binned before any output leaves the Researcher Workbench.
