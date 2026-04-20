# =============================================================================
# 03_deseq2_analysis.R
# Full DESeq2 differential expression analysis.
#
# Design  : ~ cell + treatment   (paired design; cell line as covariate)
# Contrast: dexamethasone vs untreated
# LFC shrinkage: apeglm (recommended for DESeq2 ≥ 1.28)
#
# Outputs:
#   results/deseq2_all_genes.csv        — Full results table (all genes)
#   results/deseq2_sig_padj05.csv       — Significant genes (padj < 0.05)
#   results/deseq2_sig_padj05_lfc1.csv  — Significant + |LFC| > 1
#   results/dds_fitted.rds              — Fitted DESeqDataSet
#   results/deseq2_results_shrunk.rds   — Shrunk results object
# =============================================================================

suppressPackageStartupMessages({
  library(DESeq2)
  library(apeglm)
  library(dplyr)
  library(tibble)
  library(here)
})

cat("=== Script 03: DESeq2 Differential Expression Analysis ===\n")

# ─────────────────────────────────────────────
# Load data
# ─────────────────────────────────────────────
dds <- readRDS(here("results", "dds_raw.rds"))

cat("DESeqDataSet loaded:", nrow(dds), "genes ×", ncol(dds), "samples\n")
cat("Design formula:", deparse(design(dds)), "\n")
cat("Contrast      : dexamethasone vs untreated\n\n")

# ─────────────────────────────────────────────
# 1. Run DESeq2
#    Steps performed internally by DESeq():
#    (a) Estimate size factors (normalisation)
#    (b) Estimate gene-wise dispersions
#    (c) Fit a dispersion trend (parametric by default)
#    (d) Shrink gene-wise dispersions toward the trend (MAP)
#    (e) Fit negative binomial GLM
#    (f) Wald test for each coefficient
# ─────────────────────────────────────────────
cat("Running DESeq2 (this may take a minute)...\n")
dds <- DESeq(dds, parallel = FALSE)
cat("DESeq2 fitting complete.\n\n")

# ─────────────────────────────────────────────
# 2. Check size factors (sequencing depth normalisation)
# ─────────────────────────────────────────────
cat("--- Size Factors (sequencing depth normalisation) ---\n")
sf <- sizeFactors(dds)
print(round(sf, 3))
cat("Range:", round(min(sf), 3), "–", round(max(sf), 3), "\n")
cat("(Values close to 1.0 indicate similar library depths.)\n\n")

# ─────────────────────────────────────────────
# 3. Check dispersion estimates
# ─────────────────────────────────────────────
cat("Dispersion plot saved to: figures/06_dispersion_plot.png\n")
png(here("figures", "06_dispersion_plot.png"), width = 700, height = 600, res = 130)
plotDispEsts(dds,
             main = "Gene-wise Dispersion Estimates\nGSE52778 — DESeq2")
dev.off()

# ─────────────────────────────────────────────
# 4. Extract raw Wald test results
#    contrast: dexamethasone vs untreated (reference level)
# ─────────────────────────────────────────────
cat("--- Extracting Wald test results ---\n")
res_raw <- results(dds,
                   contrast  = c("treatment", "dexamethasone", "untreated"),
                   alpha     = 0.05,    # FDR threshold for summary()
                   lfcThreshold = 0,    # null hypothesis: LFC = 0
                   pAdjustMethod = "BH")

cat("\nDESeq2 results summary (raw Wald test):\n")
summary(res_raw)

# ─────────────────────────────────────────────
# 5. LFC shrinkage with apeglm
#    Shrinkage improves ranking and visualization by:
#    - Pulling noisy (low-count) LFCs toward 0
#    - Preserving large, high-confidence LFCs
#    - Using the apeglm hierarchical model (Zhu et al. 2018)
# ─────────────────────────────────────────────
cat("\n--- Applying apeglm LFC shrinkage ---\n")

# resultsNames() gives the coefficient name needed for apeglm
coef_name <- "treatment_dexamethasone_vs_untreated"
cat("Shrinking coefficient:", coef_name, "\n")

res_shrunk <- lfcShrink(dds,
                         coef = coef_name,
                         type = "apeglm",
                         res  = res_raw)

cat("\nDESeq2 results summary (apeglm-shrunk LFC):\n")
summary(res_shrunk)

# ─────────────────────────────────────────────
# 6. Build annotated results table
# ─────────────────────────────────────────────
cat("\n--- Building annotated results table ---\n")

results_df <- as.data.frame(res_shrunk) %>%
  rownames_to_column("gene_id") %>%
  # Add gene symbols from rowData if available
  mutate(
    gene_name   = rowData(dds)[gene_id, "gene_name"],
    gene_type   = rowData(dds)[gene_id, "gene_type"],
    baseMean    = round(baseMean, 2),
    log2FC      = round(log2FoldChange, 3),
    lfcSE       = round(lfcSE, 3),
    stat        = NULL,                  # not meaningful after apeglm
    pvalue      = signif(pvalue, 4),
    padj        = signif(padj, 4)
  ) %>%
  # Classify direction of change
  mutate(
    direction = case_when(
      is.na(padj)        ~ "excluded",
      padj >= 0.05       ~ "not_significant",
      log2FC >  1        ~ "up",
      log2FC < -1        ~ "down",
      TRUE               ~ "significant_small_lfc"
    )
  ) %>%
  arrange(padj, desc(abs(log2FC)))

cat("Total genes in results :", nrow(results_df), "\n")
cat("NA padj (low-count)    :", sum(is.na(results_df$padj)), "\n")
cat("Not significant (padj≥0.05):", sum(results_df$direction == "not_significant",
                                        na.rm = TRUE), "\n")
cat("Upregulated (padj<0.05, LFC>1) :", sum(results_df$direction == "up"), "\n")
cat("Downregulated (padj<0.05, LFC<-1):", sum(results_df$direction == "down"), "\n")

# Print top 20 genes
cat("\n--- Top 20 differentially expressed genes (by padj) ---\n")
top20 <- results_df %>%
  filter(!is.na(padj)) %>%
  head(20) %>%
  select(gene_id, gene_name, baseMean, log2FC, pvalue, padj, direction)
print(top20)

# ─────────────────────────────────────────────
# 7. Save results tables
# ─────────────────────────────────────────────
RES_DIR <- here("results")

# Full results (all genes)
write.csv(results_df,
          file = file.path(RES_DIR, "deseq2_all_genes.csv"),
          row.names = FALSE)

# Significant genes: padj < 0.05
sig_05 <- results_df %>% filter(padj < 0.05)
write.csv(sig_05,
          file = file.path(RES_DIR, "deseq2_sig_padj05.csv"),
          row.names = FALSE)
cat(sprintf("\nSignificant genes (padj < 0.05): %d\n", nrow(sig_05)))

# High-confidence DE: padj < 0.05 AND |LFC| > 1
sig_strict <- results_df %>%
  filter(padj < 0.05, abs(log2FC) > 1)
write.csv(sig_strict,
          file = file.path(RES_DIR, "deseq2_sig_padj05_lfc1.csv"),
          row.names = FALSE)
cat(sprintf("Strict DE genes (padj<0.05 & |LFC|>1): %d\n", nrow(sig_strict)))

# Save R objects for downstream plotting scripts
saveRDS(dds,       file = file.path(RES_DIR, "dds_fitted.rds"))
saveRDS(res_shrunk, file = file.path(RES_DIR, "deseq2_results_shrunk.rds"))
saveRDS(results_df, file = file.path(RES_DIR, "deseq2_results_df.rds"))

cat("\nSaved:\n")
cat("  results/deseq2_all_genes.csv\n")
cat("  results/deseq2_sig_padj05.csv\n")
cat("  results/deseq2_sig_padj05_lfc1.csv\n")
cat("  results/dds_fitted.rds\n")
cat("  results/deseq2_results_shrunk.rds\n")
cat("  results/deseq2_results_df.rds\n")

cat("\n=== Script 03 complete. Next: source('scripts/04_visualization.R') ===\n")
