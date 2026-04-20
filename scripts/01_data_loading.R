# =============================================================================
# 01_data_loading.R
# Load the Himes et al. 2014 RNA-seq dataset from the Bioconductor airway
# package and prepare a DESeqDataSet for downstream analysis.
#
# The airway package provides a SummarizedExperiment object with:
#   - assay: 64,102 genes × 8 samples (raw read counts from STAR)
#   - colData: sample metadata (cell line, treatment, etc.)
#   - rowRanges: genomic coordinates of Ensembl genes (GRCh38)
#
# Alternatively, loading from a featureCounts output file is also shown.
# =============================================================================

suppressPackageStartupMessages({
  library(DESeq2)
  library(airway)
  library(SummarizedExperiment)
  library(dplyr)
  library(here)
})

cat("=== Script 01: Data Loading ===\n")

OUT_DIR <- here("results")
dir.create(OUT_DIR, recursive = TRUE, showWarnings = FALSE)

# =============================================================================
# OPTION A: Load from Bioconductor airway package (recommended for this demo)
# =============================================================================
cat("\n--- Loading data from Bioconductor airway package ---\n")

data("airway")
se <- airway   # SummarizedExperiment object

cat("Class         :", class(se), "\n")
cat("Dimensions    :", nrow(se), "genes ×", ncol(se), "samples\n")
cat("Assay names   :", paste(assayNames(se), collapse = ", "), "\n")

# ─────────────────────────────────────────────
# Inspect sample metadata
# ─────────────────────────────────────────────
cat("\n--- Sample metadata (colData) ---\n")
sample_meta <- as.data.frame(colData(se))
print(sample_meta[, c("SampleName", "cell", "dex", "albut", "avgLength")])

# Rename 'dex' to 'treatment' for clarity
colData(se)$treatment <- factor(
  ifelse(colData(se)$dex == "trt", "dexamethasone", "untreated"),
  levels = c("untreated", "dexamethasone")
)

# Set 'untreated' as the reference level
colData(se)$treatment <- relevel(colData(se)$treatment, ref = "untreated")

cat("\nTreatment groups:\n")
print(table(colData(se)$treatment))
cat("Cell lines   :", paste(unique(colData(se)$cell), collapse = ", "), "\n")

# =============================================================================
# OPTION B: Load from featureCounts output (uncomment if using your own data)
# =============================================================================
# count_file <- here("data", "all_samples_counts_clean.txt")
# raw <- read.table(count_file, header = TRUE, skip = 1, sep = "\t",
#                   check.names = FALSE)
# count_mat <- as.matrix(raw[, 7:ncol(raw)])
# rownames(count_mat) <- raw$Geneid
# colnames(count_mat) <- sub("_Aligned.*", "", colnames(count_mat))
#
# col_data <- data.frame(
#   sample    = colnames(count_mat),
#   treatment = factor(c("untreated","dexamethasone")[c(1,2,1,2,1,2,1,2)],
#                      levels = c("untreated","dexamethasone")),
#   cell_line = rep(c("N61311","N052611","N080611","N061011"), each = 2),
#   row.names = colnames(count_mat)
# )
#
# se <- SummarizedExperiment(
#   assays   = list(counts = count_mat),
#   colData  = col_data
# )

# ─────────────────────────────────────────────
# Explore raw count matrix
# ─────────────────────────────────────────────
counts_mat <- assay(se, "counts")

cat("\n--- Raw count matrix summary ---\n")
cat("Total genes     :", nrow(counts_mat), "\n")
cat("Genes with 0 in ALL samples:", sum(rowSums(counts_mat) == 0), "\n")
cat("Genes with >0 in ≥1 sample :", sum(rowSums(counts_mat) > 0), "\n")
cat("\nLibrary sizes (total counts per sample):\n")
print(sort(colSums(counts_mat), decreasing = TRUE))

# ─────────────────────────────────────────────
# Pre-filtering: remove genes with very low counts
# DESeq2 will filter internally, but pre-filtering reduces memory usage
# ─────────────────────────────────────────────
keep_genes <- rowSums(counts(se) >= 10) >= 4  # ≥10 counts in at least 4 samples
se_filtered <- se[keep_genes, ]

cat(sprintf("\n--- Pre-filtering ---\n"))
cat(sprintf("Genes before filter : %d\n", nrow(se)))
cat(sprintf("Genes after filter  : %d (kept %.1f%%)\n",
            nrow(se_filtered),
            100 * nrow(se_filtered) / nrow(se)))

# ─────────────────────────────────────────────
# Construct DESeqDataSet
# Design: ~ cell + treatment
#   - 'cell' accounts for the paired cell-line structure (4 cell lines)
#   - 'treatment' is the factor of interest
# ─────────────────────────────────────────────
cat("\n--- Constructing DESeqDataSet ---\n")
cat("Design formula: ~ cell + treatment\n")

dds <- DESeqDataSet(se_filtered, design = ~ cell + treatment)

cat("DESeqDataSet dimensions:", nrow(dds), "genes ×", ncol(dds), "samples\n")
cat("Design matrix levels:\n")
cat("  treatment:", levels(dds$treatment), "\n")
cat("  cell     :", levels(dds$cell), "\n")

# ─────────────────────────────────────────────
# Save objects for downstream scripts
# ─────────────────────────────────────────────
saveRDS(dds,         file = here("results", "dds_raw.rds"))
saveRDS(se_filtered, file = here("results", "se_filtered.rds"))

# Save sample metadata as CSV
write.csv(as.data.frame(colData(dds)),
          file = here("results", "sample_metadata.csv"),
          row.names = TRUE)

cat("\nSaved:\n")
cat("  results/dds_raw.rds         — DESeqDataSet\n")
cat("  results/se_filtered.rds     — Filtered SummarizedExperiment\n")
cat("  results/sample_metadata.csv — Sample metadata table\n")
cat("\n=== Script 01 complete. Next: source('scripts/02_exploratory_analysis.R') ===\n")
