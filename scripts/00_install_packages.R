# =============================================================================
# 00_install_packages.R
# Install all R and Bioconductor packages required for this analysis.
# Run this script ONCE before starting the analysis.
# =============================================================================

cat("=== Installing required packages ===\n")
cat("R version:", R.version$version.string, "\n\n")

# ─────────────────────────────────────────────
# 1. Install Bioconductor manager
# ─────────────────────────────────────────────
if (!requireNamespace("BiocManager", quietly = TRUE)) {
  install.packages("BiocManager")
}
BiocManager::install(version = "3.17", ask = FALSE)

# ─────────────────────────────────────────────
# 2. Core analysis packages
# ─────────────────────────────────────────────
bioc_pkgs <- c(
  "DESeq2",          # Differential expression analysis
  "airway",          # Himes et al. 2014 example dataset
  "apeglm",          # Log fold change shrinkage (recommended for DESeq2)
  "ashr",            # Alternative LFC shrinkage estimator
  "SummarizedExperiment",
  "GenomicFeatures",
  "AnnotationDbi",
  "org.Hs.eg.db",    # Human gene annotation
  "clusterProfiler", # GO and KEGG pathway analysis
  "enrichplot",      # Visualization for clusterProfiler
  "DOSE",            # Disease Ontology enrichment
  "ReactomePA",      # Reactome pathway analysis
  "EnhancedVolcano", # Publication-ready volcano plots
  "ComplexHeatmap",  # Advanced heatmaps
  "vsn"              # Variance stabilizing normalization QC
)

cran_pkgs <- c(
  "ggplot2",         # Core plotting
  "ggrepel",         # Non-overlapping text labels
  "pheatmap",        # Simple heatmaps
  "RColorBrewer",    # Color palettes
  "viridis",         # Perceptually uniform palettes
  "dplyr",           # Data manipulation
  "tidyr",           # Data tidying
  "tibble",          # Modern data frames
  "readr",           # Fast file reading
  "stringr",         # String manipulation
  "patchwork",       # Combine multiple ggplots
  "scales",          # ggplot2 scale helpers
  "here"             # Robust file paths
)

# Install CRAN packages
cat("Installing CRAN packages...\n")
missing_cran <- cran_pkgs[!sapply(cran_pkgs, requireNamespace, quietly = TRUE)]
if (length(missing_cran) > 0) {
  install.packages(missing_cran, repos = "https://cloud.r-project.org")
  cat("  Installed:", paste(missing_cran, collapse = ", "), "\n")
} else {
  cat("  All CRAN packages already installed.\n")
}

# Install Bioconductor packages
cat("Installing Bioconductor packages...\n")
missing_bioc <- bioc_pkgs[!sapply(bioc_pkgs, requireNamespace, quietly = TRUE)]
if (length(missing_bioc) > 0) {
  BiocManager::install(missing_bioc, ask = FALSE, update = FALSE)
  cat("  Installed:", paste(missing_bioc, collapse = ", "), "\n")
} else {
  cat("  All Bioconductor packages already installed.\n")
}

# ─────────────────────────────────────────────
# 3. Verify all packages load
# ─────────────────────────────────────────────
cat("\nVerifying package loading...\n")
all_pkgs <- c(bioc_pkgs, cran_pkgs)
load_errors <- c()

for (pkg in all_pkgs) {
  if (!requireNamespace(pkg, quietly = TRUE)) {
    load_errors <- c(load_errors, pkg)
  }
}

if (length(load_errors) == 0) {
  cat("✓ All packages installed and loadable.\n")
} else {
  cat("✗ Failed to install:", paste(load_errors, collapse = ", "), "\n")
  cat("  Try: BiocManager::install(c('", paste(load_errors, collapse="','"), "'))\n")
}

# ─────────────────────────────────────────────
# 4. Session info for reproducibility
# ─────────────────────────────────────────────
cat("\nSaving session info...\n")
sink("session_info.txt")
cat("Session Info — Generated:", format(Sys.time()), "\n\n")
sessionInfo()
sink()
cat("Saved: session_info.txt\n")
cat("\n=== Setup complete. Run scripts in order: 01 → 02 → 03 → 04 → 05 ===\n")
