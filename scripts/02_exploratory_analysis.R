# =============================================================================
# 02_exploratory_analysis.R
# Exploratory data analysis (EDA) before running DESeq2.
# All visualizations use rlog-transformed counts for variance stabilization.
#
# Plots produced:
#   1. Library size bar chart
#   2. Count distribution (density) per sample
#   3. Sample-to-sample distance heatmap
#   4. PCA plot (PC1 vs PC2)
#   5. Mean-SD plot (rlog vs raw counts — showing variance stabilization)
# =============================================================================

suppressPackageStartupMessages({
  library(DESeq2)
  library(pheatmap)
  library(ggplot2)
  library(ggrepel)
  library(RColorBrewer)
  library(dplyr)
  library(tidyr)
  library(vsn)
  library(here)
})

source(here("utils", "plot_themes.R"))

cat("=== Script 02: Exploratory Data Analysis ===\n")

# ─────────────────────────────────────────────
# Load DESeqDataSet from Script 01
# ─────────────────────────────────────────────
dds <- readRDS(here("results", "dds_raw.rds"))

FIG_DIR <- here("figures")
dir.create(FIG_DIR, recursive = TRUE, showWarnings = FALSE)

# ─────────────────────────────────────────────
# 1. rlog transformation (variance-stabilising, accounts for design)
# ─────────────────────────────────────────────
cat("Computing rlog transformation...\n")
rld <- rlog(dds, blind = FALSE)   # blind=FALSE uses the design to stabilize
cat("  rlog complete.\n")

# Helper: extract metadata for plotting
meta <- as.data.frame(colData(dds)) %>%
  tibble::rownames_to_column("sample_id") %>%
  mutate(
    label     = paste0(cell, "\n(", treatment, ")"),
    short_lab = paste0(substr(cell, 1, 6), "_", substr(as.character(treatment), 1, 3))
  )

# ─────────────────────────────────────────────
# 2. Library Size Bar Chart
# ─────────────────────────────────────────────
cat("Plot 1: Library sizes...\n")

lib_df <- data.frame(
  sample    = colnames(dds),
  lib_size  = colSums(counts(dds)),
  treatment = dds$treatment,
  cell      = dds$cell
)

p1 <- ggplot(lib_df,
             aes(x = reorder(sample, -lib_size), y = lib_size / 1e6,
                 fill = treatment)) +
  geom_col(width = 0.7, colour = "white", linewidth = 0.3) +
  geom_hline(yintercept = median(lib_df$lib_size / 1e6),
             linetype = "dashed", colour = "grey40", linewidth = 0.6) +
  annotate("text", x = 1, y = median(lib_df$lib_size / 1e6) + 0.3,
           label = paste0("Median: ", round(median(lib_df$lib_size / 1e6), 1), "M"),
           hjust = 0, size = 3.5, colour = "grey40") +
  scale_fill_manual(values = TREATMENT_COLS) +
  scale_y_continuous(expand = expansion(mult = c(0, 0.1))) +
  labs(title    = "Library Sizes per Sample",
       subtitle = "GSE52778 — Himes et al. 2014 | dashed line = median",
       x = NULL, y = "Total Mapped Reads (millions)",
       fill = "Treatment") +
  theme_rnaseq() +
  theme(axis.text.x = element_text(angle = 45, hjust = 1))

ggsave(file.path(FIG_DIR, "01_library_sizes.png"), p1,
       width = 8, height = 5, dpi = 200)
cat("  Saved: 01_library_sizes.png\n")

# ─────────────────────────────────────────────
# 3. Count Distribution — raw vs rlog
# ─────────────────────────────────────────────
cat("Plot 2: Count distributions...\n")

# Log2 raw counts (pseudocount +1)
raw_long <- as.data.frame(log2(counts(dds) + 1)) %>%
  tibble::rownames_to_column("gene") %>%
  pivot_longer(-gene, names_to = "sample", values_to = "log2_count") %>%
  left_join(select(meta, sample_id, treatment, cell),
            by = c("sample" = "sample_id"))

p2 <- ggplot(raw_long, aes(x = log2_count, colour = treatment, group = sample)) +
  geom_density(linewidth = 0.7, alpha = 0.8) +
  scale_colour_manual(values = TREATMENT_COLS) +
  labs(title    = "Raw Count Distributions (log2 counts + 1)",
       subtitle = "Each line = one sample",
       x = "log2(count + 1)", y = "Density",
       colour = "Treatment") +
  theme_rnaseq()

ggsave(file.path(FIG_DIR, "02_count_distributions.png"), p2,
       width = 8, height = 5, dpi = 200)
cat("  Saved: 02_count_distributions.png\n")

# ─────────────────────────────────────────────
# 4. Mean-SD Plot: rlog vs raw (vsn::meanSdPlot)
# ─────────────────────────────────────────────
cat("Plot 3: Mean-SD (variance stabilization QC)...\n")

png(file.path(FIG_DIR, "03_meansd_raw.png"), width = 600, height = 500, res = 130)
vsn::meanSdPlot(log2(counts(dds) + 1), main = "Raw log2 counts: Mean-SD plot")
dev.off()

png(file.path(FIG_DIR, "03_meansd_rlog.png"), width = 600, height = 500, res = 130)
vsn::meanSdPlot(assay(rld), main = "rlog transformed: Mean-SD plot")
dev.off()
cat("  Saved: 03_meansd_raw.png  &  03_meansd_rlog.png\n")

# ─────────────────────────────────────────────
# 5. Sample-to-Sample Distance Heatmap
# ─────────────────────────────────────────────
cat("Plot 4: Sample distance heatmap...\n")

sampleDists <- dist(t(assay(rld)))
sampleDistMatrix <- as.matrix(sampleDists)

# Clean row/col names: CellLine_Treatment
clean_names <- paste0(colData(rld)$cell, "_",
                      substr(as.character(colData(rld)$treatment), 1, 5))
rownames(sampleDistMatrix) <- clean_names
colnames(sampleDistMatrix) <- clean_names

annot_col <- data.frame(
  Treatment = colData(rld)$treatment,
  CellLine  = colData(rld)$cell,
  row.names = clean_names
)
annot_colors <- list(
  Treatment = TREATMENT_COLS,
  CellLine  = setNames(brewer.pal(4, "Set2"),
                       c("N61311","N052611","N080611","N061011"))
)

colors <- colorRampPalette(rev(brewer.pal(9, "Blues")))(255)

png(file.path(FIG_DIR, "04_sample_distance_heatmap.png"),
    width = 700, height = 650, res = 130)
pheatmap(sampleDistMatrix,
         clustering_distance_rows = sampleDists,
         clustering_distance_cols = sampleDists,
         col              = colors,
         annotation_col   = annot_col,
         annotation_row   = annot_col,
         annotation_colors = annot_colors,
         display_numbers  = TRUE,
         number_format    = "%.0f",
         fontsize         = 10,
         main             = "Sample-to-Sample Euclidean Distances (rlog)")
dev.off()
cat("  Saved: 04_sample_distance_heatmap.png\n")

# ─────────────────────────────────────────────
# 6. PCA Plot
# ─────────────────────────────────────────────
cat("Plot 5: PCA...\n")

# DESeq2's plotPCA returns a ggplot — we can extend it
pca_data <- plotPCA(rld, intgroup = c("treatment", "cell"), returnData = TRUE)
pct_var  <- round(100 * attr(pca_data, "percentVar"), 1)

pca_data <- pca_data %>%
  mutate(
    label = paste0(cell, "\n(", treatment, ")")
  )

p_pca <- ggplot(pca_data,
                aes(x = PC1, y = PC2,
                    colour = treatment,
                    shape  = cell,
                    label  = name)) +
  geom_point(size = 5, alpha = 0.9, stroke = 1.2) +
  geom_text_repel(size = 3.2, show.legend = FALSE,
                  box.padding = 0.4, max.overlaps = 20) +
  scale_colour_manual(values = TREATMENT_COLS) +
  scale_shape_manual(values = c(16, 17, 15, 18)) +
  labs(
    title    = "PCA of rlog-Transformed Counts",
    subtitle = "GSE52778 — Himes et al. 2014",
    x = paste0("PC1: ", pct_var[1], "% variance"),
    y = paste0("PC2: ", pct_var[2], "% variance"),
    colour = "Treatment", shape = "Cell Line"
  ) +
  theme_rnaseq()

ggsave(file.path(FIG_DIR, "05_pca_plot.png"), p_pca,
       width = 7, height = 6, dpi = 200)
cat("  Saved: 05_pca_plot.png\n")

# ─────────────────────────────────────────────
# Save rld for downstream scripts
# ─────────────────────────────────────────────
saveRDS(rld, file = here("results", "rld.rds"))
cat("\nSaved: results/rld.rds\n")

cat("\n=== EDA interpretation ===\n")
cat("  • PCA PC1 should separate by TREATMENT (untreated vs dexamethasone)\n")
cat("  • PCA PC2 typically captures CELL LINE variation\n")
cat("  • Samples cluster tightly by cell line in the distance heatmap\n")
cat("  • rlog dramatically reduces low-count variance (compare meanSD plots)\n")
cat("\n=== Script 02 complete. Next: source('scripts/03_deseq2_analysis.R') ===\n")
