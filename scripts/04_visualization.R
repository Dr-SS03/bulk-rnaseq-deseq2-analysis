# =============================================================================
# 04_visualization.R
# Publication-quality visualizations for DESeq2 differential expression results.
#
# Plots produced:
#   07  MA plot (shrunk LFCs)
#   08  Volcano plot (EnhancedVolcano)
#   09  Top 50 DEG heatmap (rlog counts, z-scored)
#   10  Individual gene box plots (top 6 genes)
#   11  LFC distribution plot (up vs down)
#   12  Summary bar chart (DE gene counts)
# =============================================================================

suppressPackageStartupMessages({
  library(DESeq2)
  library(EnhancedVolcano)
  library(pheatmap)
  library(ggplot2)
  library(ggrepel)
  library(RColorBrewer)
  library(dplyr)
  library(tidyr)
  library(patchwork)
  library(here)
})

source(here("utils", "plot_themes.R"))

cat("=== Script 04: Visualization ===\n")

# ─────────────────────────────────────────────
# Load results from Script 03
# ─────────────────────────────────────────────
dds        <- readRDS(here("results", "dds_fitted.rds"))
res_shrunk <- readRDS(here("results", "deseq2_results_shrunk.rds"))
results_df <- readRDS(here("results", "deseq2_results_df.rds"))
rld        <- readRDS(here("results", "rld.rds"))

FIG_DIR <- here("figures")
dir.create(FIG_DIR, recursive = TRUE, showWarnings = FALSE)

# ─────────────────────────────────────────────
# 07. MA Plot (shrunk log2 fold changes)
# ─────────────────────────────────────────────
cat("Plot 07: MA plot...\n")

ma_df <- results_df %>%
  filter(!is.na(padj)) %>%
  mutate(
    sig       = padj < 0.05,
    dot_size  = ifelse(sig, 1.2, 0.5),
    dot_alpha = ifelse(sig, 0.8, 0.3),
    colour    = case_when(
      !sig                           ~ "ns",
      log2FC >  1                    ~ "up",
      log2FC < -1                    ~ "down",
      TRUE                           ~ "sig_small_lfc"
    )
  )

# Top 10 genes to label
top_labels <- ma_df %>%
  filter(sig) %>%
  arrange(padj) %>%
  head(10)

p_ma <- ggplot(ma_df, aes(x = log10(baseMean + 1), y = log2FC)) +
  geom_point(data = filter(ma_df, colour == "ns"),
             colour = "grey70", size = 0.4, alpha = 0.3) +
  geom_point(data = filter(ma_df, colour == "sig_small_lfc"),
             colour = "#f4a261", size = 1.0, alpha = 0.7) +
  geom_point(data = filter(ma_df, colour == "up"),
             colour = TREATMENT_COLS["dexamethasone"], size = 1.2, alpha = 0.8) +
  geom_point(data = filter(ma_df, colour == "down"),
             colour = "#2a9d8f", size = 1.2, alpha = 0.8) +
  geom_hline(yintercept = 0, colour = "black", linewidth = 0.5) +
  geom_hline(yintercept = c(-1, 1), colour = "grey40",
             linewidth = 0.4, linetype = "dashed") +
  geom_text_repel(data = top_labels,
                  aes(label = gene_name),
                  size = 3.2, max.overlaps = 15,
                  box.padding = 0.4, colour = "black") +
  scale_x_continuous(labels = function(x) paste0("10^", x)) +
  labs(
    title    = "MA Plot — Dexamethasone vs Untreated (apeglm-shrunk LFC)",
    subtitle = "GSE52778 | Red = up (LFC>1), Teal = down (LFC<-1) | padj < 0.05",
    x        = "Mean Normalised Count (log10 scale)",
    y        = "log2 Fold Change (shrunk)"
  ) +
  theme_rnaseq()

ggsave(file.path(FIG_DIR, "07_MA_plot.png"), p_ma,
       width = 9, height = 6, dpi = 200)
cat("  Saved: 07_MA_plot.png\n")

# ─────────────────────────────────────────────
# 08. Volcano Plot (EnhancedVolcano)
# ─────────────────────────────────────────────
cat("Plot 08: Volcano plot...\n")

# Prepare a named vector of gene symbols for labelling
gene_names <- setNames(results_df$gene_name, results_df$gene_id)
gene_names[is.na(gene_names)] <- names(gene_names[is.na(gene_names)])

res_for_volcano <- as.data.frame(res_shrunk)
res_for_volcano$gene_name <- gene_names[rownames(res_for_volcano)]

p_volcano <- EnhancedVolcano(
  res_for_volcano,
  lab            = res_for_volcano$gene_name,
  x              = "log2FoldChange",
  y              = "padj",
  pCutoff        = 0.05,
  FCcutoff       = 1.0,
  pointSize      = 1.5,
  labSize        = 3.5,
  col            = c("grey70", "#f4a261", "#2a9d8f", TREATMENT_COLS["dexamethasone"]),
  colAlpha       = 0.7,
  legendPosition = "right",
  legendLabSize  = 10,
  title          = "Volcano Plot: Dexamethasone vs Untreated",
  subtitle       = "GSE52778 — Himes et al. 2014 | padj < 0.05 & |LFC| > 1",
  caption        = paste0("Total genes = ", nrow(res_for_volcano),
                          " | LFC shrinkage: apeglm"),
  selectLab      = head(res_for_volcano$gene_name[order(res_for_volcano$padj)], 20),
  drawConnectors = TRUE,
  widthConnectors = 0.4,
  max.overlaps   = 20
)

ggsave(file.path(FIG_DIR, "08_volcano_plot.png"), p_volcano,
       width = 10, height = 8, dpi = 200)
cat("  Saved: 08_volcano_plot.png\n")

# ─────────────────────────────────────────────
# 09. Heatmap of Top 50 DEGs (rlog counts, z-scored by row)
# ─────────────────────────────────────────────
cat("Plot 09: Top DEG heatmap...\n")

top50_ids <- results_df %>%
  filter(padj < 0.05, !is.na(padj)) %>%
  arrange(padj) %>%
  head(50) %>%
  pull(gene_id)

# Extract rlog values for top50 genes
heatmap_mat <- assay(rld)[top50_ids, ]

# Replace Ensembl IDs with gene symbols for readability
gene_sym <- results_df$gene_name[match(rownames(heatmap_mat), results_df$gene_id)]
gene_sym[is.na(gene_sym)] <- rownames(heatmap_mat)[is.na(gene_sym)]
rownames(heatmap_mat) <- gene_sym

# Z-score each gene across samples (row-wise)
heatmap_scaled <- t(scale(t(heatmap_mat)))

# Column annotations
col_annot <- data.frame(
  Treatment = colData(rld)$treatment,
  CellLine  = colData(rld)$cell,
  row.names = colnames(heatmap_scaled)
)
annot_colors <- list(
  Treatment = TREATMENT_COLS,
  CellLine  = setNames(brewer.pal(4, "Set2"),
                       c("N61311","N052611","N080611","N061011"))
)

png(file.path(FIG_DIR, "09_top50_DEG_heatmap.png"),
    width = 800, height = 1100, res = 130)
pheatmap(
  heatmap_scaled,
  annotation_col   = col_annot,
  annotation_colors = annot_colors,
  color            = colorRampPalette(c("#2166AC","white","#B2182B"))(100),
  breaks           = seq(-3, 3, length.out = 101),
  cluster_rows     = TRUE,
  cluster_cols     = TRUE,
  show_rownames    = TRUE,
  show_colnames    = TRUE,
  fontsize_row     = 8,
  fontsize_col     = 9,
  border_color     = NA,
  main             = "Top 50 DEGs — Z-scored rlog counts\n(dexamethasone vs untreated, padj < 0.05)"
)
dev.off()
cat("  Saved: 09_top50_DEG_heatmap.png\n")

# ─────────────────────────────────────────────
# 10. Individual Gene Expression Plots (Top 6 hits)
# ─────────────────────────────────────────────
cat("Plot 10: Individual gene expression plots...\n")

top6_ids <- results_df %>%
  filter(padj < 0.05) %>%
  arrange(padj) %>%
  head(6) %>%
  pull(gene_id)

top6_sym <- results_df$gene_name[match(top6_ids, results_df$gene_id)]
top6_sym[is.na(top6_sym)] <- top6_ids[is.na(top6_sym)]

gene_plots <- lapply(seq_along(top6_ids), function(i) {
  gid  <- top6_ids[i]
  gsym <- top6_sym[i]
  lfc  <- round(results_df$log2FC[results_df$gene_id == gid], 2)
  padj <- signif(results_df$padj[results_df$gene_id == gid], 3)

  # Normalised counts for this gene
  plot_df <- plotCounts(dds, gene = gid,
                        intgroup = c("treatment", "cell"),
                        returnData = TRUE)

  ggplot(plot_df, aes(x = treatment, y = count, colour = cell)) +
    geom_jitter(width = 0.15, size = 3, alpha = 0.9) +
    stat_summary(fun = mean, geom = "crossbar",
                 width = 0.4, fatten = 2, colour = "black") +
    scale_colour_brewer(palette = "Set2") +
    scale_y_continuous(trans = "log1p",
                       labels = scales::comma_format()) +
    scale_x_discrete(labels = c("untreated" = "Untrt",
                                "dexamethasone" = "Dex")) +
    labs(
      title    = gsym,
      subtitle = paste0("LFC = ", lfc, " | padj = ", padj),
      x = NULL, y = "Normalised Count (log scale)",
      colour = "Cell Line"
    ) +
    theme_rnaseq(base_size = 10) +
    theme(legend.position = "none",
          plot.title      = element_text(face = "bold", size = 11))
})

combined_gene_plots <- patchwork::wrap_plots(gene_plots, ncol = 3) +
  patchwork::plot_annotation(
    title    = "Top 6 Differentially Expressed Genes (by padj)",
    subtitle = "GSE52778 — Himes et al. 2014 | Dexamethasone vs Untreated",
    theme    = theme(plot.title    = element_text(size = 14, face = "bold"),
                     plot.subtitle = element_text(size = 11, colour = "grey40"))
  )

ggsave(file.path(FIG_DIR, "10_top6_gene_expression.png"),
       combined_gene_plots, width = 12, height = 8, dpi = 200)
cat("  Saved: 10_top6_gene_expression.png\n")

# ─────────────────────────────────────────────
# 11. LFC Distribution (up vs down)
# ─────────────────────────────────────────────
cat("Plot 11: LFC distribution...\n")

sig_df <- results_df %>%
  filter(padj < 0.05, !is.na(log2FC))

p_lfc <- ggplot(sig_df, aes(x = log2FC, fill = direction)) +
  geom_histogram(bins = 60, colour = "white", linewidth = 0.2) +
  geom_vline(xintercept = c(-1, 0, 1), linetype = c("dashed","solid","dashed"),
             colour = c("grey40","black","grey40"), linewidth = 0.5) +
  scale_fill_manual(values = c(
    "up"                 = TREATMENT_COLS["dexamethasone"],
    "down"               = "#2a9d8f",
    "significant_small_lfc" = "#f4a261"
  )) +
  labs(
    title    = "Distribution of Shrunk Log2 Fold Changes",
    subtitle = paste0("Significant genes only (padj < 0.05, n = ", nrow(sig_df), ")"),
    x        = "log2 Fold Change (apeglm-shrunk)",
    y        = "Number of Genes",
    fill     = "Direction"
  ) +
  theme_rnaseq()

ggsave(file.path(FIG_DIR, "11_lfc_distribution.png"), p_lfc,
       width = 8, height = 5, dpi = 200)
cat("  Saved: 11_lfc_distribution.png\n")

# ─────────────────────────────────────────────
# 12. Summary bar chart
# ─────────────────────────────────────────────
cat("Plot 12: DE summary bar chart...\n")

summary_counts <- results_df %>%
  filter(!is.na(padj)) %>%
  summarise(
    `Not Significant` = sum(padj >= 0.05),
    `Upregulated\n(padj<0.05, LFC>1)`   = sum(direction == "up"),
    `Downregulated\n(padj<0.05, LFC<-1)` = sum(direction == "down"),
    `Sig. small LFC\n(padj<0.05, |LFC|≤1)` = sum(direction == "significant_small_lfc")
  ) %>%
  pivot_longer(everything(), names_to = "category", values_to = "count")

p_sum <- ggplot(summary_counts,
                aes(x = reorder(category, -count), y = count,
                    fill = category)) +
  geom_col(width = 0.6, colour = "white") +
  geom_text(aes(label = scales::comma(count)),
            vjust = -0.4, size = 4, fontface = "bold") +
  scale_fill_manual(values = c(
    "Not Significant"                      = "grey70",
    "Upregulated\n(padj<0.05, LFC>1)"     = TREATMENT_COLS["dexamethasone"],
    "Downregulated\n(padj<0.05, LFC<-1)"  = "#2a9d8f",
    "Sig. small LFC\n(padj<0.05, |LFC|≤1)" = "#f4a261"
  )) +
  scale_y_continuous(expand = expansion(mult = c(0, 0.12)),
                     labels = scales::comma) +
  labs(
    title    = "DE Analysis Summary: Dexamethasone vs Untreated",
    subtitle = "GSE52778 — Himes et al. 2014 | padj < 0.05 threshold",
    x = NULL, y = "Number of Genes"
  ) +
  theme_rnaseq() +
  theme(legend.position = "none",
        axis.text.x = element_text(size = 10))

ggsave(file.path(FIG_DIR, "12_DE_summary.png"), p_sum,
       width = 9, height = 5, dpi = 200)
cat("  Saved: 12_DE_summary.png\n")

cat("\n=== Script 04 complete. Next: source('scripts/05_pathway_enrichment.R') ===\n")
cat("All figures saved to:", FIG_DIR, "\n")
