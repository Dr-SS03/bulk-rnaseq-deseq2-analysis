# =============================================================================
# 05_pathway_enrichment.R
# Functional enrichment analysis of differentially expressed genes.
#
# Methods:
#   (A) GO Over-Representation Analysis (ORA) — Fisher's exact test
#       Ontologies: Biological Process (BP), Molecular Function (MF),
#                   Cellular Component (CC)
#   (B) KEGG Pathway Over-Representation Analysis
#   (C) Gene Set Enrichment Analysis (GSEA) — uses full ranked gene list
#       (no arbitrary significance cutoff; captures directional biology)
#
# Gene ID conversion: Ensembl → Entrez (required for clusterProfiler)
#
# Plots produced:
#   13  GO BP dot plot (top 20 terms)
#   14  GO BP enrichment map (network)
#   15  KEGG dot plot
#   16  GSEA enrichment plot (top pathways)
#   17  GO upregulated vs downregulated comparison
# =============================================================================

suppressPackageStartupMessages({
  library(DESeq2)
  library(clusterProfiler)
  library(enrichplot)
  library(org.Hs.eg.db)
  library(dplyr)
  library(ggplot2)
  library(here)
})

source(here("utils", "plot_themes.R"))

cat("=== Script 05: Pathway Enrichment Analysis ===\n")

# ─────────────────────────────────────────────
# Load results
# ─────────────────────────────────────────────
results_df <- readRDS(here("results", "deseq2_results_df.rds"))
FIG_DIR    <- here("figures")
RES_DIR    <- here("results")

# ─────────────────────────────────────────────
# 1. Gene ID Conversion: Ensembl → Entrez
# ─────────────────────────────────────────────
cat("Converting Ensembl IDs to Entrez IDs...\n")

# Strip version suffix from Ensembl IDs (e.g., ENSG00000000003.14 → ENSG00000000003)
results_df <- results_df %>%
  mutate(ensembl_base = sub("\\..*", "", gene_id))

id_map <- bitr(results_df$ensembl_base,
               fromType = "ENSEMBL",
               toType   = c("ENTREZID", "SYMBOL"),
               OrgDb    = org.Hs.eg.db)

cat(sprintf("  Input genes    : %d\n", nrow(results_df)))
cat(sprintf("  Mapped to Entrez: %d (%.1f%%)\n",
            nrow(id_map), 100 * nrow(id_map) / nrow(results_df)))

# Join Entrez IDs back to results
results_annot <- results_df %>%
  left_join(id_map, by = c("ensembl_base" = "ENSEMBL")) %>%
  filter(!is.na(ENTREZID), !duplicated(ENTREZID))

cat(sprintf("  Unique Entrez IDs: %d\n\n", nrow(results_annot)))

# ─────────────────────────────────────────────
# 2. Define gene lists for ORA
# ─────────────────────────────────────────────

# Upregulated genes (padj < 0.05, LFC > 1)
up_genes <- results_annot %>%
  filter(padj < 0.05, log2FC > 1) %>%
  pull(ENTREZID)

# Downregulated genes (padj < 0.05, LFC < -1)
down_genes <- results_annot %>%
  filter(padj < 0.05, log2FC < -1) %>%
  pull(ENTREZID)

# All significant genes
sig_genes <- results_annot %>%
  filter(padj < 0.05) %>%
  pull(ENTREZID)

# Universe: all tested genes
universe <- results_annot$ENTREZID

cat(sprintf("Gene lists:\n  Upregulated  : %d\n  Downregulated: %d\n  Total sig    : %d\n  Universe     : %d\n\n",
            length(up_genes), length(down_genes), length(sig_genes), length(universe)))

# ─────────────────────────────────────────────
# A. GO Over-Representation Analysis (ORA)
# ─────────────────────────────────────────────
cat("--- (A) GO Over-Representation Analysis ---\n")

# Biological Process
go_bp <- enrichGO(
  gene          = sig_genes,
  universe      = universe,
  OrgDb         = org.Hs.eg.db,
  ont           = "BP",
  pAdjustMethod = "BH",
  pvalueCutoff  = 0.05,
  qvalueCutoff  = 0.2,
  readable      = TRUE    # convert Entrez → gene symbols in output
)

cat(sprintf("  GO BP: %d significant terms (padj < 0.05)\n", nrow(go_bp)))

# Simplify to reduce redundancy
go_bp_simp <- simplify(go_bp, cutoff = 0.7, by = "p.adjust", select_fun = min)
cat(sprintf("  GO BP (simplified): %d terms\n", nrow(go_bp_simp)))

# Molecular Function
go_mf <- enrichGO(
  gene = sig_genes, universe = universe, OrgDb = org.Hs.eg.db,
  ont = "MF", pAdjustMethod = "BH", pvalueCutoff = 0.05,
  qvalueCutoff = 0.2, readable = TRUE
)
cat(sprintf("  GO MF: %d significant terms\n", nrow(go_mf)))

# ── Plot 13: GO BP Dot Plot ──
p_go_bp <- dotplot(go_bp_simp, showCategory = 20, font.size = 10,
                   title = "GO Biological Process\n(Significant DEGs, padj < 0.05)") +
  scale_colour_gradient(low = "#e05c3a", high = "#2166AC") +
  theme_rnaseq(base_size = 10)

ggsave(file.path(FIG_DIR, "13_GO_BP_dotplot.png"), p_go_bp,
       width = 10, height = 9, dpi = 200)
cat("  Saved: 13_GO_BP_dotplot.png\n")

# ── Plot 14: Enrichment Map (network of GO terms) ──
if (nrow(go_bp_simp) >= 5) {
  go_bp_pairwise <- pairwise_termsim(go_bp_simp)
  p_emap <- emapplot(go_bp_pairwise, showCategory = 30, cex_label_category = 0.8) +
    labs(title = "GO BP Enrichment Map — Term Similarity Network")

  ggsave(file.path(FIG_DIR, "14_GO_BP_enrichment_map.png"), p_emap,
         width = 12, height = 10, dpi = 200)
  cat("  Saved: 14_GO_BP_enrichment_map.png\n")
}

# ── Plot 17: Up vs Down GO comparison ──
cat("  Comparing GO enrichment: up vs downregulated genes...\n")
go_compare <- compareCluster(
  list(Upregulated = up_genes, Downregulated = down_genes),
  fun           = "enrichGO",
  OrgDb         = org.Hs.eg.db,
  ont           = "BP",
  pAdjustMethod = "BH",
  pvalueCutoff  = 0.05,
  readable      = TRUE
)

if (!is.null(go_compare) && nrow(as.data.frame(go_compare)) > 0) {
  p_compare <- dotplot(go_compare, showCategory = 15, font.size = 9) +
    scale_colour_gradient(low = "#e05c3a", high = "#2166AC") +
    labs(title = "GO BP: Upregulated vs Downregulated Genes",
         subtitle = "GSE52778 | Dexamethasone vs Untreated") +
    theme_rnaseq(base_size = 10) +
    theme(axis.text.x = element_text(angle = 0))

  ggsave(file.path(FIG_DIR, "17_GO_up_vs_down_comparison.png"), p_compare,
         width = 12, height = 10, dpi = 200)
  cat("  Saved: 17_GO_up_vs_down_comparison.png\n")
}

# ─────────────────────────────────────────────
# B. KEGG Pathway ORA
# ─────────────────────────────────────────────
cat("\n--- (B) KEGG Pathway Analysis ---\n")

kegg_res <- enrichKEGG(
  gene          = sig_genes,
  organism      = "hsa",          # Homo sapiens
  universe      = universe,
  pAdjustMethod = "BH",
  pvalueCutoff  = 0.05,
  qvalueCutoff  = 0.2
)

if (!is.null(kegg_res) && nrow(kegg_res) > 0) {
  # Convert Entrez IDs back to symbols for readability
  kegg_readable <- setReadable(kegg_res, OrgDb = org.Hs.eg.db, keyType = "ENTREZID")
  cat(sprintf("  KEGG: %d significant pathways (padj < 0.05)\n", nrow(kegg_readable)))

  p_kegg <- dotplot(kegg_readable, showCategory = 20, font.size = 10,
                    title = "KEGG Pathway Enrichment\n(Significant DEGs, padj < 0.05)") +
    scale_colour_gradient(low = "#e05c3a", high = "#2166AC") +
    theme_rnaseq(base_size = 10)

  ggsave(file.path(FIG_DIR, "15_KEGG_dotplot.png"), p_kegg,
         width = 10, height = 8, dpi = 200)
  cat("  Saved: 15_KEGG_dotplot.png\n")

  write.csv(as.data.frame(kegg_readable),
            file = file.path(RES_DIR, "kegg_enrichment.csv"),
            row.names = FALSE)
} else {
  cat("  No significant KEGG pathways found.\n")
}

# ─────────────────────────────────────────────
# C. Gene Set Enrichment Analysis (GSEA)
# ─────────────────────────────────────────────
cat("\n--- (C) Gene Set Enrichment Analysis (GSEA) ---\n")

# GSEA requires a *ranked* gene list — use stat = sign(LFC) * -log10(pvalue)
# This ranks by both significance AND direction of change
ranked_genes <- results_annot %>%
  filter(!is.na(padj), !is.na(log2FC)) %>%
  mutate(rank_stat = sign(log2FC) * (-log10(pvalue + 1e-300))) %>%
  arrange(desc(rank_stat)) %>%
  distinct(ENTREZID, .keep_all = TRUE)

gene_rank <- setNames(ranked_genes$rank_stat, ranked_genes$ENTREZID)
cat(sprintf("  Ranked gene list: %d genes\n", length(gene_rank)))

# GSEA on GO Biological Process
gsea_go <- gseGO(
  geneList      = gene_rank,
  OrgDb         = org.Hs.eg.db,
  ont           = "BP",
  minGSSize     = 15,
  maxGSSize     = 500,
  pvalueCutoff  = 0.05,
  pAdjustMethod = "BH",
  verbose       = FALSE,
  seed          = 42
)

if (!is.null(gsea_go) && nrow(gsea_go) > 0) {
  gsea_readable <- setReadable(gsea_go, OrgDb = org.Hs.eg.db, keyType = "ENTREZID")
  cat(sprintf("  GSEA GO BP: %d significant gene sets\n", nrow(gsea_readable)))

  # GSEA enrichment plot — top activated and suppressed pathways
  top_ids <- c(
    head(gsea_readable@result$ID[gsea_readable@result$NES > 0], 3),
    head(gsea_readable@result$ID[gsea_readable@result$NES < 0], 3)
  )

  if (length(top_ids) > 0) {
    p_gsea <- gseaplot2(gsea_readable,
                        geneSetID = top_ids[1:min(3, length(top_ids))],
                        title     = "GSEA: Top Activated GO BP Pathways",
                        color     = c("#e05c3a","#2a9d8f","#4e9af1"),
                        base_size = 11)

    ggsave(file.path(FIG_DIR, "16_GSEA_enrichment_plot.png"), p_gsea,
           width = 10, height = 8, dpi = 200)
    cat("  Saved: 16_GSEA_enrichment_plot.png\n")
  }

  write.csv(as.data.frame(gsea_readable),
            file = file.path(RES_DIR, "gsea_go_bp.csv"),
            row.names = FALSE)
} else {
  cat("  No significant GSEA GO BP gene sets found at padj < 0.05.\n")
}

# ─────────────────────────────────────────────
# Save GO results
# ─────────────────────────────────────────────
write.csv(as.data.frame(go_bp_simp),
          file = file.path(RES_DIR, "go_bp_enrichment.csv"),
          row.names = FALSE)
write.csv(as.data.frame(go_mf),
          file = file.path(RES_DIR, "go_mf_enrichment.csv"),
          row.names = FALSE)

cat("\nSaved enrichment tables to results/\n")
cat("\n=== Script 05 complete ===\n")
cat("=== FULL ANALYSIS PIPELINE COMPLETE ===\n")
cat("\nKey output files:\n")
cat("  results/deseq2_all_genes.csv       — Full DE results\n")
cat("  results/deseq2_sig_padj05.csv      — Significant DEGs\n")
cat("  results/go_bp_enrichment.csv       — GO BP enrichment\n")
cat("  results/kegg_enrichment.csv        — KEGG pathway results\n")
cat("  results/gsea_go_bp.csv             — GSEA results\n")
cat("  figures/                           — All publication-quality plots\n")
