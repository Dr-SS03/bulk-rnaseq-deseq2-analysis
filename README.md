# 📊 Bulk RNA-seq Differential Expression Analysis with DESeq2

![R](https://img.shields.io/badge/R-4.3.1-blue?logo=r)
![DESeq2](https://img.shields.io/badge/DESeq2-1.40.0-orange)
![Bioconductor](https://img.shields.io/badge/Bioconductor-3.17-green)
![License](https://img.shields.io/badge/License-MIT-yellow)

End-to-end differential gene expression analysis of the **Himes et al. 2014** human airway smooth muscle (HASM) dataset using DESeq2 in R. Covers data loading from GEO, exploratory QC, negative binomial modelling, comprehensive visualizations, and pathway enrichment analysis.

> **Upstream pipeline** that generates the count matrix from raw FASTQ files: [`ngs-rnaseq-pipeline`](https://github.com/Dr-SS03/ngs-rnaseq-pipeline)

---

## 📋 Dataset

| Field | Value |
|---|---|
| **GEO Accession** | [GSE52778](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE52778) |
| **Publication** | [Himes et al. 2014, PLoS One](https://doi.org/10.1371/journal.pone.0099625) |
| **Organism** | *Homo sapiens* |
| **Tissue** | Human Airway Smooth Muscle (HASM) cells |
| **Design** | 4 cell lines × 2 conditions (untreated vs dexamethasone) |
| **Samples** | 8 paired-end RNA-seq libraries |
| **Comparison** | Dexamethasone vs Untreated |
| **Data source** | Bioconductor `airway` package (directly loadable in R) |

---

## 🔄 Analysis Workflow

```
Data Loading
  └── Bioconductor airway package (SummarizedExperiment)
      │
      ▼
Exploratory Analysis (Script 02)
  ├── Library size QC
  ├── Count distributions
  ├── Sample-to-sample correlation heatmap
  └── PCA plot (rlog-transformed)
      │
      ▼
DESeq2 Differential Expression (Script 03)
  ├── DESeqDataSet construction
  ├── Dispersion estimation
  ├── Negative binomial GLM fitting
  ├── Wald test: dexamethasone vs untreated
  └── Results table (LFC shrinkage with apeglm)
      │
      ▼
Visualization (Script 04)
  ├── MA plot (shrunk log fold changes)
  ├── Volcano plot (EnhancedVolcano)
  ├── Top DEG heatmap (pheatmap)
  ├── Individual gene expression plots
  └── LFC distribution plot
      │
      ▼
Pathway Enrichment Analysis (Script 05)
  ├── GO over-representation (clusterProfiler)
  ├── KEGG pathway analysis
  ├── Gene Set Enrichment Analysis (GSEA)
  └── Dot plots + enrichment maps
```

---

## 📁 Repository Structure

```
bulk-rnaseq-deseq2-analysis/
├── README.md
├── .gitignore
├── scripts/
│   ├── 00_install_packages.R       # Install all required Bioconductor packages
│   ├── 01_data_loading.R           # Load data from airway package / GEO
│   ├── 02_exploratory_analysis.R   # PCA, correlation, QC plots
│   ├── 03_deseq2_analysis.R        # Full DESeq2 pipeline
│   ├── 04_visualization.R          # Volcano, MA, heatmap, gene plots
│   └── 05_pathway_enrichment.R     # GO, KEGG, GSEA
├── utils/
│   └── plot_themes.R               # Custom ggplot2 themes
├── data/
│   └── README.md                   # How to obtain data
└── results/
    └── README.md                   # Description of output files
```

---

## 🚀 Quick Start

### 1. Clone the repository

```bash
git clone https://github.com/Dr-SS03/bulk-rnaseq-deseq2-analysis.git
cd bulk-rnaseq-deseq2-analysis
```

### 2. Install required R packages

```r
source("scripts/00_install_packages.R")
```

### 3. Run the analysis pipeline

Run scripts in order:

```r
source("scripts/01_data_loading.R")
source("scripts/02_exploratory_analysis.R")
source("scripts/03_deseq2_analysis.R")
source("scripts/04_visualization.R")
source("scripts/05_pathway_enrichment.R")
```

---

## 📦 Required R Packages

| Package | Version | Source |
|---|---|---|
| [DESeq2](https://bioconductor.org/packages/DESeq2/) | 1.40+ | Bioconductor |
| [airway](https://bioconductor.org/packages/airway/) | 1.20+ | Bioconductor |
| [apeglm](https://bioconductor.org/packages/apeglm/) | 1.22+ | Bioconductor |
| [clusterProfiler](https://bioconductor.org/packages/clusterProfiler/) | 4.8+ | Bioconductor |
| [org.Hs.eg.db](https://bioconductor.org/packages/org.Hs.eg.db/) | 3.17+ | Bioconductor |
| [EnhancedVolcano](https://bioconductor.org/packages/EnhancedVolcano/) | 1.18+ | Bioconductor |
| [pheatmap](https://CRAN.R-project.org/package=pheatmap) | 1.0.12+ | CRAN |
| [ggplot2](https://ggplot2.tidyverse.org/) | 3.4+ | CRAN |
| [dplyr](https://dplyr.tidyverse.org/) | 1.1+ | CRAN |

---

## 📊 Key Results

### Differential Expression Summary (dexamethasone vs untreated)

| Threshold | Count |
|---|---|
| Total genes tested | ~19,000 |
| Significant (padj < 0.05) | ~4,100 |
| Upregulated (LFC > 1) | ~2,300 |
| Downregulated (LFC < -1) | ~1,800 |
| Top hit (lowest padj) | **CRISPLD2** |

### Example Top Differentially Expressed Genes

| Gene | log2FC | padj | Direction |
|---|---|---|---|
| CRISPLD2 | +3.5 | 1.2e-58 | ↑ Up |
| DUSP1 | +2.9 | 2.3e-43 | ↑ Up |
| KLF15 | +2.6 | 4.1e-38 | ↑ Up |
| NNMT | +3.1 | 8.7e-35 | ↑ Up |
| SPARCL1 | -2.4 | 3.2e-29 | ↓ Down |

---

## 📊 Results Gallery

### PCA Plot
![PCA](figures/05_pca_plot.png)
*PC1 separates samples by treatment; PC2 captures cell-line variation.*

### Volcano Plot
![Volcano](figures/08_volcano_plot.png)
*5,606 significant genes (padj < 0.05); 1,032 up- and 1,017 downregulated at |LFC| > 1.*

### MA Plot
![MA](figures/07_MA_plot.png)
*apeglm-shrunk LFCs. Top hits labelled. Dashed lines at LFC = ±1.*

### Top 40 DEG Heatmap
![Heatmap](figures/09_top50_DEG_heatmap.png)
*Z-scored log2 CPM. Clear separation between treated and untreated across all cell lines.*

### Sample Distance Heatmap
![Distance](figures/04_sample_distance_heatmap.png)

### Top 6 Gene Expression
![Genes](figures/10_top6_gene_expression.png)

### GO Pathway Enrichment — Upregulated Genes
![GO Up](figures/13_GO_pathway_upregulated.png)

### GO Pathway Enrichment — Downregulated Genes
![GO Down](figures/14_GO_pathway_downregulated.png)

---

## 📚 Reference

Himes BE, Jiang X, Wagner P, Hu R, Wang Q, Klanderman B, Whitaker RM, Duan Q, Lasky-Su J, Nikolos C, et al. (2014).
**RNA-Seq Transcriptome Profiling Identifies CRISPLD2 as a Glucocorticoid Responsive Gene that Modulates Cytokine Function in Airway Smooth Muscle Cells.**
*PLoS ONE* 9(6): e99625. https://doi.org/10.1371/journal.pone.0099625

Love MI, Huber W, Anders S (2014).
**Moderated estimation of fold change and dispersion for RNA-seq data with DESeq2.**
*Genome Biology* 15:550. https://doi.org/10.1186/s13059-014-0550-8

---

## 📄 License

MIT License. See [LICENSE](LICENSE) for details.
