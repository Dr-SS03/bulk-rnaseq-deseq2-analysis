# Data Directory

This directory is intentionally empty in the repository. Large data files are not tracked by git.

## How to Obtain the Data

### Option A — Bioconductor `airway` package (recommended, no download needed)

The `airway` package is loaded directly in `scripts/01_data_loading.R`.
It contains the full SummarizedExperiment object with pre-computed counts.

```r
BiocManager::install("airway")
library(airway)
data("airway")
```

### Option B — Download count matrix from GEO

```bash
# GSE52778 processed count data
wget "https://www.ncbi.nlm.nih.gov/geo/download/?acc=GSE52778&format=file" \
     -O GSE52778_RAW.tar

tar -xf GSE52778_RAW.tar -C data/
```

### Option C — Generate counts from raw FASTQ (full upstream pipeline)

Follow the companion pipeline:
👉 [github.com/Dr-SS03/ngs-rnaseq-pipeline](https://github.com/Dr-SS03/ngs-rnaseq-pipeline)

Raw FASTQ files are available via NCBI SRA under accession **SRP033351**:

| SRR ID | Cell Line | Treatment |
|---|---|---|
| SRR1039508 | N61311 | untreated |
| SRR1039509 | N61311 | dexamethasone |
| SRR1039510 | N052611 | untreated |
| SRR1039511 | N052611 | dexamethasone |
| SRR1039512 | N080611 | untreated |
| SRR1039513 | N080611 | dexamethasone |
| SRR1039514 | N061011 | untreated |
| SRR1039515 | N061011 | dexamethasone |
