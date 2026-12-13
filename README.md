# scRNA-CNV-benchmark-reanalysis

## System Requirements

### Software Dependencies

The analysis scripts in this repository are written in R.
A Linux/Unix-based environment is recommended for analyses
involving multicore parallel processing.

The following R packages are used for CNV calling, genomic
data processing, statistical analysis, and visualization:

**CRAN packages:**
- dplyr
- tidyr
- ggplot2

**Bioconductor packages:**
- AneuFinder
- BiocParallel
- BSgenome.Hsapiens.UCSC.hg38
- GenomicRanges
- S4Vectors

**GitHub packages:**
- copykit

The parallel package, included with R, is also used for
parallel processing.

### Hardware Requirements

Multicore processing is used for scDNA-seq CNV calling
and downstream processing. The provided scripts configure
8–10 CPU workers for selected analyses. The number of
workers can be adjusted according to available computing
resources.

## Installation Guide

This repository contains analysis scripts rather than a
standalone software package. No compilation or installation
of the repository itself is required.

### 1. Download the repository

```bash
git clone https://github.com/HaoyuCheng03/scRNA-CNV-benchmark-reanalysis.git
cd scRNA-CNV-benchmark-reanalysis
```

Alternatively, download the repository as a ZIP file from GitHub.

### 2. Install R

R can be downloaded from:

https://cran.r-project.org/

### 3. Install the required R packages

Run the following commands in R.

**CRAN packages:**

```r
install.packages(c(
  "dplyr",
  "tidyr",
  "ggplot2",
  "BiocManager",
  "devtools"
))
```

**Bioconductor packages:**

```r
BiocManager::install(c(
  "AneuFinder",
  "BiocParallel",
  "BSgenome.Hsapiens.UCSC.hg38",
  "GenomicRanges",
  "S4Vectors"
))
```

**GitHub packages:**

```r
devtools::install_github("navinlabcode/copykit")
```

For additional installation instructions, please refer to
the official documentation of the respective packages.
