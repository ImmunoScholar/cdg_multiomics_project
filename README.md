# CDG Multi-Omics Transcriptomic Analysis

![R](https://img.shields.io/badge/R-4.3+-276DC3?logo=r)
![Bioconductor](https://img.shields.io/badge/Bioconductor-3.19-green)
![License](https://img.shields.io/badge/License-MIT-blue)
![Platform](https://img.shields.io/badge/Platform-Affymetrix-orange)
![Status](https://img.shields.io/badge/Status-Completed-brightgreen)

> **A reproducible end-to-end Bioconductor workflow for Affymetrix microarray analysis, differential gene expression, functional enrichment, protein interaction network analysis, and Gene Set Enrichment Analysis (GSEA) using human Congenital Disorders of Glycosylation (CDG-I) transcriptomic data.**

---
## Project Status

**Status:** Complete

This repository implements a complete transcriptomic analysis workflow for publicly available microarray data, including:

- Quality control
- Normalization
- Differential expression analysis
- Functional enrichment (GO, KEGG, Reactome)
- Protein–protein interaction network analysis
- Gene Set Enrichment Analysis (GSEA)
- Publication-quality figure generation
- Reproducibility report generation

The workflow is fully reproducible using R.

## Project Overview

This repository presents a complete transcriptomic analysis pipeline developed in **R** and **Bioconductor** for the analysis of Affymetrix microarray data. The workflow begins with raw CEL files obtained from the **NCBI Gene Expression Omnibus (GEO)** and proceeds through quality assessment, preprocessing, normalization, exploratory data analysis, differential expression testing, functional enrichment, protein-protein interaction analysis, Gene Set Enrichment Analysis (GSEA), and publication-quality visualization.

The project emphasizes:

- reproducible computational biology
- statistically rigorous differential expression analysis
- pathway-level biological interpretation
- publication-quality visualizations
- reproducible project organization suitable for collaborative research

All analyses are performed using widely adopted Bioconductor packages and follow established transcriptomic analysis practices.

---

# Biological Background

Congenital Disorders of Glycosylation (CDGs) are a heterogeneous group of inherited metabolic disorders caused by defects in protein and lipid glycosylation pathways. Impaired glycosylation disrupts numerous cellular processes, including protein folding, intracellular trafficking, receptor signaling, and extracellular matrix organization.

Because glycosylation influences a large number of biological pathways simultaneously, transcriptomic profiling provides a systems-level approach for identifying molecular alterations associated with disease pathogenesis.

This project investigates global gene expression changes in fibroblasts derived from patients with CDG-I using Affymetrix microarray data and integrates statistical and systems biology analyses to characterize dysregulated biological processes and signaling pathways.

---

# Project Objectives

The primary objectives of this project were to:

- Download and process raw Affymetrix CEL files from GEO.
- Perform comprehensive microarray quality control.
- Normalize expression data using Robust Multi-array Average (RMA).
- Assess sample relationships using principal component analysis (PCA) and hierarchical clustering.
- Identify differentially expressed genes using the empirical Bayes framework implemented in **limma**.
- Annotate Affymetrix probe identifiers with gene symbols and Entrez Gene identifiers.
- Identify enriched Gene Ontology (GO), KEGG, and Reactome pathways.
- Construct high-confidence protein-protein interaction (PPI) networks using STRING.
- Perform Gene Set Enrichment Analysis (GSEA) using ranked gene statistics.
- Generate publication-quality figures suitable for scientific reporting.

---

# Dataset

| Attribute | Value |
|-----------|-------|
| Database | NCBI Gene Expression Omnibus (GEO) |
| GEO Series | **GSE8440** |
| Organism | *Homo sapiens* |
| Disease | Congenital Disorders of Glycosylation Type I (CDG-I) |
| Platform | GPL96 – Affymetrix Human Genome U133A Array |
| Technology | Expression profiling by microarray |
| Sample type | Primary human fibroblasts |
| Raw data | Affymetrix CEL files |

**Dataset source**

NCBI GEO: GSE8440

The dataset contains expression profiles generated from primary fibroblasts obtained from healthy controls and patients representing multiple CDG-I subtypes. RNA samples were hybridized to the Affymetrix Human Genome U133A Array (GPL96), enabling genome-wide transcriptomic profiling of disease-associated expression changes. :contentReference[oaicite:1]{index=1}

---

# Analysis Workflow

```text
                     GEO (GSE8440)
                           │
                           ▼
                Download Raw CEL Files
                           │
                           ▼
                 Microarray Quality Control
                           │
                           ▼
                  RMA Normalization (affy)
                           │
                           ▼
               Exploratory Data Analysis
               • PCA
               • Hierarchical Clustering
                           │
                           ▼
        Differential Expression Analysis (limma)
                           │
                           ▼
                Probe Annotation (GPL96)
                           │
          ┌────────────────┼────────────────┐
          ▼                ▼                ▼
     GO Enrichment     KEGG Pathways   Reactome
          │                │                │
          └────────────────┼────────────────┘
                           ▼
                 STRING Protein Network
                           │
                           ▼
            Gene Set Enrichment Analysis
                           │
                           ▼
            Publication-quality Figures
                           │
                           ▼
                 Final Reproducible Report
```

---

# Repository Structure

```text
cdg_multiomics_project/

├── data/
│   ├── raw/
│   └── processed/
│
├── scripts/
│   ├── 01_download_GEO.R
│   ├── 02_quality_control.R
│   ├── 03_normalization.R
│   ├── 04_PCA_clustering.R
│   ├── 05_differential_expression.R
│   ├── 06_annotation.R
│   ├── 07_volcano_plot.R
│   ├── 08_DEG_summary.R
│   ├── 09_GO_enrichment.R
│   ├── 10_KEGG_Reactome_enrichment.R
│   ├── 11_STRING_network.R
│   ├── 12_GSEA.R
│   ├── 13_Publication_Figures.R
│   └── 14_Final_Report.R
│
├── results/
│   ├── figures/
│   ├── tables/
│   ├── R_objects/
│   └── reports/
│
├── README.md
├── LICENSE
└── .gitignore
```
---

# Computational Workflow

The transcriptomic analysis was implemented as a modular, script-based workflow in **R**, following widely accepted Bioconductor best practices. Each script performs a single analytical task, enabling reproducibility, transparency, and straightforward extension of the pipeline.

| Script | Description |
|---------|-------------|
| **01_download_GEO.R** | Downloads the GEO dataset and raw Affymetrix CEL files, extracts sample metadata, and organizes the project directory. |
| **02_quality_control.R** | Performs comprehensive quality assessment of raw microarray data, including boxplots, density distributions, RNA degradation analysis, Relative Log Expression (RLE), and Normalized Unscaled Standard Errors (NUSE). |
| **03_normalization.R** | Applies Robust Multi-array Average (RMA) normalization to produce background-corrected, log2-transformed, and quantile-normalized expression values. |
| **04_PCA_clustering.R** | Explores sample relationships using Principal Component Analysis (PCA), Euclidean distance matrices, and hierarchical clustering. |
| **05_differential_expression.R** | Fits linear models using the empirical Bayes framework implemented in **limma** to identify differentially expressed genes between CDG-I and control fibroblasts. |
| **06_annotation.R** | Maps Affymetrix probe identifiers to HGNC gene symbols, Entrez Gene IDs, and gene descriptions using Bioconductor annotation packages. |
| **07_volcano_plot.R** | Generates publication-quality volcano plots highlighting statistically significant differentially expressed genes. |
| **08_DEG_summary.R** | Produces summary tables describing significantly upregulated and downregulated genes and exports annotated differential expression results. |
| **09_GO_enrichment.R** | Performs Gene Ontology Biological Process enrichment analysis using **clusterProfiler**. |
| **10_KEGG_Reactome_enrichment.R** | Performs KEGG and Reactome pathway enrichment analyses to identify significantly overrepresented biological pathways. |
| **11_STRING_network.R** | Constructs high-confidence protein–protein interaction (PPI) networks using STRINGdb and computes network connectivity metrics. |
| **12_GSEA.R** | Performs Gene Set Enrichment Analysis (GSEA) on ranked gene statistics to identify coordinated pathway-level transcriptional changes. |
| **13_Publication_Figures.R** | Produces publication-ready figures summarizing all major analyses. |
| **14_Final_Report.R** | Generates a consolidated analysis report, session information, and reproducibility files. |

---

# Statistical Methodology

## Quality Control

Quality assessment was performed prior to normalization to evaluate technical consistency across microarray samples.

The QC workflow included:

- Raw intensity boxplots
- Signal density distributions
- RNA degradation assessment
- Relative Log Expression (RLE)
- Normalized Unscaled Standard Errors (NUSE)
- Sample-to-sample clustering

These diagnostics help identify technical artifacts, array failures, and potential outlier samples before downstream statistical analysis.

---

## Normalization

Microarray preprocessing was performed using the **Robust Multi-array Average (RMA)** algorithm implemented in the Bioconductor **affy** package.

RMA consists of three sequential steps:

1. Background correction
2. Quantile normalization
3. Probe set summarization using median polish

This procedure produces log₂-transformed expression estimates while minimizing technical variability between arrays. RMA remains one of the most widely adopted normalization methods for Affymetrix GeneChip data. :contentReference[oaicite:0]{index=0}

---

## Exploratory Data Analysis

Following normalization, exploratory analyses were performed to assess global transcriptional relationships among samples.

Analyses included:

- Principal Component Analysis (PCA)
- Hierarchical clustering
- Euclidean distance heatmaps

These approaches provide an overview of biological similarity between samples and help identify potential batch effects or unexpected clustering patterns before differential expression analysis.

---

## Differential Gene Expression Analysis

Differential expression analysis was performed using the **limma** Bioconductor package, which fits linear models to expression values for each probe set and applies empirical Bayes moderation to improve variance estimation.

Key features of the statistical analysis include:

- Linear modeling
- Empirical Bayes variance shrinkage
- Moderated t-statistics
- Benjamini–Hochberg False Discovery Rate (FDR) correction
- Log₂ fold-change estimation

Compared with classical gene-by-gene t-tests, the empirical Bayes framework provides greater statistical power, particularly for experiments with relatively small sample sizes.

---

## Gene Annotation

Affymetrix probe identifiers were annotated using Bioconductor annotation resources.

Each probe was mapped to:

- HGNC gene symbol
- Entrez Gene identifier
- Official gene name

Probe-level results were subsequently summarized into gene-level annotations for downstream biological interpretation.

---

# Functional Enrichment Analysis

Biological interpretation was performed using **clusterProfiler** and **ReactomePA**, two widely used Bioconductor packages for pathway analysis.

Three complementary enrichment strategies were employed.

## Gene Ontology (GO)

GO Biological Process enrichment identifies biological processes that are significantly overrepresented among differentially expressed genes.

This analysis facilitates interpretation of coordinated biological responses beyond individual genes.

---

## KEGG Pathway Analysis

KEGG enrichment identifies statistically enriched metabolic and signaling pathways represented by differentially expressed genes.

Pathway enrichment provides systems-level insight into coordinated biological mechanisms associated with disease.

---

## Reactome Pathway Analysis

Reactome enrichment complements KEGG by identifying curated human biological pathways with extensive manual annotation.

Reactome pathways are particularly valuable for investigating signaling cascades, metabolism, immune regulation, extracellular matrix remodeling, and intracellular transport.

---

# Protein–Protein Interaction Network Analysis

Protein interaction analysis was performed using **STRINGdb** (version 12).

STRING integrates multiple evidence sources, including:

- experimental interaction data
- manually curated pathway databases
- computational prediction
- genomic context
- text mining
- co-expression evidence

To minimize false-positive interactions, this project used a **high-confidence interaction score threshold (700)**.

Interaction networks were further characterized by calculating node degree, enabling identification of highly connected proteins that may represent biologically important interaction hubs.

---

# Gene Set Enrichment Analysis (GSEA)

Unlike overrepresentation analysis, which relies on predefined significance thresholds, GSEA evaluates the entire ranked transcriptome.

Genes were ranked according to differential expression statistics, allowing coordinated but modest transcriptional changes to contribute to pathway enrichment.

The workflow included:

- GO Biological Process GSEA
- KEGG pathway GSEA

This complementary strategy enables detection of pathway-level alterations that may not be captured through conventional differential expression analysis alone.

---

# Software Environment

The analysis was implemented in **R** using Bioconductor.

### Core packages

- GEOquery
- affy
- affyPLM
- limma
- AnnotationDbi
- hgu133a.db
- clusterProfiler
- ReactomePA
- STRINGdb
- enrichplot
- EnhancedVolcano
- pheatmap
- ggplot2
- dplyr
- readr
- here

Session information generated by the pipeline is provided in:

```text
results/reports/sessionInfo.txt
```

ensuring full computational reproducibility.
---

# Results

## Differential Expression Analysis

Following quality control, normalization, and statistical modeling, transcriptome-wide differential expression analysis was performed using the **limma** empirical Bayes framework.

The pipeline generated:

- Genome-wide differential expression statistics for every probe set.
- Annotated gene-level differential expression tables.
- Lists of statistically significant differentially expressed genes (DEGs).
- Publication-quality volcano plots for visualization of transcriptomic changes.

These results provide the foundation for downstream biological interpretation through pathway enrichment, protein interaction network analysis, and Gene Set Enrichment Analysis (GSEA).

---
### Summary of Major Findings

Across complementary enrichment analyses (GO, KEGG, Reactome, and GSEA), several biological themes consistently emerged:

- Extracellular matrix organization
- Collagen fibril organization
- ECM–receptor interaction
- Oxidative phosphorylation
- Cytoskeleton organization
- Protein digestion and absorption pathways

The consistency of these themes across multiple analytical approaches increases confidence in the biological interpretation of the transcriptomic changes observed in the dataset.

## Functional Enrichment Analysis

To investigate the biological processes associated with differential gene expression, over-representation analysis was performed using Gene Ontology (GO), KEGG, and Reactome pathway databases.

### Gene Ontology (GO)

GO Biological Process enrichment identified multiple significantly enriched biological processes.

Among the highest-ranking terms identified in this analysis were:

- Extracellular structure organization
- External encapsulating structure organization
- Collagen fibril organization
- Extracellular matrix organization
- Amino acid import across the plasma membrane

These findings indicate coordinated transcriptional changes affecting extracellular matrix remodeling and cellular structural organization.

---

### KEGG Pathway Analysis

KEGG enrichment analysis identified several significantly enriched pathways, including:

- ECM–receptor interaction
- Protein digestion and absorption
- Oxidative phosphorylation
- Cytoskeleton in muscle cells
- Proteasome
- Steroid biosynthesis

These enriched pathways suggest alterations in extracellular matrix biology together with mitochondrial energy metabolism and protein homeostasis.

---

### Reactome Pathway Analysis

Reactome enrichment provided complementary pathway-level interpretation using manually curated human biological pathways.

Significantly enriched pathways included processes related to:

- Extracellular matrix organization
- Collagen formation
- Cell–matrix interactions
- Metabolic pathways
- Protein processing

Because Reactome is manually curated, these results complement GO and KEGG analyses by providing biologically interpretable signaling and metabolic pathway annotations.

---

# Protein–Protein Interaction Network

High-confidence protein interaction analysis was performed using **STRINGdb (version 12)**.

A confidence score threshold of **700** was selected to prioritize experimentally supported and highly reliable interactions.

To maximize mapping efficiency, gene symbols were used as the primary identifiers, resulting in successful mapping of approximately **96%** of annotated genes.

Network analysis included:

- STRING identifier mapping
- High-confidence interaction retrieval
- Network visualization
- Degree centrality calculation for identifying highly connected proteins

Because the complete differential expression dataset contains several thousand genes, visualization of the entire interaction network exceeds the limits imposed by the STRING web interface. Consequently, network visualization is typically performed using the most significant or highest-ranked subset of genes while retaining the complete interaction data for downstream analyses.

---

# Gene Set Enrichment Analysis (GSEA)

In addition to conventional over-representation analysis, Gene Set Enrichment Analysis (GSEA) was performed using the complete ranked transcriptome.

Unlike threshold-based enrichment methods, GSEA evaluates coordinated shifts across all measured genes, allowing subtle but biologically meaningful pathway-level alterations to be detected.

Two complementary analyses were performed:

- GO Biological Process GSEA
- KEGG Pathway GSEA

Representative enriched pathways included:

**Positively enriched pathways**

- Collagen fibril organization
- Extracellular matrix organization
- ECM–receptor interaction
- Protein digestion and absorption

**Negatively enriched pathways**

- Oxidative phosphorylation
- ATP synthesis
- Proteasome
- Steroid biosynthesis

These findings demonstrate coordinated transcriptional changes affecting extracellular matrix biology, mitochondrial function, and cellular metabolism.

---

# Publication Figures

The pipeline automatically generates publication-quality figures for downstream reporting.

| Figure | Description |
|---------|-------------|
| Figure 1 | Principal Component Analysis (PCA) |
| Figure 2 | Volcano Plot |
| Figure 3 | GO Biological Process Dotplot |
| Figure 4 | KEGG Pathway Dotplot |
| Figure 5 | Reactome Pathway Dotplot |
| Figure 6 | STRING Protein–Protein Interaction Network |
| Figure 7 | GO GSEA Enrichment Plot |
| Figure 8 | KEGG GSEA Enrichment Plot |

Example repository structure:

```text
results/
└── figures/
    ├── Figure1_PCA.pdf
    ├── Figure2_Volcano.pdf
    ├── Figure3_GO_Dotplot.pdf
    ├── Figure4_KEGG_Dotplot.pdf
    ├── Figure5_Reactome_Dotplot.pdf
    ├── Figure6_STRING.pdf
    ├── Figure7_GSEA_GO.pdf
    └── Figure8_GSEA_KEGG.pdf
```

> **Note:** File names may differ slightly depending on the execution of individual scripts. The examples above illustrate the expected outputs.

---

# Output Files

Execution of the complete workflow generates four primary output directories.

## Figures

```text
results/figures/
```

Contains publication-quality visualizations generated throughout the analysis.

---

## Tables

```text
results/tables/
```

Includes:

- Differential expression results
- Annotated gene lists
- Significant DEGs
- GO enrichment tables
- KEGG enrichment tables
- Reactome enrichment tables
- Summary statistics

---

## Serialized R Objects

```text
results/R_objects/
```

Stores reusable R objects such as:

- GO enrichment results
- KEGG enrichment results
- Reactome enrichment results
- GSEA results

Saving intermediate objects avoids recomputation and supports downstream exploratory analyses.

---

## Reports

```text
results/reports/
```

Contains:

- Final analysis report
- Session information
- Project summary
- Reproducibility metadata

---

# Reproducibility

This repository was designed with reproducible computational research principles.

Key features include:

- Script-based workflow
- Consistent project directory structure
- Relative file paths using the `here` package
- Version-controlled source code
- Saved intermediate R objects
- Automatically generated reports
- Recorded R session information

Running the scripts sequentially reproduces all primary outputs from the original GEO dataset, provided that the required Bioconductor packages are installed and internet access is available for data retrieval and annotation resources.
---

# Installation

## Prerequisites

The workflow was developed in **R** using Bioconductor packages for microarray analysis and functional genomics.

Recommended environment:

- R ≥ 4.3
- Bioconductor ≥ 3.19
- RStudio (recommended)
- Internet connection (required for GEO download and annotation retrieval)

---

## Required Packages

The analysis depends primarily on the following packages:

### CRAN

```r
install.packages(c(
  "here",
  "tidyverse",
  "ggplot2",
  "pheatmap",
  "EnhancedVolcano",
  "readr",
  "dplyr"
))
```

### Bioconductor

```r
if (!require("BiocManager"))
    install.packages("BiocManager")

BiocManager::install(c(
    "GEOquery",
    "affy",
    "affyPLM",
    "limma",
    "AnnotationDbi",
    "hgu133a.db",
    "clusterProfiler",
    "ReactomePA",
    "STRINGdb",
    "enrichplot"
))
```

---

# Running the Pipeline

Execute the scripts sequentially.

```text
01_download_GEO.R

↓

02_quality_control.R

↓

03_normalization.R

↓

04_PCA_clustering.R

↓

05_differential_expression.R

↓

06_annotation.R

↓

07_volcano_plot.R

↓

08_DEG_summary.R

↓

09_GO_enrichment.R

↓

10_KEGG_Reactome_enrichment.R

↓

11_STRING_network.R

↓

12_GSEA.R

↓

13_Publication_Figures.R

↓

14_Final_Report.R
```

Each script produces intermediate outputs that are consumed by subsequent analyses.

---

# Expected Outputs

Successful execution generates the following directory structure.

```text
results/

├── figures/
│
├── tables/
│
├── R_objects/
│
└── reports/
```

## Figures

Typical figures include:

- PCA plot
- Sample clustering heatmap
- Volcano plot
- GO enrichment dotplot
- KEGG enrichment dotplot
- Reactome enrichment dotplot
- STRING interaction network
- GO GSEA enrichment plot
- KEGG GSEA enrichment plot

---

## Tables

Representative outputs include:

- Differential expression statistics
- Annotated gene lists
- Significant DEGs
- GO enrichment results
- KEGG enrichment results
- Reactome enrichment results
- DEG summary statistics

---

## Reports

The final report includes:

- Analysis summary
- Generated outputs
- Session information
- Reproducibility metadata

---

# Reproducibility

This repository follows reproducible research principles by:

- Organizing analyses into modular scripts.
- Using relative file paths through the `here` package.
- Recording computational session information.
- Saving intermediate R objects for downstream analyses.
- Exporting publication-quality figures and tabular results.
- Maintaining a consistent project directory structure.

These practices facilitate transparent analyses and simplify reproduction or extension of the workflow.

---

# Limitations

Several considerations should be noted when interpreting the results.

- This project analyzes a single publicly available microarray dataset.
- Biological conclusions should be interpreted within the context of the original experimental design.
- Functional enrichment analyses are hypothesis-generating and should ideally be supported by independent validation.
- STRING interaction networks represent known and predicted protein associations rather than experimentally validated interactions specific to this dataset.
- Gene Set Enrichment Analysis depends on the selected ranking metric and pathway database.

---

# Potential Extensions

This repository provides a foundation for more advanced transcriptomic analyses.

Possible future extensions include:

- Weighted Gene Co-expression Network Analysis (WGCNA)
- Cell-type deconvolution
- Cross-cohort validation using independent GEO datasets
- Multi-omics integration
- Machine learning-based biomarker prioritization
- Network topology analysis
- Regulatory network inference
- Transcription factor enrichment analysis
- Drug repurposing analysis
- Interactive dashboards using Shiny or Streamlit
- Containerized execution using Docker or Apptainer

---
## Skills Demonstrated

### Bioinformatics

- Transcriptomics
- Microarray analysis
- Differential expression
- Functional enrichment
- Network biology
- Gene Set Enrichment Analysis

### Programming

- R
- Bioconductor
- tidyverse
- ggplot2

### Statistical Methods

- RMA normalization
- Principal Component Analysis
- Linear modeling (limma)
- Multiple-testing correction (Benjamini–Hochberg)

### Biological Interpretation

- Gene Ontology
- KEGG
- Reactome
- STRING protein interaction networks

# References

The analytical workflow builds upon established Bioconductor packages and publicly available biological resources.

- Smyth GK. *limma: Linear Models for Microarray Data.* In: Bioinformatics and Computational Biology Solutions Using R and Bioconductor. Springer (2005). Empirical Bayes linear modelling remains the core statistical framework for differential expression analysis. :contentReference[oaicite:0]{index=0}

- Yu G, Wang LG, Han Y, He QY. *clusterProfiler: an R package for comparing biological themes among gene clusters.* OMICS (2012); subsequent releases expanded functionality for enrichment and GSEA. :contentReference[oaicite:1]{index=1}

- Yu G, He QY. *ReactomePA: an R/Bioconductor package for Reactome pathway analysis and visualization.* Molecular BioSystems (2016). :contentReference[oaicite:2]{index=2}

- STRING Consortium. STRING v12 integrates known and predicted protein–protein associations from experimental evidence, curated databases, computational prediction, and text mining. :contentReference[oaicite:3]{index=3}

- NCBI Gene Expression Omnibus (GEO). **GSE8440**: Expression profiling of primary human fibroblasts from patients with Congenital Disorders of Glycosylation Type I using the Affymetrix Human Genome U133A Array (GPL96).

---

# Citation

If you use this repository in academic work, please cite:

> Transcriptomic Analysis of Congenital Disorders of Glycosylation (CDG-I): A Reproducible Bioconductor Workflow for Microarray Data Analysis. GitHub repository.

---

# License

This project is distributed under the **MIT License** unless otherwise specified.

Please acknowledge the original GEO dataset, associated publications, and the developers of the Bioconductor packages used throughout this workflow.

---

# Acknowledgements

This project would not have been possible without the efforts of:

- The investigators who generated and deposited **GSE8440** in the NCBI Gene Expression Omnibus.
- The Bioconductor developer community.
- The developers of **limma**, **GEOquery**, **clusterProfiler**, **ReactomePA**, **STRINGdb**, and related open-source packages that underpin modern transcriptomic analysis. :contentReference[oaicite:4]{index=4}

---

## Repository Status

**Project Status:** Completed

**Analysis Type:** Transcriptomic Microarray Analysis

**Species:** *Homo sapiens*

**Disease:** Congenital Disorders of Glycosylation Type I (CDG-I)

**Platform:** Affymetrix Human Genome U133A (GPL96)

**Programming Language:** R

**Framework:** Bioconductor

**License:** MIT
## License

This project is licensed under the MIT License. See the [LICENSE](LICENSE) file for details.
---

*This repository demonstrates a complete, reproducible transcriptomic analysis workflow from raw Affymetrix CEL files to biological interpretation using differential expression analysis, pathway enrichment, protein interaction network analysis, and Gene Set Enrichment Analysis. It is intended as both a research resource and a portfolio project illustrating best practices in computational biology and reproducible bioinformatics.*