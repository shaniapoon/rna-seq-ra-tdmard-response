# Transcriptomic Analysis of Rheumatoid Arthritis Treatment Response

This repository presents a reproducible RNA-seq analysis workflow investigating transcriptomic changes in rheumatoid arthritis (RA) synovial tissue before and after triple disease-modifying anti-rheumatic drug (tDMARD) therapy.

The project was developed as a computational bioinformatics analysis using UNIX-based preprocessing and R/Bioconductor downstream analysis. It is intended as a portfolio-style repository demonstrating RNA-seq workflow organization, command-line data processing, differential expression analysis, pathway enrichment, visualization, and biological interpretation.

## Project summary

Rheumatoid arthritis is a chronic autoimmune disease characterized by synovial inflammation, immune activation, and joint destruction. This project analyzes publicly available RNA-seq data from GEO accession **GSE97165** to examine gene expression changes in synovial tissue collected from RA patients before and after tDMARD therapy.

The analysis asks:

> What transcriptomic and immune-related pathway changes are associated with tDMARD treatment response in rheumatoid arthritis synovial tissue?

## Dataset

- **Dataset:** GSE97165
- **Source:** Gene Expression Omnibus (GEO) / Sequence Read Archive (SRA) / European Nucleotide Archive (ENA)
- **Samples:** 38 paired-end RNA-seq samples
- **Design:** 19 rheumatoid arthritis patients with matched baseline and post-treatment synovial samples
- **Treatment comparison:** baseline vs. post-tDMARD therapy
- **Sequencing platform:** Illumina HiSeq

Raw FASTQ files are not included in this repository because of file size. Scripts are provided to show how public FASTQ files can be downloaded from ENA using a sample manifest.

## Workflow overview

The analysis workflow follows these main steps:

1. Download paired-end FASTQ files from ENA
2. Assess raw read quality with FastQC
3. Build a STAR genome index using GRCh38 reference files
4. Align reads to the human reference genome with STAR
5. Quantify gene-level read counts using featureCounts from Rsubread
6. Construct paired sample metadata
7. Filter lowly expressed genes and normalize counts using edgeR
8. Perform paired differential expression analysis using edgeR GLM quasi-likelihood testing
9. Annotate differentially expressed genes
10. Perform GO enrichment and GSEA using clusterProfiler
11. Generate plots including MDS, PCA, volcano plot, MA plot, heatmap, enrichment plots, and STRING network visualizations
12. Interpret immune-related transcriptional changes associated with treatment response

## Tools and packages

### Command-line tools

- UNIX/Linux shell
- wget
- FastQC
- STAR

### R/Bioconductor packages

- Rsubread
- edgeR
- ggplot2
- AnnotationDbi
- org.Hs.eg.db
- clusterProfiler
- enrichplot
- pheatmap
- STRINGdb
- igraph

## Repository structure

```text
rna-seq-ra-tdmard-response/
├── README.md
├── config/
│   └── sample_manifest_template.tsv
├── scripts/
│   ├── 01_download_fastq.sh
│   ├── 02_fastqc.sh
│   ├── 03_star_index_and_alignment.sh
│   ├── 04_featurecounts.R
│   └── 05_differential_expression_enrichment.R
├── notebooks/
│   └── ra_tdmard_rnaseq_analysis_clean.Rmd
├── figures/
│   └── .gitkeep
├── results/
│   └── .gitkeep
├── docs/
│   ├── transcriptomic_project_report.pdf
│   └── reproducibility_notes.md
├── data/
│   ├── raw/
│   │   └── .gitkeep
│   └── processed/
│       └── .gitkeep
├── .gitignore
└── LICENSE
```

## Key outputs

This project produces:

- Raw read quality summaries
- STAR alignment logs
- Gene-level count matrix
- Sample metadata table
- Library size and MDS plots
- PCA plot
- Differential expression results
- Volcano plot
- MA plot
- Top DEG heatmap
- GO enrichment dotplot
- GSEA dotplot and enrichment curve
- STRING mapped genes, interaction table, and hub gene summary

## Notes on reproducibility

Large files such as FASTQ, BAM, reference genome files, STAR genome indices, and intermediate alignment outputs are intentionally excluded from this repository. These files can be regenerated using the scripts and public dataset accessions.

Absolute server paths from the original analysis have been replaced with project-relative paths where possible. Users running the workflow should update paths, software locations, and sample manifest entries according to their own computing environment.

## Portfolio relevance

This project demonstrates experience with:

- UNIX-based computational biology workflows
- RNA-seq preprocessing and alignment
- R/Bioconductor analysis
- Differential gene expression analysis
- High-dimensional biomedical data interpretation
- Pathway enrichment and network analysis
- Reproducible research organization

