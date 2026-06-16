# Reproducibility Notes

This repository is organized as a portfolio-style reproducible workflow. The original project was run on a UNIX server because the raw RNA-seq dataset was large and required substantial storage and memory for alignment.

## Files intentionally excluded

The following files are not included in the repository:

- Raw FASTQ files
- STAR genome index files
- BAM/SAM alignment files
- Reference FASTA and GTF files
- Large intermediate outputs

These files are excluded because they are large and can be regenerated from the public dataset and reference files.

## How to reproduce the analysis

1. Fill in `config/sample_manifest_template.tsv` with all sample IDs and ENA FASTQ URLs.
2. Run `scripts/01_download_fastq.sh` to download FASTQ files.
3. Run `scripts/02_fastqc.sh` to assess sequencing quality.
4. Run `scripts/03_star_index_and_alignment.sh` after updating the STAR executable path and reference file paths.
5. Run `scripts/04_featurecounts.R` to generate a raw count matrix and sample metadata.
6. Run `scripts/05_differential_expression_enrichment.R` to perform differential expression, enrichment, visualization, and STRING network analysis.

## Computing environment

The original workflow used UNIX command-line tools and R/Bioconductor. Users should update tool paths and package versions according to their local server, HPC, or workstation environment.

## Recommended GitHub presentation

For public viewing, keep the repository focused on:

- Clear README documentation
- Clean scripts
- Reproducibility notes
- Selected figures
- A polished report PDF

Avoid uploading raw course notes, grading comments, unfinished comments, personal identifiers, or large raw data files.
