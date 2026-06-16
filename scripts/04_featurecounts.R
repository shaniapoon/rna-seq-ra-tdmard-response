#!/usr/bin/env Rscript

# Generate a gene-level count matrix from STAR-aligned BAM files using Rsubread::featureCounts.

suppressPackageStartupMessages({
  library(Rsubread)
})

project_dir <- normalizePath(file.path(dirname(commandArgs(trailingOnly = FALSE)[grep("--file=", commandArgs(trailingOnly = FALSE))]), ".."), mustWork = FALSE)
if (!dir.exists(project_dir)) {
  project_dir <- normalizePath(file.path(getwd(), ".."), mustWork = FALSE)
}

# More robust project directory when run from repository root or scripts/.
if (basename(getwd()) == "scripts") {
  project_dir <- normalizePath(file.path(getwd(), ".."), mustWork = TRUE)
} else {
  project_dir <- normalizePath(getwd(), mustWork = TRUE)
}

align_dir <- file.path(project_dir, "results", "star_alignment")
ref_gtf <- file.path(project_dir, "reference", "Homo_sapiens.GRCh38.110.gtf")
results_dir <- file.path(project_dir, "results")
dir.create(results_dir, showWarnings = FALSE, recursive = TRUE)

bam_files <- list.files(
  align_dir,
  pattern = "Aligned.sortedByCoord.out.bam$",
  full.names = TRUE
)

if (length(bam_files) == 0) {
  stop("No STAR-aligned BAM files found in: ", align_dir)
}

if (!file.exists(ref_gtf)) {
  stop("GTF annotation file not found: ", ref_gtf)
}

message("Running featureCounts on ", length(bam_files), " BAM files")

fc <- featureCounts(
  files = bam_files,
  annot.ext = ref_gtf,
  isGTFAnnotationFile = TRUE,
  GTF.attrType = "gene_id",
  isPairedEnd = TRUE,
  nthreads = 8
)

counts <- fc$counts
colnames(counts) <- basename(colnames(counts))
colnames(counts) <- sub("_Aligned.sortedByCoord.out.bam$", "", colnames(counts))

write.table(
  counts,
  file = file.path(results_dir, "raw_counts.txt"),
  sep = "\t",
  quote = FALSE,
  col.names = NA
)

write.table(
  fc$stat,
  file = file.path(results_dir, "featureCounts_summary.txt"),
  sep = "\t",
  quote = FALSE,
  col.names = NA
)

sample_names <- colnames(counts)
sample_info <- data.frame(
  Sample = sample_names,
  stringsAsFactors = FALSE
)

sample_info$Subject <- sub("_(baseline|post)$", "", sample_info$Sample)
sample_info$Condition <- ifelse(grepl("_baseline$", sample_info$Sample), "baseline", "post")
sample_info$Condition <- factor(sample_info$Condition, levels = c("baseline", "post"))

write.table(
  sample_info,
  file = file.path(results_dir, "sample_metadata.txt"),
  sep = "\t",
  quote = FALSE,
  row.names = FALSE
)

message("featureCounts complete")
message("Count matrix: ", file.path(results_dir, "raw_counts.txt"))
message("Sample metadata: ", file.path(results_dir, "sample_metadata.txt"))
