#!/usr/bin/env bash
set -euo pipefail

# Build a STAR genome index and align paired-end RNA-seq reads.
# Update STAR_BIN if STAR is not available in your PATH.

PROJECT_DIR="$(cd "$(dirname "${BASH_SOURCE[0]}")/.." && pwd)"
FASTQ_DIR="${PROJECT_DIR}/data/raw/fastq"
REF_DIR="${PROJECT_DIR}/reference"
STAR_INDEX="${PROJECT_DIR}/star_index"
ALIGN_DIR="${PROJECT_DIR}/results/star_alignment"
THREADS=8
BAM_SORT_RAM=85000000000

STAR_BIN="STAR"
GENOME_FASTA="${REF_DIR}/Homo_sapiens.GRCh38.dna.primary_assembly.fa"
GTF_FILE="${REF_DIR}/Homo_sapiens.GRCh38.110.gtf"

mkdir -p "${REF_DIR}" "${STAR_INDEX}" "${ALIGN_DIR}"

# Download GRCh38 reference genome and annotation files if they do not already exist.
if [[ ! -f "${GENOME_FASTA}" ]]; then
    wget ftp://ftp.ensembl.org/pub/release-110/fasta/homo_sapiens/dna/Homo_sapiens.GRCh38.dna.primary_assembly.fa.gz -O "${GENOME_FASTA}.gz"
    gunzip "${GENOME_FASTA}.gz"
fi

if [[ ! -f "${GTF_FILE}" ]]; then
    wget ftp://ftp.ensembl.org/pub/release-110/gtf/homo_sapiens/Homo_sapiens.GRCh38.110.gtf.gz -O "${GTF_FILE}.gz"
    gunzip "${GTF_FILE}.gz"
fi

# Build STAR index if it does not already exist.
if [[ ! -f "${STAR_INDEX}/Genome" ]]; then
    "${STAR_BIN}" \
        --runThreadN "${THREADS}" \
        --runMode genomeGenerate \
        --genomeDir "${STAR_INDEX}" \
        --genomeFastaFiles "${GENOME_FASTA}" \
        --sjdbGTFfile "${GTF_FILE}" \
        --sjdbOverhang 99
fi

# Align all samples.
for r1 in "${FASTQ_DIR}"/*_R1.fastq.gz; do
    sample=$(basename "${r1}" _R1.fastq.gz)
    r2="${FASTQ_DIR}/${sample}_R2.fastq.gz"

    if [[ ! -f "${r2}" ]]; then
        echo "Missing R2 file for ${sample}: ${r2}" >&2
        exit 1
    fi

    echo "Aligning ${sample}"
    "${STAR_BIN}" \
        --runThreadN "${THREADS}" \
        --genomeDir "${STAR_INDEX}" \
        --readFilesIn "${r1}" "${r2}" \
        --readFilesCommand zcat \
        --outFileNamePrefix "${ALIGN_DIR}/${sample}_" \
        --outSAMtype BAM SortedByCoordinate \
        --limitBAMsortRAM "${BAM_SORT_RAM}"
done

 echo "STAR alignment complete. BAM files saved to ${ALIGN_DIR}"
