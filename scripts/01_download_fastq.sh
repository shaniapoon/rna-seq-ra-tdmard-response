#!/usr/bin/env bash
set -euo pipefail

# Download paired-end FASTQ files from ENA using a sample manifest.
# Update config/sample_manifest_template.tsv with all sample IDs and FASTQ URLs before running.

PROJECT_DIR="$(cd "$(dirname "${BASH_SOURCE[0]}")/.." && pwd)"
MANIFEST="${PROJECT_DIR}/config/sample_manifest_template.tsv"
OUT_DIR="${PROJECT_DIR}/data/raw/fastq"

mkdir -p "${OUT_DIR}"

# Skip header and download read 1/read 2 for each sample.
tail -n +2 "${MANIFEST}" | while IFS=$'\t' read -r sample_id condition read1_url read2_url; do
    echo "Downloading ${sample_id} (${condition})"
    wget -c "${read1_url}" -O "${OUT_DIR}/${sample_id}_R1.fastq.gz"
    wget -c "${read2_url}" -O "${OUT_DIR}/${sample_id}_R2.fastq.gz"
done

 echo "FASTQ download complete. Files saved to ${OUT_DIR}"
