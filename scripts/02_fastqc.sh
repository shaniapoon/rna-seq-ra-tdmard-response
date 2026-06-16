#!/usr/bin/env bash
set -euo pipefail

# Run FastQC on all paired-end FASTQ files.
# Assumes FastQC is available as `fastqc` in your PATH.

PROJECT_DIR="$(cd "$(dirname "${BASH_SOURCE[0]}")/.." && pwd)"
FASTQ_DIR="${PROJECT_DIR}/data/raw/fastq"
OUT_DIR="${PROJECT_DIR}/results/fastqc"
THREADS=8

mkdir -p "${OUT_DIR}"

fastqc "${FASTQ_DIR}"/*.fastq.gz -o "${OUT_DIR}" -t "${THREADS}"

 echo "FastQC complete. Results saved to ${OUT_DIR}"
