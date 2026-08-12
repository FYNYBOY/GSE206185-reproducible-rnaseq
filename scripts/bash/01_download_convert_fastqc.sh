#!/usr/bin/env bash

set -euo pipefail

PROJECT="$(cd "$(dirname "${BASH_SOURCE[0]}")/../.." && pwd)"
THREADS=8

cd "$PROJECT"

mkdir -p \
  data/sra \
  data/fastq \
  tmp/fasterq \
  results/fastqc \
  results/source_data \
  logs/sra

RUNS=(
  SRR19662872
  SRR19662875
  SRR19662876
  SRR19662881
  SRR19662882
)

for RUN in "${RUNS[@]}"; do
  echo "=================================================="
  echo "Processing ${RUN}"
  echo "Started: $(date)"
  echo "=================================================="

  if [[ -s "data/fastq/${RUN}.fastq.gz" ]]; then
    echo "${RUN}.fastq.gz already exists; skipping download and conversion."
  else
    echo "Downloading ${RUN}..."
    prefetch "$RUN" \
      --output-directory data/sra \
      2>&1 | tee "logs/sra/${RUN}_prefetch.log"

    mkdir -p "tmp/fasterq/${RUN}"

    echo "Converting ${RUN} to FASTQ..."
    fasterq-dump "data/sra/${RUN}" \
      --outdir data/fastq \
      --temp "tmp/fasterq/${RUN}" \
      --threads "$THREADS" \
      --progress \
      2>&1 | tee "logs/sra/${RUN}_fasterq.log"

    if [[ ! -s "data/fastq/${RUN}.fastq" ]]; then
      echo "ERROR: FASTQ file was not created for ${RUN}" >&2
      exit 1
    fi

    echo "Generating sequence statistics..."
    seqkit stats -a -T "data/fastq/${RUN}.fastq" \
      > "results/source_data/${RUN}_seqkit_stats.tsv"

    echo "Compressing FASTQ..."
    pigz -p "$THREADS" "data/fastq/${RUN}.fastq"

    echo "Testing compressed FASTQ..."
    gzip -t "data/fastq/${RUN}.fastq.gz"

    rm -rf "tmp/fasterq/${RUN}"
    rm -rf "data/sra/${RUN}"
  fi

  echo "Running FastQC..."
  fastqc \
    --threads "$THREADS" \
    --outdir results/fastqc \
    "data/fastq/${RUN}.fastq.gz" \
    2>&1 | tee "logs/sra/${RUN}_fastqc.log"

  unzip -p "results/fastqc/${RUN}_fastqc.zip" \
    "${RUN}_fastqc/summary.txt" \
    > "results/source_data/${RUN}_fastqc_summary.txt"

  {
    echo "Sample: ${RUN}"
    echo "Completed: $(date)"
    echo
    echo "FASTQ file:"
    ls -lh "data/fastq/${RUN}.fastq.gz"
    echo
    echo "SeqKit statistics:"
    cat "results/source_data/${RUN}_seqkit_stats.tsv"
    echo
    echo "FastQC modules:"
    cat "results/source_data/${RUN}_fastqc_summary.txt"
  } > "logs/sra/${RUN}_verification.txt"

  echo "${RUN} completed successfully."
  echo
done

echo "All requested runs completed: $(date)"
