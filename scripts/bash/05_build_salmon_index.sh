#!/usr/bin/env bash

set -euo pipefail

# ============================================================
# Build a decoy-aware Salmon index for GENCODE v25 / GRCh38
# ============================================================

PROJECT="$(cd "$(dirname "${BASH_SOURCE[0]}")/../.." && pwd)"

REF_DIR="${PROJECT}/reference/gencode_v25"
INDEX_DIR="${PROJECT}/reference/salmon_index_gencode_v25"
LOG_DIR="${PROJECT}/logs/reference"

THREADS=$(nproc --ignore=2 2>/dev/null || nproc)

TRANSCRIPTS_GZ="${REF_DIR}/gencode.v25.transcripts.fa.gz"
GENOME_GZ="${REF_DIR}/GRCh38.primary_assembly.genome.fa.gz"

TRANSCRIPTS_FA="${REF_DIR}/gencode.v25.transcripts.fa"
GENOME_FA="${REF_DIR}/GRCh38.primary_assembly.genome.fa"

DECOYS="${REF_DIR}/decoys.txt"
GENTROME="${REF_DIR}/gencode.v25.GRCh38.gentrome.fa"

BUILD_LOG="${LOG_DIR}/salmon_index_gencode_v25.log"
SUMMARY_FILE="${REF_DIR}/salmon_index_build_summary.txt"

mkdir -p "$REF_DIR" "$INDEX_DIR" "$LOG_DIR"

cd "$PROJECT"

echo "============================================================"
echo "Salmon index build"
echo "Started: $(date)"
echo "Project: $PROJECT"
echo "Threads: $THREADS"
echo "============================================================"

# ------------------------------------------------------------
# Check required compressed reference files
# ------------------------------------------------------------

for FILE in "$TRANSCRIPTS_GZ" "$GENOME_GZ"; do
    if [[ ! -s "$FILE" ]]; then
        echo "ERROR: Required reference file is missing or empty:"
        echo "$FILE"
        exit 1
    fi
done

echo "Required reference files found."

# ------------------------------------------------------------
# Test compressed reference integrity
# ------------------------------------------------------------

echo "Testing compressed reference files..."

gzip -t "$TRANSCRIPTS_GZ"
gzip -t "$GENOME_GZ"

echo "Compressed reference files passed integrity checks."

# ------------------------------------------------------------
# Decompress transcriptome and genome without deleting .gz files
# ------------------------------------------------------------

if [[ -s "$TRANSCRIPTS_FA" ]]; then
    echo "Transcript FASTA already exists; skipping decompression."
else
    echo "Decompressing transcript FASTA..."
    pigz -dc "$TRANSCRIPTS_GZ" > "$TRANSCRIPTS_FA"
fi

if [[ -s "$GENOME_FA" ]]; then
    echo "Genome FASTA already exists; skipping decompression."
else
    echo "Decompressing genome FASTA..."
    pigz -dc "$GENOME_GZ" > "$GENOME_FA"
fi

# ------------------------------------------------------------
# Validate FASTA files
# ------------------------------------------------------------

TRANSCRIPT_COUNT=$(grep -c '^>' "$TRANSCRIPTS_FA")
GENOME_SEQUENCE_COUNT=$(grep -c '^>' "$GENOME_FA")

if [[ "$TRANSCRIPT_COUNT" -lt 1 ]]; then
    echo "ERROR: No transcript FASTA records were detected."
    exit 1
fi

if [[ "$GENOME_SEQUENCE_COUNT" -lt 1 ]]; then
    echo "ERROR: No genome FASTA records were detected."
    exit 1
fi

echo "Transcript sequences detected: $TRANSCRIPT_COUNT"
echo "Genome sequences detected: $GENOME_SEQUENCE_COUNT"

# ------------------------------------------------------------
# Create genome decoy list
# ------------------------------------------------------------

echo "Creating decoy sequence list..."

grep '^>' "$GENOME_FA" \
    | sed 's/^>//' \
    | cut -d ' ' -f 1 \
    > "$DECOYS"

DECOY_COUNT=$(wc -l < "$DECOYS")

if [[ "$DECOY_COUNT" -ne "$GENOME_SEQUENCE_COUNT" ]]; then
    echo "ERROR: Decoy count does not match genome sequence count."
    echo "Genome sequences: $GENOME_SEQUENCE_COUNT"
    echo "Decoys: $DECOY_COUNT"
    exit 1
fi

echo "Decoy sequences recorded: $DECOY_COUNT"

# ------------------------------------------------------------
# Create gentrome
# ------------------------------------------------------------

if [[ -s "$GENTROME" ]]; then
    echo "Gentrome FASTA already exists; skipping concatenation."
else
    echo "Creating gentrome FASTA..."
    cat "$TRANSCRIPTS_FA" "$GENOME_FA" > "$GENTROME"
fi

GENTROME_COUNT=$(grep -c '^>' "$GENTROME")
EXPECTED_GENTROME_COUNT=$((TRANSCRIPT_COUNT + GENOME_SEQUENCE_COUNT))

if [[ "$GENTROME_COUNT" -ne "$EXPECTED_GENTROME_COUNT" ]]; then
    echo "ERROR: Gentrome sequence count is incorrect."
    echo "Expected: $EXPECTED_GENTROME_COUNT"
    echo "Observed: $GENTROME_COUNT"
    exit 1
fi

echo "Gentrome sequences detected: $GENTROME_COUNT"

# ------------------------------------------------------------
# Avoid accidental rebuilding over an existing index
# ------------------------------------------------------------

if [[ -s "${INDEX_DIR}/info.json" \
   && -s "${INDEX_DIR}/index.ssi" \
   && -s "${INDEX_DIR}/index.ctab" \
   && -s "${INDEX_DIR}/index.ectab" \
   && -s "${INDEX_DIR}/index.refinfo" \
   && -s "${INDEX_DIR}/refseq.bin" ]]; then
    echo "A completed Salmon index already exists:"
    echo "$INDEX_DIR"
    echo "Index build skipped."
    exit 0
fi

if [[ -d "$INDEX_DIR" ]] && [[ -n "$(ls -A "$INDEX_DIR" 2>/dev/null)" ]]; then
    echo "ERROR: Index directory exists and is not empty, but no completed index was detected."
    echo "Inspect or remove this directory before rebuilding:"
    echo "$INDEX_DIR"
    exit 1
fi

# ------------------------------------------------------------
# Build Salmon index
# ------------------------------------------------------------

echo "Building decoy-aware Salmon index..."
echo "This step may take considerable time and memory."

salmon index \
    --transcripts "$GENTROME" \
    --index "$INDEX_DIR" \
    --decoys "$DECOYS" \
    --kmerLen 31 \
    --threads "$THREADS" \
    2>&1 | tee "$BUILD_LOG"

# ------------------------------------------------------------
# Verify expected index files
# ------------------------------------------------------------

REQUIRED_INDEX_FILES=(
    "${INDEX_DIR}/info.json"
    "${INDEX_DIR}/index.ssi"
    "${INDEX_DIR}/index.ctab"
    "${INDEX_DIR}/index.ectab"
    "${INDEX_DIR}/index.refinfo"
    "${INDEX_DIR}/refseq.bin"
    "${INDEX_DIR}/refseq_offsets.json"
)

for FILE in "${REQUIRED_INDEX_FILES[@]}"; do
    if [[ ! -s "$FILE" ]]; then
        echo "ERROR: Expected Salmon index file is missing:"
        echo "$FILE"
        exit 1
    fi
done

echo "Salmon index files verified."

# ------------------------------------------------------------
# Record build summary
# ------------------------------------------------------------

{
    echo "Salmon index build summary"
    echo
    echo "Completed: $(date)"
    echo "Project: $PROJECT"
    echo "Salmon version: $(salmon --version)"
    echo "Threads used: $THREADS"
    echo "K-mer length: 31"
    echo
    echo "Transcriptome:"
    echo "$TRANSCRIPTS_GZ"
    echo
    echo "Genome:"
    echo "$GENOME_GZ"
    echo
    echo "Annotation:"
    echo "${REF_DIR}/gencode.v25.annotation.gtf.gz"
    echo
    echo "Transcript sequences: $TRANSCRIPT_COUNT"
    echo "Genome decoy sequences: $DECOY_COUNT"
    echo "Gentrome sequences: $GENTROME_COUNT"
    echo
    echo "Index directory:"
    echo "$INDEX_DIR"
    echo
    echo "Index size:"
    du -sh "$INDEX_DIR"
    echo
    echo "Index files:"
    find "$INDEX_DIR" \
        -maxdepth 1 \
        -type f \
        -printf '%f\t%s bytes\n' \
        | sort
} > "$SUMMARY_FILE"

echo "============================================================"
echo "Salmon index completed successfully."
echo "Completed: $(date)"
echo "Index: $INDEX_DIR"
echo "Summary: $SUMMARY_FILE"
echo "Log: $BUILD_LOG"
echo "============================================================"
