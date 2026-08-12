#!/usr/bin/env bash
set -euo pipefail

PROJECT="$(cd "$(dirname "${BASH_SOURCE[0]}")/../.." && pwd)"
REF="${PROJECT}/reference/gencode_v25"
LOG="${PROJECT}/logs/reference"

BASE_URL="https://ftp.ebi.ac.uk/pub/databases/gencode/Gencode_human/release_25"

mkdir -p "$REF" "$LOG"
cd "$REF"

FILES=(
  "gencode.v25.transcripts.fa.gz"
  "gencode.v25.annotation.gtf.gz"
  "GRCh38.primary_assembly.genome.fa.gz"
)

for FILE in "${FILES[@]}"; do
    if [[ -s "$FILE" ]]; then
        echo "$FILE already exists; skipping download."
    else
        echo "Downloading $FILE..."
        wget \
          --continue \
          --tries=5 \
          --timeout=60 \
          "${BASE_URL}/${FILE}" \
          2>&1 | tee "${LOG}/${FILE}.download.log"
    fi
done

echo "Testing gzip integrity..."
for FILE in "${FILES[@]}"; do
    gzip -t "$FILE"
    echo "PASS: $FILE"
done

echo "Recording SHA-256 checksums..."
sha256sum "${FILES[@]}" > SHA256SUMS.txt

echo "Recording compressed file sizes..."
du -h "${FILES[@]}" > reference_file_sizes.txt

echo "Counting annotation records..."
zgrep -v '^#' gencode.v25.annotation.gtf.gz |
    awk -F '\t' '
        $3=="gene"       {genes++}
        $3=="transcript" {transcripts++}
        $3=="exon"       {exons++}
        END {
            print "genes\t" genes
            print "transcripts\t" transcripts
            print "exons\t" exons
        }
    ' > gencode_v25_annotation_summary.tsv

echo "Counting transcript sequences..."
zgrep -c '^>' gencode.v25.transcripts.fa.gz \
    > gencode_v25_transcript_count.txt

echo "Reference download completed: $(date)"
