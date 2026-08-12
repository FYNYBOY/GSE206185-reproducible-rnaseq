#!/usr/bin/env bash

set -euo pipefail

PROJECT="$(cd "$(dirname "${BASH_SOURCE[0]}")/../.." && pwd)"
INDEX="${PROJECT}/reference/salmon_index_gencode_v25"
FASTQ_DIR="${PROJECT}/data/fastq"
OUT_DIR="${PROJECT}/results/salmon"
LOG_DIR="${PROJECT}/logs/salmon"
SOURCE_DIR="${PROJECT}/results/source_data"

THREADS=$(nproc --ignore=2 2>/dev/null || nproc)

mkdir -p "$OUT_DIR" "$LOG_DIR" "$SOURCE_DIR"

cd "$PROJECT"

RUNS=(
  SRR19662871
  SRR19662872
  SRR19662875
  SRR19662876
  SRR19662881
  SRR19662882
)

for RUN in "${RUNS[@]}"; do

    FASTQ="${FASTQ_DIR}/${RUN}.fastq.gz"
    SAMPLE_OUT="${OUT_DIR}/${RUN}"
    LOG_FILE="${LOG_DIR}/${RUN}_salmon.log"

    echo "============================================================"
    echo "Quantifying ${RUN}"
    echo "Started: $(date)"
    echo "Threads: ${THREADS}"
    echo "============================================================"

    if [[ ! -s "$FASTQ" ]]; then
        echo "ERROR: FASTQ file missing: $FASTQ" >&2
        exit 1
    fi

    if [[ -s "${SAMPLE_OUT}/quant.sf" ]]; then
        echo "${RUN} already has quant.sf; skipping quantification."
    else
        salmon quant \
          --index "$INDEX" \
          --libType A \
          --unmatedReads "$FASTQ" \
          --output "$SAMPLE_OUT" \
          --threads "$THREADS" \
          --seqBias \
          --gcBias \
          --validateMappings \
          2>&1 | tee "$LOG_FILE"
    fi

    REQUIRED_FILES=(
      "${SAMPLE_OUT}/quant.sf"
      "${SAMPLE_OUT}/aux_info/meta_info.json"
      "${SAMPLE_OUT}/cmd_info.json"
      "${SAMPLE_OUT}/lib_format_counts.json"
    )

    for FILE in "${REQUIRED_FILES[@]}"; do
        if [[ ! -s "$FILE" ]]; then
            echo "ERROR: Missing Salmon output: $FILE" >&2
            exit 1
        fi
    done

    python - "$RUN" "$SAMPLE_OUT" <<'PY'
import json
import sys
from pathlib import Path

run = sys.argv[1]
sample_out = Path(sys.argv[2])

with open(sample_out / "aux_info" / "meta_info.json") as f:
    meta = json.load(f)

with open(sample_out / "lib_format_counts.json") as f:
    lib = json.load(f)

print(f"Sample: {run}")
print(f"Processed fragments: {meta.get('num_processed', 'NA')}")
print(f"Mapped fragments: {meta.get('num_mapped', 'NA')}")
print(f"Percent mapped: {meta.get('percent_mapped', 'NA')}")
print(f"Expected format: {lib.get('expected_format', 'NA')}")
print(f"Compatible fragment ratio: {lib.get('compatible_fragment_ratio', 'NA')}")
PY

    echo "${RUN} completed successfully."
    echo

done

python - <<'PY'
import csv
import json
from pathlib import Path

root = Path("results/salmon")
runs = [
    "SRR19662871",
    "SRR19662872",
    "SRR19662875",
    "SRR19662876",
    "SRR19662881",
    "SRR19662882",
]

rows = []

for run in runs:
    sample = root / run

    with open(sample / "aux_info" / "meta_info.json") as f:
        meta = json.load(f)

    with open(sample / "lib_format_counts.json") as f:
        lib = json.load(f)

    rows.append({
        "sra_run": run,
        "num_processed": meta.get("num_processed"),
        "num_mapped": meta.get("num_mapped"),
        "percent_mapped": meta.get("percent_mapped"),
        "num_decoy_fragments": meta.get("num_decoy_fragments"),
        "expected_format": lib.get("expected_format"),
        "compatible_fragment_ratio": lib.get("compatible_fragment_ratio"),
        "num_assigned_fragments": lib.get("num_assigned_fragments"),
    })

output = Path("results/source_data/salmon_quantification_summary.tsv")

with open(output, "w", newline="") as f:
    writer = csv.DictWriter(
        f,
        fieldnames=rows[0].keys(),
        delimiter="\t"
    )
    writer.writeheader()
    writer.writerows(rows)

print(f"Wrote {output}")
PY

echo "============================================================"
echo "All Salmon quantifications completed successfully."
echo "Completed: $(date)"
echo "============================================================"
