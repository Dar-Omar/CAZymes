#!/bin/bash
#SBATCH --job-name=extract_tax_prot
#SBATCH --partition=cpu
#SBATCH --cpus-per-task=8
#SBATCH --mem=32G
#SBATCH --time=00:30:00
#SBATCH --output=logs/%x_%j.out

# Extract the sequences of the substrate-annotated CAZymes for taxonomy, and
# split them into chunks of 1,000,000 for mmseqs_prot_array.sh.

# Inputs:  tax_all_ids.txt (one MGYP ID per line), chunks_1071/*.faa.gz
# Outputs: tax_proteins.faa.gz, tax_prot_chunks/*.faa.gz

# Requires seqkit available

set -euo pipefail

# project folder: the submit directory (or one level above scripts/), else from the script location
PROJECT=${SLURM_SUBMIT_DIR:-$(cd "$(dirname "$0")/.." && pwd)}
[ "$(basename "$PROJECT")" = scripts ] && PROJECT=$(dirname "$PROJECT")
cd "$PROJECT"

IDS=${IDS:-tax_all_ids.txt}
CHUNK_DIR=${CHUNK_DIR:-chunks_1071}
OUT=${OUT:-tax_proteins.faa.gz}
SPLIT_DIR=${SPLIT_DIR:-tax_prot_chunks}
THREADS=${SLURM_CPUS_PER_TASK:-8}

command -v seqkit >/dev/null || { echo "seqkit not found (activate its environment first)" >&2; exit 1; }
[ -s "$IDS" ] || { echo "missing $IDS" >&2; exit 1; }
ls "$CHUNK_DIR"/*.faa.gz >/dev/null 2>&1 || { echo "no chunks in $CHUNK_DIR" >&2; exit 1; }

echo "start $(date '+%F %T')"
TMP_OUT="${OUT%.faa.gz}.tmp.faa.gz"
rm -f "$TMP_OUT"
seqkit grep -j "$THREADS" -f "$IDS" "$CHUNK_DIR"/*.faa.gz -o "$TMP_OUT"
mv "$TMP_OUT" "$OUT"

n_ids=$(wc -l < "$IDS")
n_seq=$(seqkit stats -T "$OUT" | tail -1 | cut -f4)
echo "extracted: $n_seq of $n_ids"
[ "$n_seq" -eq "$n_ids" ] || echo "WARNING: extracted count differs from the number of IDs" >&2

rm -rf "$SPLIT_DIR" "$SPLIT_DIR.tmp"
seqkit split2 -s 1000000 -O "$SPLIT_DIR.tmp" "$OUT"
mv "$SPLIT_DIR.tmp" "$SPLIT_DIR"
echo "chunks: $(ls "$SPLIT_DIR"/*.faa.gz | wc -l)"
echo "done $(date '+%F %T')"
