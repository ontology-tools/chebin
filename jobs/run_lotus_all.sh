#!/bin/bash
#SBATCH --job-name=lotus_all
#SBATCH --output=logs/out/lotus_all%j.out
#SBATCH --error=logs/err/lotus_all%j.err
#SBATCH --partition=cpu
#SBATCH --nodes=1
#SBATCH --ntasks-per-node=1
#SBATCH --cpus-per-task=2
#SBATCH --mem=16GB
#SBATCH --time=48:00:00
#SBATCH --account metabolinkai

# Download all of LOTUS, map every structure to ChEBI (local match, then
# ChEBI Lookup / Chebifier on the API), then index the taxa for the website.
#
# The mapping is resumable: if the job stops (time limit, crash), submit it
# again and it continues where it left off, retrying failed requests. The
# download is skipped when data/lotus/structures.csv already exists, so a
# resubmitted job keeps working on the same LOTUS snapshot. Pass --redownload
# to force a fresh download (already-mapped InChIKeys are still reused).
#
# This is the one-off full mapping (about 2h20 with 10 workers). Each month,
# create_files tops it up instead (lotus/update.py). Pass --remap to map
# everything again, e.g. when the monthly Chebifier model check warns that the
# model behind best_model has changed: the old cache is kept as
# structure_to_chebi.<date>.tsv, and LOTUS is downloaded fresh.
#
# Usage: sbatch jobs/run_lotus_all.sh [--redownload | --remap]
# Extra settings via environment, e.g.:
#   WORKERS=20 SMILES_ORDER=connectivity-first sbatch jobs/run_lotus_all.sh

set -euo pipefail

echo "Running on $(hostname) at $(date)"
START=$(date +%s)

cd /idiap/temp/mcarlsson/chebin/binche2 || exit

# shellcheck source=/dev/null
source .venv/bin/activate

LOTUS_DIR=data/lotus
WORKERS=${WORKERS:-10}
SMILES_ORDER=${SMILES_ORDER:-isomeric-first}

if [[ "${1:-}" == "--remap" && -f "$LOTUS_DIR/structure_to_chebi.tsv" ]]; then
    STAMP=$(date +%Y%m%d)
    for f in structure_to_chebi.tsv structure_to_chebi_manifest.json; do
        if [[ -f "$LOTUS_DIR/$f" ]]; then
            mv "$LOTUS_DIR/$f" "$LOTUS_DIR/${f%.*}.$STAMP.${f##*.}"
        fi
    done
    echo "== Old cache kept as $LOTUS_DIR/structure_to_chebi.$STAMP.tsv"
fi

if [[ "${1:-}" == "--redownload" || "${1:-}" == "--remap" || ! -f "$LOTUS_DIR/structures.csv" ]]; then
    echo "== Downloading all of LOTUS ($(date))"
    python -m chebin.preparing_data.lotus.download_all --out "$LOTUS_DIR"
else
    echo "== Using existing download in $LOTUS_DIR (pass --redownload to refresh)"
fi
echo "== Download step finished after $(($(date +%s) - START)) s"

echo "== Mapping structures to ChEBI ($(date))"
python -m chebin.preparing_data.lotus.map_structures \
    --lotus-dir "$LOTUS_DIR" \
    --workers "$WORKERS" \
    --smiles-order "$SMILES_ORDER"

echo "== Expanding compounds to leaves and indexing taxa ($(date))"
python -m chebin.preparing_data.lotus.compound_table --lotus-dir "$LOTUS_DIR"
python -m chebin.preparing_data.lotus.taxon_index --lotus-dir "$LOTUS_DIR"

END=$(date +%s)
echo "Done at $(date), total $(((END - START) / 3600))h$((((END - START) % 3600) / 60))m"
