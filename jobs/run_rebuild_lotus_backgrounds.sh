#!/bin/bash
#SBATCH --job-name=rebuild_lotus_bg
#SBATCH --output=logs/out/rebuild_lotus_bg%j.out
#SBATCH --error=logs/err/rebuild_lotus_bg%j.err
#SBATCH --partition=cpu
#SBATCH --nodes=1
#SBATCH --ntasks-per-node=1
#SBATCH --mem=20GB
#SBATCH --time=2:00:00
#SBATCH --account metabolinkai

# Rebuild only the LOTUS-based backgrounds (broad human, Arabidopsis) with the
# current code, reusing the ChEBI and HMDB files in data/. The files it
# overwrites are backed up to data/backup_lotus_backgrounds_<timestamp>/.
#
# Usage: sbatch jobs/run_rebuild_lotus_backgrounds.sh [--no-download]

set -euo pipefail

echo "Running on $(hostname) at $(date)"

cd /idiap/temp/mcarlsson/chebin/binche2 || exit

# shellcheck source=/dev/null
source .venv/bin/activate

python -m chebin.preparing_data.rebuild_lotus_backgrounds "$@"

echo "Done at $(date)"
