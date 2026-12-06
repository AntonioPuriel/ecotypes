#!/bin/bash
#SBATCH --job-name=ecotypes
#SBATCH --partition=standard
#SBATCH --account=uppa
#SBATCH --cpus-per-task=16
#SBATCH --mem=30G
#SBATCH --time=24:00:00
#SBATCH --output=ecotypes_%j.log
#
# ecotypes on the Pyrene cluster (UPPA). 16 cores and 30 GB were enough for 19 species and
# 134 genomes (~50 min). Run from the repository or give the path to it:
#   sbatch slurm/pyrene.sbatch members.tsv OUTDIR
# Settings: config.sh of the repository, or the file in $ECOTYPES_CONFIG.
set -euo pipefail
[ $# -eq 2 ] || { echo "Usage: sbatch slurm/pyrene.sbatch members.tsv OUTDIR"; exit 1; }
REPO=${ECOTYPES_REPO:-$SLURM_SUBMIT_DIR}
[ -x "$REPO/bin/ecotypes_run.sh" ] || { echo "Set ECOTYPES_REPO to the ecotypes repository"; exit 1; }
CONFIG=${ECOTYPES_CONFIG:-$REPO/config.sh}
[ -s "$CONFIG" ] || { echo "Missing $CONFIG (copy config.example.sh)"; exit 1; }
set +u
. "$CONFIG"
set -u
echo "Node: $(hostname); /work: $(du -s --block-size=1G "/work/$USER" 2>/dev/null | cut -f1) GB"
"$REPO/bin/ecotypes_run.sh" "$1" "$2"
