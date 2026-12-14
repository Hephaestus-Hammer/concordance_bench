#!/bin/bash
#SBATCH --job-name=scaling-on-analysis
#SBATCH --output=slurm-logs/%x-%j.log
#SBATCH --nodelist=rolandgarros
#SBATCH --cpus-per-task=8
#SBATCH --mem=32G
#SBATCH --time=08:00:00
# Tables and report over the three scaling-on folders (CPU only; the render takes about 2 hours).
# Only the pipelines ran, so the Full pipeline tab is the one to read; the stage tabs hold only
# what the baseline pipeline shares with the slices.
source scripts/slurm/scaling-on/common.sh
outs=()
for r in $(seq 1 "$REPS"); do outs+=("${PREFIX}_rep${r}"); done
pixi run python analysis/phase2.py --from_out "${outs[@]}" --output_dir "$RESULTS"
git checkout -q HEAD -- pixi.lock 2>/dev/null || true
