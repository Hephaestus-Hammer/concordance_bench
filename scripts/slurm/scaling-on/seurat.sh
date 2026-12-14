#!/bin/bash
#SBATCH --job-name=scaling-on-seurat
#SBATCH --output=slurm-logs/%x-%j.log
#SBATCH --nodelist=rolandgarros
#SBATCH --cpus-per-task=8
#SBATCH --mem=32G
#SBATCH --time=12:00:00
# Scaling-on rerun, seurat pipelines (seurat-defaults): CPU only. Same node as the unscaled runs
# (rolandgarros, 8 cores), so their times compare. Submitted by submit.sh, which writes the
# plan and filters and chains this job after the previous one; to rerun it alone:
#   sbatch scripts/slurm/scaling-on/seurat.sh
source scripts/slurm/scaling-on/common.sh
run_pipelines seurat-defaults
