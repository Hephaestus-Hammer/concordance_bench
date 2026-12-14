#!/bin/bash
#SBATCH --job-name=scaling-on-scanpy
#SBATCH --output=slurm-logs/%x-%j.log
#SBATCH --nodelist=rolandgarros
#SBATCH --cpus-per-task=8
#SBATCH --mem=32G
#SBATCH --time=1-00:00:00
# Scaling-on rerun, scanpy pipelines (baseline scanpy-defaults tuned-cpu): CPU only. Same node as the unscaled runs
# (rolandgarros, 8 cores), so their times compare. Submitted by submit.sh, which writes the
# plan and filters and chains this job after the previous one; to rerun it alone:
#   sbatch scripts/slurm/scaling-on/scanpy.sh
source scripts/slurm/scaling-on/common.sh
run_pipelines baseline scanpy-defaults tuned-cpu
