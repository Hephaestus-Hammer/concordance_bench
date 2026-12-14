#!/bin/bash
# Scaling on, in every pipeline: the seven Phase 2 pipelines rerun with each gene scaled to unit
# variance before PCA (not clipped), into their own folders (out-phase2_scaled_float64_L4_8core_rep1..3)
# and report (results/phase2_scaled_float64_L4_8core). Run on the login node, from the repository:
#
#   SCANPY_COMMIT=<sha> RAPIDS_COMMIT=<sha> bash scripts/slurm/scaling-on/submit.sh
#
# SCANPY_COMMIT, RAPIDS_COMMIT: the forks' commits with pca.py --scale (scanpy-scale-option.patch,
# rapids-scale-option.patch, pushed). This writes benchmark-phase2-scaled.yaml and
# filters/phase2-scaled/, then submits one job per library, each after the previous one ends:
#   scanpy (baseline, scanpy-defaults, tuned-cpu) -> seurat -> brisc -> rapids (all-gpu, hybrid, GPU)
#   -> analysis
# so only the rapids job holds the GPU. They run one after another, not side by side, because
# they share the output folders: two snakemake runs in one folder lock each other out, and each
# ob run rewrites the folder's Snakefile.
#
# LIBS="rapids brisc" ...   submit only these (in this order), then the analysis
# NO_PLAN=1 ...             keep the plan and filters already written (a resubmission)
set -euo pipefail
cd "$(git rev-parse --show-toplevel)"
d=scripts/slurm/scaling-on
mkdir -p slurm-logs

if [[ -z "${NO_PLAN:-}" ]]; then
    : "${SCANPY_COMMIT:?set SCANPY_COMMIT to the scanpy fork commit with pca.py --scale}"
    : "${RAPIDS_COMMIT:?set RAPIDS_COMMIT to the rapids-singlecell fork commit with pca.py --scale}"
    pixi run python "$d/make_plan.py" --scanpy_commit "$SCANPY_COMMIT" --rapids_commit "$RAPIDS_COMMIT"
    pixi run python scripts/make_filters.py --plan benchmark-phase2-scaled.yaml --out filters/phase2-scaled
    git checkout -q HEAD -- pixi.lock 2>/dev/null || true
fi
[[ -d filters/phase2-scaled/pipelines ]] || { echo "no filters/phase2-scaled/pipelines" >&2; exit 2; }

prev=""
for lib in ${LIBS:-scanpy seurat brisc rapids}; do
    [[ -f "$d/$lib.sh" ]] || { echo "no $d/$lib.sh" >&2; exit 2; }
    job=$(sbatch --parsable ${prev:+--dependency=afterany:$prev} "$d/$lib.sh")
    echo "$lib: job $job${prev:+ (starts after $prev)}"
    prev=$job
done
job=$(sbatch --parsable ${prev:+--dependency=afterany:$prev} "$d/analysis.sh")
echo "analysis: job $job${prev:+ (starts after $prev)}"
