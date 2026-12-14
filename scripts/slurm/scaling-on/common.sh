# Shared by the scaling-on job scripts (scanpy.sh, seurat.sh, brisc.sh, rapids.sh, analysis.sh).
# Sourced, not run. Everything happens from the repository root.
set -euo pipefail
cd "${SLURM_SUBMIT_DIR:-$(git rev-parse --show-toplevel)}"

PLAN=benchmark-phase2-scaled.yaml
FILTERS=filters/phase2-scaled
PREFIX=out-phase2_scaled_float64_L4_8core     # + _rep1 .. _rep3
RESULTS=results/phase2_scaled_float64_L4_8core
REPS="${REPS:-3}"
CORES="${SLURM_CPUS_PER_TASK:-8}"
MEM_MB="${MEM_MB:-29000}"                     # snakemake's memory budget, under the job's --mem

# run_pipelines <pipeline>...: every seed of each pipeline in every replicate folder. One filter per
# pipeline and seed (scripts/make_filters.py): ob resolves and clones on one core (ob 0.8 races
# when parallel jobs clone the same module), then snakemake runs the jobs on all cores.
run_pipelines() {
    [[ -f "$PLAN" && -d "$FILTERS/pipelines" ]] \
        || { echo "no $PLAN or $FILTERS/pipelines: submit with scripts/slurm/scaling-on/submit.sh" >&2; exit 2; }
    local failed=0 r name f out
    for r in $(seq 1 "$REPS"); do
        out="${PREFIX}_rep${r}"
        for name in "$@"; do
            for f in "$FILTERS"/pipelines/"$name"-seed*.yaml; do
                echo "== $out  $f  ($(date))"
                pixi run ob run "$PLAN" --filter "$f" --out-dir "$out" --dry --cores 1
                if ! (cd "$out" && pixi run --manifest-path ../pixi.toml snakemake --snakefile Snakefile \
                        --use-conda --cores "$CORES" --keep-going --resources mem_mb="$MEM_MB"); then
                    echo "!! failures: $out $f"
                    failed=$((failed + 1))
                fi
            done
        done
    done
    git checkout -q HEAD -- pixi.lock 2>/dev/null || true   # pixi 0.63 rewrites the v7 lock file
    echo "done: $failed filter runs with failures ($(date))"
}
