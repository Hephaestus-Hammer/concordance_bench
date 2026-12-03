# concordance-bench

Omnibenchmark (`ob`) benchmark measuring concordance between single-cell
pipelines (scanpy, rapids) across runs and seeds, plus resource use per job.
`README.md` has the goals, the repository layout and how to run; read it first.

## Rules

- `analysis/` only reads `out/`; it never writes into the ob output tree.
- `results/` holds only small, committed outputs (summary CSVs, final figures).
- Figures use the omnicol palette (`OMNICOL` in `analysis/figures.py`) for every
  categorical colour, in any figure, report or slide: `#b82033 #fa8e1b #dec03c
  #738c18 #045207 #cf84b2 #425fed #69b09c #81207e #8584be`. Noise floors (seed,
  replicate) stay grey. Orange/yellow and pink/lavender are the pairs closest
  under colour blindness: don't put them next to each other for things to compare.
- Metrics are developed in `analysis/concordance.py` first and become the
  `modules/concordance.py` stage only once proven.
- Every metric is defined in `docs/metrics.md`; every non-default setting is
  justified in `docs/decisions.md`.
- Keep `README.md` in step when the layout or the run commands change.

## Working with ob

- Use the omnibenchmark-* skills in `.claude/skills/` before writing plan YAML,
  modules or running `ob`.
- `ob` is pinned in `pixi.toml` to 0.8.0 plus omnibenchmark#443 (launcher entrypoints,
  git commit `bc6f9e3`); back to a release once #443 is in one. Its CLI changes between releases, so
  check `ob <cmd> --help` in the pixi environment rather than guessing flags.
- `benchmark.yaml` uses `api_version: "0.8.0"`: stage and module ids are letters,
  digits and `_` only, every module gets `--output <id>=<path>` per output, and each
  node has one directory, `<stage>.<module>.<hash>`. The phase 2 plans stay at
  `"0.7.0"` (three directories per node); `analysis/load.py` reads both layouts.
- Stages, outputs and plan parameters are the author's decisions: ask before
  writing them into `benchmark.yaml`.
- Run everything inside the pixi environment (`pixi run <cmd>` or `pixi shell`).
- This repo's own modules (`modules/`, entrypoints in `omnibenchmark.yaml`) are
  referenced from the plan by this repo's URL and a commit. Changing one is two
  commits: the module, then the plan bumped to that commit's SHA. For local
  development, point the module at `url: .` and run with `--dirty`.
- `--filter` bypasses the capability gate: a filter that picks rapids modules runs
  them even on a CPU host. Filters meant for CPU hosts must leave them out.
- The omni-scrna module CLIs reject unknown arguments, so a plan parameter they
  don't define fails the job.

## Open questions

- **Seeds (decided 27/10).** Seeded modules list `random_seed` 0-19 (seed 0
  first); the noise floor is measured one stage at a time through
  `filters/noise-*.yaml` (`all` on one stage, `first` elsewhere). Matched seeds
  across stages are not needed: a seed number means nothing across stages. Every
  `ob run` goes through a filter. Same-seed replicates (non-seed noise such as
  GPU atomics) will be separate `ob run`s into separate output folders, merged in
  `analysis/`, instead of `hao_input`'s `replicate` parameter (Ben's suggestion).
- **Modules on forks.** Every module pins its fork's `bench-0.8` branch: scanpy
  `Hephaestus-Hammer/scanpy` (`baseline-options` + `knn-options` + `pca_solvers` +
  `profiling`), rapids `Hephaestus-Hammer/rapids-singlecell` (`knn-weights` + `main`'s input
  formats + `profiling`), Seurat `Hephaestus-Hammer/seurat` (`main` + `knn-stage` +
  `profiling`), brisc `Hephaestus-Hammer/brisc` (omni-scrna's `70420ca` + `knn-connectivities`
  + `profiling`). `baseline-options` adds `covariance_eigh`, `--transformer`, `--n_iterations`, `--blas_threads`
  and load/compute/write phases to omni-scrna/scanpy, with upstream's defaults. Move them back to `omni-scrna/scanpy`
  once those are merged upstream. The fork's `knn.py` and `cluster.py` have
  `--blas_threads` too, so every baseline stage runs with 1 BLAS thread.
- **Environment pinning.** The module environments are pixi environments
  (`[feature.data|scanpy|rapids]` in `pixi.toml`), locked in `pixi.lock`.
  `envs/<env>.yml`, which ob reads, are generated from the lock with
  `pixi run lock-envs`: exact conda builds and PyPI versions. Change a dependency
  in `pixi.toml`, then `pixi lock` and `pixi run lock-envs`; never edit `envs/`.
  rapids-singlecell is 0.18.1, newer than the module's 0.16.1 pin
  (`docs/decisions.md`).
- **Resource traces.** The plans reference every PCA, kNN and Leiden module at its
  `-prof` entrypoint (`pca-prof`, `knn-prof`, `cluster-prof`): `denet --json run <script>`
  in the fork's `omnibenchmark.yaml`, so the trace is in the job's log
  (`out/.logs/<rule>.log`); `analysis/resources.trace_path()` finds it from the Snakefile
  (older runs: `<output_dir>/denet.jsonl`). Changing a module means changing its
  `repository.commit`. Jobs without a trace fall back to Snakemake's `performance.txt`
  (sparse sampling: lower bounds).
