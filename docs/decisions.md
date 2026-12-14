# Decisions

Why the blessed baseline's settings are what they are, and what the code actually
does. The summary is in the README's *Blessed baseline* section; this is the full
record. Every non-default setting in `benchmark.yaml` gets an entry here.

## Defaults table

"scanpy defaults" is what the `pc_scanpy`, `nn_scanpy` and `cl_scanpy` modules
run now: `omni-scrna/scanpy@b98b70b`'s code paths, through the
`Hephaestus-Hammer/scanpy` fork (same defaults; adds options and phase logging):
`f2dfe37` (`baseline-options`) for PCA and Leiden, `fd16f19` (`knn-options`) for kNN.

| Stage | Setting | scanpy defaults | Blessed | Why |
|---|---|---|---|---|
| PCA | solver | `arpack` | `covariance_eigh` | Direct method: no iterations, tolerance or random start, so the seed has no effect. `arpack` is iterative and seed-dependent. |
| PCA | dtype | float64 (set in the plan) | float64 | |
| kNN | search | exact below 8,192 cells, pynndescent (approximate) above | exact (brute force) at every size | The switch is silent. All three sizes in the plan (10k, 50k, 100k) are above it, so the scanpy-defaults kNN is approximate everywhere. |
| kNN | connectivities | `umap` | `umap` | Deterministic once the neighbours are fixed. |
| Leiden | implementation | igraph | leidenalg | Reproducible per seed; avoids igraph's `n_iterations=-1` bug. |
| Leiden | iterations | 2 | `-1` (until converged) | |
| Leiden | graph | undirected | undirected | Like the GPU implementation. |
| Leiden | resolution | 1.0 | 1.0 | |
| Leiden | seeds | 0 | 0–4 | Different seeds reach different, equally valid partitions; seed-to-seed agreement is the noise floor. |
| All | BLAS threads | inherited from Snakemake (`OMP_NUM_THREADS` = rule threads) | 1 | Multithreaded reductions can change results in the last bits between runs. |
| All | versions | exact builds (`pixi.lock`, `envs/` generated) | exact builds | Same lock for every module, CPU and GPU. |

## Code findings

Checked against the pinned commits.

- **scanpy's exact/approximate kNN threshold is 8,192 cells for euclidean
  distance.** `scanpy/neighbors/__init__.py` (scanpy 1.12.4) uses dense, exact
  distances when `metric == "euclidean" and n_obs < 8192`; otherwise it falls
  back to pynndescent above 4,096 cells. The 4,096 threshold applies only to other
  metrics.
- **`omni-scrna/scanpy` `pca.py` has no `covariance_eigh`.** Its `--solver`
  choices are `arpack`, `randomized` and `full`, although scanpy itself supports
  `svd_solver="covariance_eigh"` for sparse input.
- **`omni-scrna/scanpy` `knn.py` cannot force exact search.** It calls
  `sc.pp.neighbors(..., method=flavor)` with `--n_neighbors`, `--flavor`
  (`umap`/`gauss`) and `--random_seed` only, so the threshold above decides.
- **`omni-scrna/scanpy` `cluster.py` hardcodes `n_iterations=2`** for both
  flavors (lines 84 and 89), with `directed=False`. Only `--resolution`,
  `--random_seed`, `--flavor` and `--partition_type` are exposed.
- **Only `pca.py` exposes `--blas_threads`** (0 = inherit `OMP_NUM_THREADS`) in
  `omni-scrna/scanpy`; `knn.py` and `cluster.py` have no thread setting. Added to
  both in the fork (`fcd967d`); the baseline uses 1 in every stage.

## kNN connectivities (decided 30/11, shelved 03/12)

**Shelved on 03/12:** the `_snn` modules are out of `benchmark.yaml` and its filters. The
SNN weights were the forks' additions, not the libraries' own (native) implementations.
The forks keep `--connectivities` (default `native`, what every module now runs). The
record below is kept for when this comes back.

Every kNN module runs twice on the same neighbours: with its own UMAP weights
(`--connectivities native`, the default; `nn_scanpy`, `nn_baseline`, `nn_rapids`) and
with Seurat's shared-nearest-neighbour graph (`--connectivities snn`; `nn_scanpy_snn`,
`nn_baseline_snn`, `nn_rapids_snn`). Every Leiden module clusters on that
`/connectivities` group, so the pair `X vs X_snn` measures what the weighting alone does
to the partitions, and the `_snn` modules against each other compare libraries' neighbours
under one shared weighting.

- **`snn`** is the same definition in the scanpy and rapids forks and Seurat's kNN in
  phase 2 (brisc's own SNN graph prunes differently): the Jaccard index |N_i ∩ N_j| / |N_i ∪ N_j|
  of the neighbour sets, each cell itself included, k = `n_neighbors`; edges below
  1/15 removed (Seurat's `prune.SNN`, the module default `--snn_prune`); diagonal 1.
  rapids-singlecell's own `method="jaccard"` is PhenoGraph's variant (kNN edges only,
  averaged, unpruned), so the rapids module computes it on the host instead.
- **`umap` is not a third arm**: all three modules already use UMAP weights
  (`flavor: umap`; rapids has only those), so `--connectivities umap` would duplicate
  `native`. scanpy's `gauss` kernel was left out.
- **Separate modules, not a `connectivities: [native, snn]` list**: a filter's `first`
  keeps only a module's first parameter combination, so a list would silently drop
  `snn` from every seed-0 filter. As modules, `first`/`all` keep meaning seed 0/every
  seed, and analysis labels name the weighting by module id.
- **Commits**: the scanpy kNN modules pin `Hephaestus-Hammer/scanpy@fd16f19`
  (`knn-options`): `baseline-options`' `knn.py` plus `--connectivities`. The rapids
  modules pin `Hephaestus-Hammer/rapids-singlecell@6491ffc` (`knn-weights`): the
  previous pin `omni-scrna/rapids-singlecell@29b6614` plus `--output` (api 0.8) and
  `--connectivities`, nothing else.

## api 0.8 (30/11)

`benchmark.yaml` moved to `api_version: "0.8.0"` (ob 0.8.0) on the `api-0.8` branch.
Module ids changed from `-` to `_` (0.8 rejects `-`); filters follow. Under 0.8 every
module gets `--output <id>=<path>`, which a CLI that rejects unknown arguments fails
on, so every module moved to a commit that accepts it: `hao_input` (this repo),
`Hephaestus-Hammer/scanpy@f2dfe37` for PCA and Leiden (was `fcd967d`), and the kNN and
rapids commits above. omni-huggingface already accepted it. `f2dfe37` also carries
changes made on `baseline-options` after `fcd967d`: PCA reads every input format, real
randomized and lanczos solvers (not used here), `knn.py --n_jobs` and the same stored
k (n_neighbors − 1) on every kNN path. So results are not byte-comparable with 0.7 runs.

## brisc: the official omni-scrna/brisc module (decided 30/11)

The phase 2 brisc arm (`pc-brisc`, `nn-brisc`, `cl-brisc`) runs
`omni-scrna/brisc@70420ca` instead of this repository's `modules/brisc/` (removed; the
earlier runs' scripts are at `f6af3b9`). It is referenced directly (`entrypoint: pca`,
`knn`, `cluster`); it has no `-prof` entrypoints, so these jobs have no denet trace or obkit
phases, only Snakemake's `performance.txt` (lower bounds), until the module profiles itself.

- **kNN size: `n_neighbors: 15`**, the cell itself included (14 stored), as every other
  kNN module here, instead of brisc's default of 20 besides the cell (`k: 20` before). The
  arm compares brisc's method at the shared neighbourhood size rather than its default k.
- **Threads:** the module takes `OMP_NUM_THREADS`, which Snakemake sets to the job's
  threads (= the stage's `cores`): 8 for PCA and kNN as before; Leiden serial as before.
- **Dropped options:** `--num_threads` and `--min_shared_neighbors` (brisc's default
  pruning now); neither was set in the plan.
- **Loadings** are recovered with another scaling (`V / sum(E^2)` rather than unit norm).
- **brisc version:** the module is written against 0.2.5 (PyPI); the plan's `envs/brisc.yml`
  keeps 0.2.6 (conda-forge, MKL). Checked: every call it makes exists in 0.2.6, and
  pca → knn → cluster runs end to end on synthetic data.

## Profiling in the modules, not a `stage` wrapper (decided 30/11)

The plans used to run every PCA, kNN and Leiden module through this repository's `stage`
entrypoint (`modules/stage.sh`): the module and its script were plan parameters, and the
wrapper cloned the module and ran the script under the denet CLI. That kept the traces but
hid the real module from ob (provenance named this repository; ob neither fetched nor cached
the module). Now each fork carries the profiling itself, after upstream's convention of a
plain entrypoint plus a `-prof` twin (`pca` / `pca-prof`):

- `pca-prof: prof-pca.py` (and knn, cluster) on each fork's `prof-entrypoints` branch: a file,
  because ob runs an entrypoint as a file path (upstream's `pca-prof: denet pca.py` runs as
  `python3 denet pca.py`). `src/prof.py`, the same in every fork, starts the script paused,
  attaches denet's `ProcessMonitor`, and lets it run: the trace starts at the script's first
  instruction, as under the CLI. stdout and stderr go to `module.log` and through live;
  SIGTERM/SIGINT reach the script; cold numba/CuPy/CUDA caches unless `PROF_CACHE=warm`
  (was `CONCORDANCE_CACHE`).
- denet and obkit are optional: without denet the script runs unprofiled; without obkit
  (`src/phases.py` in the Python forks; Seurat's logger is vendored) no phases are logged.
- Lost against the CLI: denet's host record (`--write-env`), which `analysis/` does not
  read. Commits: scanpy `d15e92f`, rapids `9f55500`, Seurat `1e4b82e`. Every parameter hash
  changed (no `module`/`script`), so the phase 2 filters were regenerated; the float32 plan
  and its filters were regenerated the way `scripts/run_phase2.sbatch` makes them.
- Phase 2 behaviour: scanpy `9dd05b3` -> `d15e92f` adds only the shared readers/writers
  (byte-identical files), `--output`, `--connectivities` (default native) and the optional
  phases; rapids `1d2ff76` -> `9f55500` the same plus the merge of its two branches; Seurat
  `dbffe69` -> `1e4b82e` only the entrypoint files.

## rapids-singlecell version (decided 04/11)

**0.18.1**, the newest release (0.19 is a release candidate), instead of the 0.16.1
that `omni-scrna/rapids-singlecell@29b6614` pins. The code reading of 12/10 was on
0.18.1 too. For the calls the module makes:

- **API:** 0.18 renames `random_state` to `rng` but still accepts `random_state`
  (`_accepts_legacy_random_state`) in `pca`, `neighbors` and `leiden`, which is what
  the module passes. An integer is forwarded to cuML/cuGraph unchanged
  (`_seed_from_rng`), so a seed means the same as in 0.16.1.
- **Defaults on the module's paths are unchanged:** PCA `covariance_eigh` (chosen
  explicitly; Gram matrix accumulated with `atomicAdd`, covariance divided by n, no
  sign fix), kNN `algorithm="brute"`, Leiden cuGraph with `n_iterations=100`,
  `theta=1.0` and float32 weights.
- **Changed in between** (67 commits): the Lanczos and randomized PCA paths (not
  used: 2,000 genes, solver fixed), approximate kNN back ends (not used), variance
  scaling of the uncentred PCA path (not used).
- The module's kNN docstring says the default is CAGRA; the code default is brute
  force in both versions. To confirm on the runs.

The brute-force kNN code in rapids-singlecell is unchanged, but the lock also moves
cuML, cuGraph and CuPy to the versions 0.18.1 resolves (26.10 / 14.2 in the first
lock), which do the actual work. GPU results from before the switch (0.16.1) are
therefore not mixed with later ones.

## Profiling as `denet --json run`, modules on `bench-0.8` (decided 03/12)

omnibenchmark#443 lets an entrypoint start with a launcher command, so each fork's `-prof`
entrypoint is now `denet --json run <script>` (rapids adds `--gpu`) and the `prof-*.py`
wrappers and `src/prof.py` are gone. denet's flags go before `run`; `denet <script>`
fails (`unrecognized subcommand`), tested under ob from #443. The trace goes to stdout,
hence to the job's log, because a launcher cannot name a per-job file: ob quotes
`$OUTPUT_DIR` in it, and a relative path lands in the module checkout that all jobs at a
commit share. `analysis/resources.trace_path()` maps a node to its log through the
Snakefile. Lost against the wrappers: the per-job cold compilation caches
(`PROF_CACHE`) and `module.log`.

ob is pinned to #443's head (`bc6f9e3`, 0.8.0.post10) until it is released. Each fork's
`bench-0.8` branch merges the branches the plans need, with the profiling: scanpy
`df1ff1b`, rapids `085ded9`, Seurat `0ebca72`, brisc `9ad6b5c`. With `pca_solvers`
(library PCA only): `covariance_eigh` takes no `--random_seed` (dropped from
pc_baseline / pc-baseline), scanpy's `randomized` needs `--dense true` (added to
pc-randomized), and pc-lanczos is dropped (scanpy has no Lanczos solver; rapids'
pc-rapids-lanczos stays). rapids and brisc envs gain `python-igraph` (kNN SNN through
igraph), brisc `umap-learn`; `envs/brisc.yml` and `envs/seurat.yml` are now generated
from the lock like the others. Phase 2 filters regenerated.

## Seeds: 5 instead of 20 (decided 04/12)

Every seeded module in `benchmark.yaml` (arpack PCA, pynndescent kNN, every Leiden) lists
seeds 0-4 instead of 0-19: the 20-seed plan was estimated at 45 days on one GPU node.
Seed 0 still comes first, so `first` in the filters is unchanged.

## brisc in phase 1 (decided 05/12)

`benchmark.yaml` gains `pc_brisc`, `nn_brisc` and `cl_brisc`: the phase 2 brisc modules (the
Hephaestus-Hammer/brisc fork, `bench-0.8`, at its `-prof` entrypoints) with phase 1's settings,
seeds 0-4 and Leiden resolution 1.0. brisc runs with its own defaults: genes scaled to unit
variance and float32 in the PCA (no switch for either), IVF neighbours, its Jaccard SNN graph as
the connectivities (brisc's native weights), its serial Leiden. Each filter gives the brisc
modules the scanpy module's pick in the same stage. Every module consumes every upstream
output, so the full plan grows from 1,212 to 5,847 jobs (64 combinations per size, 27 on a
CPU host).

## Leiden on two fixed graphs: scanpy's kNN, Seurat's SNN (decided 07/12)

The Clustering tab of the Phase 2 report has two subtabs, one per input graph, both built by the
libraries' own code: **kNN graph**, every Leiden implementation on `nn-baseline` (scanpy's
`neighbors`, exact neighbours, UMAP weights; `slice-cluster`, unchanged), and **SNN graph**,
every Leiden implementation on `nn-seurat` (Seurat's `FindNeighbors`, annoy, k 20, SNN pruned at
1/15) at seed 0 (`slice-cluster-snn`, new in `scripts/make_filters.py`). No change to
`benchmark-phase2.yaml`: the cluster stage already takes every kNN output; only the filter picks
which run.

- **Not the forks' SNN**: the `--connectivities snn` weights (shelved 03/12) are our code, not
  the libraries'; Seurat's graph is Seurat's own.
- **Across the subtabs more than the weighting differs**: k (20 against 15) and the neighbour
  search (annoy against exact). Within a subtab every implementation sees an identical graph.
- **Modularity on the graph the run clustered** for the SNN subtab (`modularity_own` in
  `analysis/phase2.py`): scoring it on the exact kNN graph would rank it on an objective it never
  optimised. Every other tab keeps modularity on the exact kNN graph, so earlier numbers do not
  move.
- **Oracle resolution per graph**: the SNN subtab reads each implementation at its own oracle
  resolution on that graph, and its concordance at the baseline Leiden's oracle on that graph;
  resolution 1 does not mean the same granularity on an SNN graph as on UMAP weights.
- In the TSVs the subtab is `stage`/`tab` `cluster-snn` (stages, stage_concordance, obs,
  celltypes); `cluster` is the kNN graph, as before.


## No scaling before PCA, anywhere (decided 09/12)

Every PCA module mean-centres the genes and none scales them to unit variance. In the phase 2
report, seurat-defaults and brisc-defaults (the two pipelines that scaled) beat every other
pipeline by about 0.1 ARI at the oracle resolution, while no single stage of theirs did: their PCA
with the baseline graph, or their graph with the baseline PCA, scored like the baseline. Scaling
plus a shared-nearest-neighbour graph, and the reference labels' own Seurat workflow, are the likely
cause. Scaling for everyone would have meant choosing how (clip at 10, as Seurat's ScaleData and the
scanpy tutorial do, or not) and rerunning all of phase 2; not scaling keeps scanpy and rapids as they
run and reruns only the Seurat and brisc chains.

- pc-seurat: `scale: "false"` (the module's `ScaleData(do.scale = FALSE)`).
- pc-brisc and phase 1's pc_brisc: `scale: "false"`, the Hephaestus-Hammer/brisc fork's new
  `--scale` on brisc 0.3.0 (`pca(scale=False)`, added upstream in briscverse/brisc f7b9812). The
  fork's default stays scaled and unclipped (`max_value=None`), as it was on brisc 0.2.
- The pipelines keep their names (seurat-defaults, brisc-defaults); the report's pipeline table and
  descriptions say that their PCA is centred only.


## SNN graph comparison removed; Seurat at 15 neighbours (decided 10/12)

The kNN graph / SNN graph comparison (the Clustering tab's SNN graph subtab, 07/12, and the Full
pipeline tab's SNN graph twins, 08/12) is removed: the analysis, the report, the filters
(`slice-cluster-snn`, `slice-cluster-snn-brisc`, `pipelines-snn/`) and the run scripts. It was
added to test whether Seurat's and brisc's lead in accuracy came from their shared-nearest-
neighbour graphs (and from labels made with one). It did not: with scaling off (09/12) the lead
went away, seurat-defaults 0.494 to 0.464 ARI and brisc-defaults 0.484 to 0.427, below the
baseline's 0.477, while swapping Seurat's graph into the other pipelines had changed little. The
difference was the PCA's scaling.

nn-seurat now searches `k: 15` (the cell itself included, so 14 neighbours stored, as every other
kNN module) instead of Seurat's default 20 (19 stored). At 20 its recall of the exact neighbours
and its shared-neighbour agreement were inflated against modules storing 14, and every comparison
on its graph also compared 19 against 14 neighbours. seurat-defaults stays on its SNN graph with
Louvain; only the neighbour count is aligned.

## Scaling on, every pipeline, as a separate run (decided 14/12)

With scaling off everywhere (09/12) the question left is what scaling does when every pipeline
does it, not only Seurat's and brisc's. The seven pipelines are rerun with each gene scaled to
unit variance before PCA, into their own folders (`out-phase2_scaled_float64_L4_8core_rep1..3`)
and report (`results/phase2_scaled_float64_L4_8core`); the main benchmark stays centred only.

- One estimand for all: (X - mean) / sd, not clipped. The scanpy and rapids forks gained
  `pca.py --scale` (sc.pp.scale / rsc.pp.scale with `zero_center=False, max_value=None`, so a
  sparse matrix stays sparse and every solver runs on the input it runs on unscaled; the PCA
  centres). Seurat's ScaleData and brisc 0.3 clip at 10 by default, which needs the centred,
  dense matrix, so Seurat runs with `scale_max: 1e9` and brisc's module never clips. These are
  not exactly the scaled Seurat and brisc runs of 07-09/12, which clipped at 10 (Seurat) and used
  20 neighbours (Seurat).
- `scripts/slurm/scaling-on/`: `make_plan.py` writes `benchmark-phase2-scaled.yaml` from the main
  plan (pipeline PCA modules get `scale: "true"`, the forks are repinned); `submit.sh` writes it
  and its filters, then one Slurm job per library, chained (scanpy, seurat, brisc, rapids,
  analysis), so only the rapids job holds the GPU. Chained, not side by side: they share the
  output folders, where two snakemake runs lock each other out and each ob run rewrites the
  Snakefile.
- The oracle bound in that report comes from the scaled exact PCA, so its accuracy shares are
  not on the same scale as the main report's; compare raw ARI, Jaccard or 1 − NVI across the two.
