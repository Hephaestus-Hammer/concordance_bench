#!/usr/bin/env python3
"""Phase 2 tables, per stage and per named pipeline, per dataset and subsample size.

Reads one or several ob output trees of benchmark-phase2.yaml (several = same-seed replicates,
as in report.py) and writes TSVs only; report/phase2.qmd reads them. Definitions are
docs/phase2-plan.md's; in short:

  stage tabs        PCA, kNN, Clustering, each read from its slice: the other stages at the
                    exact baselines, so every difference belongs to that stage. Clustering has
                    two tabs, one per input graph (CLUSTER_TABS), both built by the libraries'
                    own code: "cluster", scanpy's kNN graph with UMAP weights (nn-baseline,
                    exact neighbours); "cluster-snn", Seurat's SNN graph (nn-seurat, seed 0),
                    except brisc's Leiden, on brisc's own SNN graph (nn-brisc, seed 0;
                    CLUSTER_OWN_GRAPH)
  stability         agreement between runs whose seeds differ, within one output folder
  reproducibility   agreement between runs with identical parameters in different folders
  PCA agreement     variance-weighted: the share of one run's top-50 variance the other's
                    subspace holds (concordance.pca_fidelity); fidelity = against the exact
                    solver (pc-baseline); between seeds, averaged over both directions
  kNN agreement     shared neighbours per cell; fidelity = recall of the exact (nn-baseline)
                    neighbours
  accuracy          ARI of the final clusters against the reference labels, also as a share of
                    the range between chance (0) and the oracle bound (the better of logistic
                    regression and 15-NN, cross-validated on the exact embedding)
  resolution        every summary is given at every resolution of the sweep (res_key "0.5",
                    ...) and at the oracle resolution (res_key "oracle"): the resolution with
                    the best median accuracy over seeds (never per seed). At "oracle", stage
                    tabs read downstream results at the *baseline pipeline's* oracle
                    resolution, so a worse PCA or kNN cannot be rescued by another resolution;
                    the Clustering tab and the named pipelines use their own.
  cost              wall time: of a stage's own job in the stage tabs; per answer for the named
                    pipelines always the whole sweep, PCA + kNN + Leiden at every resolution,
                    whatever resolution the accuracy is read at: running a pipeline means
                    sweeping the resolution, so that is what choosing one costs. The first
                    rapids job of a module in a folder is a cold start: flagged, and left out of
                    medians where there are others.
  concordance       between two implementations: the median agreement between their runs
                    against each one's own seed floor (median agreement between its own runs);
                    gap = floor - between. No significance tests.
  named pipelines   baseline, scanpy-defaults, tuned-cpu, all-gpu, hybrid, seurat-defaults,
                    brisc-defaults (PIPELINES), with matched seeds: seed i at every seeded stage.
                    Two graph tabs, like Clustering's: "pipeline", each as it is run (graph
                    "knn"); "pipeline-snn", each with its kNN stage swapped for Seurat's SNN
                    graph (nn-seurat, PIPELINES_SNN; graph "snn"). Time and memory breakdowns
                    are of the pipelines as run only

    python analysis/phase2.py --from_out out-phase2 [out-phase2-rep1 ...] --output_dir results/phase2

Outputs (phase2_<name>.tsv):
  bounds                    dataset x size: cells, labels, chance and oracle bounds
  runs                      every clustering: pipeline, resolution, seeds, folder, ARI, clusters
  jobs                      every job: wall time, memory, cores, GPU, start (resources.runtimes)
  pca, knn                  every PCA / kNN run of its slice: fidelity, wall time, cold start
  pca_pairs, knn_pairs      seed pairs (stability) and replicate pairs (reproducibility)
  stage_concordance         every pair of modules of a stage, per dataset and size, on the
                            stage's own measure (Leiden: ARI, per resolution), against each
                            one's own seed floor; "stage" is the tab (cluster, cluster-snn for Leiden)
  stability, reproducibility  final clusters: per pipeline and resolution (pairs, quartiles)
  stages                    stage x module x dataset x size x res_key: fidelity, stage
                            stability and reproducibility, downstream accuracy and stability,
                            cost: the stage tabs' summary
  answers                   every answer: wall time per stage and in total, cold start; per
                            resolution (scope "single") and for the whole sweep (scope "sweep")
  pca_pcs                   PCA, per pair of implementations (A, B; A == B: its own seeds) and PC:
                            |r| between their scores, median and 10th / 90th percentiles over
                            run pairs in one folder (analysis/pca_metrics.py)
  pca_spectrum              per PCA run and PC, against the exact solver: variance, share of the
                            exact top-k variance, relative eigenvalue error, principal angle
  pca_classic               per PCA run, against the exact solver: largest and median principal
                            angle, loading orthogonality, Procrustes residual, top-k variance ratio
  pipelines                 named pipeline x graph x dataset x size x res_key: accuracy, stability,
                            reproducibility, cost, log10 cost against the fastest
  pipelines_runs            the named pipelines' runs per res_key (accuracy distributions)
  celltypes                 per cell type (reference label): its best-match Jaccard with the
                            clusters and its one-vs-rest ARI and 1 - NVI against that best cluster,
                            medians over seeds, per Clustering module and named
                            pipeline, dataset, size and res_key
  traces                    memory (RAM and GPU, GB) and cores busy over time of one representative job per
                            module (the median wall time) at each dataset's largest size
  time                      where a named pipeline's time goes (the whole sweep): per dataset and size, the median
                            seconds of each segment (startup, gpu_transfer, pca, knn, cluster; io, the
                            load and write phases, listed but left out of the total), from the modules'
                            obkit phases over their denet traces
  obs                       every individual observation behind the medians, for box plots:
                            tab, metric, group (module, pipeline or "A vs B"), dataset,
                            subsample, cells, res_key ("*" where the resolution does not
                            matter), value, cold_start
partitions are compared three ways (EXTRA; columns _jaccard, _nvi): ARI, the symmetric best-match
Jaccard (each cluster's Jaccard index with its best match in the other partition, mean over
clusters, both directions), and 1 - NVI (I / H(joint), the normalised variation of information as
an agreement, 1 for identical partitions);
against the labels also homogeneity and completeness, with the number of clusters alongside, and
modularity on the exact kNN graph at the run's own resolution (how well Leiden optimised); on the
cluster-snn tab, on the graph the run clustered (Seurat's SNN), so that tab is not scored on another
graph's objective.
memory: a job's peak RAM (denet's peak RSS of the process tree) plus its peak GPU memory, in GB;
an answer's peak is the largest of its jobs' (the stages run one after another).
"""

import argparse
import itertools
import os
import shutil
import subprocess
import sys
from pathlib import Path

import numpy as np
import pandas as pd

sys.path.insert(0, str(Path(__file__).parent))
import concordance as cc  # noqa: E402
import pca_metrics  # noqa: E402
import progress  # noqa: E402
import resources as rs  # noqa: E402
from load import REPLICATE_KEYS, index_runs  # noqa: E402

LOG = progress.NULL  # main() swaps in a real Log; tests and importers stay quiet

STAGES = ("pca", "knn", "cluster")
BASELINE = {"pca": "pc-baseline", "knn": "nn-baseline", "cluster": "cl-baseline"}
BASELINE_PIPELINE = " > ".join(BASELINE.values())
# The Clustering tabs: every Leiden implementation on one fixed graph, built by the libraries' own
# code (keep in step with scripts/make_filters.py's slice-cluster and slice-cluster-snn).
CLUSTER_TABS = {"cluster": BASELINE["knn"],  # scanpy's kNN graph, UMAP weights, exact neighbours
                "cluster-snn": "nn-seurat"}  # Seurat's SNN graph (FindNeighbors, annoy, k 20), seed 0
# Leiden implementations that cluster their own library's graph in a tab instead: brisc's Leiden on
# brisc's SNN graph (nn-brisc, seed 0, same exact PCA), not Seurat's.
CLUSTER_OWN_GRAPH = {"cluster-snn": {"cl-brisc": "nn-brisc"}}
# kNN modules that already build an SNN graph: a pipeline on one is its own SNN graph twin.
OWN_SNN = {"nn-seurat", "nn-brisc"}
TABS = (*STAGES, "cluster-snn")  # the stage tabs, in report order
ORACLE = "oracle"  # res_key of the oracle-resolution rows; the others are f"{resolution:g}"
# Partition measures beside ARI (the report's toggle): each column of theirs is the ARI column's
# name + "_" + the measure. Jaccard: best-match, clusters equally weighted; nvi: 1 - NVI.
EXTRA = {"jaccard": cc.jaccard, "nvi": cc.nvi}
PIPELINES = {  # keep in step with scripts/make_filters.py
    "baseline":        ("pc-baseline", "nn-baseline", "cl-baseline"),
    "scanpy-defaults": ("pc-scanpy", "nn-scanpy", "cl-scanpy"),
    "tuned-cpu":       ("pc-randomized", "nn-scanpy-mt", "cl-baseline"),
    "all-gpu":         ("pc-rapids", "nn-rapids", "cl-rapids"),
    "hybrid":          ("pc-rapids", "nn-rapids", "cl-baseline"),
    "seurat-defaults": ("pc-seurat", "nn-seurat", "cl-seurat"),
    "brisc-defaults":  ("pc-brisc", "nn-brisc", "cl-brisc"),
}
# The Full pipeline section's SNN graph tab: every named pipeline with its kNN stage swapped for
# Seurat's SNN graph (nn-seurat), PCA and Leiden its own, matched seeds; the carry-over of the
# Clustering tabs to whole pipelines. A pipeline already on an SNN graph (OWN_SNN: seurat-defaults,
# brisc-defaults) is its own twin. Keep in step with scripts/make_filters.py
# (filters/phase2/pipelines-snn/).
SNN_GRAPH = CLUSTER_TABS["cluster-snn"]
PIPELINES_SNN = {name: (pca, knn if knn in OWN_SNN else SNN_GRAPH, cl) for name, (pca, knn, cl) in PIPELINES.items()}
PIPELINE_TABS = {"pipeline": ("knn", PIPELINES), "pipeline-snn": ("snn", PIPELINES_SNN)}  # obs tab -> graph, pipelines


# ---- identity ------------------------------------------------------------------------

def _seed(node):
    """A node's seed (random_seed/seed), ignoring replicate tags; '' if it has none."""
    return ",".join(f"{v}" for k, v in node.seeds if k not in REPLICATE_KEYS)


def _run_tag(nodes):
    """The output folder a lineage came from (load.index_runs' "run" seed), '' for one folder."""
    return next((str(v) for k, v in nodes[1].params if k == "run"), "") if len(nodes) > 1 else ""


def _node_dir(path, depth_from_file=0):
    """The node directory of an output file, or of its ancestor depth_from_file stages up."""
    d = Path(path).parent
    for _ in range(depth_from_file):
        d = d.parents[2]
    return str(d)


def stage_rows(df, output, stage_index):
    """One row per output of a stage (pca: 2, knn: 3), with its lineage identity."""
    rows = []
    for _, r in df[df["output"] == output].iterrows():
        nodes = r["nodes"]
        if len(nodes) != stage_index + 1:
            continue
        mods = [n.module for n in nodes[2:]]
        rows.append({"dataset": nodes[0].module, "subsample": nodes[1].module, "run": _run_tag(nodes),
                     "module": nodes[-1].module, "seed": _seed(nodes[-1]),
                     "upstream": " > ".join(mods[:-1]), "upstream_seeds": ",".join(_seed(n) for n in nodes[2:-1]),
                     "path": r["path"], "dir": _node_dir(r["path"]), "nodes": nodes})
    return pd.DataFrame(rows)


def clustering_table(df):
    """One row per clustering with its pipeline, resolution, seeds, folder and job directories."""
    rows = []
    for _, r in df[df["output"] == "clusters_tsv"].iterrows():
        nodes = r["nodes"]
        if len(nodes) < 5:
            continue
        data, inp, pca, knn, clu = nodes[:5]
        mods = (pca.module, knn.module, clu.module)
        rows.append({
            "dataset": data.module, "subsample": inp.module, "pca": pca.module, "knn": knn.module,
            "cluster": clu.module, "pipeline": " > ".join(mods),
            "resolution": float(dict(clu.settings).get("resolution", np.nan)),
            "pca_seed": _seed(pca), "knn_seed": _seed(knn), "cluster_seed": _seed(clu),
            "run": _run_tag(nodes), "label": r["label"], "path": r["path"],
            "pca_dir": _node_dir(r["path"], 2), "knn_dir": _node_dir(r["path"], 1), "cluster_dir": _node_dir(r["path"]),
            "varies": ",".join(s for s, m in zip(STAGES, mods) if m != BASELINE[s]) or "none",
        })
    return pd.DataFrame(rows)


# ---- accuracy and bounds ------------------------------------------------------------------

def oracle_bounds(embedding, labels, folds=5, seed=0):
    """{measure: (logistic regression, 15-NN)}, cross-validated, predicting labels from an
    embedding: "ari" and every EXTRA measure."""
    from sklearn.linear_model import LogisticRegression
    from sklearn.model_selection import StratifiedKFold, cross_val_predict
    from sklearn.neighbors import KNeighborsClassifier
    from sklearn.pipeline import make_pipeline
    from sklearn.preprocessing import StandardScaler

    y = np.asarray(labels)
    k = int(min(folds, pd.Series(y).value_counts().min()))  # rare classes: fewer folds
    measures = {"ari": cc.ari, **EXTRA}
    if k < 2:
        return {m: (np.nan, np.nan) for m in measures}
    cv = StratifiedKFold(n_splits=k, shuffle=True, random_state=seed)
    out = {m: [] for m in measures}
    for clf in (make_pipeline(StandardScaler(), LogisticRegression(max_iter=2000)),
                KNeighborsClassifier(n_neighbors=15)):
        pred = cross_val_predict(clf, embedding, y, cv=cv)
        yc, pc = cc.codes(pd.Series(y)), cc.codes(pd.Series(pred))
        for m, f in measures.items():
            out[m].append(f(yc, pc))
    return {m: tuple(v) for m, v in out.items()}


def accuracy(df, runs, celltypes=None, with_bounds=True):
    """Adds ari_truth, jaccard_truth, nvi_truth (1 - NVI), homogeneity, completeness and clusters
    (their number) to runs; returns (runs, bounds). `celltypes`, a list, gets one row per run and
    label: the label's best-match Jaccard with the run's clusters and the one-vs-rest ARI and
    1 - NVI against that best cluster (how well that cell type is recovered).
    with_bounds=False skips the oracle bounds (cross-validated classifiers: slow at 100k cells)."""
    from sklearn.metrics import homogeneity_completeness_v_measure

    runs = runs.copy()
    for c in ("ari_truth", "jaccard_truth", "nvi_truth", "homogeneity", "completeness", "clusters"):
        runs[c] = np.nan
    bounds = []
    truth_rows = df[df["output"] == "rawdata_clusters_truth"]
    emb_rows = df[df["output"] == "embedding_tsv"]
    bar = LOG.bar("clusterings scored", len(runs))
    for (dataset, subsample, run), idx in runs.groupby(["dataset", "subsample", "run"]).groups.items():
        # each folder's own truth file (replicate folders hold identical ones)
        t = truth_rows[[n[0].module == dataset and len(n) > 1 and n[1].module == subsample and _run_tag(n) == run
                        for n in truth_rows["nodes"]]]
        if not len(t):
            continue
        truth = cc.read_truth(t["path"].iloc[0])["truths"]
        order, tc = truth.index, cc.codes(truth)
        names, sizes = pd.factorize(truth.to_numpy())[1], np.bincount(tc)
        for i in idx:
            lab = cc.read_clusters(runs.at[i, "path"]).reindex(order)
            if lab.isna().any():
                raise ValueError(f"cells missing from {runs.at[i, 'path']} relative to the truth file")
            codes = cc.codes(lab)
            runs.at[i, "ari_truth"] = cc.ari(tc, codes)
            jt, jc = cc.jaccard_best_match(tc, codes)
            runs.at[i, "jaccard_truth"] = float((jt.mean() + jc.mean()) / 2)
            runs.at[i, "nvi_truth"] = cc.nvi(tc, codes)
            h, c, _ = homogeneity_completeness_v_measure(tc, codes)
            runs.at[i, "homogeneity"], runs.at[i, "completeness"] = h, c
            runs.at[i, "clusters"] = codes.max() + 1
            bar.tick()
            if celltypes is not None:
                _, ct_ari, ct_nvi = cc.celltype_scores(tc, codes)
                celltypes.extend({"row": i, "label": names[li], "label_cells": int(sizes[li]), "jaccard": float(jt[li]),
                                  "ari": float(ct_ari[li]), "nvi": float(ct_nvi[li])} for li in range(len(names)))
        if not with_bounds or any(b["dataset"] == dataset and b["subsample"] == subsample for b in bounds):
            continue  # one bound per dataset and size, from the first folder
        e = emb_rows[[n[0].module == dataset and n[1].module == subsample and n[-1].module == BASELINE["pca"]
                      for n in emb_rows["nodes"]]]
        e = e if len(e) else emb_rows[[n[0].module == dataset and n[1].module == subsample for n in emb_rows["nodes"]]]
        LOG.say(f"  oracle bounds for {dataset} {subsample} (cross-validated classifiers on {len(truth):,} cells)")
        ob_ = (oracle_bounds(cc.read_embedding(e["path"].iloc[0]).reindex(order).to_numpy(), truth.to_numpy())
               if len(e) else {m: (np.nan, np.nan) for m in ("ari", *EXTRA)})
        best = lambda v: float(np.nanmax(v)) if np.isfinite(v).any() else np.nan  # noqa: E731
        (lr, knn) = ob_["ari"]
        bounds.append({"dataset": dataset, "subsample": subsample, "cells": len(truth),
                       "labels": truth.nunique(), "chance": 0.0, "oracle_logreg": lr, "oracle_knn": knn,
                       "oracle": best([lr, knn]), **{f"oracle_{m}": best(list(ob_[m])) for m in EXTRA}})
    return runs, pd.DataFrame(bounds)


def add_modularity(df, runs):
    """Modularity of every clustering on the exact kNN graph of its folder (the baseline
    kNN's connectivities on the baseline PCA), at the run's own resolution."""
    runs = runs.copy()
    runs["modularity"] = np.nan
    nb = df[df["output"] == "neighbors_h5"]
    bar = LOG.bar("clusterings", len(runs))
    for (d, s, run), idx in runs.groupby(["dataset", "subsample", "run"]).groups.items():
        e = nb[[len(n) >= 4 and n[0].module == d and n[1].module == s and n[2].module == BASELINE["pca"]
                and n[3].module == BASELINE["knn"] and _run_tag(n) == run for n in nb["nodes"]]]
        if not len(e):
            continue
        graph, cells = cc.read_connectivities(e["path"].iloc[0])
        graph = ((graph + graph.T) / 2).tocsr()
        for i in idx:
            bar.tick()
            lab = cc.read_clusters(runs.at[i, "path"]).reindex(cells)
            if lab.isna().any():
                continue
            runs.at[i, "modularity"] = cc.modularity(graph, cc.codes(lab), runs.at[i, "resolution"])
    return runs


def add_modularity_own(df, runs):
    """modularity_own: modularity of the cluster-snn tab's clusterings on the graph they clustered
    (the run's own kNN node: Seurat's SNN, brisc's for cl-brisc), at the run's own resolution; NaN
    for every other run.
    The tab is then not scored on the exact kNN graph's objective, which it never optimised."""
    runs = runs.copy()
    runs["modularity_own"] = np.nan
    sl = cluster_slice(runs, "cluster-snn")
    if not len(sl):
        return runs
    nb = df[df["output"] == "neighbors_h5"]
    graph_of = {_node_dir(p): p for p in nb["path"]}
    bar = LOG.bar("clusterings on the SNN graph", len(sl))
    for kdir, idx in sl.groupby("knn_dir").groups.items():
        if kdir not in graph_of:
            continue
        graph, cells = cc.read_connectivities(graph_of[kdir])
        graph = ((graph + graph.T) / 2).tocsr()
        for i in idx:
            bar.tick()
            lab = cc.read_clusters(runs.at[i, "path"]).reindex(cells)
            if lab.isna().any():
                continue
            runs.at[i, "modularity_own"] = cc.modularity(graph, cc.codes(lab), runs.at[i, "resolution"])
    return runs


def oracle_resolution(g):
    """The resolution with the best median ARI over seeds (ties: the first, lowest)."""
    med = g.groupby("resolution")["ari_truth"].median().dropna()
    return float(med.sort_values(ascending=False, kind="stable").index[0]) if len(med) else np.nan


# ---- stability and reproducibility of the final clusters ------------------------------------

PAIR_COLS = ["pairs", "q25", "median", "q75", "min"]


def _summarise(values):
    q = np.quantile(values, [0.25, 0.5, 0.75])
    return dict(zip(PAIR_COLS, (len(values), q[0], q[1], q[2], float(np.min(values)))))


def pair_obs(runs, key, same_folder):
    """Every pairwise ARI and Jaccard within groups sharing `key`: seeds differ within one folder
    (stability), or identical seeds across folders (reproducibility). One row per pair."""
    seeds = ["pca_seed", "knn_seed", "cluster_seed"]
    out = []
    groups = runs.groupby(key, dropna=False)
    bar = LOG.bar("groups of runs", groups.ngroups)
    for k, g in groups:
        bar.tick()
        if len(g) < 2:
            continue
        order = cc.read_clusters(g["path"].iloc[0]).index
        lab = {p: cc.codes(cc.read_clusters(p).reindex(order)) for p in g["path"]}
        for (_, a), (_, b) in itertools.combinations(g.iterrows(), 2):
            same_seeds = all(a[s] == b[s] for s in seeds)
            if same_folder and (a["run"] != b["run"] or same_seeds):
                continue
            if not same_folder and (a["run"] == b["run"] or not same_seeds):
                continue
            x, y = lab[a["path"]], lab[b["path"]]
            out.append({**dict(zip(key, k)), "value": cc.ari(x, y), **{m: f(x, y) for m, f in EXTRA.items()}})
    return pd.DataFrame(out, columns=[*key, "value", *EXTRA])


def summarise_pairs(obs, key, col="value"):
    """PAIR_COLS of `col` (value = ARI, or an EXTRA measure) per group."""
    rows = [{**dict(zip(key, k)), **_summarise(g[col].to_numpy())} for k, g in obs.groupby(key, dropna=False)]
    return pd.DataFrame(rows, columns=[*key, *PAIR_COLS])


def _pairs(runs, key, same_folder):
    return summarise_pairs(pair_obs(runs, key, same_folder), key)


KEY = ["dataset", "subsample", "pipeline", "resolution"]


def stability(runs):
    return _pairs(runs, KEY, same_folder=True)


def reproducibility(runs):
    return _pairs(runs, KEY, same_folder=False)


# ---- PCA and kNN stages ---------------------------------------------------------------

def pca_stage(df):
    """Per PCA run of the PCA slice: fidelity to the exact solver in its folder; seed and
    replicate pairs of the variance-weighted agreement."""
    t = stage_rows(df, "embedding_tsv", 2)
    load = stage_rows(df, "loadings_tsv", 2)
    if not len(t) or not len(load):
        return t.drop(columns=["nodes"], errors="ignore"), pd.DataFrame()
    t = t.merge(load[["dir", "path"]].rename(columns={"path": "loadings"}), on="dir", how="left")
    cache = {}

    def get(r):
        if r["dir"] not in cache:
            emb = cc.read_embedding(r["path"])
            cache[r["dir"]] = (cc.read_loadings(r["loadings"]), emb.var(axis=0, ddof=1).to_numpy())
        return cache[r["dir"]]

    t["fidelity"] = np.nan
    bar = LOG.bar("PCA runs read", len(t))
    for (d, s, run), g in t.groupby(["dataset", "subsample", "run"]):
        ex = g[g["module"] == BASELINE["pca"]]
        if not len(ex):
            continue
        v_ex, var_ex = get(ex.iloc[0])
        for i, r in g.iterrows():
            bar.tick()
            v, _ = get(r)
            t.at[i, "fidelity"] = cc.pca_fidelity(v_ex.to_numpy(), var_ex, v.reindex(v_ex.index).to_numpy())
    pairs = []
    for (d, s, m), g in t.groupby(["dataset", "subsample", "module"]):
        for (_, a), (_, b) in itertools.combinations(g.iterrows(), 2):
            kind = ("stability" if a["run"] == b["run"] and a["seed"] != b["seed"] else
                    "reproducibility" if a["run"] != b["run"] and a["seed"] == b["seed"] else None)
            if kind:
                (va, la), (vb, lb) = get(a), get(b)
                pairs.append({"dataset": d, "subsample": s, "module": m, "kind": kind,
                              "value": cc.pca_agreement(va.to_numpy(), la, vb.reindex(va.index).to_numpy(), lb)})
    return t.drop(columns=["nodes"]), pd.DataFrame(pairs, columns=["dataset", "subsample", "module", "kind", "value"])


def knn_stage(df):
    """Per kNN run on the exact embedding (the kNN slice): recall of the exact neighbours in its
    folder; seed and replicate pairs of the shared-neighbour fraction."""
    t = stage_rows(df, "neighbors_h5", 3)
    if not len(t):
        return t, pd.DataFrame()
    t = t[t["upstream"] == BASELINE["pca"]].copy()
    near, order = {}, {}

    def get(r):
        key = (r["dataset"], r["subsample"], r["run"])
        if r["dir"] not in near:
            g, cells = cc.read_neighbors(r["path"])
            order.setdefault(key, cells)
            g = cc.align_graph(g, cells, order[key])
            near[r["dir"]] = (g, cc.neighbours_per_cell(g))
        return near[r["dir"]]

    t["fidelity"] = np.nan
    bar = LOG.bar("kNN graphs read", len(t))
    for (d, s, run), g in t.groupby(["dataset", "subsample", "run"]):
        ex = g[g["module"] == BASELINE["knn"]]
        if not len(ex):
            continue
        g_ex, _ = get(ex.iloc[0])
        for i, r in g.iterrows():
            bar.tick()
            t.at[i, "fidelity"] = float(cc.knn_shared_fraction(g_ex, get(r)[0]).mean())
    pairs = []
    for (d, s, m), g in t.groupby(["dataset", "subsample", "module"]):
        for (_, a), (_, b) in itertools.combinations(g.iterrows(), 2):
            kind = ("stability" if a["run"] == b["run"] and a["seed"] != b["seed"] else
                    "reproducibility" if a["run"] != b["run"] and a["seed"] == b["seed"] else None)
            if kind:
                ga, gb = get(a)[0], get(b)[0]
                if a["run"] != b["run"]:  # other folder: align to one cell order
                    gb = cc.align_graph(gb, order[(d, s, b["run"])], order[(d, s, a["run"])])
                pairs.append({"dataset": d, "subsample": s, "module": m, "kind": kind,
                              "value": float(cc.knn_shared_fraction(ga, gb).mean())})
    return t.drop(columns=["nodes"]), pd.DataFrame(pairs, columns=["dataset", "subsample", "module", "kind", "value"])


def res_key(r):
    return ORACLE if isinstance(r, str) else f"{float(r):g}"


def stage_concordance(stage, t, items, sim, by=("dataset", "subsample")):
    """Every pair of modules of one stage, per group (dataset and size; Leiden also resolution):
    the median agreement between their runs against each one's own seed floor, the median
    agreement between its own runs (undefined, not 1, for a module that ran once). Runs are
    compared within one output folder and upstream only.

    Each pair of runs is compared once (memo): a module's seed floor is the same comparisons
    for every module it is paired with, so they are not recomputed per pair. `items` must
    return the same object for the same run (the callers cache them), which the memo keys on;
    the order of the two runs is kept, so an asymmetric `sim` gives what it always did."""
    rows = []
    memo = {}

    def sim_once(x, y):
        key = (id(x), id(y))
        if key not in memo:
            memo[key] = sim(x, y)
        return memo[key]

    for k, g in t.groupby(list(by)):
        # each module's runs per (output folder, upstream), in table order
        mods = {m: {key: [items(r) for _, r in gs.iterrows()]
                    for key, gs in gm.groupby(["run", "upstream"], sort=False, dropna=False)}
                for m, gm in g.groupby("module")}
        for a, b in itertools.combinations(sorted(mods), 2):
            strata = [(mods[a][key], mods[b][key]) for key in sorted(set(mods[a]) & set(mods[b]))]
            if not strata:
                continue
            between = [sim_once(x, y) for ra, rb in strata for x in ra for y in rb]
            within = {side: [sim_once(x, y) for st in strata for x, y in itertools.combinations(st[i], 2)]
                      for side, i in (("A", 0), ("B", 1))}
            med = {side: float(np.median(w)) if w else np.nan for side, w in within.items()}
            bmed = float(np.median(between))
            rows.append({"stage": stage, **dict(zip(by, k)), "A": a, "B": b,
                         "runs A": sum(len(x[0]) for x in strata), "runs B": sum(len(x[1]) for x in strata),
                         "within A median": med["A"], "within B median": med["B"], "between median": bmed,
                         "gap A": med["A"] - bmed, "gap B": med["B"] - bmed,
                         "_between": between, "_within A": within["A"], "_within B": within["B"]})
    return pd.DataFrame(rows)


def pca_concordance(pca):
    cache = {}

    def items(r):
        if r["dir"] not in cache:
            emb = cc.read_embedding(r["path"])
            cache[r["dir"]] = (cc.read_loadings(r["loadings"]), emb.var(axis=0, ddof=1).to_numpy())
        return cache[r["dir"]]

    def sim(x, y):
        return cc.pca_agreement(x[0].to_numpy(), x[1], y[0].reindex(x[0].index).to_numpy(), y[1])

    return stage_concordance("pca", pca, items, sim) if len(pca) else pd.DataFrame()


def knn_concordance(knn):
    cache, order = {}, {}
    per_cell, near = {}, {}  # per graph: neighbours per cell; its k nearest (sorted once, not per pair)

    def items(r):
        if r["dir"] not in cache:
            g, cells = cc.read_neighbors(r["path"])
            key = (r["dataset"], r["subsample"], r["run"])
            order.setdefault(key, cells)
            cache[r["dir"]] = cc.align_graph(g, cells, order[key])
        return cache[r["dir"]]

    def nearest(g, k):
        if (id(g), k) not in near:
            near[(id(g), k)] = cc.nearest(g, k)
        return near[(id(g), k)]

    def sim(x, y):  # = cc.knn_shared_fraction(x, y), with both graphs' nearest neighbours reused
        for g in (x, y):
            if id(g) not in per_cell:
                per_cell[id(g)] = cc.neighbours_per_cell(g)
        k = min(per_cell[id(x)], per_cell[id(y)])
        return float(cc.knn_shared_fraction(x, y, k, nearest(x, k), nearest(y, k)).mean())

    return stage_concordance("knn", knn, items, sim) if len(knn) else pd.DataFrame()


def cluster_graph(runs, tab="cluster"):
    """Per run, the graph its Leiden module clusters in a Clustering tab: the tab's (CLUSTER_TABS),
    or the module's own (CLUSTER_OWN_GRAPH)."""
    own = runs["cluster"].map(CLUSTER_OWN_GRAPH.get(tab, {}))
    return own.astype(object).where(own.notna(), CLUSTER_TABS[tab])


def cluster_slice(runs, tab="cluster"):
    """A Clustering slice: the exact PCA and the tab's graph (CLUSTER_TABS; CLUSTER_OWN_GRAPH for a
    module that clusters its own) at seed 0, every Leiden."""
    sl = runs[(runs["pca"] == BASELINE["pca"]) & (runs["knn"] == cluster_graph(runs, tab))]
    return sl[sl["pca_seed"].isin(["0", ""]) & sl["knn_seed"].isin(["0", ""])]


def cluster_concordance(runs, tab="cluster"):
    """Leiden implementations on a Clustering slice (one graph, CLUSTER_TABS): ARI and Jaccard between
    them at equal resolutions, against each one's seed floor; per resolution, and at res_key "oracle"
    the rows at the baseline Leiden's oracle resolution on that graph. "stage" is the tab."""
    sl = cluster_slice(runs, tab)
    if not len(sl):
        return pd.DataFrame()
    t = sl.assign(module=sl["cluster"], upstream=sl["pca"] + " > " + sl["knn"], dir=sl["cluster_dir"])
    cache, own = {}, {}  # labels per clustering; their integer codes in their own cell order

    def items(r):
        if r["path"] not in cache:
            cache[r["path"]] = cc.read_clusters(r["path"])
        return cache[r["path"]]

    def coded(x, y):
        """codes(x), codes(y.reindex(x.index)): each clustering coded once, not per pair (when
        both list the cells in the same order, as runs on one upstream do, the reindex is a no-op)."""
        for z in (x, y):
            if id(z) not in own:
                own[id(z)] = cc.codes(z)
        b = own[id(y)] if y.index.equals(x.index) else cc.codes(y.reindex(x.index))
        return own[id(x)], b

    def sim(x, y):
        return cc.ari(*coded(x, y))

    def measured(f):
        return lambda x, y: f(*coded(x, y))

    by = ("dataset", "subsample", "resolution")
    c = pd.concat([stage_concordance(tab, t, items, sim, by=by).assign(measure="ari"),
                   *(stage_concordance(tab, t, items, measured(f), by=by).assign(measure=m)
                     for m, f in EXTRA.items())],
                  ignore_index=True)
    if not len(c):
        return c
    c["res_key"] = c["resolution"].map(res_key)
    orc = []
    for (d, s), g in t.groupby(["dataset", "subsample"]):
        base = g[g["cluster"] == BASELINE["cluster"]]
        r = oracle_resolution(base) if len(base) else np.nan
        orc.append(c[(c["dataset"] == d) & (c["subsample"] == s) & (c["resolution"] == r)].assign(res_key=ORACLE))
    return pd.concat([c, *orc], ignore_index=True)


# ---- cost ------------------------------------------------------------------------------

def output_folder(node_dir):
    """The ob output tree a node dir belongs to: everything above its top-level data/ stage dir."""
    parts = Path(node_dir).parts
    return str(Path(*parts[: parts.index("data")])) if "data" in parts else ""


def cold_starts(rt):
    """Job dirs of cold starts: per output folder, the first-started job of each rapids module."""
    if not len(rt) or rt["t0_ms"].isna().all():
        return set()
    gpu = rt.dropna(subset=["t0_ms"])
    gpu = gpu[gpu["module"].str.contains("rapids")].copy()
    if not len(gpu):
        return set()
    gpu["folder"] = gpu["dir"].map(output_folder)
    return set(gpu.loc[gpu.groupby(["folder", "module"])["t0_ms"].idxmin(), "dir"])


def job_memory_gb(rt):
    """Per job dir: peak RAM + peak GPU memory (GB)."""
    if not len(rt):
        return {}
    gpu = rt["gpu_mem_peak_mb"] if "gpu_mem_peak_mb" in rt.columns else 0.0
    mem = (pd.to_numeric(rt["max_rss"], errors="coerce") + pd.to_numeric(gpu, errors="coerce").fillna(0)) / 1024
    return dict(zip(rt["dir"], mem))


def add_cost(t, rt, cold):
    wall = dict(zip(rt["dir"], rt["s"])) if len(rt) else {}
    cpu = dict(zip(rt["dir"], rt["cpu_time"])) if len(rt) else {}
    mem = job_memory_gb(rt)
    t = t.copy()
    t["wall_s"] = [wall.get(d, np.nan) for d in t["dir"]]
    t["cpu_s"] = [cpu.get(d, np.nan) for d in t["dir"]]
    t["mem_gb"] = [mem.get(d, np.nan) for d in t["dir"]]
    t["cold_start"] = [d in cold for d in t["dir"]]
    return t


def warm(x):
    """Leave cold starts out where there are others."""
    return x[~x["cold_start"]] if (~x["cold_start"]).any() else x


def warm_median(x, col="wall_s"):
    w = warm(x)
    return float(w[col].median()) if len(w) else np.nan


def answers(runs, rt, cold):
    """One row per answer and resolution (scope "single": PCA + kNN + one Leiden run) and per
    answer for the whole sweep (scope "sweep": PCA + kNN + Leiden at every resolution)."""
    wall = dict(zip(rt["dir"], rt["s"])) if len(rt) else {}
    cpu = dict(zip(rt["dir"], rt["cpu_time"])) if len(rt) else {}
    mem = job_memory_gb(rt)
    key = ["dataset", "subsample", "pipeline", "pca_seed", "knn_seed", "cluster_seed", "run"]
    out = []

    def row(k, scope, res, cdirs, g):
        dirs = [g["pca_dir"].iloc[0], g["knn_dir"].iloc[0], *cdirs]
        w = [wall.get(d, np.nan) for d in dirs]
        return {**dict(zip(key, k)), "scope": scope, "resolution": res, "resolutions": len(cdirs),
                "pca_s": w[0], "knn_s": w[1], "cluster_s": float(np.sum(w[2:])),
                "wall_s": float(np.sum(w)) if np.isfinite(w).all() else np.nan,
                "cpu_s": float(np.nansum([cpu.get(d, np.nan) for d in dirs])),
                "mem_gb": float(np.nanmax(m)) if np.isfinite(m := [mem.get(d, np.nan) for d in dirs]).any() else np.nan,
                "cold_start": any(d in cold for d in dirs)}

    for k, g in runs.groupby(key, dropna=False):
        out.append(row(k, "sweep", np.nan, list(g["cluster_dir"]), g))
        for res, gr in g.groupby("resolution"):
            out.append(row(k, "single", res, list(gr["cluster_dir"]), g))
    return pd.DataFrame(out)


# ---- where the time goes ---------------------------------------------------------------

# Segments of a job's wall time, from its obkit phases over its denet trace. Reading the input
# and writing the output are left out (the same files for every method; they measure the disk
# and the format, not the method); start-up and GPU transfers stay in, as the price of running
# the method at all.
SEGMENTS = ["startup", "gpu_transfer", "pca", "knn", "cluster"]
IO_PHASES = {"load", "write"}
GPU_PHASES = {"gpu_upload", "gpu_download"}


def segment(stage, phase):
    """A phase's segment: io (left out), startup, gpu_transfer, or the stage's own work."""
    if phase in IO_PHASES:
        return "io"
    if phase in GPU_PHASES:
        return "gpu_transfer"
    if phase == "(unphased)":
        return "startup"
    return stage


def job_segments(rt, ph):
    """{job dir: {segment: seconds}}. A job without phases counts whole as its stage's work."""
    out = {}
    if len(ph):
        for (d, stage), g in ph.groupby(["dir", "stage"]):
            seg = {}
            for _, r in g.iterrows():
                k = segment(stage, r["phase"])
                seg[k] = seg.get(k, 0.0) + float(r["duration_s"])
            out[d] = seg
    for _, r in rt.iterrows():
        if r["dir"] not in out and r["stage"] in STAGES and np.isfinite(r["s"]):
            out[r["dir"]] = {r["stage"]: float(r["s"]), "unphased_job": 1.0}
    return out


def time_breakdown(named, rt, ph, cold, bounds):
    """Per named pipeline, dataset and size: the median seconds of each segment over the
    pipeline's answers, each the whole sweep (PCA + kNN + Leiden at every resolution, as a
    pipeline is run), cold starts left out where there are others. res_key "*": the same at
    every resolution. Long format: one row per segment, io included for reference (not part of
    the bar)."""
    if not len(named):
        return pd.DataFrame()
    segs = job_segments(rt, ph)
    cells = {(b["dataset"], b["subsample"]): b["cells"] for _, b in bounds.iterrows()} if len(bounds) else {}
    key = ["dataset", "subsample", "named", "pca_seed", "knn_seed", "cluster_seed", "run"]
    answers_ = []
    for k, g in named.groupby(key, dropna=False):
        for rk, gr in (("*", g),):
            dirs = [g["pca_dir"].iloc[0], g["knn_dir"].iloc[0], *gr["cluster_dir"]]
            if any(d not in segs for d in dirs):
                continue
            tot = {}
            for d in dirs:
                for sname, v in segs[d].items():
                    tot[sname] = tot.get(sname, 0.0) + v
            answers_.append({**dict(zip(key, k)), "res_key": rk, "cold": any(d in cold for d in dirs),
                             "resolutions": len(gr), **tot})
    a = pd.DataFrame(answers_)
    if not len(a):
        return pd.DataFrame()
    for c in [*SEGMENTS, "io", "unphased_job"]:
        a[c] = a[c].fillna(0.0) if c in a else 0.0
    rows = []
    for (d, sub, name, rk), g in a.groupby(["dataset", "subsample", "named", "res_key"]):
        g = g[~g["cold"]] if (~g["cold"]).any() else g
        base = {"dataset": d, "subsample": sub, "cells": cells.get((d, sub), np.nan), "pipeline": name,
                "res_key": rk, "answers": len(g), "resolutions": int(g["resolutions"].iloc[0]),
                "unphased_jobs": int((g["unphased_job"] > 0).sum())}
        meds = {c: float(g[c].median()) for c in [*SEGMENTS, "io"]}
        total = sum(meds[c] for c in SEGMENTS)
        for c in [*SEGMENTS, "io"]:
            rows.append({**base, "segment": c, "seconds": meds[c],
                         "share": meds[c] / total if total > 0 and c != "io" else np.nan, "total_s": total})
    return pd.DataFrame(rows)


# ---- where the memory goes -------------------------------------------------------------

# The same segments as the time, but memory does not add up: each segment's height is the peak
# reached while the process was in it (RAM: resident set; GPU: the process's own device memory),
# and a pipeline's peak is the largest of them (its stages run one after another, in separate
# processes). Peaks come from denet's samples, so a phase shorter than the sampling interval can
# show no sample (left blank) or miss a brief spike.
# Peaks count only the samples taken inside a segment (resources: rss_in_mb, gpu_in_mb), so a short
# phase does not inherit its neighbour's peak.
MEM_KINDS = {"rss": ("rss_in_mb", "max_rss"), "gpu": ("gpu_in_mb", "gpu_mem_peak_mb")}


def job_memory(rt, ph):
    """{job dir: {segment: {"rss": MB, "gpu": MB}}}, the peak in each segment. A job without phases
    counts whole as its stage's work, at the job's peak."""
    out = {}
    if len(ph):
        for (d, stage), g in ph.groupby(["dir", "stage"]):
            seg = {}
            for _, r in g.iterrows():
                k = segment(stage, r["phase"])
                cur = seg.setdefault(k, {"rss": np.nan, "gpu": np.nan})
                for kind, (col, _) in MEM_KINDS.items():
                    v = float(r[col]) if pd.notna(r[col]) else np.nan
                    cur[kind] = np.nanmax([cur[kind], v]) if np.isfinite(v) else cur[kind]
            out[d] = seg
    for _, r in rt.iterrows():
        if r["dir"] not in out and r["stage"] in STAGES:
            out[r["dir"]] = {r["stage"]: {kind: float(r[col]) if pd.notna(r[col]) else np.nan
                                          for kind, (_, col) in MEM_KINDS.items()},
                             "unphased_job": {"rss": 1.0, "gpu": np.nan}}
    return out


def memory_breakdown(named, rt, ph, cold, bounds):
    """Per named pipeline, dataset and size: the median over the pipeline's answers (each the whole
    sweep, cold starts left out where there are others) of the peak RAM and GPU memory in each
    segment, and of the answer's overall peak (the largest segment, io left out). Long format: one
    row per segment, io included for reference (not part of the peak). MB."""
    if not len(named):
        return pd.DataFrame()
    mem = job_memory(rt, ph)
    cells = {(b["dataset"], b["subsample"]): b["cells"] for _, b in bounds.iterrows()} if len(bounds) else {}
    key = ["dataset", "subsample", "named", "pca_seed", "knn_seed", "cluster_seed", "run"]
    answers_ = []
    for k, g in named.groupby(key, dropna=False):
        dirs = [g["pca_dir"].iloc[0], g["knn_dir"].iloc[0], *g["cluster_dir"]]
        if any(d not in mem for d in dirs):
            continue
        row = {**dict(zip(key, k)), "res_key": "*", "cold": any(d in cold for d in dirs),
               "unphased_job": any("unphased_job" in mem[d] for d in dirs)}
        for sname in [*SEGMENTS, "io"]:
            for kind in MEM_KINDS:
                vals = [mem[d][sname][kind] for d in dirs if sname in mem[d]]
                vals = [v for v in vals if np.isfinite(v)]
                row[f"{sname}:{kind}"] = max(vals) if vals else np.nan
        for kind in MEM_KINDS:
            vals = [row[f"{s_}:{kind}"] for s_ in SEGMENTS if np.isfinite(row[f"{s_}:{kind}"])]
            row[f"peak:{kind}"] = max(vals) if vals else np.nan
        answers_.append(row)
    a = pd.DataFrame(answers_)
    if not len(a):
        return pd.DataFrame()
    rows = []
    for (d, sub, name, rk), g in a.groupby(["dataset", "subsample", "named", "res_key"]):
        g = g[~g["cold"]] if (~g["cold"]).any() else g
        base = {"dataset": d, "subsample": sub, "cells": cells.get((d, sub), np.nan), "pipeline": name,
                "res_key": rk, "answers": len(g), "unphased_jobs": int(g["unphased_job"].sum()),
                "peak_rss_mb": float(g["peak:rss"].median()), "peak_gpu_mb": float(g["peak:gpu"].median())}
        for c in [*SEGMENTS, "io"]:
            rows.append({**base, "segment": c, "rss_mb": float(g[f"{c}:rss"].median()),
                         "gpu_mb": float(g[f"{c}:gpu"].median())})
    return pd.DataFrame(rows)


# ---- summaries -------------------------------------------------------------------------

def _pick(t, col="median", **where):
    if not len(t):
        return np.nan
    m = t
    for k, v in where.items():
        m = m[m[k] == v]
    return float(m[col].iloc[0]) if len(m) else np.nan


RUN_METRICS = ["n_clusters", "homogeneity", "completeness", "modularity"]


def _run_metrics(at):
    """Medians over runs of the label-free and label-based per-run metrics."""
    return {**{f"accuracy_{m}": float(at[f"{m}_truth"].median()) if len(at) else np.nan for m in EXTRA},
            "n_clusters": float(at["clusters"].median()) if len(at) else np.nan,
            **{m: float(at[m].median()) if len(at) and m in at else np.nan for m in RUN_METRICS[1:]}}


def _run_obs(ob, at, *args):
    """Per-run observations: Jaccard and 1 - NVI against the labels, number of clusters,
    homogeneity, completeness, modularity."""
    for m in EXTRA:
        ob(*args[:1], f"accuracy_{m}", *args[1:], at[f"{m}_truth"])
    ob(*args[:1], "n_clusters", *args[1:], at["clusters"])
    for m in RUN_METRICS[1:]:
        if m in at:
            ob(*args[:1], m, *args[1:], at[m])


def _share(ari, oracle):
    return (ari - 0.0) / oracle if np.isfinite(oracle) and oracle > 0 else np.nan


def stages_summary(runs, bounds, pca, pca_pairs, knn, knn_pairs, rt, cold, obs=None, celltypes=None,
                   ct_rows=None):
    """Stage x module x dataset x size x res_key: the stage tabs' numbers. `obs`, a list, gets
    the individual observations behind them; `ct_rows`, a list, the Clustering groups for the
    per-cell-type table (with `celltypes`, the per-run per-label rows from accuracy())."""
    obs = [] if obs is None else obs
    ct_rows = [] if ct_rows is None else ct_rows

    def ob(tab, metric, group, d, s, cells, key, values, cold_flags=None):
        cold_flags = [False] * len(values) if cold_flags is None else list(cold_flags)
        obs.extend({"tab": tab, "metric": metric, "group": group, "dataset": d, "subsample": s,
                    "cells": cells, "res_key": key, "value": float(v), "cold_start": bool(c)}
                   for v, c in zip(values, cold_flags) if np.isfinite(v))
    b = bounds.set_index(["dataset", "subsample"]) if len(bounds) else pd.DataFrame()
    # A stage tab lets only that stage's seed vary: the other stages at the baseline modules
    # and at seed 0, so downstream accuracy and stability measure that stage alone, for the
    # exact baseline row as for the variants.
    # The Clustering tabs (CLUSTER_TABS) are one fixed graph each: cluster_slice.
    other_seeds = {"pca": ("knn_seed", "cluster_seed"), "knn": ("pca_seed", "cluster_seed")}
    sliced = {}
    for stage in TABS:
        if stage in CLUSTER_TABS:
            sl = cluster_slice(runs, stage)
            if stage != "cluster":  # its modularity: on the graph it clustered (add_modularity_own)
                sl = sl.assign(modularity=sl["modularity_own"]) if "modularity_own" in sl else sl
        else:
            sl = runs[runs["varies"].isin(["none", stage])]
            for c in other_seeds[stage]:
                sl = sl[sl[c].isin(["0", ""])]
        so, ro = pair_obs(sl, KEY, True), pair_obs(sl, KEY, False)
        sliced[stage] = (sl, summarise_pairs(so, KEY), summarise_pairs(ro, KEY), so, ro,
                         {m: (summarise_pairs(so, KEY, m), summarise_pairs(ro, KEY, m)) for m in EXTRA})
    grid = sorted(runs["resolution"].dropna().unique())
    rows = []
    for (d, s), g in runs.groupby(["dataset", "subsample"]):
        oracle = b.at[(d, s), "oracle"] if (d, s) in b.index else np.nan
        base = g[g["pipeline"] == BASELINE_PIPELINE]
        res_base = oracle_resolution(base) if len(base) else np.nan
        for stage in TABS:
            sl_all, stab, repro, so, ro, extra = sliced[stage]
            cells = b.at[(d, s), "cells"] if (d, s) in b.index else np.nan
            sl = sl_all[(sl_all["dataset"] == d) & (sl_all["subsample"] == s)]
            clustering = stage in CLUSTER_TABS
            for module, gm in sl.groupby("cluster" if clustering else stage):
                pipeline = gm["pipeline"].iloc[0]
                own = {"fidelity": np.nan, "stage_stability": np.nan, "stage_reproducibility": np.nan,
                       "cost_s": np.nan, "cpu_s": np.nan, "mem_gb": np.nan}
                if stage in ("pca", "knn"):
                    st, pairs = (pca, pca_pairs) if stage == "pca" else (knn, knn_pairs)
                    r = st[(st["dataset"] == d) & (st["subsample"] == s) & (st["module"] == module)] if len(st) else st
                    p = pairs[(pairs["dataset"] == d) & (pairs["subsample"] == s) & (pairs["module"] == module)] if len(pairs) else pairs
                    own = {"fidelity": float(r["fidelity"].median()) if len(r) else np.nan,
                           "stage_stability": float(p[p["kind"] == "stability"]["value"].median()) if len(p) else np.nan,
                           "stage_reproducibility": float(p[p["kind"] == "reproducibility"]["value"].median()) if len(p) else np.nan,
                           "cost_s": warm_median(r) if len(r) else np.nan,
                           "cpu_s": warm_median(r, "cpu_s") if len(r) else np.nan,
                           "mem_gb": warm_median(r, "mem_gb") if len(r) else np.nan}
                    if len(r):
                        ob(stage, "fidelity", module, d, s, cells, "*", r["fidelity"])
                        w = warm(r)
                        ob(stage, "cost_s", module, d, s, cells, "*", w["wall_s"], w["cold_start"])
                        ob(stage, "cpu_s", module, d, s, cells, "*", w["cpu_s"], w["cold_start"])
                        ob(stage, "mem_gb", module, d, s, cells, "*", w["mem_gb"], w["cold_start"])
                    if len(p):
                        ob(stage, "stage_stability", module, d, s, cells, "*", p.loc[p["kind"] == "stability", "value"])
                        ob(stage, "stage_reproducibility", module, d, s, cells, "*", p.loc[p["kind"] == "reproducibility", "value"])
                choices = [(ORACLE, res_base if not clustering else oracle_resolution(gm),
                            "baseline oracle" if not clustering else "own oracle")]
                choices += [(res_key(x), x, "fixed") for x in grid]
                for key, res, rule in choices:
                    at = gm[gm["resolution"] == res]
                    row = {"stage": stage, "module": module, "dataset": d, "subsample": s,
                           "cells": b.at[(d, s), "cells"] if (d, s) in b.index else np.nan,
                           "res_key": key, "resolution": res, "resolution_rule": rule,
                           "accuracy_ari": float(at["ari_truth"].median()) if len(at) else np.nan,
                           "accuracy_share": _share(float(at["ari_truth"].median()), oracle) if len(at) else np.nan,
                           "downstream_stability": _pick(stab, dataset=d, subsample=s, pipeline=pipeline, resolution=res),
                           "downstream_stability_min": _pick(stab, "min", dataset=d, subsample=s, pipeline=pipeline, resolution=res),
                           "downstream_reproducibility": _pick(repro, dataset=d, subsample=s, pipeline=pipeline, resolution=res),
                           **{f"downstream_{kind}_{m}": _pick(pairs_[i_], dataset=d, subsample=s, pipeline=pipeline,
                                                               resolution=res)
                              for m, pairs_ in extra.items()
                              for i_, kind in enumerate(("stability", "reproducibility"))},
                           **_run_metrics(at), **own}
                    ds = so[(so["dataset"] == d) & (so["subsample"] == s) & (so["pipeline"] == pipeline) & (so["resolution"] == res)]
                    dr = ro[(ro["dataset"] == d) & (ro["subsample"] == s) & (ro["pipeline"] == pipeline) & (ro["resolution"] == res)]
                    ob(stage, "accuracy_share", module, d, s, cells, key, [_share(x, oracle) for x in at["ari_truth"]])
                    ob(stage, "downstream_stability", module, d, s, cells, key, ds["value"])
                    ob(stage, "downstream_reproducibility", module, d, s, cells, key, dr["value"])
                    for m in EXTRA:
                        ob(stage, f"downstream_stability_{m}", module, d, s, cells, key, ds[m])
                        ob(stage, f"downstream_reproducibility_{m}", module, d, s, cells, key, dr[m])
                    _run_obs(ob, at, stage, module, d, s, cells, key)
                    if celltypes is not None and len(celltypes) and clustering:
                        ct_rows.append((stage, module, d, s, cells, key, at.index))
                    if clustering:
                        jobs = add_cost(at.rename(columns={"cluster_dir": "dir"})[["dir"]], rt, cold)
                        row.update({"stage_stability": row["downstream_stability"],
                                    "stage_reproducibility": row["downstream_reproducibility"],
                                    "cost_s": warm_median(jobs) if len(jobs) else np.nan,  # one Leiden run
                                    "cpu_s": warm_median(jobs, "cpu_s") if len(jobs) else np.nan,
                                    "mem_gb": warm_median(jobs, "mem_gb") if len(jobs) else np.nan})
                        if len(jobs):
                            w = warm(jobs)
                            ob(stage, "cost_s", module, d, s, cells, key, w["wall_s"], w["cold_start"])
                            ob(stage, "cpu_s", module, d, s, cells, key, w["cpu_s"], w["cold_start"])
                            ob(stage, "mem_gb", module, d, s, cells, key, w["mem_gb"], w["cold_start"])
                    rows.append(row)
    return pd.DataFrame(rows)


def _pick_j(po, d, s, pipeline, res, col="jaccard"):
    """Median of an EXTRA measure (col) over the pairs of one pipeline, dataset, size and resolution."""
    if po is None or not len(po):
        return np.nan
    v = po[(po["dataset"] == d) & (po["subsample"] == s) & (po["pipeline"] == pipeline) & (po["resolution"] == res)]
    return float(v[col].median()) if len(v) else np.nan


def _mean_pairs(po, d, s, pipeline, res, col):
    """Mean over the same-seed pairs (reproducibility) of one pipeline, dataset, size and
    resolution; NaN without replicate folders."""
    if po is None or not len(po):
        return np.nan
    v = po[(po["dataset"] == d) & (po["subsample"] == s) & (po["pipeline"] == pipeline) & (po["resolution"] == res)]
    return float(v[col].mean()) if len(v) else np.nan


def celltype_table(runs, celltypes, ct_rows):
    """Per cell type: its best-match Jaccard and one-vs-rest ARI and 1 - NVI, medians over the group's runs."""
    if not celltypes or not ct_rows:
        return pd.DataFrame()
    ct = pd.DataFrame(celltypes).set_index("row")
    out = []
    for tab, group, d, s, cells, key, idx in ct_rows:
        g = ct[ct.index.isin(idx)]
        for (label, size), x in g.groupby(["label", "label_cells"]):
            out.append({"tab": tab, "group": group, "dataset": d, "subsample": s, "cells": cells, "res_key": key,
                        "label": label, "label_cells": size, "jaccard": float(x["jaccard"].median()),
                        "ari": float(x["ari"].median()) if "ari" in x else np.nan,
                        "nvi": float(x["nvi"].median()) if "nvi" in x else np.nan, "runs": len(x)})
    return pd.DataFrame(out)


def traces(rt, runs, bounds):
    """Memory and CPU over time of one representative job per stage and module (the median wall
    time) at each dataset's largest size: RAM (process tree) and GPU memory, GB, and cores busy
    (CPU use / 100 %)."""
    if not len(rt) or not len(runs):
        return pd.DataFrame()
    from obkit import prof
    where = {}
    for _, r in runs.iterrows():
        for stage in STAGES:
            where[r[f"{stage}_dir"]] = (r["dataset"], r["subsample"])
    cells = {(r["dataset"], r["subsample"]): r["cells"] for _, r in bounds.iterrows()}
    t = rt[rt["dir"].isin(where) & rt["stage"].isin(STAGES)].dropna(subset=["s"]).copy()
    if not len(t):
        return pd.DataFrame()
    t["dataset"] = [where[x][0] for x in t["dir"]]
    t["subsample"] = [where[x][1] for x in t["dir"]]
    t["cells"] = [cells.get(where[x], np.nan) for x in t["dir"]]
    out = []
    for (d, stage, module), g in t.groupby(["dataset", "stage", "module"]):
        g = g[g["cells"] == g["cells"].max()]
        r = g.iloc[int(np.argmin((g["s"] - g["s"].median()).abs().to_numpy()))]
        path = rs.trace_path(r["dir"])
        tr = prof.load_denet(path) if path is not None else None
        if not tr or not tr["samples"]:
            continue
        for smp in tr["samples"]:
            gb = smp.get("gpu_mem_bytes")
            out.append({"dataset": d, "subsample": r["subsample"], "cells": r["cells"], "stage": stage,
                        "module": module, "t_s": (smp["ts_ms"] - tr["t0_ms"]) / 1000.0,
                        "ram_gb": smp["mem_rss_kb"] / 1024 ** 2, "gpu_gb": gb / 1024 ** 3 if gb is not None else np.nan,
                        "cores": smp["cpu_usage"] / 100.0})
    return pd.DataFrame(out)


def named_pipeline_runs(runs, pipelines=PIPELINES):
    """The named pipelines' runs with matched seeds (seed i at every seeded stage), tagged;
    pipelines=PIPELINES_SNN for their SNN graph twins."""
    seeded = {m for col, scol in (("pca", "pca_seed"), ("knn", "knn_seed"), ("cluster", "cluster_seed"))
              for m, g in runs.groupby(col) if g[scol].nunique() > 1}
    out = []
    for name, mods in pipelines.items():
        g = runs[(runs["pca"] == mods[0]) & (runs["knn"] == mods[1]) & (runs["cluster"] == mods[2])]
        for i, r in g.iterrows():
            s = {r[sc] for m, sc in zip(mods, ("pca_seed", "knn_seed", "cluster_seed")) if m in seeded}
            if len(s) <= 1:
                out.append((i, name))
    t = runs.loc[[i for i, _ in out]].copy()
    t["named"] = [n for _, n in out]
    return t


def pipelines_summary(named, bounds, stab, repro, ans, stab_obs=None, repro_obs=None, obs=None, ct_rows=None,
                      tab="pipeline"):
    """Named pipeline x dataset x size x res_key. The cost of an answer is always the whole sweep
    (PCA + kNN + Leiden at every resolution): a pipeline is run with a resolution sweep, so
    that is its cost at whatever resolution its accuracy is read. tab: "pipeline" (as run) or
    "pipeline-snn" (the SNN graph twins), the obs and cell-type tab, and the "graph" column."""
    graph = PIPELINE_TABS[tab][0]
    b = bounds.set_index(["dataset", "subsample"]) if len(bounds) else pd.DataFrame()
    grid = sorted(named["resolution"].dropna().unique()) if len(named) else []
    rows, at_res = [], []
    for (d, s, name), g in named.groupby(["dataset", "subsample", "named"]):
        oracle = b.at[(d, s), "oracle"] if (d, s) in b.index else np.nan
        pipeline = g["pipeline"].iloc[0]
        keys = set(zip(g["pca_seed"], g["knn_seed"], g["cluster_seed"], g["run"]))
        a = ans[(ans["dataset"] == d) & (ans["subsample"] == s) & (ans["pipeline"] == pipeline)]
        a = a[[k in keys for k in zip(a["pca_seed"], a["knn_seed"], a["cluster_seed"], a["run"])]]
        choices = [(ORACLE, oracle_resolution(g))] + [(res_key(x), x) for x in grid]
        for key, res in choices:
            at = g[g["resolution"] == res]
            if not len(at):
                continue
            c = a[a["scope"] == "sweep"]  # the whole sweep, at every res_key
            if obs is not None:
                cells = b.at[(d, s), "cells"] if (d, s) in b.index else np.nan
                base = {"tab": tab, "group": name, "dataset": d, "subsample": s, "cells": cells, "res_key": key}
                obs.extend({**base, "metric": "accuracy_share", "value": _share(x, oracle), "cold_start": False}
                           for x in at["ari_truth"])
                for metric, po in (("stability", stab_obs), ("reproducibility", repro_obs)):
                    if po is not None and len(po):
                        v = po[(po["dataset"] == d) & (po["subsample"] == s) & (po["pipeline"] == pipeline)
                               & (po["resolution"] == res)]
                        obs.extend({**base, "metric": metric, "value": float(x), "cold_start": False} for x in v["value"])
                        for m in EXTRA:
                            obs.extend({**base, "metric": f"{metric}_{m}", "value": float(x), "cold_start": False}
                                       for x in v[m])
                for metric, col in (*((f"accuracy_{m}", f"{m}_truth") for m in EXTRA), ("n_clusters", "clusters"),
                                    *((m, m) for m in RUN_METRICS[1:])):
                    if col in at:
                        obs.extend({**base, "metric": metric, "value": float(x), "cold_start": False}
                                   for x in at[col] if np.isfinite(x))
                if ct_rows is not None:
                    ct_rows.append((tab, name, d, s, cells, key, at.index))
                w = warm(c) if len(c) else c
                for metric, col in (("cost_s", "wall_s"), ("cpu_s", "cpu_s"), ("mem_gb", "mem_gb")):
                    obs.extend({**base, "metric": metric, "value": float(x), "cold_start": bool(cs)}
                               for x, cs in zip(w[col], w["cold_start"]) if np.isfinite(x))
            rows.append({"dataset": d, "subsample": s,
                         "cells": b.at[(d, s), "cells"] if (d, s) in b.index else np.nan,
                         "pipeline": name, "graph": graph, "modules": pipeline, "res_key": key,
                         "resolution": res,
                         "runs": len(at), "accuracy_ari": float(at["ari_truth"].median()),
                         "accuracy_q10": float(at["ari_truth"].quantile(0.1)),
                         "accuracy_q90": float(at["ari_truth"].quantile(0.9)),
                         "accuracy_share": _share(float(at["ari_truth"].median()), oracle),
                         "stability": _pick(stab, dataset=d, subsample=s, pipeline=pipeline, resolution=res),
                         "stability_min": _pick(stab, "min", dataset=d, subsample=s, pipeline=pipeline, resolution=res),
                         "reproducibility": _pick(repro, dataset=d, subsample=s, pipeline=pipeline, resolution=res),
                         **{f"stability_{m}": _pick_j(stab_obs, d, s, pipeline, res, m) for m in EXTRA},
                         **{f"reproducibility_{m}": _pick_j(repro_obs, d, s, pipeline, res, m) for m in EXTRA},
                         "reproducibility_mean": _mean_pairs(repro_obs, d, s, pipeline, res, "value"),
                         **{f"reproducibility_{m}_mean": _mean_pairs(repro_obs, d, s, pipeline, res, m)
                            for m in EXTRA},
                         **_run_metrics(at),
                         "cost_s": warm_median(c) if len(c) else np.nan,
                         "cpu_s": warm_median(c, "cpu_s") if len(c) else np.nan,
                         "mem_gb": warm_median(c, "mem_gb") if len(c) else np.nan,
                         "cost_cold_answers": int(c["cold_start"].sum()) if len(c) else 0})
            at_res.append(at.assign(res_key=key, accuracy_share=[_share(x, oracle) for x in at["ari_truth"]]))
    p = pd.DataFrame(rows)
    if len(p):
        p["log10_cost_vs_fastest"] = np.log10(
            p["cost_s"] / p.groupby(["dataset", "subsample", "res_key"])["cost_s"].transform("min"))
    pr = pd.concat(at_res) if at_res else pd.DataFrame()
    return p, pr


def concordance_obs(conc, bounds):
    """The individual agreements behind the concordance medians: "between" per pair of
    implementations, "within" (each one's own seed floor) per implementation."""
    if not len(conc):
        return pd.DataFrame()
    cells = {(r["dataset"], r["subsample"]): r["cells"] for _, r in bounds.iterrows()}
    out = []
    for _, r in conc.iterrows():
        key = r["res_key"] if "res_key" in r and isinstance(r["res_key"], str) else "*"
        base = {"tab": r["stage"], "dataset": r["dataset"], "subsample": r["subsample"],
                "cells": cells.get((r["dataset"], r["subsample"]), np.nan), "res_key": key, "cold_start": False}
        sfx = f'_{r["measure"]}' if r.get("measure") in EXTRA else ""
        out += [{**base, "metric": f"between{sfx}", "group": f'{r["A"]} vs {r["B"]}', "value": v} for v in r["_between"]]
        out += [{**base, "metric": f"within{sfx}", "group": f'{r["A"]} vs {r["B"]}|{r[side]}', "value": v}
                for side, col in (("A", "_within A"), ("B", "_within B")) for v in r[col]]
    return pd.DataFrame(out)


def main():
    p = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    p.add_argument("--from_out", type=Path, nargs="+", required=True)
    p.add_argument("--output_dir", type=Path, default=Path("results/phase2"))
    p.add_argument("--no_report", action="store_true",
                   help="write the TSVs only; skip rendering report/phase2.qmd to HTML")
    args = p.parse_args()

    global LOG
    LOG = progress.Log("phase2", steps=13)
    LOG.say(f"analysing {len(args.from_out)} folder(s): {' '.join(str(f) for f in args.from_out)}")
    with LOG.step("indexing the output folders"):
        df = index_runs(args.from_out)
        runs = clustering_table(df)
        if not len(runs):
            raise SystemExit("no Phase 2 clusterings found (data > input > pca > knn > cluster)")
        LOG.say(f"  {len(df):,} outputs, {len(runs):,} clusterings")
    celltypes = []
    with LOG.step("accuracy against the labels (and the oracle bounds)"):
        runs, bounds = accuracy(df, runs, celltypes)
    with LOG.step("modularity on the exact kNN graph (and on Seurat's SNN graph for its tab)"):
        runs = add_modularity(df, runs)
        runs = add_modularity_own(df, runs)
    with LOG.step("stability: every pair of seeds"):
        stab_obs = pair_obs(runs, KEY, True)
    with LOG.step("reproducibility: same seeds across folders"):
        repro_obs = pair_obs(runs, KEY, False)
        stab, repro = summarise_pairs(stab_obs, KEY), summarise_pairs(repro_obs, KEY)
    with LOG.step("run times, memory and phases (denet, obkit)"):
        rt, _, ph = rs.runtimes(df)
        cold = cold_starts(rt)
        LOG.say(f"  {len(rt):,} jobs")
    with LOG.step("PCA slice: fidelity and agreement"):
        pca, pca_pairs = pca_stage(df)
        pca = add_cost(pca, rt, cold) if len(pca) else pca
    with LOG.step("PCA slice: PC by PC, spectrum, principal angles, Procrustes"):
        pca_pcs, pca_spectrum, pca_classic = pca_metrics.compute(pca, LOG)
    with LOG.step("kNN slice: recall and shared neighbours"):
        knn, knn_pairs = knn_stage(df)
        knn = add_cost(knn, rt, cold) if len(knn) else knn
    with LOG.step("concordance between implementations"):
        stage_conc = pd.concat([pca_concordance(pca), knn_concordance(knn),
                                *(cluster_concordance(runs, tab) for tab in CLUSTER_TABS)], ignore_index=True)
    with LOG.step("stage and pipeline summaries"):
        ans = answers(runs, rt, cold)
        obs, ct_rows = [], []
        stages = stages_summary(runs, bounds, pca, pca_pairs, knn, knn_pairs, rt, cold, obs, celltypes, ct_rows)
        named = named_pipeline_runs(runs)  # as run: the time and memory breakdowns are of these
        pipes, pipe_runs = [], []
        for tab, (graph, pipelines) in PIPELINE_TABS.items():
            p_, pr_ = pipelines_summary(named_pipeline_runs(runs, pipelines), bounds, stab, repro, ans,
                                        stab_obs, repro_obs, obs, ct_rows, tab)
            pipes.append(p_)
            pipe_runs.append(pr_.assign(graph=graph) if len(pr_) else pr_)
        pipes, pipe_runs = pd.concat(pipes, ignore_index=True), pd.concat(pipe_runs)
        cts = celltype_table(runs, celltypes, ct_rows)
        obs = pd.concat([pd.DataFrame(obs), concordance_obs(stage_conc, bounds)], ignore_index=True)
        stage_conc = stage_conc.drop(columns=[c for c in stage_conc.columns if c.startswith("_")])

    out = args.output_dir
    out.mkdir(parents=True, exist_ok=True)
    LOG.i += 1
    LOG.say(f"step {LOG.i}/{LOG.steps}: traces, time and memory breakdowns and the tables in {out}")
    drop = ["path", "pca_dir", "knn_dir", "cluster_dir", "loadings", "dir"]
    tables = {"bounds": bounds, "runs": runs, "jobs": rt, "pca": pca, "pca_pairs": pca_pairs,
              "pca_pcs": pca_pcs, "pca_spectrum": pca_spectrum, "pca_classic": pca_classic, "knn": knn,
              "knn_pairs": knn_pairs, "stability": stab, "reproducibility": repro, "stages": stages,
              "answers": ans, "pipelines": pipes, "pipelines_runs": pipe_runs,
              "stage_concordance": stage_conc, "obs": obs, "celltypes": cts, "traces": traces(rt, runs, bounds),
              "time": time_breakdown(named, rt, ph, cold, bounds),
              "memory": memory_breakdown(named, rt, ph, cold, bounds)}
    for name, t in tables.items():
        t.drop(columns=[c for c in drop if c in t.columns and name != "jobs"]).to_csv(
            out / f"phase2_{name}.tsv", sep="\t", index=False)
    pd.DataFrame({"folder": [Path(f).name for f in args.from_out],
                  "precision": [_folder_part(f, ("float32", "float64")) for f in args.from_out],
                  "format": [_folder_part(f, ("10x", "h5ad", "h5ad-dense")) or "omni" for f in args.from_out],
                  "hardware": [_folder_hardware(f) for f in args.from_out]}).to_csv(
        out / "phase2_folders.tsv", sep="\t", index=False)
    LOG.say(f"  wrote {out}/phase2_*.tsv: {len(runs)} clusterings, {len(stages)} stage rows, "
            f"{len(pipes)} named-pipeline rows")
    if not args.no_report:
        with LOG.step("rendering the report (quarto prints each cell as it runs)"):
            render_report(out)
    LOG.say("finished")


def _folder_part(folder, options):
    name = Path(folder).name
    return next((o for o in options if o in name.split("_")), "")


def _folder_hardware(folder):
    """The hardware tag scripts/hw_tag.sh put in the folder name (<GPU>_<N>core), if any."""
    parts = Path(folder).name.split("_")
    i = next((i for i, x in enumerate(parts) if x.endswith("core") and x[:-4].isdigit()), None)
    return "_".join(parts[i - 1:i + 1]) if i else ""


def render_report(out):
    """Render report/phase2.qmd from the TSVs in `out` to out/phase2.html (needs quarto), and copy the
    .qmd next to it."""
    out = out.resolve()
    qmd = Path(__file__).resolve().parent.parent / "report" / "phase2.qmd"
    subprocess.run(["quarto", "render", str(qmd), "--output-dir", str(out)], check=True,
                   env={**os.environ, "PHASE2_RESULTS": str(out)})
    shutil.copy2(qmd, out / qmd.name)  # the source next to the page it drew
    print(f"wrote {out / 'phase2.html'} and {out / qmd.name}")


if __name__ == "__main__":
    main()
