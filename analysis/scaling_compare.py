#!/usr/bin/env python3
"""Scaled against centred-only PCA: does scaling change each pipeline's accuracy by more than seed noise?

Reads phase2_runs.tsv (and phase2_bounds.tsv for the cell counts) from two analysis/phase2.py
results folders: the main run (centred only) and the scaling-on run. For each named pipeline,
dataset, size and accuracy measure (ARI, best-match Jaccard, 1 - NVI against the labels; raw
values, never shares of the oracle, whose bound differs between the two runs):

  - one value per seed: the three replicate folders rerun the same seed and reproduce it almost
    exactly, so they are averaged, not counted as extra observations;
  - the two conditions are compared unpaired (seed i on scaled data shares no randomness with seed
    i on centred data), with an exact permutation test of the difference in means (all C(n1+n2, n1)
    splits; 252 for 5 against 5, so the smallest two-sided p is 2/252 = 0.008);
  - corrected across pipelines and sizes, within each measure and resolution choice, two ways:
    Holm (family-wise error) and Benjamini-Hochberg (false discovery rate). With 5 seeds against 5
    the smallest exact p is 0.008, so over 35 tests Holm can never go below 0.28: it cannot flag
    anything. Benjamini-Hochberg can, when many comparisons separate cleanly. More seeds is the
    real fix (10 against 10: smallest p 1.1e-5);
  - the effect size beside it: the difference in medians and each condition's seed range. A
    pipeline whose stages are deterministic barely varies across seeds, so a small difference can
    test as significant: read delta against the ranges and the gaps between pipelines.

Sizes are nested subsamples of one dataset, so they are tested separately, and nothing here
generalises beyond the dataset: that needs several datasets, one difference each.

Resolution: --resolution 1 (fixed) and/or best (each pipeline's own best ARI resolution, chosen
separately in each condition, as the report's oracle choice). Default: both.

Writes scaling_compare.tsv and scaling_compare_<choice>.png to --output_dir:
  pixi run python analysis/scaling_compare.py --centred results/phase2_float64_L4_8core \\
      --scaled results/phase2_scaled_float64_L4_8core --output_dir results/scaling_compare
"""

import argparse
import itertools
import sys
from pathlib import Path

import numpy as np
import pandas as pd

sys.path.insert(0, str(Path(__file__).resolve().parent))
import figures as fg  # noqa: E402  (Agg backend and the shared style)
import matplotlib.pyplot as plt  # noqa: E402
import phase2 as p2  # noqa: E402

MEASURES = {"ari": ("ari_truth", "ARI"), "jaccard": ("jaccard_truth", "best-match Jaccard"),
            "nvi": ("nvi_truth", "1 − NVI")}
SEEDS = ["pca_seed", "knn_seed", "cluster_seed"]
MAX_SPLITS = 200_000  # beyond this, a Monte Carlo permutation test


def load(folder):
    f = Path(folder)
    r = pd.read_csv(f / "phase2_runs.tsv", sep="\t", dtype={c: str for c in SEEDS + ["run"]})
    for c in SEEDS:
        r[c] = r[c].fillna("")
    for c in ["resolution"] + [m[0] for m in MEASURES.values()]:
        r[c] = pd.to_numeric(r[c], errors="coerce")
    named = p2.named_pipeline_runs(r)
    named["seed"] = named[SEEDS].agg("/".join, axis=1)
    b = f / "phase2_bounds.tsv"
    cells = {}
    if b.exists():
        bb = pd.read_csv(b, sep="\t")
        cells = {(x["dataset"], x["subsample"]): x["cells"] for _, x in bb.iterrows()}
    return named, cells


def per_seed(named, choice):
    """(dataset, subsample, pipeline) -> (resolution, DataFrame seed x measure), replicates averaged."""
    out = {}
    for (d, s, name), g in named.groupby(["dataset", "subsample", "named"]):
        res = p2.oracle_resolution(g) if choice == "best" else float(choice)
        at = g[np.isclose(g["resolution"], res)]
        if len(at):
            out[(d, s, name)] = (res, at.groupby("seed")[[m[0] for m in MEASURES.values()]].mean())
    return out


def permutation_p(a, b, rng):
    """Two-sided p of the difference in means, exact over every split (Monte Carlo past MAX_SPLITS)."""
    a, b = np.asarray(a, float), np.asarray(b, float)
    if len(a) < 2 or len(b) < 2:
        return np.nan
    pooled = np.concatenate([a, b])
    if np.ptp(pooled) == 0:
        return 1.0
    obs = abs(b.mean() - a.mean())
    n, k = len(pooled), len(b)
    total = pooled.sum()
    tol = 1e-12 * max(1.0, abs(obs))
    from math import comb
    if comb(n, k) <= MAX_SPLITS:
        hits = splits = 0
        for idx in itertools.combinations(range(n), k):
            sb = pooled[list(idx)].sum()
            stat = abs(sb / k - (total - sb) / (n - k))
            hits += stat >= obs - tol
            splits += 1
        return hits / splits
    hits = 0
    for _ in range(MAX_SPLITS):
        perm = rng.permutation(pooled)
        hits += abs(perm[:k].mean() - perm[k:].mean()) >= obs - tol
    return (hits + 1) / (MAX_SPLITS + 1)


def holm(p):
    p = np.asarray(p, float)
    out = np.full(len(p), np.nan)
    ok = np.where(np.isfinite(p))[0]
    order = ok[np.argsort(p[ok], kind="stable")]
    running = 0.0
    for i, j in enumerate(order):
        running = max(running, min(1.0, (len(order) - i) * p[j]))
        out[j] = running
    return out


def bh(p):
    """Benjamini-Hochberg adjusted p (q-values)."""
    p = np.asarray(p, float)
    out = np.full(len(p), np.nan)
    ok = np.where(np.isfinite(p))[0]
    if not len(ok):
        return out
    order = ok[np.argsort(p[ok], kind="stable")]
    m = len(order)
    q = np.minimum.accumulate((p[order] * m / np.arange(1, m + 1))[::-1])[::-1]
    out[order] = np.minimum(q, 1.0)
    return out


def compare(centred, scaled, cells, choices, rng):
    rows = []
    for choice in choices:
        c, s = per_seed(centred, choice), per_seed(scaled, choice)
        for key in sorted(set(c) & set(s)):
            d, sub, name = key
            (rc, vc), (rs, vs) = c[key], s[key]
            for m, (col, _) in MEASURES.items():
                a, b = vc[col].dropna().to_numpy(), vs[col].dropna().to_numpy()
                if not len(a) or not len(b):
                    continue
                rng_c, rng_s = float(np.ptp(a)), float(np.ptp(b))
                delta = float(np.median(b) - np.median(a))
                spread = max(rng_c, rng_s)
                rows.append({"choice": choice, "measure": m, "dataset": d, "subsample": sub,
                             "cells": cells.get((d, sub), np.nan), "pipeline": name,
                             "resolution_centred": rc, "resolution_scaled": rs, "n_centred": len(a),
                             "n_scaled": len(b), "median_centred": float(np.median(a)),
                             "median_scaled": float(np.median(b)), "delta": delta, "range_centred": rng_c,
                             "range_scaled": rng_s, "delta_over_range": delta / spread if spread > 0 else np.nan,
                             "p_exact": permutation_p(a, b, rng)})
    t = pd.DataFrame(rows)
    if len(t):
        t["p_holm"] = np.nan
        t["q_bh"] = np.nan
        for _, g in t.groupby(["choice", "measure"]):
            t.loc[g.index, "p_holm"] = holm(g["p_exact"].to_numpy())
            t.loc[g.index, "q_bh"] = bh(g["p_exact"].to_numpy())
    return t


def figure(t, choice, order, path):
    x = t[t["choice"] == choice]
    if not len(x):
        return
    colour = {p: fg.OMNICOL[i % len(fg.OMNICOL)] for i, p in enumerate(order)}
    datasets = sorted(x["dataset"].unique())
    fig, axes = plt.subplots(len(datasets), len(MEASURES), figsize=(4.2 * len(MEASURES) + 1.6, 3.3 * len(datasets)),
                             constrained_layout=True, squeeze=False)
    for row, d in zip(axes, datasets):
        sizes = sorted(x.loc[x["dataset"] == d, "cells"].dropna().unique())
        for ax, (m, (_, label)) in zip(row, MEASURES.items()):
            y = x[(x["dataset"] == d) & (x["measure"] == m)]
            ax.axhline(0, color="#8c8b87", lw=0.8)
            w = 0.8 / max(len(order), 1)
            for i, p in enumerate(o for o in order if o in set(y["pipeline"])):
                g = y[y["pipeline"] == p].set_index("cells").reindex(sizes)
                xs = np.arange(len(sizes)) - 0.4 + w * (i + 0.5)
                half = g[["range_centred", "range_scaled"]].max(axis=1) / 2
                ax.errorbar(xs, g["delta"], yerr=half, fmt="none", ecolor=colour[p], elinewidth=1, alpha=0.6)
                sig = (g["q_bh"] < 0.05).to_numpy()
                ax.scatter(xs[sig], g["delta"][sig], s=34, color=colour[p], zorder=3, label=p)
                ax.scatter(xs[~sig], g["delta"][~sig], s=34, facecolors="none", edgecolors=colour[p], zorder=3,
                           label=None if sig.any() else p)
            ax.set_xticks(range(len(sizes)), [f"{c / 1000:g}k" for c in sizes])
            ax.set_title(f"{d} · {label}", loc="left", fontsize=9)
            ax.set_xlabel("cells")
            if ax is row[0]:
                ax.set_ylabel("scaled − centred (median over seeds)")
    hs, ls = [], []
    for ax in axes.flat:
        for h, l in zip(*ax.get_legend_handles_labels()):
            if l not in ls:
                hs.append(h)
                ls.append(l)
    fig.legend(hs, ls, loc="outside right center", frameon=False, fontsize=8)
    res = "resolution 1" if choice != "best" else "each pipeline's best resolution"
    fig.suptitle(f"Scaling against centring, at {res}. Filled: Benjamini-Hochberg q < 0.05 (exact "
                 "permutation, seeds as replicates); bars: ± half the larger seed range", fontsize=9)
    fig.savefig(path, dpi=150)
    plt.close(fig)


def main():
    p = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    p.add_argument("--centred", type=Path, required=True, help="results folder of the main (centred-only) run")
    p.add_argument("--scaled", type=Path, required=True, help="results folder of the scaling-on run")
    p.add_argument("--resolution", nargs="+", default=["1", "best"],
                   help="a fixed resolution (e.g. 1) and/or best; default: 1 best")
    p.add_argument("--output_dir", type=Path, default=Path("results/scaling_compare"))
    p.add_argument("--seed", type=int, default=0, help="for the Monte Carlo test past %d splits" % MAX_SPLITS)
    a = p.parse_args()
    for f in (a.centred, a.scaled):
        if not (f / "phase2_runs.tsv").exists():
            sys.exit(f"{f}/phase2_runs.tsv not found: run analysis/phase2.py on that run first")
    centred, cells = load(a.centred)
    scaled, cells_s = load(a.scaled)
    cells = {**cells_s, **cells}
    t = compare(centred, scaled, cells, a.resolution, np.random.default_rng(a.seed))
    if not len(t):
        sys.exit("no pipeline, dataset and size in both runs")
    a.output_dir.mkdir(parents=True, exist_ok=True)
    t = t.sort_values(["choice", "measure", "dataset", "cells", "pipeline"])
    t.to_csv(a.output_dir / "scaling_compare.tsv", sep="\t", index=False)
    order = [p for p in p2.PIPELINES if p in set(t["pipeline"])]
    for choice in a.resolution:
        figure(t, choice, order, a.output_dir / f"scaling_compare_{choice}.png")
    pd.set_option("display.width", 200)
    show = t[["choice", "measure", "dataset", "cells", "pipeline", "median_centred", "median_scaled", "delta", "range_centred",
              "range_scaled", "p_exact", "p_holm", "q_bh"]]
    for (choice, m), g in show.groupby(["choice", "measure"], sort=False):
        print(f"\n== {MEASURES[m][1]}, resolution {choice}")
        print(g.drop(columns=["choice", "measure"]).to_string(index=False, float_format=lambda v: f"{v:.3f}"))
    print(f"\nwrote {a.output_dir / 'scaling_compare.tsv'} and the figures beside it")


if __name__ == "__main__":
    main()
