"""PCA, component by component and the classic measures: what analysis/phase2.py's PCA tab shows
besides the variance-weighted subspace agreement (concordance.pca_fidelity).

Three tables, all from the PCA slice's embedding and loadings files (no new runs):

  pcs        per dataset, size and pair of implementations (A, B), per PC: the absolute
             correlation |r| between A's and B's scores for that PC (sign-invariant), median and
             10th / 90th percentiles over every pair of their runs in one output folder. A == B: the
             pairs of A's own seeds (its PC-by-PC stability). B == the exact solver: PC-by-PC
             fidelity.
  spectrum   per PCA run and PC, against the exact solver (pc-baseline) in its folder: the PC's
             variance (lambda), its share of the exact solver's top-k variance, the relative
             eigenvalue error lambda / lambda_exact - 1, and the PC-th principal angle (degrees,
             ascending) between the two loading subspaces.
  classic    per PCA run, against the exact solver in its folder: the largest and the median
             principal angle, loading orthogonality max |V'V - I|, the orthogonal Procrustes
             residual of the scores ||B R - A|| / ||A||, and the top-k variance ratio
             sum(lambda) / sum(lambda_exact).

A low |r| at a PC whose eigenvalue is close to its neighbours' is expected even for a correct
solver: inside a near-degenerate eigenspace the components may come out rotated or swapped. The
principal angles and the subspace agreement do not see such rotations; read them together.
"""

import itertools

import numpy as np
import pandas as pd

import concordance as cc

EXACT = "pc-baseline"


def pc_abs_r(a, b):
    """Per component: |Pearson r| between the two score columns (cells x k each, same cell order)."""
    a = np.asarray(a, dtype=np.float64)
    b = np.asarray(b, dtype=np.float64)
    k = min(a.shape[1], b.shape[1])
    a, b = a[:, :k] - a[:, :k].mean(0), b[:, :k] - b[:, :k].mean(0)
    den = np.linalg.norm(a, axis=0) * np.linalg.norm(b, axis=0)
    with np.errstate(invalid="ignore", divide="ignore"):
        return np.clip(np.abs((a * b).sum(0)) / den, 0, 1)


def principal_angles(va, vb):
    """All principal angles (degrees, ascending) between the column spans of va and vb (genes x k).
    Each angle from both its cosine and its sine (atan2), accurate for tiny and for large angles."""
    qa, _ = np.linalg.qr(np.asarray(va, dtype=np.float64))
    qb, _ = np.linalg.qr(np.asarray(vb, dtype=np.float64))
    cos = np.clip(np.linalg.svd(qa.T @ qb, compute_uv=False), 0, 1)        # descending
    sin = np.clip(np.linalg.svd(qb - qa @ (qa.T @ qb), compute_uv=False), 0, 1)[::-1]  # ascending
    k = min(len(cos), len(sin))
    return np.degrees(np.arctan2(sin[:k], cos[:k]))


def orthogonality(v):
    """max |V'V - I| of the loadings (genes x k): 0 for orthonormal components."""
    v = np.asarray(v, dtype=np.float64)
    return float(np.abs(v.T @ v - np.eye(v.shape[1])).max())


def procrustes(a, b):
    """||B R - A||_F / ||A||_F with R the best rotation (orthogonal Procrustes) of B onto A: how far
    the two embeddings are apart once rotations, reflections and PC order no longer count."""
    a = np.asarray(a, dtype=np.float64)
    b = np.asarray(b, dtype=np.float64)
    k = min(a.shape[1], b.shape[1])
    a, b = a[:, :k], b[:, :k]
    u, _, vt = np.linalg.svd(b.T @ a)
    return float(np.linalg.norm(b @ (u @ vt) - a) / np.linalg.norm(a))


def _summary(values):
    v = np.asarray(values, dtype=np.float64)
    return {"median": float(np.median(v)), "q10": float(np.quantile(v, 0.1)), "q90": float(np.quantile(v, 0.9)),
            "pairs": int(len(v))}


def compute(pca, log=None):
    """(pcs, spectrum, classic) from phase2.pca_stage()'s table (path, loadings, dataset,
    subsample, run, module, seed). One output folder and input at a time, so only that group's
    embeddings are held in memory."""
    pcs_obs, spectrum, classic = {}, [], []
    if not len(pca) or "loadings" not in pca:
        return pd.DataFrame(), pd.DataFrame(), pd.DataFrame()
    bar = log.bar("PCA runs, PC by PC", len(pca)) if log is not None else None
    for (d, s, run), g in pca.groupby(["dataset", "subsample", "run"]):
        g = g.reset_index(drop=True)
        emb, load = {}, {}
        order = None
        for i, r in g.iterrows():
            e = cc.read_embedding(r["path"])
            order = e.index if order is None else order
            emb[i] = e.reindex(order).to_numpy(dtype=np.float64)
            load[i] = cc.read_loadings(r["loadings"]) if isinstance(r["loadings"], str) else None
            if bar is not None:
                bar.tick()
        # PC by PC between every two runs of this folder: within a module (seeds), between modules
        for i, j in itertools.combinations(range(len(g)), 2):
            a, b = g.loc[i, "module"], g.loc[j, "module"]
            if a == b and g.loc[i, "seed"] == g.loc[j, "seed"]:
                continue
            r_ = pc_abs_r(emb[i], emb[j])
            for x, y in ((a, b),) if a == b else ((a, b), (b, a)):
                pcs_obs.setdefault((d, s, x, y), []).append(r_)
        # every run against the exact solver of its folder
        ex = g.index[g["module"] == EXACT]
        if not len(ex):
            continue
        e0 = ex[0]
        lam_ex = emb[e0].var(axis=0, ddof=1)
        for i, r in g.iterrows():
            lam = emb[i].var(axis=0, ddof=1)
            k = min(len(lam), len(lam_ex))
            angles = (principal_angles(load[e0].to_numpy(), load[i].reindex(load[e0].index).to_numpy())
                      if load[i] is not None and load[e0] is not None else np.full(k, np.nan))
            base = {"dataset": d, "subsample": s, "run": run, "module": r["module"], "seed": r["seed"]}
            spectrum.extend({**base, "pc": pc + 1, "variance": float(lam[pc]),
                             "share_of_exact": float(lam[pc] / lam_ex[:k].sum()),
                             "relative_error": float(lam[pc] / lam_ex[pc] - 1),
                             "angle": float(angles[pc]) if pc < len(angles) else np.nan} for pc in range(k))
            classic.append({**base, "cells": len(order),
                            "angle_max": float(np.nanmax(angles)) if np.isfinite(angles).any() else np.nan,
                            "angle_median": float(np.nanmedian(angles)) if np.isfinite(angles).any() else np.nan,
                            "orthogonality": orthogonality(load[i].to_numpy()) if load[i] is not None else np.nan,
                            "procrustes": procrustes(emb[e0], emb[i]),
                            "variance_ratio": float(lam[:k].sum() / lam_ex[:k].sum())})
    rows = []
    for (d, s, a, b), vs in pcs_obs.items():
        k = min(len(v) for v in vs)
        m = np.stack([v[:k] for v in vs])
        rows.extend({"dataset": d, "subsample": s, "A": a, "B": b, "pc": pc + 1, **_summary(m[:, pc])}
                    for pc in range(k))
    return pd.DataFrame(rows), pd.DataFrame(spectrum), pd.DataFrame(classic)
