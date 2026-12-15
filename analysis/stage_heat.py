"""Concordance between implementations of one stage (PCA, kNN or Leiden) as heatmaps.

One figure per dataset, one panel per size: an implementation × implementation matrix. Off the
diagonal, the median agreement between two implementations' runs (every pair of their seeds, same
upstream, same output folder); on the diagonal, each implementation's own seed floor (the median
between its own seeds; "ran once" for an implementation without a seed). Cells show the absolute
agreement; the colour scale is linear and shared by every panel, from the smallest absolute value
rounded down to the first decimal (0.98 -> 0.9) up to 1. A black frame marks a pair that agrees
less than both implementations agree with themselves.

The measure is each stage's own: PCA agreement (PCA), the shared-neighbour fraction (kNN), and
ARI, best-match Jaccard or 1 - NVI at one resolution (Leiden, on the Clustering slice's graph).

Two sources:
  --from_out FOLDER...   compute it from Phase 2 output folders (PCA and kNN slices only: minutes,
                         not the whole analysis/phase2.py)
  --results DIR          read phase2_stage_concordance.tsv (and phase2_bounds.tsv for the cell
                         counts) that analysis/phase2.py already wrote

Writes <stage>_concordance.tsv and <stage>_heatmap_<dataset>[_<resolution>_<measure>].png to
--output_dir. Run from the repository root:
  pixi run python analysis/stage_heat.py --stage pca --from_out out-phase2_float64_L4_8core_rep* --output_dir results/heat
  pixi run python analysis/stage_heat.py --stage knn --results results/phase2_float64_L4_8core --output_dir results/heat
  pixi run python analysis/stage_heat.py --stage cluster --measure nvi --results results/phase2_float64_L4_8core --output_dir results/heat
"""

import argparse
import sys
from pathlib import Path

import numpy as np
import pandas as pd

sys.path.insert(0, str(Path(__file__).resolve().parent))
import figures as fg  # noqa: E402  (Agg backend and the shared style)
import matplotlib.pyplot as plt  # noqa: E402
from matplotlib.colors import Normalize  # noqa: E402
from matplotlib.patches import Rectangle  # noqa: E402

COLS = ["dataset", "subsample", "cells", "A", "B", "runs A", "runs B", "within A median", "within B median",
        "between median", "gap A", "gap B"]
# per stage: axis name, colour-bar label (by measure for Leiden), decimals shown in the cells
STAGE = {
    "pca": ("PCA implementation", {None: "|PCA agreement|"}, 4),
    "knn": ("kNN implementation", {None: "shared-neighbour fraction"}, 4),
    "cluster": ("Leiden implementation", {"ari": "ARI", "jaccard": "best-match Jaccard", "nvi": "1 − NVI"}, 3),
}
MEASURES = ("ari", "jaccard", "nvi")


def _cells(rows, read):
    return {(d, s): len(read(g["path"].iloc[0])) for (d, s), g in rows.groupby(["dataset", "subsample"])}


def from_out(folders, stage="pca"):
    """PCA or kNN concordance from the output folders, with phase2.py's own functions."""
    import concordance as cc
    import phase2 as p2
    df = p2.index_runs(folders)
    if stage == "pca":
        rows, _ = p2.pca_stage(df)
        conc = p2.pca_concordance(rows) if len(rows) else pd.DataFrame()
        cells = _cells(rows, cc.read_embedding) if len(rows) else {}
    elif stage == "knn":
        rows, _ = p2.knn_stage(df)
        conc = p2.knn_concordance(rows) if len(rows) else pd.DataFrame()
        cells = _cells(rows, lambda p: cc.read_neighbors(p)[1]) if len(rows) else {}
    else:
        raise SystemExit("--from_out covers the PCA and kNN slices; for Leiden use --results")
    if not len(conc):
        raise SystemExit(f"no pairs of {stage} implementations found")
    conc["cells"] = [cells.get((d, s), np.nan) for d, s in zip(conc["dataset"], conc["subsample"])]
    return conc[COLS]


def select(t, stage="pca", res_key=None, measure=None, cells=None):
    """The rows of a stage_concordance table for one stage (Leiden: one resolution and measure),
    with the cell counts (`cells`: (dataset, subsample) -> cells) as a column."""
    # a table with no clustering pairs (only pipelines ran) has no resolution or measure columns
    t = t.assign(**{c: np.nan for c in ("stage", "res_key", "measure") if c not in t})
    t = t[t["stage"] == stage]
    if stage == "cluster":
        if res_key is not None:
            t = t[t["res_key"].astype(str) == str(res_key)]
        if measure is not None and "measure" in t:
            t = t[t["measure"] == measure]
    cells = cells or {}
    t = t.assign(cells=[cells.get((d, s), np.nan) for d, s in zip(t["dataset"], t["subsample"])])
    return t[COLS + (["res_key", "measure"] if stage == "cluster" else [])]


def from_results(res, stage="pca", res_key=None, measure=None):
    p = Path(res) / "phase2_stage_concordance.tsv"
    if not p.exists():
        raise SystemExit(f"{p} not found: analysis/phase2.py has not written it yet (use --from_out)")
    t = pd.read_csv(p, sep="\t", dtype={"res_key": str})
    b = Path(res) / "phase2_bounds.tsv"
    cells = {}
    if b.exists():
        bb = pd.read_csv(b, sep="\t")
        cells = {(r["dataset"], r["subsample"]): r["cells"] for _, r in bb.iterrows()}
    return select(t, stage, res_key, measure, cells)


def lowest(t):
    """The bottom of the colour scale for the values in t: the smallest, rounded down to the first
    decimal (0.98 -> 0.9); 0.9 when every value is 1."""
    vals = pd.concat([t["between median"], t["within A median"], t["within B median"]]).abs().dropna()
    lo = np.floor(round(float(vals.min()) * 10, 9)) / 10 if len(vals) else 0.0
    return 0.9 if lo >= 1 else max(lo, 0.0)


def figures(t, stage="pca", measure=None, lo=None, title=""):
    """(dataset, figure) per dataset, from a table with COLS (from_out, from_results or select).
    `lo` fixes the bottom of the colour scale (to share it across calls); `title` is appended to
    each panel's. Used by heatmaps() here and by report/phase2.qmd."""
    axis, labels, digits = STAGE[stage]
    label = labels.get(measure, labels.get(None, measure))
    mods = sorted(set(t["A"]) | set(t["B"]))
    colour = {m: fg.OMNICOL[i % len(fg.OMNICOL)] for i, m in enumerate(mods)}
    ix = {m: i for i, m in enumerate(mods)}
    norm = Normalize(vmin=lowest(t) if lo is None else lo, vmax=1.0)
    for d, x in t.groupby("dataset"):
        # sizes by cells when known, else by name
        keys = list(x[["subsample", "cells"]].drop_duplicates()
                    .sort_values(["cells", "subsample"], na_position="last").itertuples(index=False))
        side = 0.55 * len(mods) + 1.4
        fig, axes = plt.subplots(1, len(keys), figsize=(min(20, side * len(keys) + 1.5), side),
                                 constrained_layout=True, squeeze=False)
        im = None
        for ax, (sub, c) in zip(axes[0], keys):
            y = x[x["subsample"] == sub]
            agree = np.full((len(mods), len(mods)), np.nan)
            beyond = []
            for _, r in y.iterrows():
                i, j = ix[r["A"]], ix[r["B"]]
                bt, wa, wb = r["between median"], r["within A median"], r["within B median"]
                agree[i, j] = agree[j, i] = bt
                if np.isfinite(wa):
                    agree[i, i] = wa
                if np.isfinite(wb):
                    agree[j, j] = wb
                if np.isfinite(wa) and np.isfinite(wb) and bt < min(wa, wb):
                    beyond.append((i, j))
            v = np.abs(agree)
            im = ax.imshow(np.ma.masked_invalid(v), cmap="Blues", norm=norm, aspect="equal")
            for (i, j), a in np.ndenumerate(v):
                if np.isfinite(a):
                    dark = norm(a) > 0.6
                    ax.text(j, i, f"{a:.{digits}f}", ha="center", va="center", fontsize=6,
                            color="white" if dark else "#222")
                elif i == j:
                    ax.text(j, i, "ran once", ha="center", va="center", fontsize=5.5, color="#8c8b87")
            for i, j in beyond:
                for p, q in ((i, j), (j, i)):
                    ax.add_patch(Rectangle((q - 0.5, p - 0.5), 1, 1, fill=False, ec="#111", lw=1.4))
            ax.set_xticks(range(len(mods)), mods, rotation=45, ha="right", fontsize=7)
            ax.set_yticks(range(len(mods)), mods if ax is axes[0][0] else [""] * len(mods), fontsize=7)
            for lab in ax.get_xticklabels() + ax.get_yticklabels():
                lab.set_color(colour.get(lab.get_text(), "#222"))
            ax.grid(False)
            ax.set_xlabel(axis, fontsize=7)
            if ax is axes[0][0]:
                ax.set_ylabel(axis, fontsize=7)
            size = f"{c / 1000:g}k cells" if np.isfinite(c) else sub
            ax.set_title(f"{d} · {size}{title}", loc="left", fontsize=8)
        if im is not None:
            fig.colorbar(im, ax=axes[0].tolist(), shrink=0.8, label=label)
        yield d, fig


def heatmaps(t, out, stage="pca", measure=None, suffix="", lo=None, title=""):
    """<stage>_heatmap_<dataset><suffix>.png per dataset in `out`."""
    written = []
    for d, fig in figures(t, stage, measure, lo, title):
        path = out / f"{stage}_heatmap_{d}{suffix}.png"
        fig.savefig(path, dpi=150)
        plt.close(fig)
        written.append(path)
    return written


def main():
    p = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    p.add_argument("--stage", choices=sorted(STAGE), default="pca")
    src = p.add_mutually_exclusive_group(required=True)
    src.add_argument("--from_out", type=Path, nargs="+", help="Phase 2 output folders (replicates of one plan)")
    src.add_argument("--results", type=Path, help="a results folder with analysis/phase2.py's TSVs")
    p.add_argument("--measure", choices=MEASURES, default="ari", help="Leiden only: the partition measure")
    p.add_argument("--resolution", nargs="*", default=None,
                   help="Leiden only: resolutions to draw (res_key, e.g. 1 or oracle); default every one")
    p.add_argument("--output_dir", type=Path, default=Path("results/heat"))
    args = p.parse_args()
    args.output_dir.mkdir(parents=True, exist_ok=True)
    s = args.stage
    if s != "cluster":
        t = from_out(args.from_out, s) if args.from_out else from_results(args.results, s)
        written = heatmaps(t, args.output_dir, s)
    else:
        if args.from_out:
            raise SystemExit("--from_out covers the PCA and kNN slices; for Leiden use --results")
        t = from_results(args.results, s, measure=args.measure)
        keys = args.resolution or [k for k in dict.fromkeys(
            pd.read_csv(Path(args.results) / "phase2_stage_concordance.tsv", sep="\t", dtype={"res_key": str})
            .query("stage == @s")["res_key"])]
        lo = lowest(t)  # one scale across resolutions
        written = []
        for k in keys:
            tk = from_results(args.results, s, k, args.measure)
            written += heatmaps(tk, args.output_dir, s, args.measure, f"_{k}_{args.measure}", lo,
                                " · oracle resolution" if k == "oracle" else f" · resolution {k}")
    order = [c for c in ("dataset", "res_key", "cells", "A", "B") if c in t]
    t.sort_values(order).to_csv(args.output_dir / f"{s}_concordance.tsv", sep="\t", index=False)
    for path in written:
        print(f"wrote {path}")
    print(f"wrote {args.output_dir / f'{s}_concordance.tsv'}")


if __name__ == "__main__":
    main()
