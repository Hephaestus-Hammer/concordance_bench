"""PCA concordance between implementations as heatmaps, on its own (outside the Phase 2 report).

One figure per dataset, one panel per size: a PCA implementation × PCA implementation matrix.
Off the diagonal, the median PCA agreement between two implementations' runs (every pair of their
seeds, same input, same output folder); on the diagonal, each implementation's own seed floor
(the median between its own seeds; "ran once" for an implementation without a seed). Cells show
the absolute agreement; the colour scale is linear and shared by every panel, from the smallest
absolute value rounded down to the first decimal (0.98 -> 0.9) up to 1. A black frame marks a pair
that agrees less than both implementations agree with themselves.

Two sources:
  --from_out FOLDER...   compute it from Phase 2 output folders (the PCA slice only: minutes, not
                         the whole analysis/phase2.py)
  --results DIR          read phase2_stage_concordance.tsv (and phase2_bounds.tsv for the cell
                         counts) that analysis/phase2.py already wrote

Writes pca_concordance.tsv and pca_heatmap_<dataset>.png to --output_dir. Run from the repository root:
  pixi run python analysis/pca_heat.py --from_out out-phase2_float64_L4_8core_rep* --output_dir results/pca_heat
  pixi run python analysis/pca_heat.py --results results/phase2_float64_L4_8core --output_dir results/pca_heat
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


def from_out(folders):
    """PCA concordance from the output folders, with phase2.py's own functions."""
    import concordance as cc
    import phase2 as p2
    df = p2.index_runs(folders)
    pca, _ = p2.pca_stage(df)
    if not len(pca):
        raise SystemExit("no PCA runs found (data > input > pca)")
    conc = p2.pca_concordance(pca)
    if not len(conc):
        raise SystemExit("no pairs of PCA implementations found")
    cells = {}
    for (d, s), g in pca.groupby(["dataset", "subsample"]):
        cells[(d, s)] = len(cc.read_embedding(g["path"].iloc[0]))
    conc["cells"] = [cells.get((d, s), np.nan) for d, s in zip(conc["dataset"], conc["subsample"])]
    return conc[COLS]


def from_results(res):
    p = Path(res) / "phase2_stage_concordance.tsv"
    if not p.exists():
        raise SystemExit(f"{p} not found: analysis/phase2.py has not written it yet (use --from_out)")
    t = pd.read_csv(p, sep="\t", dtype={"res_key": str})
    t = t[t["stage"] == "pca"]
    b = Path(res) / "phase2_bounds.tsv"
    cells = {}
    if b.exists():
        bb = pd.read_csv(b, sep="\t")
        cells = {(r["dataset"], r["subsample"]): r["cells"] for _, r in bb.iterrows()}
    t = t.assign(cells=[cells.get((d, s), np.nan) for d, s in zip(t["dataset"], t["subsample"])])
    return t[COLS]


def figures(t):
    """(dataset, figure) per dataset, from a table with COLS (from_out or from_results). Used by
    heatmaps() here and by report/phase2.qmd."""
    mods = sorted(set(t["A"]) | set(t["B"]))
    colour = {m: fg.OMNICOL[i % len(fg.OMNICOL)] for i, m in enumerate(mods)}
    ix = {m: i for i, m in enumerate(mods)}
    vals = pd.concat([t["between median"], t["within A median"], t["within B median"]]).abs().dropna()
    lo = np.floor(round(float(vals.min()) * 10, 9)) / 10 if len(vals) else 0.0  # 0.98 -> 0.9
    if lo >= 1:  # every value is 1: keep a range to draw
        lo = 0.9
    norm = Normalize(vmin=lo, vmax=1.0)
    for d, x in t.groupby("dataset"):
        # sizes by cells when known, else by name
        keys = (x[["subsample", "cells"]].drop_duplicates()
                .sort_values(["cells", "subsample"], na_position="last").itertuples(index=False))
        keys = list(keys)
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
                    ax.text(j, i, f"{a:.4f}", ha="center", va="center", fontsize=6,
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
            ax.set_xlabel("PCA implementation", fontsize=7)
            if ax is axes[0][0]:
                ax.set_ylabel("PCA implementation", fontsize=7)
            size = f"{c / 1000:g}k cells" if np.isfinite(c) else sub
            ax.set_title(f"{d} · {size}", loc="left", fontsize=8)
        if im is not None:
            fig.colorbar(im, ax=axes[0].tolist(), shrink=0.8, label="|PCA agreement|")
        yield d, fig


def heatmaps(t, out):
    """pca_heatmap_<dataset>.png per dataset in `out`."""
    written = []
    for d, fig in figures(t):
        path = out / f"pca_heatmap_{d}.png"
        fig.savefig(path, dpi=150)
        plt.close(fig)
        written.append(path)
    return written


def main():
    p = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    src = p.add_mutually_exclusive_group(required=True)
    src.add_argument("--from_out", type=Path, nargs="+", help="Phase 2 output folders (replicates of one plan)")
    src.add_argument("--results", type=Path, help="a results folder with analysis/phase2.py's TSVs")
    p.add_argument("--output_dir", type=Path, default=Path("results/pca_heat"))
    args = p.parse_args()
    args.output_dir.mkdir(parents=True, exist_ok=True)
    t = from_out(args.from_out) if args.from_out else from_results(args.results)
    t.sort_values(["dataset", "cells", "A", "B"]).to_csv(args.output_dir / "pca_concordance.tsv", sep="\t", index=False)
    for path in heatmaps(t, args.output_dir):
        print(f"wrote {path}")
    print(f"wrote {args.output_dir / 'pca_concordance.tsv'}")


if __name__ == "__main__":
    main()
