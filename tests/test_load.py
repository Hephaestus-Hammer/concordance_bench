"""analysis/load.py lineage() reads both ob output layouts: one directory per node
(api 0.8.0, benchmark.yaml) and three (api 0.7.0, the phase 2 plans)."""

import json
import sys
from pathlib import Path

ROOT = Path(__file__).resolve().parent.parent
sys.path.insert(0, str(ROOT / "analysis"))
import load  # noqa: E402

LINEAGE = [("data", "hao2021_10k", {"files": "hao2021_10k.h5ad"}),
           ("input", "hao_input", {"replicate": 0}),
           ("knn", "nn_scanpy_snn", {"connectivities": "snn", "random_seed": 3})]


def _node(d, params):
    d.mkdir(parents=True)
    (d / "parameters.json").write_text(json.dumps(params))
    return d


def _tree(out, flat):
    out.mkdir()
    (out / "Snakefile").write_text("")
    d = out
    for i, (stage, module, params) in enumerate(LINEAGE):
        h = f"{i:08x}"
        d = _node(d / f"{stage}.{module}.{h}" if flat else d / stage / module / f".{h}", params)
    f = d / "nn_scanpy_snn_neighbors.h5"
    f.write_text("")
    return f


def _expect():
    return tuple(load.Node(s, m, tuple(sorted(p.items()))) for s, m, p in LINEAGE)


def test_flat_layout(tmp_path):
    assert load.lineage(_tree(tmp_path / "out", flat=True)) == _expect()


def test_nested_layout(tmp_path):
    assert load.lineage(_tree(tmp_path / "out", flat=False)) == _expect()


def test_index_flat(tmp_path):
    out = tmp_path / "out"
    _tree(out, flat=True)
    df = load.index(load.find(out))
    assert list(df["output"]) == ["neighbors_h5"]
    assert df["size"].iloc[0] == "hao2021_10k"
    assert df["label"].iloc[0] == "nn_scanpy_snn"
