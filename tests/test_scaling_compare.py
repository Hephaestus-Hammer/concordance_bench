"""analysis/scaling_compare.py: the exact permutation test and the two corrections."""

import sys
from pathlib import Path

import numpy as np
import pytest

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "analysis"))
sc = pytest.importorskip("scaling_compare")


def test_exact_permutation_p():
    rng = np.random.default_rng(0)
    # complete separation of 5 against 5: 2 of the 252 splits are as extreme
    assert sc.permutation_p([1, 2, 3, 4, 5], [6, 7, 8, 9, 10], rng) == pytest.approx(2 / 252)
    assert sc.permutation_p([1, 1, 1], [1, 1, 1], rng) == 1.0
    assert np.isnan(sc.permutation_p([1], [2, 3], rng))
    # against scipy's exact permutation test where it is available
    stats = pytest.importorskip("scipy.stats")
    a, b = [0.51, 0.49, 0.53, 0.50, 0.48], [0.52, 0.55, 0.50, 0.56, 0.54]
    ref = stats.permutation_test((a, b), lambda x, y: np.mean(y) - np.mean(x), permutation_type="independent",
                                 n_resamples=np.inf, alternative="two-sided").pvalue
    assert sc.permutation_p(a, b, rng) == pytest.approx(ref)


def test_holm_and_bh():
    p = np.array([0.01, 0.04, 0.03, np.nan])
    assert np.allclose(sc.holm(p)[:3], [0.03, 0.06, 0.06]) and np.isnan(sc.holm(p)[3])
    assert np.allclose(sc.bh(p)[:3], [0.03, 0.04, 0.04])
    # 35 tests all at the 5-seed floor: Holm cannot reach 0.05, Benjamini-Hochberg keeps them
    floor = np.full(35, 2 / 252)
    assert sc.holm(floor).min() > 0.05 and sc.bh(floor).max() < 0.05
