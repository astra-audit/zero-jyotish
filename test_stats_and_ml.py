"""Unit tests for statistics, Holm-Bonferroni, tie-handling, and connected-component CV."""

from __future__ import annotations

import math

import numpy as np
import pytest

from src import astro_core as ac
from src.placebo import connected_component_groups, group_kfold_splits
from src.track1_eval import (
    clopper_pearson_or_ci,
    cluster_diff_inference,
    exact_mcnemar,
    holm_bonferroni,
    mde_delta_pp,
    paired_diff_ci_pp,
)
from src.track3_ml import paired_win_rate

def test_exact_mcnemar():
    p_two, p_one = exact_mcnemar(0, 0)
    assert p_two == 1.0 and p_one == 1.0

    p_two, p_one = exact_mcnemar(10, 0)
    assert abs(p_two - 2 * (0.5 ** 10)) < 1e-12
    assert abs(p_one - (0.5 ** 10)) < 1e-12

    p_two, p_one = exact_mcnemar(50, 50)
    assert abs(p_two - 1.0) < 1e-12

def test_holm_bonferroni():
    raw = [0.01, 0.04, 0.03, 0.005]
    adj = holm_bonferroni(raw)
    assert len(adj) == 4
    assert abs(adj[3] - 0.02) < 1e-12
    assert abs(adj[0] - 0.03) < 1e-12
    assert abs(adj[2] - 0.06) < 1e-12
    assert abs(adj[1] - 0.06) < 1e-12

def test_clopper_pearson_and_diff_ci():
    odds, lo, hi = clopper_pearson_or_ci(20, 10)
    assert abs(odds - 2.0) < 1e-12
    assert 0.0 < lo < odds < hi

    d_lo, d_hi = paired_diff_ci_pp(100, 20, 10)
    assert d_lo < 10.0 < d_hi

    mde05 = mde_delta_pp(500, 100, 100, alpha=0.05)
    mde01 = mde_delta_pp(500, 100, 100, alpha=0.01)
    assert 0.0 < mde05 < mde01 < 100.0

def test_paired_win_rate_tie_handling():
    pair_ids = np.array([1, 1, 2, 2, 3, 3, 4, 4])
    y = np.array([1, 0, 1, 0, 1, 0, 1, 0])
    probs = np.array([0.8, 0.2, 0.3, 0.7, 0.5, 0.5, 0.9, 0.4])
    res = paired_win_rate(pair_ids, y, probs)
    assert res["wins"] == 2
    assert res["losses"] == 1
    assert res["ties"] == 1
    assert res["n_eff"] == 3
    assert res["n_pairs"] == 4
    assert math.isclose(res["wr_no_ties"], 2.0 / 3.0)
    assert math.isclose(res["wr_half"], 2.5 / 4.0)

def test_connected_component_cv_zero_leakage():
    persons = ["P1", "P2", "P2", "P3", "P4", "P5", "P6", "P7", "P8", "P9"]
    swap_ids = [10, 10, 20, 20, 30, 30, 40, 40, 50, 50]
    groups = connected_component_groups(persons, swap_ids)
    assert groups[0] == groups[1] == groups[2] == groups[3]
    assert groups[4] == groups[5]
    assert groups[4] != groups[0]

    splits = group_kfold_splits(groups, n_folds=3, seed=42)
    for tr_idx, va_idx in splits:
        tr_p = {persons[i] for i in tr_idx}
        va_p = {persons[i] for i in va_idx}
        tr_s = {swap_ids[i] for i in tr_idx}
        va_s = {swap_ids[i] for i in va_idx}
        assert len(tr_p & va_p) == 0, "Person overlap across fold!"
        assert len(tr_s & va_s) == 0, "Swap-pair overlap across fold!"

def test_ephe_fail_closed_by_default(tmp_path):
    with pytest.raises(FileNotFoundError):
        ac.init_ephe(None)
    with pytest.raises(FileNotFoundError):
        ac.init_ephe(tmp_path)
    with pytest.warns(RuntimeWarning):
        mode = ac.init_ephe(tmp_path, allow_moshier=True)
    assert mode == "MOSEPH"
    ac.close_ephe()

def test_cluster_diff_inference():
    diffs = [1, 1, 1, 1, 1, 1, -1, 0]
    clusters = [0, 0, 1, 1, 2, 2, 3, 3]
    lo, hi, p_perm, n_cl = cluster_diff_inference(diffs, clusters, n_boot=500, seed=42)
    assert n_cl == 4
    assert lo <= hi
    assert 0.0 < p_perm <= 1.0
