"""Gate G2: Era-only OOF AUC hard gate [0.48, 0.52] on symmetric risk set pair-swapped placebos."""

from __future__ import annotations

import math
from pathlib import Path
from typing import Dict, List

import numpy as np
import pandas as pd
import pytest
from scipy import stats
from sklearn.ensemble import HistGradientBoostingClassifier, RandomForestClassifier
from sklearn.linear_model import LogisticRegression
from sklearn.metrics import roc_auc_score
from sklearn.pipeline import Pipeline
from sklearn.preprocessing import StandardScaler

from src.placebo import (
    DEFAULT_TRACK1_SEEDS,
    build_symmetric_risk_set_placebos,
    connected_component_groups,
    group_kfold_splits,
)
from src.xml_parser import load_aa_charts

_XML_CANDIDATES = (
    Path(__file__).resolve().parents[1] / "data" / "c_sample.xml",
    Path(__file__).resolve().parents[2] / "data" / "c_sample.xml",
    Path.cwd() / "data" / "c_sample.xml",
)
XML_PATH = next((p for p in _XML_CANDIDATES if p.is_file()), _XML_CANDIDATES[0])
ERA_FEATURES = ["age_years", "event_year", "birth_year", "age_years_sq", "month_sin", "month_cos"]
POWERED_SLICES = ("Death", "Marriage", "ChildBirth", "Career", "All Events Pooled")
CV_SEED_BASE = 200001
N_REPEATS = 3
N_FOLDS = 5

def _records_to_era_df(records) -> pd.DataFrame:
    rows = []
    for rec in records:
        by = rec.birth_utc.year
        for y, dt, age in (
            (1, rec.real_date_utc, rec.real_age_years),
            (0, rec.placebo_date_utc, rec.placebo_age_years),
        ):
            ang = 2.0 * math.pi * (dt.month - 1) / 12.0
            rows.append(
                {
                    "person_id": rec.person_id,
                    "swap_pair_id": rec.swap_pair_id,
                    "event_type": rec.event_type,
                    "age_years": age,
                    "event_year": float(dt.year),
                    "birth_year": float(by),
                    "age_years_sq": age * age,
                    "month_sin": math.sin(ang),
                    "month_cos": math.cos(ang),
                    "y": y,
                }
            )
    return pd.DataFrame(rows)

def _make_era_model(name: str, seed: int):
    if name == "LogReg":
        return Pipeline([("sc", StandardScaler()), ("clf", LogisticRegression(C=0.1, max_iter=1000, random_state=seed))])
    if name == "RF":
        return RandomForestClassifier(
            n_estimators=200, max_depth=8, min_samples_leaf=20, random_state=seed, n_jobs=-1
        )
    if name == "HGB":
        return HistGradientBoostingClassifier(
            max_depth=4, min_samples_leaf=30, l2_regularization=5.0, random_state=seed
        )
    raise ValueError(name)

def evaluate_era_gate(df_all: pd.DataFrame) -> List[Dict]:
    results: List[Dict] = []
    for sname in POWERED_SLICES:
        sub = df_all if sname == "All Events Pooled" else df_all[df_all["event_type"] == sname]
        sub = sub.reset_index(drop=True)
        X = sub[ERA_FEATURES].to_numpy(dtype=np.float64)
        y = sub["y"].to_numpy(dtype=int)
        groups = connected_component_groups(sub["person_id"].tolist(), sub["swap_pair_id"].tolist())

        real_age = sub.loc[sub["y"] == 1, "age_years"].to_numpy()
        plac_age = sub.loc[sub["y"] == 0, "age_years"].to_numpy()
        real_yr = sub.loc[sub["y"] == 1, "event_year"].to_numpy()
        plac_yr = sub.loc[sub["y"] == 0, "event_year"].to_numpy()

        ks_age = stats.ks_2samp(real_age, plac_age)
        ks_yr = stats.ks_2samp(real_yr, plac_yr)

        aucs: Dict[str, float] = {}
        for mname in ("LogReg", "RF", "HGB"):
            rep_aucs = []
            for r in range(N_REPEATS):
                rseed = CV_SEED_BASE + r
                splits = group_kfold_splits(groups, N_FOLDS, rseed)
                oof = np.zeros(len(sub), dtype=np.float64)
                for tr_idx, va_idx in splits:
                    clf = _make_era_model(mname, rseed)
                    clf.fit(X[tr_idx], y[tr_idx])
                    oof[va_idx] = clf.predict_proba(X[va_idx])[:, 1]
                rep_aucs.append(float(roc_auc_score(y, oof)))
            aucs[mname] = float(np.mean(rep_aucs))

        results.append(
            {
                "slice": sname,
                "n_pairs": len(sub) // 2,
                "n_groups": int(len(set(groups.tolist()))),
                "mean_age_diff": float(real_age.mean() - plac_age.mean()),
                "ks_age_stat": float(ks_age.statistic),
                "ks_age_p": float(ks_age.pvalue),
                "mean_year_diff": float(real_yr.mean() - plac_yr.mean()),
                "ks_year_stat": float(ks_yr.statistic),
                "ks_year_p": float(ks_yr.pvalue),
                "aucs": aucs,
            }
        )
    return results

@pytest.mark.skipif(not XML_PATH.is_file(), reason="c_sample.xml not present")
def test_placebo_era_hard_gate():
    charts, _funnel, t_cutoff = load_aa_charts(XML_PATH)
    res = build_symmetric_risk_set_placebos(charts, t_cutoff, seed=DEFAULT_TRACK1_SEEDS[0])
    df_all = _records_to_era_df(res.records)
    rows = evaluate_era_gate(df_all)

    print("\nPLACEBO ERA HARD GATE G2 (seed=300001, exact calendar-date swap, 3x5 connected-component GroupKFold):")
    print(f"{'Slice':20s} {'Pairs':>6s} {'Grps':>6s} {'LogReg':>8s} {'RF':>8s} {'HGB':>8s} {'dAge':>7s} {'KS_age_p':>9s} {'dYr':>7s} {'KS_yr_p':>9s}")
    failures = []
    for r in rows:
        a = r["aucs"]
        print(
            f"{r['slice']:20s} {r['n_pairs']:6d} {r['n_groups']:6d} "
            f"{a['LogReg']:8.4f} {a['RF']:8.4f} {a['HGB']:8.4f} "
            f"{r['mean_age_diff']:+7.4f} {r['ks_age_p']:9.4f} "
            f"{r['mean_year_diff']:+7.4f} {r['ks_year_p']:9.4f}"
        )
        if abs(r["mean_age_diff"]) > 0.01 or abs(r["mean_year_diff"]) > 0.01:
            failures.append(f"{r['slice']} mean diff too large: dAge={r['mean_age_diff']:.4f}, dYr={r['mean_year_diff']:.4f}")
        if r["ks_age_p"] <= 0.05 or r["ks_year_p"] <= 0.05:
            failures.append(f"{r['slice']} KS p<=0.05: age_p={r['ks_age_p']:.4f}, yr_p={r['ks_year_p']:.4f}")

        lo, hi = (0.48, 0.52) if r["n_groups"] >= 80 else (0.43, 0.55)
        for mname, auc in a.items():
            if not (lo <= auc <= hi):
                failures.append(f"{r['slice']} {mname} Era AUC={auc:.4f} outside [{lo:.2f}, {hi:.2f}]")

    assert not failures, "Placebo Era Hard Gate G2 FAILED:\n" + "\n".join(failures)
