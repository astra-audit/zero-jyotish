"""Track 3: Hardened Non-Linear ML Information-Ceiling Benchmark.

Design features:
- Symmetric Birth-Cohort Risk Set Pair-Swapping placebo (eliminates age/era leak).
- Connected-component 3x5 GroupKFold grouped by BOTH person_id AND swap_pair_id.
- Full 200-permutation empirical paired-null (parallelized via joblib n_jobs=-1)
  across ALL 8 primary Task A combos: (Compact, Full) x (LogReg, HGB) x (Death, Pooled).
- 4-mode Canary Positive Control with exact feature column counts printed.
"""

from __future__ import annotations

import math
import os
import time
import warnings
from datetime import datetime, timezone
from typing import Dict, List, Sequence, Tuple

os.environ.setdefault("OMP_NUM_THREADS", "1")
os.environ.setdefault("OPENBLAS_NUM_THREADS", "1")
os.environ.setdefault("MKL_NUM_THREADS", "1")

import numpy as np
import pandas as pd
from joblib import Parallel, delayed
from scipy import stats
from sklearn.compose import ColumnTransformer
from sklearn.ensemble import HistGradientBoostingClassifier, RandomForestClassifier
from sklearn.inspection import permutation_importance
from sklearn.linear_model import LogisticRegression
from sklearn.metrics import roc_auc_score
from sklearn.pipeline import Pipeline
from sklearn.preprocessing import OneHotEncoder, StandardScaler

from . import astro_core as ac
from .placebo import (
    DEFAULT_COHORT_WINDOW_YEARS,
    DEFAULT_TRACK1_SEEDS,
    PairedEventRecord,
    build_symmetric_risk_set_placebos,
    connected_component_groups,
    group_kfold_splits,
)
from .xml_parser import (
    CAT_DEATH,
    DAYS_PER_JULIAN_YEAR,
    TASK_A_CATEGORIES,
    BirthChart,
    diff_days,
)

warnings.filterwarnings("ignore", category=UserWarning)

CV_SEED = 200001
N_REPEATS = 3
N_FOLDS = 5
RF_TREES = 200
EMP_NULL_PERMS = 200

KARAKA_NAMES = ("AK", "AmK", "DK", "PK", "GK")
TRANSIT_PLANETS = ("Saturn", "Jupiter", "Rahu", "Ketu", "Mars")
ANGLE_TARGETS = (
    ("sun", False, "Sun"),
    ("moon", False, "Moon"),
    ("lagna", True, "Sun"),
    ("ven", False, "Venus"),
    ("mars", False, "Mars"),
    ("jup", False, "Jupiter"),
    ("sat", False, "Saturn"),
)
BNN_TARGETS = (
    ("jup", False, "Jupiter"),
    ("sat", False, "Saturn"),
    ("ven", False, "Venus"),
    ("mars", False, "Mars"),
    ("moon", False, "Moon"),
    ("lagna", True, "Sun"),
)
TASK_A_EVENT_VARGAS = (("d9", 9, 7), ("d7", 7, 5), ("d10", 10, 10))
LONGEVITY_LORD_HOUSES = (1, 8, 2, 7, 3, 10)
LONGEVITY_OCC_HOUSES = (1, 6, 8, 12, 2, 7)
BENEFIC_PLANETS = ("Jupiter", "Venus", "Mercury", "Moon")
MALEFIC_PLANETS = ("Saturn", "Mars", "Rahu", "Ketu", "Sun")
BNN_NATAL_SOURCES = ("Saturn", "Jupiter", "Mars", "Rahu")
ERA_COLS = ["age_years", "event_year", "birth_year", "age_years_sq", "month_sin", "month_cos"]
TASK_A_META = {"person_id", "swap_pair_id", "event_type", "pair_id", "minute_non_round", *ERA_COLS, "y"}
TASK_B_META = {"person_id", "birth_year", "death_age", "y"}
FORBIDDEN_SUBSTRINGS = ("year", "jd", "lon", "person_id", "pair_id", "age", "minute")
DEG_TO_RAD = math.pi / 180.0

def _is_bnn_trine(s1: int, s2: int) -> int:
    return int(((s1 - s2 + 12) % 12) in (0, 4, 8))

def _is_bnn_flank(s1: int, s2: int) -> int:
    return int(((s1 - s2 + 12) % 12) in (1, 11))

def _compute_transit_lons(ev_dt: datetime, cache: Dict[Tuple[int, int, int], Dict[str, float]]) -> Dict[str, float]:
    key = (ev_dt.year, ev_dt.month, ev_dt.day)
    cached = cache.get(key)
    if cached is not None:
        return cached
    noon = datetime(ev_dt.year, ev_dt.month, ev_dt.day, 12, 0, 0, tzinfo=timezone.utc)
    jd = ac.calc_julian_day(noon)
    out: Dict[str, float] = {}
    for p in ("Saturn", "Jupiter", "Rahu", "Mars"):
        lon, _, _ = ac.calculate_planet(jd, p)
        out[p] = ac.norm_deg(lon)
    out["Ketu"] = ac.norm_deg(out["Rahu"] + 180.0)
    cache[key] = out
    return out

def _extract_task_a_feature_dict(
    ev_dt: datetime,
    snap: ac.NatalSnapshot,
    d9: Tuple[int, Dict[str, int]],
    d7: Tuple[int, Dict[str, int]],
    d10: Tuple[int, Dict[str, int]],
    t_lons: Dict[str, float],
) -> Dict[str, float]:
    row: Dict[str, float] = {}
    moon_sign = snap.planets["Moon"].sign
    md, ad, pad = ac.calc_vimshottari_md_ad_pad(snap.moon_lon, snap.birth_utc, ev_dt, ac.DASHAYEAR_SIDEREAL)
    for lvl, p in (("md", md), ("ad", ad), ("pad", pad)):
        p_sign = snap.planets[p].sign
        row[f"v_{lvl}_planet_id"] = ac.PLANET_ID_MAP[p]
        row[f"v_{lvl}_house_lagna"] = ac.sign_to_house(snap.lagna_sign, p_sign)
        row[f"v_{lvl}_house_moon"] = ac.sign_to_house(moon_sign, p_sign)
        for h in range(1, 13):
            hs = ac.house_to_sign(snap.lagna_sign, h)
            row[f"v_{lvl}_lord_h{h}"] = int(ac.SIGN_LORD[hs] == p)
        row[f"v_{lvl}_dignity"] = ac.dignity_code_by_sign(p, p_sign)
        _num, _nm, _pada, sl_lord = ac.calculate_nakshatra(snap.planets[p].longitude)
        sl_sign = snap.planets[sl_lord].sign
        row[f"v_{lvl}_starlord_house_lagna"] = ac.sign_to_house(snap.lagna_sign, sl_sign)
        row[f"v_{lvl}_starlord_house_moon"] = ac.sign_to_house(moon_sign, sl_sign)
    row["v_ad_from_md"] = ac.sign_to_house(snap.planets[md].sign, snap.planets[ad].sign)

    ci = ac.calc_chara_dasha_kn_rao(
        snap.birth_utc, ev_dt, snap.lagna_sign, snap.planets, snap.scorpio_lord, snap.aquarius_lord
    )
    for lvl, cs in (("cmd", ci.md_sign), ("cad", ci.ad_sign)):
        row[f"c_{lvl}_house_lagna"] = ac.sign_to_house(snap.lagna_sign, cs)
        for ck in KARAKA_NAMES:
            kp = snap.planet_by_ck.get(ck)
            if kp is None:
                row[f"c_{lvl}_house_from_{ck}"] = 0
                row[f"c_{lvl}_rashi_drishti_{ck}"] = 0
            else:
                ks = snap.planets[kp].sign
                row[f"c_{lvl}_house_from_{ck}"] = ac.sign_to_house(ks, cs)
                row[f"c_{lvl}_rashi_drishti_{ck}"] = int(ac.has_rashi_drishti(cs, ks))

    for tp in TRANSIT_PLANETS:
        tn = ac.PLANET_SHORT[tp]
        tlon = t_lons[tp]
        tsign = ac.lon_to_sign(tlon)
        row[f"tr_{tn}_house_lagna"] = ac.sign_to_house(snap.lagna_sign, tsign)
        row[f"tr_{tn}_house_moon"] = ac.sign_to_house(moon_sign, tsign)
        for aname, is_lg, ap in ANGLE_TARGETS:
            nlon = snap.lagna_lon if is_lg else snap.planets[ap].longitude
            rad = (tlon - nlon) * DEG_TO_RAD
            row[f"tr_{tn}_cos_{aname}"] = math.cos(rad)
            row[f"tr_{tn}_sin_{aname}"] = math.sin(rad)
        for bname, is_lg, bp in BNN_TARGETS:
            nsign = snap.lagna_sign if is_lg else snap.planets[bp].sign
            row[f"tr_{tn}_bnn_trine_{bname}"] = _is_bnn_trine(tsign, nsign)
            row[f"tr_{tn}_bnn_flank_{bname}"] = _is_bnn_flank(tsign, nsign)

    for (vname, _div, house), (vl, vs) in zip(TASK_A_EVENT_VARGAS, (d9, d7, d10)):
        t_sign = ac.house_to_sign(vl, house)
        t_lord = ac.SIGN_LORD[t_sign]
        for lvl, p in (("md", md), ("ad", ad)):
            row[f"vg_{vname}_{lvl}_house"] = ac.sign_to_house(vl, vs[p])
            row[f"vg_{vname}_{lvl}_lord_h{house}"] = int(p == t_lord)

    return row

def _extract_task_b_row(chart_id: str, birth_year: int, death_age: float, y: int, snap: ac.NatalSnapshot) -> Dict:
    row: Dict = {"person_id": chart_id, "birth_year": birth_year, "death_age": death_age, "y": y}
    d1_signs = {p: snap.planets[p].sign for p in ac.CLASSICAL_PLANETS}
    d9_l, d9_s = ac.build_varga_snapshot(snap, 9)
    d30_l, d30_s = ac.build_varga_snapshot(snap, 30)
    for vname, vl, vs in (("d1", snap.lagna_sign, d1_signs), ("d9", d9_l, d9_s), ("d30", d30_l, d30_s)):
        for p in ac.CLASSICAL_PLANETS:
            pn = ac.PLANET_SHORT[p]
            sg = vs[p]
            row[f"nat_{vname}_{pn}_house"] = ac.sign_to_house(vl, sg)
            row[f"nat_{vname}_{pn}_dignity"] = ac.dignity_code_by_sign(p, sg)
    for h in LONGEVITY_LORD_HOUSES:
        lord = ac.SIGN_LORD[ac.house_to_sign(snap.lagna_sign, h)]
        row[f"nat_d1_lord_h{h}_house"] = snap.planets[lord].house
    for h in LONGEVITY_OCC_HOUSES:
        row[f"nat_d1_h{h}_benefic_cnt"] = sum(1 for p in BENEFIC_PLANETS if snap.planets[p].house == h)
        row[f"nat_d1_h{h}_malefic_cnt"] = sum(1 for p in MALEFIC_PLANETS if snap.planets[p].house == h)
    l1 = ac.SIGN_LORD[ac.house_to_sign(snap.lagna_sign, 1)]
    l8 = ac.SIGN_LORD[ac.house_to_sign(snap.lagna_sign, 8)]
    ang_defs = (
        ("l1", snap.planets[l1].longitude),
        ("l8", snap.planets[l8].longitude),
        ("sat", snap.planets["Saturn"].longitude),
        ("moon", snap.planets["Moon"].longitude),
        ("mars", snap.planets["Mars"].longitude),
        ("rahu", snap.planets["Rahu"].longitude),
    )
    for i in range(len(ang_defs)):
        for j in range(i + 1, len(ang_defs)):
            rad = (ang_defs[i][1] - ang_defs[j][1]) * DEG_TO_RAD
            row[f"nat_ang_cos_{ang_defs[i][0]}_{ang_defs[j][0]}"] = math.cos(rad)
            row[f"nat_ang_sin_{ang_defs[i][0]}_{ang_defs[j][0]}"] = math.sin(rad)
    moon_sign = snap.planets["Moon"].sign
    for p in BNN_NATAL_SOURCES:
        pn = ac.PLANET_SHORT[p]
        ps = snap.planets[p].sign
        row[f"nat_bnn_trine_{pn}_lagna"] = _is_bnn_trine(ps, snap.lagna_sign)
        row[f"nat_bnn_trine_{pn}_moon"] = _is_bnn_trine(ps, moon_sign)
    return row

def build_feature_dataframes(
    charts: Sequence[BirthChart],
    t_cutoff: datetime,
    placebo_seed: int = DEFAULT_TRACK1_SEEDS[0],
) -> Tuple[pd.DataFrame, pd.DataFrame]:
    """Build Task A (symmetric risk set pair-swapped) and Task B (longevity) DataFrames."""
    chart_by_id = {ch.chart_id: ch for ch in charts}
    snaps: Dict[str, ac.NatalSnapshot] = {}
    vargas: Dict[str, Tuple] = {}
    for ch in charts:
        try:
            sn = ac.compute_natal_snapshot(ch.birth_utc, ch.birth_jd, ch.lat, ch.lon)
            snaps[ch.chart_id] = sn
            vargas[ch.chart_id] = (
                ac.build_varga_snapshot(sn, 9),
                ac.build_varga_snapshot(sn, 7),
                ac.build_varga_snapshot(sn, 10),
            )
        except Exception:
            continue

    swap = build_symmetric_risk_set_placebos(
        charts, t_cutoff, seed=placebo_seed, cohort_window_years=DEFAULT_COHORT_WINDOW_YEARS
    )
    t_cache: Dict[Tuple[int, int, int], Dict[str, float]] = {}

    task_a_rows: List[Dict] = []
    pair_id = 0
    for rec in swap.records:
        if rec.event_type not in TASK_A_CATEGORIES:
            continue
        sn = snaps.get(rec.person_id)
        if sn is None:
            continue
        d9, d7, d10 = vargas[rec.person_id]
        pair_id += 1
        by = float(rec.birth_utc.year)
        for y, ev_dt, age_y in (
            (1, rec.real_date_utc, rec.real_age_years),
            (0, rec.placebo_date_utc, rec.placebo_age_years),
        ):
            t_lons = _compute_transit_lons(ev_dt, t_cache)
            feats = _extract_task_a_feature_dict(ev_dt, sn, d9, d7, d10, t_lons)
            ang = 2.0 * math.pi * (ev_dt.month - 1) / 12.0
            meta = {
                "person_id": rec.person_id,
                "swap_pair_id": rec.swap_pair_id,
                "event_type": rec.event_type,
                "pair_id": pair_id,
                "minute_non_round": int(rec.minute_mod5_nonzero),
                "age_years": age_y,
                "event_year": float(ev_dt.year),
                "birth_year": by,
                "age_years_sq": age_y * age_y,
                "month_sin": math.sin(ang),
                "month_cos": math.cos(ang),
                "y": y,
            }
            meta.update(feats)
            task_a_rows.append(meta)

    task_b_rows: List[Dict] = []
    for ch in charts:
        by = ch.birth_utc.year
        if by < 1800 or by > 1935:
            continue
        deaths = [e.date_utc for e in ch.events if e.event_type == CAT_DEATH]
        if not deaths:
            continue
        d_age = diff_days(min(deaths), ch.birth_utc) / DAYS_PER_JULIAN_YEAR
        if d_age < 50.0 or d_age >= 80.0:
            sn = snaps.get(ch.chart_id)
            if sn is None:
                continue
            y = 1 if d_age >= 80.0 else 0
            task_b_rows.append(_extract_task_b_row(ch.chart_id, by, d_age, y, sn))

    return pd.DataFrame(task_a_rows), pd.DataFrame(task_b_rows)

def assert_clean_features(df: pd.DataFrame, feat_cols: Sequence[str], label: str) -> None:
    if not feat_cols:
        raise ValueError(f"{label}: zero feature columns")
    for col in feat_cols:
        if col == "event_type":
            continue
        low = col.lower()
        for bad in FORBIDDEN_SUBSTRINGS:
            if bad in low:
                raise ValueError(f"{label}: forbidden substring '{bad}' in feature '{col}'")
    num_cols = [c for c in feat_cols if c != "event_type"]
    arr = df[num_cols].to_numpy(dtype=np.float64)
    if np.isnan(arr).any() or np.isinf(arr).any():
        raise ValueError(f"{label}: NaN or Inf found in features")

def is_categorical_col(col: str) -> bool:
    if col == "event_type":
        return True
    if col.endswith("_planet_id"):
        return True
    if col.endswith("_house") or col.endswith("_house_lagna") or col.endswith("_house_moon"):
        return True
    if "_house_from_" in col or col == "v_ad_from_md":
        return True
    return False

def build_compact_task_a_cols(slice_name: str, all_cols: Sequence[str]) -> List[str]:
    avail = set(all_cols)
    keep: List[str] = []

    def add(*names: str) -> None:
        for n in names:
            if n in avail and n not in keep:
                keep.append(n)

    add(
        "v_md_planet_id", "v_ad_planet_id", "v_pad_planet_id",
        "v_md_house_lagna", "v_ad_house_lagna",
        "v_md_dignity", "v_ad_dignity",
        "v_md_starlord_house_lagna", "v_ad_starlord_house_lagna",
        "v_ad_from_md",
    )
    if slice_name == "Death":
        for lvl in ("md", "ad", "pad"):
            add(f"v_{lvl}_lord_h8", f"v_{lvl}_lord_h2", f"v_{lvl}_lord_h7")
        add(
            "c_cmd_house_from_AK", "c_cad_house_from_AK",
            "c_cmd_rashi_drishti_AK", "c_cad_rashi_drishti_AK",
            "tr_sat_house_lagna", "tr_sat_house_moon",
            "tr_jup_house_lagna", "tr_jup_house_moon",
            "tr_rahu_house_lagna", "tr_mars_house_lagna",
            "tr_sat_bnn_trine_lagna", "tr_sat_bnn_trine_moon",
            "tr_sat_bnn_trine_sat", "tr_jup_bnn_trine_lagna",
            "tr_jup_bnn_trine_moon",
        )
    elif slice_name == "Marriage":
        for lvl in ("md", "ad", "pad"):
            add(f"v_{lvl}_lord_h7")
        add(
            "c_cmd_house_from_DK", "c_cad_house_from_DK",
            "c_cmd_rashi_drishti_DK", "c_cad_rashi_drishti_DK",
            "vg_d9_md_house", "vg_d9_ad_house",
            "vg_d9_md_lord_h7", "vg_d9_ad_lord_h7",
            "tr_jup_house_lagna", "tr_jup_house_moon",
            "tr_sat_house_lagna", "tr_sat_house_moon",
            "tr_rahu_house_lagna",
            "tr_jup_bnn_trine_ven", "tr_jup_bnn_trine_lagna",
            "tr_sat_bnn_trine_ven", "tr_sat_bnn_trine_lagna",
        )
    elif slice_name == "ChildBirth":
        for lvl in ("md", "ad", "pad"):
            add(f"v_{lvl}_lord_h5")
        add(
            "c_cmd_house_from_PK", "c_cad_house_from_PK",
            "c_cmd_rashi_drishti_PK", "c_cad_rashi_drishti_PK",
            "vg_d7_md_house", "vg_d7_ad_house",
            "vg_d7_md_lord_h5", "vg_d7_ad_lord_h5",
            "tr_jup_house_lagna", "tr_jup_house_moon",
            "tr_sat_house_lagna", "tr_sat_house_moon",
            "tr_jup_bnn_trine_jup", "tr_jup_bnn_trine_lagna",
            "tr_sat_bnn_trine_lagna",
        )
    elif slice_name == "Career":
        for lvl in ("md", "ad", "pad"):
            add(f"v_{lvl}_lord_h10")
        add(
            "c_cmd_house_from_AmK", "c_cad_house_from_AmK",
            "c_cmd_rashi_drishti_AmK", "c_cad_rashi_drishti_AmK",
            "vg_d10_md_house", "vg_d10_ad_house",
            "vg_d10_md_lord_h10", "vg_d10_ad_lord_h10",
            "tr_sat_house_lagna", "tr_sat_house_moon",
            "tr_jup_house_lagna", "tr_jup_house_moon",
            "tr_sat_bnn_trine_sat", "tr_sat_bnn_trine_lagna",
            "tr_jup_bnn_trine_lagna",
        )
    else:
        add("event_type")
        for ck in ("AK", "AmK", "DK", "PK", "GK"):
            add(f"c_cmd_rashi_drishti_{ck}", f"c_cad_rashi_drishti_{ck}")
        add(
            "vg_d9_md_lord_h7", "vg_d9_ad_lord_h7",
            "vg_d7_md_lord_h5", "vg_d7_ad_lord_h5",
            "vg_d10_md_lord_h10", "vg_d10_ad_lord_h10",
            "tr_sat_house_lagna", "tr_sat_house_moon",
            "tr_jup_house_lagna", "tr_jup_house_moon",
            "tr_sat_bnn_trine_lagna", "tr_sat_bnn_trine_moon",
            "tr_jup_bnn_trine_lagna", "tr_jup_bnn_trine_moon",
        )
    return keep

def build_compact_task_b_cols(all_cols: Sequence[str]) -> List[str]:
    avail = set(all_cols)
    keep: List[str] = []

    def add(*names: str) -> None:
        for n in names:
            if n in avail and n not in keep:
                keep.append(n)

    for p in ("sat", "jup", "mars", "rahu", "moon", "sun"):
        add(f"nat_d1_{p}_house", f"nat_d1_{p}_dignity")
    for p in ("sat", "mars", "rahu", "jup"):
        add(f"nat_d9_{p}_dignity", f"nat_d30_{p}_dignity")
    add(
        "nat_d1_lord_h1_house", "nat_d1_lord_h8_house",
        "nat_d1_lord_h2_house", "nat_d1_lord_h7_house",
        "nat_d1_h1_malefic_cnt", "nat_d1_h8_malefic_cnt",
        "nat_d1_h12_malefic_cnt", "nat_d1_h1_benefic_cnt",
        "nat_d1_h8_benefic_cnt",
        "nat_ang_cos_l1_l8", "nat_ang_sin_l1_l8",
        "nat_ang_cos_l1_sat", "nat_ang_sin_l1_sat",
        "nat_ang_cos_l8_sat", "nat_ang_sin_l8_sat",
        "nat_bnn_trine_sat_lagna", "nat_bnn_trine_sat_moon",
        "nat_bnn_trine_jup_lagna", "nat_bnn_trine_mars_lagna",
        "nat_bnn_trine_rahu_lagna",
    )
    return keep

def make_pipeline(mname: str, feat_cols: Sequence[str], seed: int, rf_n_jobs: int = -1) -> Pipeline:
    cat_cols = [c for c in feat_cols if is_categorical_col(c)]
    num_cols = [c for c in feat_cols if c not in cat_cols]
    transformers = []
    if cat_cols:
        transformers.append(
            ("cat", OneHotEncoder(handle_unknown="ignore", sparse_output=False, dtype=np.float32), cat_cols)
        )
    if num_cols:
        if mname == "LogReg":
            transformers.append(("num", StandardScaler(), num_cols))
        else:
            transformers.append(("num", "passthrough", num_cols))
    pre = ColumnTransformer(transformers=transformers, remainder="drop")
    if mname == "RF":
        clf = RandomForestClassifier(
            n_estimators=RF_TREES, max_depth=8, min_samples_leaf=20, random_state=seed, n_jobs=rf_n_jobs
        )
    elif mname == "HGB":
        clf = HistGradientBoostingClassifier(
            max_depth=4, min_samples_leaf=30, l2_regularization=5.0, random_state=seed
        )
    else:
        clf = LogisticRegression(C=0.1, max_iter=1000, random_state=seed)
    return Pipeline([("pre", pre), ("clf", clf)])

def paired_win_rate(pair_ids: np.ndarray, y_true: np.ndarray, probs: np.ndarray) -> Dict:
    tmp = pd.DataFrame({"pair_id": pair_ids, "y": y_true, "p": probs})
    piv = tmp.pivot(index="pair_id", columns="y", values="p").dropna()
    n_pairs = len(piv)
    wins = int((piv[1] > piv[0]).sum())
    losses = int((piv[1] < piv[0]).sum())
    ties = int((piv[1] == piv[0]).sum())
    n_eff = wins + losses
    wr_no_ties = (wins / n_eff) if n_eff > 0 else 0.5
    p_no_ties = float(stats.binomtest(wins, n_eff, p=0.5, alternative="two-sided").pvalue) if n_eff > 0 else 1.0
    wr_half = ((wins + 0.5 * ties) / n_pairs) if n_pairs > 0 else 0.5
    p_half = (
        float(stats.binomtest(int(round(wins + 0.5 * ties)), n_pairs, p=0.5, alternative="two-sided").pvalue)
        if n_pairs > 0
        else 1.0
    )
    return {
        "wins": wins,
        "losses": losses,
        "ties": ties,
        "n_eff": n_eff,
        "n_pairs": n_pairs,
        "wr_no_ties": wr_no_ties,
        "p_no_ties": p_no_ties,
        "wr_half": wr_half,
        "p_half": p_half,
    }

def make_paired_null_labels(pair_ids: np.ndarray, y: np.ndarray, seed: int) -> np.ndarray:
    rng = np.random.default_rng(seed)
    uniq = np.unique(pair_ids)
    flip_map = {pid: bool(rng.integers(0, 2)) for pid in uniq}
    flips = np.array([flip_map[pid] for pid in pair_ids], dtype=bool)
    out = y.copy()
    out[flips] = 1 - out[flips]
    return out

def _single_perm_auc(
    X: pd.DataFrame,
    y: np.ndarray,
    pair_ids: np.ndarray,
    groups: np.ndarray,
    feat_cols: List[str],
    mname: str,
    p_seed: int,
) -> float:
    y_null = make_paired_null_labels(pair_ids, y, p_seed)
    splits = group_kfold_splits(groups, N_FOLDS, p_seed)
    oof = np.zeros(len(y), dtype=np.float64)
    for tr_idx, va_idx in splits:
        pipe = make_pipeline(mname, feat_cols, p_seed)
        pipe.fit(X.iloc[tr_idx], y_null[tr_idx])
        oof[va_idx] = pipe.predict_proba(X.iloc[va_idx])[:, 1]
    return float(roc_auc_score(y_null, oof))

def run_empirical_null_parallel(
    df_a: pd.DataFrame, full_a: List[str], n_perms: int = EMP_NULL_PERMS
) -> List[Dict]:
    """Parallel 200-perm empirical null across ALL 8 primary Task A combos."""
    out: List[Dict] = []
    for sname in ("Death", "All Events Pooled"):
        sub = (df_a if sname == "All Events Pooled" else df_a[df_a["event_type"] == sname]).reset_index(drop=True)
        f_full = full_a + ["event_type"] if sname == "All Events Pooled" else list(full_a)
        f_comp = build_compact_task_a_cols(sname, full_a)
        groups = connected_component_groups(sub["person_id"].tolist(), sub["swap_pair_id"].tolist())
        pair_ids = sub["pair_id"].to_numpy()
        y = sub["y"].to_numpy(dtype=int)

        for fset, fcols in (("Compact", f_comp), ("Full", f_full)):
            X = sub[fcols]
            for mname in ("LogReg", "HGB"):
                t0 = time.time()
                aucs = Parallel(n_jobs=-1, backend="loky")(
                    delayed(_single_perm_auc)(
                        X, y, pair_ids, groups, fcols, mname, CV_SEED + 50000 + p_idx
                    )
                    for p_idx in range(n_perms)
                )
                arr = np.array(aucs, dtype=np.float64)
                dt_s = time.time() - t0
                print(
                    f"  [Null {n_perms}p] {sname} | {fset} ({len(fcols)}p) | {mname}: "
                    f"mean={arr.mean():.4f} sd={arr.std(ddof=1):.4f} "
                    f"[p05={np.percentile(arr,5):.4f}, p50={np.percentile(arr,50):.4f}, p95={np.percentile(arr,95):.4f}] "
                    f"({dt_s:.1f}s)",
                    flush=True,
                )
                out.append(
                    {
                        "slice": sname,
                        "feat_set": fset,
                        "n_feats": len(fcols),
                        "model": mname,
                        "n_perms": n_perms,
                        "mean": float(arr.mean()),
                        "sd": float(arr.std(ddof=1)),
                        "min": float(arr.min()),
                        "p05": float(np.percentile(arr, 5)),
                        "median": float(np.percentile(arr, 50)),
                        "p95": float(np.percentile(arr, 95)),
                        "max": float(arr.max()),
                        "frac_below_050": float((arr < 0.50).mean()),
                        "runtime_s": dt_s,
                    }
                )
    return out

def run_task_a_grouped(
    slice_name: str,
    df_slice: pd.DataFrame,
    feat_set_name: str,
    feat_cols: List[str],
    run_controls: bool = True,
    era_cache: Dict[str, float] | None = None,
) -> Dict:
    df_s = df_slice.reset_index(drop=True)
    groups = connected_component_groups(df_s["person_id"].tolist(), df_s["swap_pair_id"].tolist())
    pair_ids = df_s["pair_id"].to_numpy()
    y = df_s["y"].to_numpy(dtype=int)
    X = df_s[feat_cols]
    era_astro_cols = list(feat_cols) + [c for c in ERA_COLS if c not in feat_cols]
    X_era = df_s[ERA_COLS]
    X_era_astro = df_s[era_astro_cols]

    models_out: Dict[str, Dict] = {}
    for mname in ("RF", "HGB", "LogReg"):
        rep_tr, rep_oof, rep_wr_nt, rep_wr_h = [], [], [], []
        rep_wins, rep_losses, rep_ties, rep_np = [], [], [], []
        rep_null, rep_era, rep_ea = [], [], []
        last_pipe = last_va = None

        for r in range(N_REPEATS):
            rseed = CV_SEED + r
            splits = group_kfold_splits(groups, N_FOLDS, rseed)
            oof = np.zeros(len(df_s), dtype=np.float64)
            oof_n = np.zeros(len(df_s), dtype=np.float64)
            oof_e = np.zeros(len(df_s), dtype=np.float64)
            oof_ea = np.zeros(len(df_s), dtype=np.float64)
            f_tr = []
            y_null = make_paired_null_labels(pair_ids, y, rseed + 100) if run_controls else None

            for f_idx, (tr_idx, va_idx) in enumerate(splits):
                pipe = make_pipeline(mname, feat_cols, rseed, rf_n_jobs=1)
                pipe.fit(X.iloc[tr_idx], y[tr_idx])
                f_tr.append(float(roc_auc_score(y[tr_idx], pipe.predict_proba(X.iloc[tr_idx])[:, 1])))
                oof[va_idx] = pipe.predict_proba(X.iloc[va_idx])[:, 1]
                if r == 0 and f_idx == 0:
                    last_pipe, last_va = pipe, va_idx

                if run_controls:
                    pn = make_pipeline(mname, feat_cols, rseed)
                    pn.fit(X.iloc[tr_idx], y_null[tr_idx])
                    oof_n[va_idx] = pn.predict_proba(X.iloc[va_idx])[:, 1]

                    if era_cache is None or mname not in era_cache:
                        pe = make_pipeline(mname, ERA_COLS, rseed)
                        pe.fit(X_era.iloc[tr_idx], y[tr_idx])
                        oof_e[va_idx] = pe.predict_proba(X_era.iloc[va_idx])[:, 1]

                    pea = make_pipeline(mname, era_astro_cols, rseed)
                    pea.fit(X_era_astro.iloc[tr_idx], y[tr_idx])
                    oof_ea[va_idx] = pea.predict_proba(X_era_astro.iloc[va_idx])[:, 1]

            rep_tr.append(float(np.mean(f_tr)))
            rep_oof.append(float(roc_auc_score(y, oof)))
            wr = paired_win_rate(pair_ids, y, oof)
            rep_wins.append(wr["wins"]); rep_losses.append(wr["losses"]); rep_ties.append(wr["ties"])
            rep_np.append(wr["n_pairs"])
            rep_wr_nt.append(wr["wr_no_ties"]); rep_wr_h.append(wr["wr_half"])
            if run_controls:
                rep_null.append(float(roc_auc_score(y_null, oof_n)))
                if era_cache is None or mname not in era_cache:
                    rep_era.append(float(roc_auc_score(y, oof_e)))
                rep_ea.append(float(roc_auc_score(y, oof_ea)))

        avg_w = int(round(float(np.mean(rep_wins))))
        avg_l = int(round(float(np.mean(rep_losses))))
        avg_t = int(round(float(np.mean(rep_ties))))
        n_eff = avg_w + avg_l
        n_p = rep_np[0]
        p_nt = float(stats.binomtest(avg_w, n_eff, 0.5, "two-sided").pvalue) if n_eff > 0 else 1.0
        p_h = float(stats.binomtest(int(round(avg_w + 0.5 * avg_t)), n_p, 0.5, "two-sided").pvalue) if n_p > 0 else 1.0
        mean_oof = float(np.mean(rep_oof))
        if era_cache is not None and mname in era_cache:
            mean_era = era_cache[mname]
        else:
            mean_era = float(np.mean(rep_era)) if run_controls else float("nan")
            if era_cache is not None and run_controls:
                era_cache[mname] = mean_era
        mean_ea = float(np.mean(rep_ea)) if run_controls else float("nan")

        triggered = False
        top10 = []
        if run_controls and mean_oof > 0.55 and p_nt < 0.01:
            triggered = True
            if last_pipe is not None and last_va is not None:
                pi = permutation_importance(last_pipe, X.iloc[last_va], y[last_va], n_repeats=5, scoring="roc_auc", random_state=CV_SEED, n_jobs=1)
                order = np.argsort(pi.importances_mean)[::-1][:10]
                top10 = [(feat_cols[i], float(pi.importances_mean[i]), float(pi.importances_std[i])) for i in order]

        models_out[mname] = {
            "train_auc": float(np.mean(rep_tr)),
            "oof_auc": mean_oof,
            "oof_sd": float(np.std(rep_oof)),
            "wr_no_ties": float(np.mean(rep_wr_nt)),
            "p_no_ties": p_nt,
            "wr_half": float(np.mean(rep_wr_h)),
            "p_half": p_h,
            "ties_avg": avg_t,
            "null_oof": float(np.mean(rep_null)) if run_controls else float("nan"),
            "era_oof": mean_era,
            "era_astro_oof": mean_ea,
            "delta_era_auc": (mean_ea - mean_era) if run_controls else float("nan"),
            "triggered": triggered,
            "top10": top10,
        }
    return {
        "slice": slice_name,
        "feat_set": feat_set_name,
        "n_feats": len(feat_cols),
        "n_pairs": int(df_s["pair_id"].nunique()),
        "n_groups": int(len(set(groups.tolist()))),
        "models": models_out,
    }

def run_canary_4mode(df_death: pd.DataFrame, full_a: List[str]) -> List[Dict]:
    """4-mode Canary Positive Control with exact column counts printed:
    1. Strong linear +15% (Full+Univariate +15%) & Isolated XOR
    2. Weak linear +5% (Full+Univariate +5%)
    3. Upstream feature-level canary injected BEFORE feature-matrix encoding
    4. High-dimensional Full+XOR
    """
    df_c = df_death.reset_index(drop=True).copy()
    rng = np.random.default_rng(CV_SEED + 999)
    y = df_c["y"].to_numpy(dtype=int)

    x1 = rng.integers(0, 2, size=len(y))
    flip15 = (rng.random(len(y)) >= 0.65).astype(int)
    df_c["canary_x1"] = x1
    df_c["canary_x2"] = (x1 ^ y ^ flip15).astype(int)
    df_c["canary_uni15"] = (y ^ flip15).astype(int)

    flip05 = (rng.random(len(y)) >= 0.55).astype(int)
    df_c["canary_uni05"] = (y ^ flip05).astype(int)

    df_up = df_death.reset_index(drop=True).copy()
    flip_up = (rng.random(len(y)) >= 0.65).astype(int)
    df_up["v_md_lord_h8"] = (y ^ flip_up).astype(int)

    modes = [
        ("Mode 1a", df_c, f"Mode 1a: Full+Univariate +15% ({len(full_a)+1}p)", list(full_a) + ["canary_uni15"]),
        ("Mode 1b", df_c, "Mode 1b: Isolated XOR (2p)", ["canary_x1", "canary_x2"]),
        ("Mode 2", df_c, f"Mode 2: Full+Univariate +5% ({len(full_a)+1}p)", list(full_a) + ["canary_uni05"]),
        ("Mode 3", df_up, f"Mode 3: Upstream Raw v_md_lord_h8 +15% ({len(full_a)}p)", list(full_a)),
        ("Mode 4", df_c, f"Mode 4: High-Dim Full+XOR +15% ({len(full_a)+2}p)", list(full_a) + ["canary_x1", "canary_x2"]),
    ]
    out: List[Dict] = []
    for short, df_m, label, cols in modes:
        t0 = time.time()
        res = run_task_a_grouped("Death_Canary", df_m, label, cols, run_controls=False)
        print(
            f"  [Canary {short}] ({len(cols)}p) DONE in {time.time()-t0:.1f}s | "
            f"RF={res['models']['RF']['oof_auc']:.4f} HGB={res['models']['HGB']['oof_auc']:.4f} "
            f"LogReg={res['models']['LogReg']['oof_auc']:.4f}",
            flush=True,
        )
        out.append(res)
    return out

def match_task_b_birthyear(df_b: pd.DataFrame, max_diff: float = 3.0) -> pd.DataFrame:
    df = df_b.sort_values("person_id").reset_index(drop=True)
    early = df[df["y"] == 0].reset_index(drop=True)
    long_df = df[df["y"] == 1].reset_index(drop=True)
    used = np.zeros(len(long_df), dtype=bool)
    long_years = long_df["birth_year"].to_numpy(dtype=np.float64)
    kept = []
    pid = 0
    for _, erow in early.iterrows():
        diffs = np.abs(long_years - float(erow["birth_year"]))
        diffs[used] = np.inf
        best_j = int(np.argmin(diffs))
        if diffs[best_j] <= max_diff:
            used[best_j] = True
            pid += 1
            ed = erow.to_dict(); ed["match_pair_id"] = pid
            ld = long_df.iloc[best_j].to_dict(); ld["match_pair_id"] = pid
            kept.append(ed); kept.append(ld)
    return pd.DataFrame(kept).reset_index(drop=True)

def run_task_b_grouped(df_matched: pd.DataFrame, feat_set_name: str, feat_cols: List[str]) -> Dict:
    y = df_matched["y"].to_numpy(dtype=int)
    pair_ids = df_matched["match_pair_id"].to_numpy()
    X = df_matched[feat_cols]
    X_by = df_matched[["birth_year"]]
    models_out: Dict[str, Dict] = {}
    for mname in ("RF", "HGB", "LogReg"):
        rep_tr, rep_oof, rep_null, rep_by = [], [], [], []
        for r in range(N_REPEATS):
            rseed = CV_SEED + r
            splits = group_kfold_splits(pair_ids, N_FOLDS, rseed)
            oof = np.zeros(len(df_matched), dtype=np.float64)
            oof_n = np.zeros(len(df_matched), dtype=np.float64)
            oof_b = np.zeros(len(df_matched), dtype=np.float64)
            y_null = make_paired_null_labels(pair_ids, y, rseed + 200)
            f_tr = []
            for tr_idx, va_idx in splits:
                pipe = make_pipeline(mname, feat_cols, rseed, rf_n_jobs=1)
                pipe.fit(X.iloc[tr_idx], y[tr_idx])
                f_tr.append(float(roc_auc_score(y[tr_idx], pipe.predict_proba(X.iloc[tr_idx])[:, 1])))
                oof[va_idx] = pipe.predict_proba(X.iloc[va_idx])[:, 1]
                pn = make_pipeline(mname, feat_cols, rseed)
                pn.fit(X.iloc[tr_idx], y_null[tr_idx])
                oof_n[va_idx] = pn.predict_proba(X.iloc[va_idx])[:, 1]
                pb = make_pipeline(mname, ["birth_year"], rseed)
                pb.fit(X_by.iloc[tr_idx], y[tr_idx])
                oof_b[va_idx] = pb.predict_proba(X_by.iloc[va_idx])[:, 1]
            rep_tr.append(float(np.mean(f_tr)))
            rep_oof.append(float(roc_auc_score(y, oof)))
            rep_null.append(float(roc_auc_score(y_null, oof_n)))
            rep_by.append(float(roc_auc_score(y, oof_b)))
        mean_oof = float(np.mean(rep_oof))
        n_pos = int((y == 1).sum())
        n_neg = int((y == 0).sum())
        se = math.sqrt(
            (mean_oof * (1 - mean_oof) + (n_pos - 1) * (mean_oof / (2 - mean_oof) - mean_oof ** 2) + (n_neg - 1) * (2 * mean_oof ** 2 / (1 + mean_oof) - mean_oof ** 2))
            / (n_pos * n_neg)
        )
        p_approx = float(2 * (1 - stats.norm.cdf(abs((mean_oof - 0.5) / se)))) if se > 0 else 1.0
        models_out[mname] = {
            "train_auc": float(np.mean(rep_tr)),
            "oof_auc": mean_oof,
            "oof_sd": float(np.std(rep_oof)),
            "null_oof": float(np.mean(rep_null)),
            "by_oof": float(np.mean(rep_by)),
            "p_approx": p_approx,
        }
    return {"feat_set": feat_set_name, "n_feats": len(feat_cols), "models": models_out}

def _single_task_b_perm_auc(
    X: pd.DataFrame,
    y: np.ndarray,
    pair_ids: np.ndarray,
    feat_cols: List[str],
    mname: str,
    p_seed: int,
) -> float:
    y_null = make_paired_null_labels(pair_ids, y, p_seed)
    splits = group_kfold_splits(pair_ids, N_FOLDS, p_seed)
    oof = np.zeros(len(y), dtype=np.float64)
    for tr_idx, va_idx in splits:
        pipe = make_pipeline(mname, feat_cols, p_seed, rf_n_jobs=1)
        pipe.fit(X.iloc[tr_idx], y_null[tr_idx])
        oof[va_idx] = pipe.predict_proba(X.iloc[va_idx])[:, 1]
    return float(roc_auc_score(y_null, oof))

def run_task_b_empirical_null(
    df_matched: pd.DataFrame,
    feat_sets: Sequence[Tuple[str, List[str]]],
    observed_aucs: Dict[Tuple[str, str], float],
    n_perms: int = EMP_NULL_PERMS,
) -> List[Dict]:
    y = df_matched["y"].to_numpy(dtype=int)
    pair_ids = df_matched["match_pair_id"].to_numpy()
    out: List[Dict] = []
    for fset, fcols in feat_sets:
        X = df_matched[fcols]
        for mname in ("RF", "HGB", "LogReg"):
            t0 = time.time()
            aucs = Parallel(n_jobs=-1, backend="loky")(
                delayed(_single_task_b_perm_auc)(
                    X, y, pair_ids, fcols, mname, CV_SEED + 70000 + p_idx
                )
                for p_idx in range(n_perms)
            )
            arr = np.array(aucs, dtype=np.float64)
            obs = observed_aucs[(fset, mname)]
            p_one = float((1 + int(np.sum(arr >= obs - 1e-12))) / (n_perms + 1))
            p_two = float((1 + int(np.sum(np.abs(arr - 0.5) >= abs(obs - 0.5) - 1e-12))) / (n_perms + 1))
            out.append(
                {
                    "feat_set": fset,
                    "n_feats": len(fcols),
                    "model": mname,
                    "n_perms": n_perms,
                    "obs_oof": obs,
                    "mean": float(arr.mean()),
                    "sd": float(arr.std(ddof=1)),
                    "p05": float(np.percentile(arr, 5)),
                    "median": float(np.percentile(arr, 50)),
                    "p95": float(np.percentile(arr, 95)),
                    "p_emp_one": p_one,
                    "p_emp_two": p_two,
                    "runtime_s": time.time() - t0,
                }
            )
    return out

def run_track3(
    charts: Sequence[BirthChart],
    t_cutoff: datetime,
    dataset_sha256: str,
    ephe_mode: str,
    n_perms: int = EMP_NULL_PERMS,
) -> Tuple[str, Dict]:
    t0 = time.time()
    df_a, df_b = build_feature_dataframes(charts, t_cutoff, placebo_seed=DEFAULT_TRACK1_SEEDS[0])
    full_a = [c for c in df_a.columns if c not in TASK_A_META]
    full_b = [c for c in df_b.columns if c not in TASK_B_META]
    assert_clean_features(df_a, full_a, "Task A")
    assert_clean_features(df_b, full_b, "Task B")

    df_b_matched = match_task_b_birthyear(df_b, max_diff=3.0)
    n_matched_pairs = len(df_b_matched) // 2

    df_death = df_a[df_a["event_type"] == "Death"].reset_index(drop=True)
    print(f"  Track 3 features built: Task A={len(df_a)} rows ({len(full_a)}p), Task B matched={n_matched_pairs} pairs ({len(full_b)}p)", flush=True)
    print("  Running 4-mode Canary Positive Control...", flush=True)
    canary_results = run_canary_4mode(df_death, full_a)
    print("  Canary DONE. Running parallel 200-perm empirical null on 8 primary combos...", flush=True)
    emp_null_rows = run_empirical_null_parallel(df_a, full_a, n_perms=n_perms)

    task_a_results = []
    for sname in ("Death", "Marriage", "ChildBirth", "Career", "All Events Pooled"):
        sub = df_a if sname == "All Events Pooled" else df_a[df_a["event_type"] == sname]
        f_full = full_a + ["event_type"] if sname == "All Events Pooled" else list(full_a)
        f_comp = build_compact_task_a_cols(sname, full_a)
        era_cache: Dict[str, float] = {}
        task_a_results.append(run_task_a_grouped(sname, sub, "Full", f_full, run_controls=True, era_cache=era_cache))
        task_a_results.append(run_task_a_grouped(sname, sub, "Compact", f_comp, run_controls=True, era_cache=era_cache))
        print(f"  [Task A] {sname} DONE", flush=True)

    b_full = run_task_b_grouped(df_b_matched, "Full", full_b)
    b_comp = run_task_b_grouped(df_b_matched, "Compact", build_compact_task_b_cols(full_b))
    elapsed = time.time() - t0

    any_triggered = any(m["triggered"] for r in task_a_results for m in r["models"].values())

    lines: List[str] = []
    lines.append("# Track 3: Non-Linear ML Information-Ceiling Report — zero-jyotish\n")
    lines.append(f"- **Dataset SHA-256:** `{dataset_sha256}`")
    lines.append(f"- **Ephemeris Mode:** `{ephe_mode}` (Geocentric Apparent Sidereal, True Chitra Paksha `SIDM_TRUE_CITRA`, True Node)")
    lines.append(f"- **Placebo Engine:** Symmetric Birth-Cohort Risk Set Pair-Swapping (`seed={DEFAULT_TRACK1_SEEDS[0]}`, `|birth_year_A - birth_year_B| <= {DEFAULT_COHORT_WINDOW_YEARS}`)")
    lines.append(f"- **Validation Scheme:** `3x5` Repeated Connected-Component `GroupKFold` grouped by `(person_id, swap_pair_id)` (`0` person AND `0` swap-pair overlap across all 15 folds)")
    lines.append(f"- **Task A Dataset:** `{df_a['pair_id'].nunique()}` pairs (`{len(df_a)}` rows, `{df_a['person_id'].nunique()}` unique AA persons, `{len(full_a)}` Jyotish features, `0` NaN/Inf)")
    lines.append(f"- **Task B Matched Dataset:** `{n_matched_pairs}` 1:1 birth-year matched pairs (`{len(df_b_matched)}` rows, `|diff| <= 3.0y`, `{len(full_b)}` Jyotish features)")
    lines.append(f"- **Era Controls:** `{', '.join(ERA_COLS)}`")
    lines.append(f"- **Runtime:** `{elapsed:.1f}s`\n")

    lines.append("## 1. 4-Mode Canary Positive Controls (`Death`)\n")
    lines.append("| Mode | Model | Train AUC | OOF AUC ± SD | WR_no_ties (p) | ties | WR_half (p) |")
    lines.append("|---|---|---:|---:|---|---:|---|")
    for cr in canary_results:
        for mname in ("RF", "HGB", "LogReg"):
            m = cr["models"][mname]
            lines.append(
                f"| {cr['feat_set']} | {mname} | {m['train_auc']:.4f} | {m['oof_auc']:.4f}±{m['oof_sd']:.4f} | "
                f"{m['wr_no_ties']*100:.2f}% (p={m['p_no_ties']:.4g}) | {m['ties_avg']} | "
                f"{m['wr_half']*100:.2f}% (p={m['p_half']:.4g}) |"
            )

    lines.append(f"\n## 2. Empirical Paired-Null Distribution (`{n_perms}` Permutations, All 8 Primary Task A Combos)\n")
    lines.append("| Slice | Set (p) | Model | N_perms | Mean OOF | SD | p05 | Median | p95 | Frac < 0.50 | Time (s) |")
    lines.append("|---|---|---|---:|---:|---:|---:|---:|---:|---:|---:|")
    for s in emp_null_rows:
        lines.append(
            f"| {s['slice']} | {s['feat_set']} ({s['n_feats']}) | {s['model']} | {s['n_perms']} | "
            f"{s['mean']:.4f} | {s['sd']:.4f} | {s['p05']:.4f} | {s['median']:.4f} | {s['p95']:.4f} | "
            f"{s['frac_below_050']*100:.1f}% | {s['runtime_s']:.1f} |"
        )

    lines.append("\n## 3. Task A — `3x5` Connected-Component GroupKFold OOF Table\n")
    lines.append("| Slice | Set (p) | N_pairs | Grps | Model | Train AUC | OOF AUC ± SD | WR_no_ties (p) | ties | WR_half | Null OOF | Era OOF | Era+Astro OOF | ΔAUC |")
    lines.append("|---|---|---:|---:|---|---:|---:|---|---:|---:|---:|---:|---:|---:|")
    for r in task_a_results:
        for mname in ("RF", "HGB", "LogReg"):
            m = r["models"][mname]
            lines.append(
                f"| {r['slice']} | {r['feat_set']} ({r['n_feats']}) | {r['n_pairs']} | {r['n_groups']} | {mname} | "
                f"{m['train_auc']:.4f} | {m['oof_auc']:.4f}±{m['oof_sd']:.4f} | "
                f"{m['wr_no_ties']*100:.2f}% (p={m['p_no_ties']:.4g}) | {m['ties_avg']} | "
                f"{m['wr_half']*100:.2f}% | {m['null_oof']:.4f} | {m['era_oof']:.4f} | "
                f"{m['era_astro_oof']:.4f} | {m['delta_era_auc']:+.4f} |"
            )

    lines.append("\n## 4. Task B — Birth-Year Matched Longevity (`3x5` Pair-Grouped GroupKFold)\n")
    lines.append(f"Matched cohort: **`N_matched_pairs = {n_matched_pairs}`** (`{len(df_b_matched)}` AA charts).\n")
    lines.append("| Set (p) | Model | Train AUC | OOF AUC ± SD | Null OOF | BirthYear OOF | p_approx |")
    lines.append("|---|---|---:|---:|---:|---:|---:|")
    for r in (b_full, b_comp):
        for mname in ("RF", "HGB", "LogReg"):
            m = r["models"][mname]
            lines.append(
                f"| {r['feat_set']} ({r['n_feats']}) | {mname} | {m['train_auc']:.4f} | "
                f"{m['oof_auc']:.4f}±{m['oof_sd']:.4f} | {m['null_oof']:.4f} | {m['by_oof']:.4f} | {m['p_approx']:.4g} |"
            )

    lines.append("\n## 5. Signal Discovery Gate\n")
    if not any_triggered:
        lines.append("**Status:** `NOT DETECTED`\n")
        lines.append("No Task A slice achieved `OOF ROC-AUC > 0.55` AND `Paired WR p < 0.01`.")
    else:
        lines.append("**Status:** `SIGNAL FLAG TRIGGERED — REQUIRES MULTI-SEED AUDIT`\n")
        for r in task_a_results:
            for mname, m in r["models"].items():
                if m["triggered"]:
                    lines.append(f"### {r['slice']} / {r['feat_set']} (`{mname}`)")
                    for rank, (fn, mi, si) in enumerate(m["top10"], 1):
                        lines.append(f"- {rank}. `{fn}`: {mi:+.6f} ± {si:.6f}")

    summary = {
        "n_pairs_a": int(df_a["pair_id"].nunique()),
        "n_feats_a": len(full_a),
        "n_matched_pairs_b": n_matched_pairs,
        "n_feats_b": len(full_b),
        "any_triggered": any_triggered,
        "canary_results": canary_results,
        "emp_null": emp_null_rows,
        "task_a": task_a_results,
        "task_b": [b_full, b_comp],
        "runtime_s": elapsed,
    }
    return "\n".join(lines) + "\n", summary
