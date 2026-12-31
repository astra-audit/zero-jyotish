"""Track 1: Event Timing Analysis with 5-seed Symmetric Risk Set Pair-Swapping Placebo."""

from __future__ import annotations

import math
import time
from collections import defaultdict
from datetime import datetime, timezone
from typing import Dict, List, Sequence, Tuple

import numpy as np
from scipy import stats

from . import astro_core as ac
from .placebo import (
    DEFAULT_COHORT_WINDOW_YEARS,
    DEFAULT_TRACK1_SEEDS,
    PairedEventRecord,
    build_symmetric_risk_set_placebos,
    connected_component_groups,
)
from .xml_parser import (
    ALL_CATEGORIES,
    CAT_CAREER,
    CAT_CHILDBIRTH,
    CAT_DEATH,
    CAT_DIVORCE,
    CAT_HEALTH_CRISIS,
    CAT_MARRIAGE,
    BirthChart,
    DatasetFunnel,
)

CORE_FORMULAS: Tuple[str, ...] = ("F1", "F2", "F3", "F1_2", "F4", "F5", "F6")

EVENT_FORMULA_SPECS: Dict[str, Tuple[int, str]] = {
    CAT_DEATH: (8, "AK"),
    CAT_MARRIAGE: (7, "DK"),
    CAT_DIVORCE: (6, "GK"),
    CAT_CHILDBIRTH: (5, "PK"),
    CAT_CAREER: (10, "AmK"),
    CAT_HEALTH_CRISIS: (6, "GK"),
}

def build_ext_matrix() -> List[Tuple[str, str, str]]:
    out: List[Tuple[str, str, str]] = []
    for tgt in ("Death_H2", "Death_H7", "Death_Maraka_H2H7"):
        for f in ("F1", "F2", "F3", "F1_2", "F6"):
            out.append(("A_DeathMaraka", tgt, f))
    for tgt in (
        "Death_H8", "Death_H2", "Death_H7", "Death_Maraka_H2H7",
        "Marriage_H7", "Divorce_H6", "ChildBirth_H5", "Career_H10", "HealthCrisis_H6",
    ):
        for f in ("F1_sav", "F2_sav", "F3_sav", "F1_2_sav"):
            out.append(("B_Savana360", tgt, f))
    for tgt in ("Marriage_D9", "ChildBirth_D7", "Career_D10"):
        for f in ("F1", "F2", "F3", "F1_2", "F1_sav", "F2_sav", "F3_sav", "F1_2_sav"):
            out.append(("C_Vargas", tgt, f))
    return out

EXT_MATRIX: Tuple[Tuple[str, str, str], ...] = tuple(build_ext_matrix())

def _signifies_d1(planet: str, houses: Sequence[int], snap: ac.NatalSnapshot) -> bool:
    p_house = snap.planets[planet].house
    for h in houses:
        if p_house == h:
            return True
        hs = ac.house_to_sign(snap.lagna_sign, h)
        if planet == ac.SIGN_LORD[hs]:
            return True
    return False

def _signifies_varga(planet: str, house: int, v_lagna: int, v_signs: Dict[str, int]) -> bool:
    target_sign = ac.house_to_sign(v_lagna, house)
    return planet == ac.SIGN_LORD[target_sign] or v_signs[planet] == target_sign

def _chara_activates(sign: int, ck_name: str, snap: ac.NatalSnapshot) -> bool:
    kp = snap.planet_by_ck.get(ck_name)
    if kp is None:
        return False
    ks = snap.planets[kp].sign
    return sign == ks or ac.has_rashi_drishti(sign, ks)

def _double_transit_multi(sat_sign: int, jup_sign: int, houses: Sequence[int], snap: ac.NatalSnapshot) -> bool:
    targets = set()
    for h in houses:
        hs = ac.house_to_sign(snap.lagna_sign, h)
        targets.add(hs)
        targets.add(snap.planets[ac.SIGN_LORD[hs]].sign)
    for ts in targets:
        if ac.planet_hits_sign_by_transit("Saturn", sat_sign, ts) and ac.planet_hits_sign_by_transit(
            "Jupiter", jup_sign, ts
        ):
            return True
    return False

def _transit_signs_noon_utc(ev_dt: datetime, cache: Dict[Tuple[int, int, int], Tuple[int, int]]) -> Tuple[int, int]:
    key = (ev_dt.year, ev_dt.month, ev_dt.day)
    cached = cache.get(key)
    if cached is not None:
        return cached
    noon = datetime(ev_dt.year, ev_dt.month, ev_dt.day, 12, 0, 0, tzinfo=timezone.utc)
    jd = ac.calc_julian_day(noon)
    sat_lon, _, _ = ac.calculate_planet(jd, "Saturn")
    jup_lon, _, _ = ac.calculate_planet(jd, "Jupiter")
    val = (ac.lon_to_sign(sat_lon), ac.lon_to_sign(jup_lon))
    cache[key] = val
    return val

def evaluate_event_all(
    ev_type: str,
    ev_dt: datetime,
    snap: ac.NatalSnapshot,
    d9: Tuple[int, Dict[str, int]],
    d7: Tuple[int, Dict[str, int]],
    d10: Tuple[int, Dict[str, int]],
    transit_cache: Dict[Tuple[int, int, int], Tuple[int, int]],
) -> Tuple[Dict[str, int], Dict[Tuple[str, str, str], int]]:
    primary_h, ck_name = EVENT_FORMULA_SPECS[ev_type]
    sat_sign, jup_sign = _transit_signs_noon_utc(ev_dt, transit_cache)

    sid_md, sid_ad, sid_pad = ac.calc_vimshottari_md_ad_pad(
        snap.moon_lon, snap.birth_utc, ev_dt, ac.DASHAYEAR_SIDEREAL
    )
    sav_md, sav_ad, sav_pad = ac.calc_vimshottari_md_ad_pad(
        snap.moon_lon, snap.birth_utc, ev_dt, ac.DASHAYEAR_SAVANA
    )

    f1 = _signifies_d1(sid_md, (primary_h,), snap)
    f2 = _signifies_d1(sid_ad, (primary_h,), snap)
    f3 = _signifies_d1(sid_pad, (primary_h,), snap)
    ci = ac.calc_chara_dasha_kn_rao(
        snap.birth_utc, ev_dt, snap.lagna_sign, snap.planets, snap.scorpio_lord, snap.aquarius_lord
    )
    f4 = _chara_activates(ci.md_sign, ck_name, snap)
    f5 = _chara_activates(ci.ad_sign, ck_name, snap)
    f6 = _double_transit_multi(sat_sign, jup_sign, (primary_h,), snap)

    core = {
        "F1": int(f1),
        "F2": int(f2),
        "F3": int(f3),
        "F1_2": int(f1 and f2),
        "F4": int(f4),
        "F5": int(f5),
        "F6": int(f6),
    }

    ext: Dict[Tuple[str, str, str], int] = {}

    def rec_d1(block: str, target: str, houses: Tuple[int, ...], use_sav: bool, inc_dt: bool) -> None:
        if not use_sav:
            s1 = _signifies_d1(sid_md, houses, snap)
            s2 = _signifies_d1(sid_ad, houses, snap)
            s3 = _signifies_d1(sid_pad, houses, snap)
            ext[(block, target, "F1")] = int(s1)
            ext[(block, target, "F2")] = int(s2)
            ext[(block, target, "F3")] = int(s3)
            ext[(block, target, "F1_2")] = int(s1 and s2)
            if inc_dt:
                ext[(block, target, "F6")] = int(_double_transit_multi(sat_sign, jup_sign, houses, snap))
        else:
            s1 = _signifies_d1(sav_md, houses, snap)
            s2 = _signifies_d1(sav_ad, houses, snap)
            s3 = _signifies_d1(sav_pad, houses, snap)
            ext[(block, target, "F1_sav")] = int(s1)
            ext[(block, target, "F2_sav")] = int(s2)
            ext[(block, target, "F3_sav")] = int(s3)
            ext[(block, target, "F1_2_sav")] = int(s1 and s2)

    def rec_varga(target: str, house: int, vg: Tuple[int, Dict[str, int]]) -> None:
        vl, vs = vg
        s1 = _signifies_varga(sid_md, house, vl, vs)
        s2 = _signifies_varga(sid_ad, house, vl, vs)
        s3 = _signifies_varga(sid_pad, house, vl, vs)
        ext[("C_Vargas", target, "F1")] = int(s1)
        ext[("C_Vargas", target, "F2")] = int(s2)
        ext[("C_Vargas", target, "F3")] = int(s3)
        ext[("C_Vargas", target, "F1_2")] = int(s1 and s2)
        a1 = _signifies_varga(sav_md, house, vl, vs)
        a2 = _signifies_varga(sav_ad, house, vl, vs)
        a3 = _signifies_varga(sav_pad, house, vl, vs)
        ext[("C_Vargas", target, "F1_sav")] = int(a1)
        ext[("C_Vargas", target, "F2_sav")] = int(a2)
        ext[("C_Vargas", target, "F3_sav")] = int(a3)
        ext[("C_Vargas", target, "F1_2_sav")] = int(a1 and a2)

    if ev_type == CAT_DEATH:
        rec_d1("A_DeathMaraka", "Death_H2", (2,), False, True)
        rec_d1("A_DeathMaraka", "Death_H7", (7,), False, True)
        rec_d1("A_DeathMaraka", "Death_Maraka_H2H7", (2, 7), False, True)
        rec_d1("B_Savana360", "Death_H8", (8,), True, False)
        rec_d1("B_Savana360", "Death_H2", (2,), True, False)
        rec_d1("B_Savana360", "Death_H7", (7,), True, False)
        rec_d1("B_Savana360", "Death_Maraka_H2H7", (2, 7), True, False)
    elif ev_type == CAT_MARRIAGE:
        rec_d1("B_Savana360", "Marriage_H7", (7,), True, False)
        rec_varga("Marriage_D9", 7, d9)
    elif ev_type == CAT_DIVORCE:
        rec_d1("B_Savana360", "Divorce_H6", (6,), True, False)
    elif ev_type == CAT_CHILDBIRTH:
        rec_d1("B_Savana360", "ChildBirth_H5", (5,), True, False)
        rec_varga("ChildBirth_D7", 5, d7)
    elif ev_type == CAT_CAREER:
        rec_d1("B_Savana360", "Career_H10", (10,), True, False)
        rec_varga("Career_D10", 10, d10)
    elif ev_type == CAT_HEALTH_CRISIS:
        rec_d1("B_Savana360", "HealthCrisis_H6", (6,), True, False)

    return core, ext

def exact_mcnemar(b: int, c: int) -> Tuple[float, float]:
    """Return (two_sided_p, one_sided_greater_p) for paired discordant counts b (R>P), c (P>R)."""
    n = b + c
    if n <= 0:
        return 1.0, 1.0
    p_two = float(stats.binomtest(b, n, p=0.5, alternative="two-sided").pvalue)
    p_one = float(stats.binomtest(b, n, p=0.5, alternative="greater").pvalue)
    return p_two, p_one

def clopper_pearson_or_ci(b: int, c: int, alpha: float = 0.05) -> Tuple[float, float, float]:
    """Exact Clopper-Pearson 95% CI for paired Odds Ratio = b / c."""
    n = b + c
    if n == 0:
        return 1.0, 0.0, float("inf")
    odds_est = (b / c) if c > 0 else float("inf")
    p_lo = 0.0 if b == 0 else float(stats.beta.ppf(alpha / 2.0, b, n - b + 1))
    p_hi = 1.0 if b == n else float(stats.beta.ppf(1.0 - alpha / 2.0, b + 1, n - b))
    or_lo = p_lo / (1.0 - p_lo) if p_lo < 1.0 else float("inf")
    or_hi = p_hi / (1.0 - p_hi) if p_hi < 1.0 else float("inf")
    return odds_est, or_lo, or_hi

def paired_diff_ci_pp(n: int, b: int, c: int, alpha: float = 0.05) -> Tuple[float, float]:
    """Paired difference (Real - Placebo) 95% CI in percentage points."""
    if n <= 0:
        return 0.0, 0.0
    d = (b - c) / n
    var = max(0.0, ((b + c) / n) - d * d)
    se = math.sqrt(var / n)
    z = float(stats.norm.ppf(1.0 - alpha / 2.0))
    return (d - z * se) * 100.0, (d + z * se) * 100.0

def holm_bonferroni(p_values: Sequence[float]) -> List[float]:
    """Step-down Holm-Bonferroni adjusted p-values preserving input order."""
    m = len(p_values)
    if m == 0:
        return []
    order = sorted(range(m), key=lambda i: p_values[i])
    adj = [0.0] * m
    running_max = 0.0
    for rank, idx in enumerate(order):
        val = min(1.0, (m - rank) * p_values[idx])
        if val < running_max:
            val = running_max
        running_max = val
        adj[idx] = val
    return adj

def mde_delta_pp(n: int, b: int, c: int, alpha: float, power: float = 0.80, two_sided: bool = True) -> float:
    if n <= 0 or (b + c) <= 0:
        return float("nan")
    p_disc = (b + c) / n
    z_alpha = float(stats.norm.ppf(1.0 - (alpha / 2.0 if two_sided else alpha)))
    z_beta = float(stats.norm.ppf(power))
    return (z_alpha + z_beta) * math.sqrt(p_disc / n) * 100.0

def cluster_diff_inference(
    diffs: Sequence[int],
    cluster_ids: Sequence[int],
    n_boot: int = 2000,
    seed: int = 300001,
) -> Tuple[float, float, float, int]:
    if not diffs:
        return 0.0, 0.0, 1.0, 0
    d_arr = np.asarray(diffs, dtype=np.float64)
    c_arr = np.asarray(cluster_ids, dtype=np.int64)
    uniq, inv = np.unique(c_arr, return_inverse=True)
    n_clusters = len(uniq)
    s_g = np.bincount(inv, weights=d_arr)
    n_g = np.bincount(inv).astype(np.float64)
    total_n = float(n_g.sum())
    obs_sum = float(s_g.sum())

    rng = np.random.default_rng(seed)
    boot_idx = rng.integers(0, n_clusters, size=(n_boot, n_clusters))
    boot_sums = s_g[boot_idx].sum(axis=1)
    boot_ns = n_g[boot_idx].sum(axis=1)
    boot_pp = (boot_sums / boot_ns) * 100.0
    ci_lo = float(np.percentile(boot_pp, 2.5))
    ci_hi = float(np.percentile(boot_pp, 97.5))

    signs = rng.choice(np.array([-1.0, 1.0]), size=(n_boot, n_clusters))
    perm_sums = np.abs(signs @ s_g)
    p_perm = float((1 + int(np.sum(perm_sums >= abs(obs_sum) - 1e-12))) / (n_boot + 1))
    return ci_lo, ci_hi, p_perm, n_clusters

def summarize_paired_counts(n: int, hits_r: int, hits_p: int, b: int, c: int) -> Dict:
    rate_r = (hits_r / n) * 100.0 if n > 0 else 0.0
    rate_p = (hits_p / n) * 100.0 if n > 0 else 0.0
    lift = rate_r - rate_p
    p_two, p_one = exact_mcnemar(b, c)
    or_est, or_lo, or_hi = clopper_pearson_or_ci(b, c)
    ci_lo, ci_hi = paired_diff_ci_pp(n, b, c)
    mde_05 = mde_delta_pp(n, b, c, alpha=0.05, power=0.80, two_sided=True)
    mde_01 = mde_delta_pp(n, b, c, alpha=0.01, power=0.80, two_sided=True)
    return {
        "n": n,
        "hits_r": hits_r,
        "hits_p": hits_p,
        "rate_r": rate_r,
        "rate_p": rate_p,
        "lift_pp": lift,
        "b": b,
        "c": c,
        "or_est": or_est,
        "or_lo": or_lo,
        "or_hi": or_hi,
        "ci_lo": ci_lo,
        "ci_hi": ci_hi,
        "p_two": p_two,
        "p_one": p_one,
        "mde_05": mde_05,
        "mde_01": mde_01,
    }

def _fmt_or(est: float, lo: float, hi: float) -> str:
    def f(x: float) -> str:
        return "inf" if math.isinf(x) else f"{x:.2f}"
    return f"{f(est)} [{f(lo)}, {f(hi)}]"

def run_track1(
    charts: Sequence[BirthChart],
    funnel: DatasetFunnel,
    t_cutoff: datetime,
    dataset_sha256: str,
    ephe_mode: str,
    seeds: Sequence[int] = DEFAULT_TRACK1_SEEDS,
) -> Tuple[str, Dict]:
    t0 = time.time()
    chart_by_id: Dict[str, BirthChart] = {ch.chart_id: ch for ch in charts}

    snaps: Dict[str, ac.NatalSnapshot] = {}
    vargas: Dict[str, Tuple] = {}
    eval_errors = 0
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
            eval_errors += 1

    transit_cache: Dict[Tuple[int, int, int], Tuple[int, int]] = {}

    core_seed_rows: Dict[Tuple[str, str], List[Dict]] = defaultdict(list)
    core_seed_mod5: Dict[Tuple[str, str], List[Dict]] = defaultdict(list)
    ext_seed_rows: Dict[Tuple[str, str, str], List[Dict]] = defaultdict(list)
    ext_seed_mod5: Dict[Tuple[str, str, str], List[Dict]] = defaultdict(list)
    first_event_sens: Dict[Tuple[str, str], List[Dict]] = defaultdict(list)

    seed_meta: List[Dict] = []
    primary_core_all: List[Dict] = []
    primary_core_mod5: List[Dict] = []
    primary_ext_all: List[Dict] = []
    primary_ext_mod5: List[Dict] = []

    for s_idx, seed in enumerate(seeds):
        swap = build_symmetric_risk_set_placebos(
            charts, t_cutoff, seed=seed, cohort_window_years=DEFAULT_COHORT_WINDOW_YEARS
        )
        by_cat_age_r: Dict[str, List[float]] = defaultdict(list)
        by_cat_age_p: Dict[str, List[float]] = defaultdict(list)
        by_cat_yr_r: Dict[str, List[float]] = defaultdict(list)
        by_cat_yr_p: Dict[str, List[float]] = defaultdict(list)

        c_core_all: Dict[Tuple[str, str], List[int]] = defaultdict(lambda: [0, 0, 0, 0, 0])
        c_core_mod5: Dict[Tuple[str, str], List[int]] = defaultdict(lambda: [0, 0, 0, 0, 0])
        c_ext_all: Dict[Tuple[str, str, str], List[int]] = defaultdict(lambda: [0, 0, 0, 0, 0])
        c_ext_mod5: Dict[Tuple[str, str, str], List[int]] = defaultdict(lambda: [0, 0, 0, 0, 0])

        earliest_rec: Dict[Tuple[str, str], PairedEventRecord] = {}
        for rec in swap.records:
            if rec.event_type in (CAT_MARRIAGE, CAT_CHILDBIRTH):
                k = (rec.person_id, rec.event_type)
                if k not in earliest_rec or rec.real_date_utc < earliest_rec[k].real_date_utc:
                    earliest_rec[k] = rec
        c_first: Dict[Tuple[str, str], List[int]] = defaultdict(lambda: [0, 0, 0, 0, 0])

        for rec in swap.records:
            sn = snaps.get(rec.person_id)
            if sn is None:
                continue
            d9, d7, d10 = vargas[rec.person_id]
            by_cat_age_r[rec.event_type].append(rec.real_age_years)
            by_cat_age_p[rec.event_type].append(rec.placebo_age_years)
            by_cat_yr_r[rec.event_type].append(float(rec.real_date_utc.year))
            by_cat_yr_p[rec.event_type].append(float(rec.placebo_date_utc.year))

            r_core, r_ext = evaluate_event_all(rec.event_type, rec.real_date_utc, sn, d9, d7, d10, transit_cache)
            p_core, p_ext = evaluate_event_all(rec.event_type, rec.placebo_date_utc, sn, d9, d7, d10, transit_cache)

            is_first = (
                rec.event_type in (CAT_MARRIAGE, CAT_CHILDBIRTH)
                and earliest_rec.get((rec.person_id, rec.event_type)) is rec
            )

            for f in CORE_FORMULAS:
                rv, pv = r_core[f], p_core[f]
                acc = c_core_all[(rec.event_type, f)]
                acc[0] += 1; acc[1] += rv; acc[2] += pv
                if rv == 1 and pv == 0:
                    acc[3] += 1
                elif rv == 0 and pv == 1:
                    acc[4] += 1
                if rec.minute_mod5_nonzero:
                    am = c_core_mod5[(rec.event_type, f)]
                    am[0] += 1; am[1] += rv; am[2] += pv
                    if rv == 1 and pv == 0:
                        am[3] += 1
                    elif rv == 0 and pv == 1:
                        am[4] += 1
                if is_first:
                    af = c_first[(rec.event_type, f)]
                    af[0] += 1; af[1] += rv; af[2] += pv
                    if rv == 1 and pv == 0:
                        af[3] += 1
                    elif rv == 0 and pv == 1:
                        af[4] += 1

            for key, rv in r_ext.items():
                pv = p_ext[key]
                acc = c_ext_all[key]
                acc[0] += 1; acc[1] += rv; acc[2] += pv
                if rv == 1 and pv == 0:
                    acc[3] += 1
                elif rv == 0 and pv == 1:
                    acc[4] += 1
                if rec.minute_mod5_nonzero:
                    am = c_ext_mod5[key]
                    am[0] += 1; am[1] += rv; am[2] += pv
                    if rv == 1 and pv == 0:
                        am[3] += 1
                    elif rv == 0 and pv == 1:
                        am[4] += 1

        core_rows = []
        core_mod5_rows = []
        for cat in ALL_CATEGORIES:
            for f in CORE_FORMULAS:
                d = summarize_paired_counts(*c_core_all[(cat, f)])
                d.update({"event_type": cat, "formula": f, "seed": seed})
                core_rows.append(d)
                core_seed_rows[(cat, f)].append(d)
                dm = summarize_paired_counts(*c_core_mod5[(cat, f)])
                dm.update({"event_type": cat, "formula": f, "seed": seed})
                core_mod5_rows.append(dm)
                core_seed_mod5[(cat, f)].append(dm)
        for rows in (core_rows, core_mod5_rows):
            adjs = holm_bonferroni([r["p_two"] for r in rows])
            for r, a in zip(rows, adjs):
                r["p_adj"] = a

        ext_rows = []
        ext_mod5_rows = []
        for key in EXT_MATRIX:
            blk, tgt, f = key
            d = summarize_paired_counts(*c_ext_all[key])
            d.update({"block": blk, "target": tgt, "formula": f, "seed": seed})
            ext_rows.append(d)
            ext_seed_rows[key].append(d)
            dm = summarize_paired_counts(*c_ext_mod5[key])
            dm.update({"block": blk, "target": tgt, "formula": f, "seed": seed})
            ext_mod5_rows.append(dm)
            ext_seed_mod5[key].append(dm)
        for rows in (ext_rows, ext_mod5_rows):
            adjs = holm_bonferroni([r["p_two"] for r in rows])
            for r, a in zip(rows, adjs):
                r["p_adj"] = a

        for cat in (CAT_MARRIAGE, CAT_CHILDBIRTH):
            for f in CORE_FORMULAS:
                df1 = summarize_paired_counts(*c_first[(cat, f)])
                df1.update({"event_type": cat, "formula": f, "seed": seed})
                first_event_sens[(cat, f)].append(df1)

        if s_idx == 0:
            primary_core_all = core_rows
            primary_core_mod5 = core_mod5_rows
            primary_ext_all = ext_rows
            primary_ext_mod5 = ext_mod5_rows
            for cat in ALL_CATEGORIES:
                ar, ap = by_cat_age_r[cat], by_cat_age_p[cat]
                yr, yp = by_cat_yr_r[cat], by_cat_yr_p[cat]
                if ar:
                    ks_a = stats.ks_2samp(ar, ap)
                    ks_y = stats.ks_2samp(yr, yp)
                    seed_meta.append(
                        {
                            "cat": cat,
                            "n_paired": len(ar),
                            "excluded_no_valid": swap.excluded_no_valid_placebo[cat],
                            "excluded_oob": swap.excluded_out_of_bounds[cat],
                            "d_age": float(np.mean(ar) - np.mean(ap)),
                            "ks_age_p": float(ks_a.pvalue),
                            "d_yr": float(np.mean(yr) - np.mean(yp)),
                            "ks_yr_p": float(ks_y.pvalue),
                        }
                    )

    core_5seed = []
    for cat in ALL_CATEGORIES:
        for f in CORE_FORMULAS:
            rs = core_seed_rows[(cat, f)]
            lifts = [r["lift_pp"] for r in rs]
            ptwos = [r["p_two"] for r in rs]
            padjs = [r["p_adj"] for r in rs]
            r0 = rs[0]
            core_5seed.append(
                {
                    "event_type": cat,
                    "formula": f,
                    "n": r0["n"],
                    "med_lift": float(np.median(lifts)),
                    "mean_lift": float(np.mean(lifts)),
                    "min_p_two": float(np.min(ptwos)),
                    "med_p_two": float(np.median(ptwos)),
                    "med_p_adj": float(np.median(padjs)),
                    "passes_holm": sum(1 for a in padjs if a < 0.05),
                    "mde_05": r0["mde_05"],
                    "mde_01": r0["mde_01"],
                }
            )

    first_rows = []
    for cat in (CAT_MARRIAGE, CAT_CHILDBIRTH):
        for f in CORE_FORMULAS:
            rs = first_event_sens[(cat, f)]
            r0 = rs[0]
            first_rows.append(
                {
                    "event_type": cat,
                    "formula": f,
                    "n": r0["n"],
                    "med_lift": float(np.median([r["lift_pp"] for r in rs])),
                    "med_p_two": float(np.median([r["p_two"] for r in rs])),
                    "min_p_two": float(np.min([r["p_two"] for r in rs])),
                    "b": r0["b"],
                    "c": r0["c"],
                }
            )
    first_adjs = holm_bonferroni([r["med_p_two"] for r in first_rows])
    for r, a in zip(first_rows, first_adjs):
        r["med_p_adj"] = a

    total_core_passes = sum(1 for r in core_5seed if r["passes_holm"] >= 3)
    total_ext_passes = sum(1 for r in primary_ext_all if r["p_adj"] < 0.05)
    elapsed = time.time() - t0

    lines: List[str] = []
    lines.append("# Track 1: Event Timing Analysis Report — zero-jyotish\n")
    lines.append(f"- **Dataset SHA-256:** `{dataset_sha256}`")
    lines.append(f"- **Ephemeris Mode:** `{ephe_mode}` (Geocentric Apparent Sidereal, True Chitra Paksha `SIDM_TRUE_CITRA`, True Node)")
    lines.append(f"- **Placebo Engine:** Symmetric Birth-Cohort Risk Set Pair-Swapping (`|birth_year_A - birth_year_B| <= {DEFAULT_COHORT_WINDOW_YEARS}`)")
    lines.append(f"- **Seeds:** `{', '.join(str(s) for s in seeds)}` (5-seed replication)")
    lines.append(f"- **T_cutoff:** `{t_cutoff.strftime('%Y-%m-%d')}` | **Eval Errors:** `{eval_errors}` | **Runtime:** `{elapsed:.2f}s`")
    lines.append(f"- **Unique Hypothesis Count (`M`):** `42` (Core Rules: `6 events × 7 formulas`) + `75` (Extended Rules: `15 + 36 + 24`) = **`117`** nominal tests (note: `F1..F3`/`F1_2` and `Sidereal`/`Savana` are correlated; effective independent `M_eff < 117`).")
    lines.append(f"- **Overall Holm-Bonferroni Summary:** Core Rules (`>=3/5` seeds `p_adj < 0.05`, family `M = 42`): **`{total_core_passes}/42`** | Extended Rules (seed `{seeds[0]}` `p_adj < 0.05`, family `M = 75`): **`{total_ext_passes}/75`**\n")

    lines.append("## 1. Risk Set Placebo Balance Audit (Primary Seed `300001`)\n")
    lines.append("| Event | N_paired | Excl_no_partner | Excl_age_oob | ΔAge (yr) | KS_age p | ΔYear (yr) | KS_year p |")
    lines.append("|---|---:|---:|---:|---:|---:|---:|---:|")
    for sm in seed_meta:
        lines.append(
            f"| {sm['cat']} | {sm['n_paired']} | {sm['excluded_no_valid']} | {sm['excluded_oob']} | "
            f"{sm['d_age']:+.4f} | {sm['ks_age_p']:.4f} | {sm['d_yr']:+.4f} | {sm['ks_yr_p']:.4f} |"
        )

    lines.append("\n## 2. Core Rules (42) — Primary Seed (`300001`) All AA (`M = 42`)\n")
    lines.append("| Event | Formula | N | Real% | Plac% | Δpp [95% CI] | b / c | OR [95% CI] | p_two | p_one | p_adj (Holm) |")
    lines.append("|---|---|---:|---:|---:|---|---:|---|---:|---:|---:|")
    for r in primary_core_all:
        lines.append(
            f"| {r['event_type']} | `{r['formula']}` | {r['n']} | {r['rate_r']:.2f}% | {r['rate_p']:.2f}% | "
            f"{r['lift_pp']:+.2f} [{r['ci_lo']:+.2f}, {r['ci_hi']:+.2f}] | {r['b']} / {r['c']} | "
            f"{_fmt_or(r['or_est'], r['or_lo'], r['or_hi'])} | {r['p_two']:.4g} | {r['p_one']:.4g} | {r['p_adj']:.4g} |"
        )

    lines.append("\n## 3. Core Rules (42) — 5-Seed Replication Summary (`300001..300005`, `M = 42`)\n")
    lines.append("| Event | Formula | N | Med Δpp | Mean Δpp | Min p_two | Med p_two | Med p_adj | Seeds p_adj<0.05 | MDE (α=0.05) | MDE (α=0.01) |")
    lines.append("|---|---|---:|---:|---:|---:|---:|---:|---:|---:|---:|")
    for r in core_5seed:
        lines.append(
            f"| {r['event_type']} | `{r['formula']}` | {r['n']} | {r['med_lift']:+.2f} | {r['mean_lift']:+.2f} | "
            f"{r['min_p_two']:.4g} | {r['med_p_two']:.4g} | {r['med_p_adj']:.4g} | {r['passes_holm']}/5 | "
            f"±{r['mde_05']:.2f} pp | ±{r['mde_01']:.2f} pp |"
        )

    lines.append("\n## 4. Core Rules (42) — Non-Rounded Minutes (`minute % 5 != 0`, Seed `300001`)\n")
    lines.append("| Event | Formula | N | Real% | Plac% | Δpp [95% CI] | b / c | p_two | p_adj |")
    lines.append("|---|---|---:|---:|---:|---|---:|---:|---:|")
    for r in primary_core_mod5:
        lines.append(
            f"| {r['event_type']} | `{r['formula']}` | {r['n']} | {r['rate_r']:.2f}% | {r['rate_p']:.2f}% | "
            f"{r['lift_pp']:+.2f} [{r['ci_lo']:+.2f}, {r['ci_hi']:+.2f}] | {r['b']} / {r['c']} | {r['p_two']:.4g} | {r['p_adj']:.4g} |"
        )

    lines.append("\n## 5. Sensitivity: 1-Event-Per-Person (`Marriage` & `ChildBirth`, First Event Only, 5-Seed Median)\n")
    lines.append("| Event | Formula | N_persons | Med Δpp | b / c (s1) | Min p_two | Med p_two | Med p_adj (M=14) |")
    lines.append("|---|---|---:|---:|---:|---:|---:|---:|")
    for r in first_rows:
        lines.append(
            f"| {r['event_type']} | `{r['formula']}` | {r['n']} | {r['med_lift']:+.2f} | {r['b']} / {r['c']} | "
            f"{r['min_p_two']:.4g} | {r['med_p_two']:.4g} | {r['med_p_adj']:.4g} |"
        )

    lines.append("\n## 6. MDE Power Summary (Primary Event Categories, 80% Power)\n")
    lines.append("Computed post-hoc from observed discordant counts `(b + c)` assuming independent pairs (optimistic under swap-pair and within-person clustering). Slices with MDE >= 10 pp at Holm-adjusted `α = 0.05 / 42` (`0.00119`) or global `α = 0.05 / 117` (`0.00043`) leave moderate and large effects unexcluded.\n")
    lines.append("| Event | Formula (ref) | N | Discordant (b+c) | MDE α=0.05 (pp) | MDE α=0.05/42 (pp) | MDE α=0.05/117 (pp) | MDE Band |")
    lines.append("|---|---|---:|---:|---:|---:|---:|---|")
    for cat in ALL_CATEGORIES:
        ref = next((r for r in primary_core_all if r["event_type"] == cat and r["formula"] == "F2"), None)
        if ref is None:
            continue
        mde_holm42 = mde_delta_pp(ref["n"], ref["b"], ref["c"], alpha=0.05 / 42.0, power=0.80, two_sided=True)
        mde_holm117 = mde_delta_pp(ref["n"], ref["b"], ref["c"], alpha=0.05 / 117.0, power=0.80, two_sided=True)
        band = "MDE >= 10 pp" if (math.isnan(mde_holm42) or mde_holm42 >= 10.0) else "MDE < 10 pp"
        lines.append(
            f"| {cat} | `F2` | {ref['n']} | {ref['b']+ref['c']} | ±{ref['mde_05']:.2f} | ±{mde_holm42:.2f} | ±{mde_holm117:.2f} | {band} |"
        )

    for blk, title in (
        ("A_DeathMaraka", "7. Extended Rules Block A — Death Marakas (`H2`, `H7`, `H2|H7`, All AA, Seed `300001`)"),
        ("B_Savana360", "8. Extended Rules Block B — 360-Day Savana Vimshottari (All AA, Seed `300001`)"),
        ("C_Vargas", "9. Extended Rules Block C — Classical Vargas `D9`, `D7`, `D10` (All AA, Seed `300001`)"),
    ):
        lines.append(f"\n## {title}\n")
        lines.append("| Target | Formula | N | Real% | Plac% | Δpp | b / c | p_two | p_adj (Holm M=75) |")
        lines.append("|---|---|---:|---:|---:|---:|---:|---:|---:|")
        for r in primary_ext_all:
            if r["block"] == blk:
                lines.append(
                    f"| {r['target']} | `{r['formula']}` | {r['n']} | {r['rate_r']:.2f}% | {r['rate_p']:.2f}% | "
                    f"{r['lift_pp']:+.2f} | {r['b']} / {r['c']} | {r['p_two']:.4g} | {r['p_adj']:.4g} |"
                )

    summary = {
        "core_passes_holm": total_core_passes,
        "ext_passes_holm": total_ext_passes,
        "m_core": 42,
        "m_ext": 75,
        "m_total": 117,
        "core_primary_all": primary_core_all,
        "core_5seed": core_5seed,
        "first_event_sens": first_rows,
        "seed_meta": seed_meta,
        "runtime_s": elapsed,
    }
    return "\n".join(lines) + "\n", summary
