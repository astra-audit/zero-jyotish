"""Exploratory Phase 3 extension checks executed on the same c_sample.xml snapshot.

Run standalone via:
    python3 -m src.phase3_ext --xml <path> --ephe <dir> --out reports/PHASE3_EXTENSION.md
"""

from __future__ import annotations

import argparse
import math
import time
from collections import defaultdict
from datetime import datetime, timedelta, timezone
from pathlib import Path
from typing import Dict, List, Sequence, Tuple

import numpy as np
import swisseph as swe
from scipy import stats

from . import astro_core as ac
from .placebo import DEFAULT_COHORT_WINDOW_YEARS, build_symmetric_risk_set_placebos
from .track1_eval import (
    CORE_FORMULAS,
    evaluate_event_all,
    exact_mcnemar,
    holm_bonferroni,
    summarize_paired_counts,
)
from .track2_eval import DEFAULT_TRACK2_SEED, RULE_NAMES, _eval_btr_rules, _generate_shifts, _summarize_cohort
from .xml_parser import (
    ALL_CATEGORIES,
    CAT_CAREER,
    CAT_CHILDBIRTH,
    CAT_DEATH,
    CAT_DIVORCE,
    CAT_HEALTH_CRISIS,
    CAT_MARRIAGE,
    DAYS_PER_TROPICAL_YEAR,
    BirthChart,
    load_aa_charts,
    load_all_aa_natal_cases,
    sha256_file,
)

SEVEN_GRAHAS: Tuple[str, ...] = ("Sun", "Moon", "Mars", "Mercury", "Jupiter", "Venus", "Saturn")

BAV_EXPECTED_SUMS: Dict[str, int] = {
    "Sun": 48,
    "Moon": 49,
    "Mars": 39,
    "Mercury": 54,
    "Jupiter": 56,
    "Venus": 52,
    "Saturn": 39,
}

BAV_TABLES: Dict[str, Dict[str, Tuple[int, ...]]] = {
    "Sun": {
        "Sun": (1, 2, 4, 7, 8, 9, 10, 11),
        "Moon": (3, 6, 10, 11),
        "Mars": (1, 2, 4, 7, 8, 9, 10, 11),
        "Mercury": (3, 5, 6, 9, 10, 11, 12),
        "Jupiter": (5, 6, 9, 11),
        "Venus": (6, 7, 12),
        "Saturn": (1, 2, 4, 7, 8, 9, 10, 11),
        "Lagna": (3, 4, 6, 10, 11, 12),
    },
    "Moon": {
        "Sun": (3, 6, 7, 8, 10, 11),
        "Moon": (1, 3, 6, 7, 10, 11),
        "Mars": (2, 3, 5, 6, 9, 10, 11),
        "Mercury": (1, 3, 4, 5, 7, 8, 10, 11),
        "Jupiter": (1, 4, 7, 8, 10, 11, 12),
        "Venus": (3, 4, 5, 7, 9, 10, 11),
        "Saturn": (3, 5, 6, 11),
        "Lagna": (3, 6, 10, 11),
    },
    "Mars": {
        "Sun": (3, 5, 6, 10, 11),
        "Moon": (3, 6, 11),
        "Mars": (1, 2, 4, 7, 8, 10, 11),
        "Mercury": (3, 5, 6, 11),
        "Jupiter": (6, 10, 11, 12),
        "Venus": (6, 8, 11, 12),
        "Saturn": (1, 4, 7, 8, 9, 10, 11),
        "Lagna": (1, 3, 6, 10, 11),
    },
    "Mercury": {
        "Sun": (5, 6, 9, 11, 12),
        "Moon": (2, 4, 6, 8, 10, 11),
        "Mars": (1, 2, 4, 7, 8, 9, 10, 11),
        "Mercury": (1, 3, 5, 6, 9, 10, 11, 12),
        "Jupiter": (6, 8, 11, 12),
        "Venus": (1, 2, 3, 4, 5, 8, 9, 11),
        "Saturn": (1, 2, 4, 7, 8, 9, 10, 11),
        "Lagna": (1, 2, 4, 6, 8, 10, 11),
    },
    "Jupiter": {
        "Sun": (1, 2, 3, 4, 7, 8, 9, 10, 11),
        "Moon": (2, 5, 7, 9, 11),
        "Mars": (1, 2, 4, 7, 8, 10, 11),
        "Mercury": (1, 2, 4, 5, 6, 9, 10, 11),
        "Jupiter": (1, 2, 3, 4, 7, 8, 10, 11),
        "Venus": (2, 5, 6, 9, 10, 11),
        "Saturn": (3, 5, 6, 12),
        "Lagna": (1, 2, 4, 5, 6, 7, 9, 10, 11),
    },
    "Venus": {
        "Sun": (8, 11, 12),
        "Moon": (1, 2, 3, 4, 5, 8, 9, 11, 12),
        "Mars": (3, 5, 6, 9, 11, 12),
        "Mercury": (3, 5, 6, 9, 11),
        "Jupiter": (5, 8, 9, 10, 11),
        "Venus": (1, 2, 3, 4, 5, 8, 9, 10, 11),
        "Saturn": (3, 4, 5, 8, 9, 10, 11),
        "Lagna": (1, 2, 3, 4, 5, 8, 9, 11),
    },
    "Saturn": {
        "Sun": (1, 2, 4, 7, 8, 10, 11),
        "Moon": (3, 6, 11),
        "Mars": (3, 5, 6, 10, 11, 12),
        "Mercury": (6, 8, 9, 10, 11, 12),
        "Jupiter": (5, 6, 11, 12),
        "Venus": (6, 11, 12),
        "Saturn": (3, 5, 6, 11),
        "Lagna": (1, 3, 4, 6, 10, 11),
    },
}

RASHI_GUNAKARA: Tuple[int, ...] = (7, 10, 8, 4, 10, 5, 7, 8, 9, 5, 11, 12)
GRAHA_GUNAKARA: Dict[str, int] = {
    "Sun": 5,
    "Moon": 5,
    "Mars": 8,
    "Mercury": 5,
    "Jupiter": 10,
    "Venus": 7,
    "Saturn": 5,
}
DUAL_SIGN_PAIRS: Tuple[Tuple[int, int], ...] = ((0, 7), (1, 6), (2, 5), (8, 11), (9, 10))

BNN_KARAKA: Dict[str, str] = {
    CAT_DEATH: "Saturn",
    CAT_MARRIAGE: "Venus",
    CAT_DIVORCE: "Mars",
    CAT_CHILDBIRTH: "Jupiter",
    CAT_CAREER: "Saturn",
    CAT_HEALTH_CRISIS: "Mars",
}

SHIFT_OFFSETS_MIN: Tuple[int, ...] = (-15, -10, -5, 0, 5, 10, 15)
COMPOSITE_RULES: Tuple[str, ...] = (
    "N1_Pranapada_DC",
    "N3_Shiva24_DC",
    "N4_Gulika_D1_DC",
    "N4_Gulika_D9_DC",
    "N5_Shadvarga",
)


def compute_bav_and_sav(snap: ac.NatalSnapshot) -> Tuple[Dict[str, List[int]], List[int]]:
    contrib_sign: Dict[str, int] = {p: snap.planets[p].sign for p in SEVEN_GRAHAS}
    contrib_sign["Lagna"] = snap.lagna_sign
    bav: Dict[str, List[int]] = {}
    sav = [0] * 12
    for target in SEVEN_GRAHAS:
        row = [0] * 12
        table = BAV_TABLES[target]
        for contrib, offsets in table.items():
            base = contrib_sign[contrib]
            for h in offsets:
                idx = (base - 1 + h - 1) % 12
                row[idx] += 1
        assert sum(row) == BAV_EXPECTED_SUMS[target], f"BAV sum mismatch for {target}: {sum(row)}"
        bav[target] = row
        for i in range(12):
            sav[i] += row[i]
    assert sum(sav) == 337, f"SAV total mismatch: {sum(sav)}"
    return bav, sav


def saturn_shodhya_pinda(sat_bav: Sequence[int], snap: ac.NatalSnapshot) -> int:
    vals = list(sat_bav)
    for start in range(4):
        idxs = (start, start + 4, start + 8)
        m = min(vals[i] for i in idxs)
        for i in idxs:
            vals[i] -= m

    occupied = [0] * 12
    for p in SEVEN_GRAHAS:
        occupied[snap.planets[p].sign - 1] += 1

    for a, b in DUAL_SIGN_PAIRS:
        oa, ob = occupied[a] > 0, occupied[b] > 0
        if oa and ob:
            continue
        if not oa and not ob:
            if vals[a] == vals[b]:
                vals[a] = 0
                vals[b] = 0
            elif vals[a] > vals[b]:
                vals[a] = vals[b]
            else:
                vals[b] = vals[a]
        elif oa and not ob:
            if vals[b] > vals[a]:
                vals[b] = vals[a]
            elif vals[b] < vals[a]:
                vals[b] = 0
        else:
            if vals[a] > vals[b]:
                vals[a] = vals[b]
            elif vals[a] < vals[b]:
                vals[a] = 0

    rashi_pinda = sum(vals[i] * RASHI_GUNAKARA[i] for i in range(12))
    graha_pinda = sum(vals[snap.planets[p].sign - 1] * GRAHA_GUNAKARA[p] for p in SEVEN_GRAHAS)
    return rashi_pinda + graha_pinda


def _transit_all_signs_noon(
    ev_dt: datetime, cache: Dict[Tuple[int, int, int], Dict[str, int]]
) -> Dict[str, int]:
    key = (ev_dt.year, ev_dt.month, ev_dt.day)
    cached = cache.get(key)
    if cached is not None:
        return cached
    noon = datetime(ev_dt.year, ev_dt.month, ev_dt.day, 12, 0, 0, tzinfo=timezone.utc)
    jd = ac.calc_julian_day(noon)
    signs: Dict[str, int] = {}
    for p in ("Mars", "Jupiter", "Saturn", "Rahu", "Ketu"):
        lon, _, _ = ac.calculate_planet(jd, p)
        signs[p] = ac.lon_to_sign(lon)
    cache[key] = signs
    return signs


def _chain_signs(base_sign: int, offsets_1based: Tuple[int, ...]) -> set:
    return {((base_sign - 1 + off - 1) % 12) + 1 for off in offsets_1based}


def _modality(sign: int) -> str:
    m = sign % 3
    if m == 1:
        return "C"
    if m == 2:
        return "F"
    return "D"


def _jaimini_pair_score(sign_a: int, sign_b: int) -> int:
    pair = sorted((_modality(sign_a), _modality(sign_b)))
    if pair == ["C", "C"] or pair == ["D", "F"]:
        return 1
    if pair == ["F", "F"] or pair == ["C", "D"]:
        return -1
    return 0


def _hora_lagna_sign(birth_utc: datetime, lat: float, lon: float) -> int:
    jd = ac.calc_julian_day(birth_utc)
    cyc = ac.resolve_sun_cycle(jd, lat, lon, 100.0, ac.SUNRISE_DISC_CENTER_REFR)
    sun_sr, _, _ = ac.calculate_planet(cyc.prev_sunrise_jd, "Sun")
    elapsed_hours = (jd - cyc.prev_sunrise_jd) * 24.0
    if elapsed_hours < 0.0:
        elapsed_hours += 24.0
    hl_lon = ac.norm_deg(sun_sr + elapsed_hours * 30.0)
    return ac.lon_to_sign(hl_lon)


def _jaimini_3pair_total(birth_utc: datetime, lat: float, lon: float, snap: ac.NatalSnapshot) -> Tuple[int, int]:
    l1 = ac.SIGN_LORD[snap.lagna_sign]
    h8_sign = ac.house_to_sign(snap.lagna_sign, 8)
    l8 = ac.SIGN_LORD[h8_sign]
    hl_sign = _hora_lagna_sign(birth_utc, lat, lon)
    p1 = _jaimini_pair_score(snap.planets[l1].sign, snap.planets[l8].sign)
    p2 = _jaimini_pair_score(snap.planets["Moon"].sign, snap.planets["Saturn"].sign)
    p3 = _jaimini_pair_score(snap.lagna_sign, hl_sign)
    return p1 + p2 + p3, hl_sign


def _rec_mcnemar(acc: List[int], rv: int, pv: int) -> None:
    acc[0] += 1
    acc[1] += rv
    acc[2] += pv
    if rv == 1 and pv == 0:
        acc[3] += 1
    elif rv == 0 and pv == 1:
        acc[4] += 1


def _row_from_acc(check: str, test_id: str, acc: Sequence[int], note: str = "") -> Dict:
    s = summarize_paired_counts(*acc)
    return {
        "check": check,
        "test": test_id,
        "n": s["n"],
        "metric": f"{s['lift_pp']:+.2f} pp ({s['rate_r']:.2f}% vs {s['rate_p']:.2f}%, b/c={s['b']}/{s['c']})",
        "lift_pp": s["lift_pp"],
        "p_raw": s["p_two"],
        "note": note,
    }


def run_phase3(xml_path: Path, ephe_dir: Path | None, out_path: Path, allow_moshier: bool = False) -> Dict:
    t0 = time.time()
    ds_sha = sha256_file(xml_path)
    ephe_mode = ac.init_ephe(ephe_dir, allow_moshier=allow_moshier)
    results: List[Dict] = []

    try:
        charts_t1, _funnel, t_cutoff = load_aa_charts(xml_path)
        cases_t2, counts_t2 = load_all_aa_natal_cases(xml_path)
        swap = build_symmetric_risk_set_placebos(
            charts_t1, t_cutoff, seed=300001, cohort_window_years=DEFAULT_COHORT_WINDOW_YEARS
        )
        chart_by_id: Dict[str, BirthChart] = {ch.chart_id: ch for ch in charts_t1}

        ac.set_astro_modes(sid_mode=swe.SIDM_LAHIRI, node_mode=swe.MEAN_NODE)
        snaps_lm: Dict[str, ac.NatalSnapshot] = {}
        vargas_lm: Dict[str, Tuple] = {}
        for ch in charts_t1:
            sn = ac.compute_natal_snapshot(ch.birth_utc, ch.birth_jd, ch.lat, ch.lon)
            snaps_lm[ch.chart_id] = sn
            vargas_lm[ch.chart_id] = (
                ac.build_varga_snapshot(sn, 9),
                ac.build_varga_snapshot(sn, 7),
                ac.build_varga_snapshot(sn, 10),
            )
        tcache_lm_pair: Dict[Tuple[int, int, int], Tuple[int, int]] = {}
        tcache_lm_all: Dict[Tuple[int, int, int], Dict[str, int]] = {}

        c1_t1: Dict[Tuple[str, str], List[int]] = defaultdict(lambda: [0, 0, 0, 0, 0])
        c2_bnn: Dict[str, List[int]] = defaultdict(lambda: [0, 0, 0, 0, 0])
        bnn_cat_desc: Dict[str, List[int]] = defaultdict(lambda: [0, 0, 0, 0, 0])

        for rec in swap.records:
            sn = snaps_lm[rec.person_id]
            d9, d7, d10 = vargas_lm[rec.person_id]
            r_core, _ = evaluate_event_all(rec.event_type, rec.real_date_utc, sn, d9, d7, d10, tcache_lm_pair)
            p_core, _ = evaluate_event_all(rec.event_type, rec.placebo_date_utc, sn, d9, d7, d10, tcache_lm_pair)
            for f in CORE_FORMULAS:
                _rec_mcnemar(c1_t1[(rec.event_type, f)], r_core[f], p_core[f])

            karaka = BNN_KARAKA[rec.event_type]
            k_sign = sn.planets[karaka].sign
            s_159 = _chain_signs(k_sign, (1, 5, 9))
            s_212 = _chain_signs(k_sign, (2, 12))
            s_7 = _chain_signs(k_sign, (7,))
            s_all = s_159 | s_212 | s_7

            tr_r = _transit_all_signs_noon(rec.real_date_utc, tcache_lm_all)
            tr_p = _transit_all_signs_noon(rec.placebo_date_utc, tcache_lm_all)

            _rec_mcnemar(c2_bnn["BNN_159_Jup"], int(tr_r["Jupiter"] in s_159), int(tr_p["Jupiter"] in s_159))
            _rec_mcnemar(c2_bnn["BNN_159_Sat"], int(tr_r["Saturn"] in s_159), int(tr_p["Saturn"] in s_159))
            _rec_mcnemar(c2_bnn["BNN_159_Rahu"], int(tr_r["Rahu"] in s_159), int(tr_p["Rahu"] in s_159))
            _rec_mcnemar(c2_bnn["BNN_159_Ketu"], int(tr_r["Ketu"] in s_159), int(tr_p["Ketu"] in s_159))
            _rec_mcnemar(c2_bnn["BNN_212_Jup"], int(tr_r["Jupiter"] in s_212), int(tr_p["Jupiter"] in s_212))
            _rec_mcnemar(c2_bnn["BNN_212_Sat"], int(tr_r["Saturn"] in s_212), int(tr_p["Saturn"] in s_212))
            _rec_mcnemar(c2_bnn["BNN_7_Jup"], int(tr_r["Jupiter"] in s_7), int(tr_p["Jupiter"] in s_7))
            _rec_mcnemar(c2_bnn["BNN_7_Sat"], int(tr_r["Saturn"] in s_7), int(tr_p["Saturn"] in s_7))
            dbl_r = int(tr_r["Jupiter"] in s_all and tr_r["Saturn"] in s_all)
            dbl_p = int(tr_p["Jupiter"] in s_all and tr_p["Saturn"] in s_all)
            _rec_mcnemar(c2_bnn["BNN_Any_DoubleJupSat"], dbl_r, dbl_p)
            _rec_mcnemar(bnn_cat_desc[rec.event_type], dbl_r, dbl_p)

        for cat in ALL_CATEGORIES:
            for f in CORE_FORMULAS:
                results.append(_row_from_acc("1_LahiriMean_T1", f"LM_{cat}_{f}", c1_t1[(cat, f)]))

        shifts_t2 = _generate_shifts(len(cases_t2), DEFAULT_TRACK2_SEED)
        pairs_t2_lm: List[Tuple[Dict[str, int], Dict[str, int]]] = []
        for ch, sh in zip(cases_t2, shifts_t2):
            t_fake = ch.birth_utc + timedelta(seconds=sh)
            try:
                rt = _eval_btr_rules(ch.birth_utc, ch.lat, ch.lon, ch.gender)
                rf = _eval_btr_rules(t_fake, ch.lat, ch.lon, ch.gender)
                pairs_t2_lm.append((rt, rf))
            except Exception:
                continue
        rows_t2_lm = _summarize_cohort(pairs_t2_lm)
        for r in rows_t2_lm:
            results.append(
                {
                    "check": "1_LahiriMean_T2",
                    "test": f"LM_{r['rule']}",
                    "n": r["n"],
                    "metric": f"{r['lift_pp']:+.2f} pp ({r['hit_true_pct']:.2f}% vs {r['hit_fake_pct']:.2f}%, b/c={r['b']}/{r['c']})",
                    "lift_pp": r["lift_pp"],
                    "p_raw": r["p_two"],
                    "note": "",
                }
            )

        for tid in (
            "BNN_159_Jup", "BNN_159_Sat", "BNN_159_Rahu", "BNN_159_Ketu",
            "BNN_212_Jup", "BNN_212_Sat", "BNN_7_Jup", "BNN_7_Sat", "BNN_Any_DoubleJupSat",
        ):
            results.append(_row_from_acc("2_BNN_LahiriMean", tid, c2_bnn[tid]))

        ac.set_astro_modes(sid_mode=swe.SIDM_TRUE_CITRA, node_mode=swe.TRUE_NODE)
        snaps_tc: Dict[str, ac.NatalSnapshot] = {}
        vargas_tc: Dict[str, Tuple] = {}
        bavs_tc: Dict[str, Dict[str, List[int]]] = {}
        pinda_tc: Dict[str, int] = {}
        sav_verified = 0
        for ch in charts_t1:
            sn = ac.compute_natal_snapshot(ch.birth_utc, ch.birth_jd, ch.lat, ch.lon)
            snaps_tc[ch.chart_id] = sn
            vargas_tc[ch.chart_id] = (
                ac.build_varga_snapshot(sn, 9),
                ac.build_varga_snapshot(sn, 7),
                ac.build_varga_snapshot(sn, 10),
            )
            bav, _sav = compute_bav_and_sav(sn)
            bavs_tc[ch.chart_id] = bav
            pinda_tc[ch.chart_id] = saturn_shodhya_pinda(bav["Saturn"], sn)
            sav_verified += 1

        tcache_tc_pair: Dict[Tuple[int, int, int], Tuple[int, int]] = {}
        tcache_tc_all: Dict[Tuple[int, int, int], Dict[str, int]] = {}

        c3_paksha: Dict[str, List[int]] = defaultdict(lambda: [0, 0, 0, 0, 0])
        c4_av: Dict[str, List[int]] = defaultdict(lambda: [0, 0, 0, 0, 0])
        c6_sum4: Dict[str, List[int]] = defaultdict(lambda: [0, 0, 0, 0, 0])

        for rec in swap.records:
            sn = snaps_tc[rec.person_id]
            d9, d7, d10 = vargas_tc[rec.person_id]
            bav = bavs_tc[rec.person_id]
            pinda_sign = ((pinda_tc[rec.person_id] - 1) % 12) + 1
            pinda_trine = _chain_signs(pinda_sign, (1, 5, 9))

            r_core, _ = evaluate_event_all(rec.event_type, rec.real_date_utc, sn, d9, d7, d10, tcache_tc_pair)
            p_core, _ = evaluate_event_all(rec.event_type, rec.placebo_date_utc, sn, d9, d7, d10, tcache_tc_pair)

            elong = ac.norm_deg(sn.moon_lon - sn.planets["Sun"].longitude)
            paksha = "Shukla" if elong < 180.0 else "Krishna"
            for f in ("F1", "F2", "F1_2"):
                _rec_mcnemar(c3_paksha[f"Pooled_{paksha}_{f}"], r_core[f], p_core[f])
                if rec.event_type == CAT_DEATH:
                    _rec_mcnemar(c3_paksha[f"Death_{paksha}_{f}"], r_core[f], p_core[f])

            tr_r = _transit_all_signs_noon(rec.real_date_utc, tcache_tc_all)
            tr_p = _transit_all_signs_noon(rec.placebo_date_utc, tcache_tc_all)

            sat_br = bav["Saturn"][tr_r["Saturn"] - 1]
            sat_bp = bav["Saturn"][tr_p["Saturn"] - 1]
            jup_br = bav["Jupiter"][tr_r["Jupiter"] - 1]
            jup_bp = bav["Jupiter"][tr_p["Jupiter"] - 1]
            mar_br = bav["Mars"][tr_r["Mars"] - 1]
            mar_bp = bav["Mars"][tr_p["Mars"] - 1]

            if rec.event_type == CAT_DEATH:
                _rec_mcnemar(c4_av["AV_Sat_BAV_Low_Death"], int(sat_br <= 3), int(sat_bp <= 3))
                _rec_mcnemar(
                    c4_av["AV_Sat_Shodhya_Pinda_Death"],
                    int(tr_r["Saturn"] in pinda_trine),
                    int(tr_p["Saturn"] in pinda_trine),
                )
            if rec.event_type in (CAT_MARRIAGE, CAT_CHILDBIRTH, CAT_CAREER):
                _rec_mcnemar(c4_av["AV_Jup_BAV_High_Pos"], int(jup_br >= 5), int(jup_bp >= 5))
            _rec_mcnemar(c4_av["AV_Zero_Rekha_Sat_Pooled"], int(sat_br == 0), int(sat_bp == 0))
            _rec_mcnemar(
                c4_av["AV_Zero_Rekha_Any3_Pooled"],
                int(sat_br == 0 or jup_br == 0 or mar_br == 0),
                int(sat_bp == 0 or jup_bp == 0 or mar_bp == 0),
            )
            _rec_mcnemar(
                c4_av["AV_Sat_Shodhya_Pinda_Pooled"],
                int(tr_r["Saturn"] in pinda_trine),
                int(tr_p["Saturn"] in pinda_trine),
            )

            sum4_lon = ac.norm_deg(
                sn.planets["Sun"].longitude
                + sn.planets["Moon"].longitude
                + sn.planets["Jupiter"].longitude
                + sn.planets["Saturn"].longitude
            )
            sum4_sign = ac.lon_to_sign(sum4_lon)
            sum4_trine = _chain_signs(sum4_sign, (1, 5, 9))
            _rec_mcnemar(
                c6_sum4["Sum4_Sat_Exact_Pooled"],
                int(tr_r["Saturn"] == sum4_sign),
                int(tr_p["Saturn"] == sum4_sign),
            )
            _rec_mcnemar(
                c6_sum4["Sum4_Sat_Trine_Pooled"],
                int(tr_r["Saturn"] in sum4_trine),
                int(tr_p["Saturn"] in sum4_trine),
            )
            if rec.event_type == CAT_DEATH:
                _rec_mcnemar(
                    c6_sum4["Sum4_Sat_Exact_Death"],
                    int(tr_r["Saturn"] == sum4_sign),
                    int(tr_p["Saturn"] == sum4_sign),
                )

        for tid in (
            "Pooled_Shukla_F1", "Pooled_Shukla_F2", "Pooled_Shukla_F1_2",
            "Pooled_Krishna_F1", "Pooled_Krishna_F2", "Pooled_Krishna_F1_2",
            "Death_Shukla_F1", "Death_Shukla_F2", "Death_Shukla_F1_2",
            "Death_Krishna_F1", "Death_Krishna_F2", "Death_Krishna_F1_2",
        ):
            results.append(_row_from_acc("3_Paksha_Vimshottari", tid, c3_paksha[tid]))

        for tid in (
            "AV_Sat_BAV_Low_Death",
            "AV_Jup_BAV_High_Pos",
            "AV_Zero_Rekha_Sat_Pooled",
            "AV_Zero_Rekha_Any3_Pooled",
            "AV_Sat_Shodhya_Pinda_Death",
            "AV_Sat_Shodhya_Pinda_Pooled",
        ):
            results.append(_row_from_acc("4_Ashtakavarga", tid, c4_av[tid], note=f"SAV==337 asserted on {sav_verified} charts"))

        jaimini_rows: List[Tuple[int, float, int, bool]] = []
        for ch in charts_t1:
            deaths = [ev for ev in ch.events if ev.event_type == CAT_DEATH]
            if not deaths:
                continue
            dt = min(d.date_utc for d in deaths)
            age = (dt - ch.birth_utc).total_seconds() / (86400.0 * DAYS_PER_TROPICAL_YEAR)
            if age < 12.0:
                continue
            sn = snaps_tc[ch.chart_id]
            try:
                score, hl_sign = _jaimini_3pair_total(ch.birth_utc, ch.lat, ch.lon, sn)
                dt_m = ch.birth_utc - timedelta(minutes=15)
                dt_p = ch.birth_utc + timedelta(minutes=15)
                lag_m = ac.lon_to_sign(ac.calculate_lagna(ac.calc_julian_day(dt_m), ch.lat, ch.lon))
                lag_p = ac.lon_to_sign(ac.calculate_lagna(ac.calc_julian_day(dt_p), ch.lat, ch.lon))
                hl_m = _hora_lagna_sign(dt_m, ch.lat, ch.lon)
                hl_p = _hora_lagna_sign(dt_p, ch.lat, ch.lon)
                stable = (lag_m == sn.lagna_sign == lag_p) and (hl_m == hl_sign == hl_p)
                decade = (ch.birth_utc.year // 20) * 20
                jaimini_rows.append((score, age, decade, stable))
            except Exception:
                continue

        def _eval_jaimini_subset(sub: List[Tuple[int, float, int, bool]], tid: str) -> Dict:
            by_dec: Dict[int, List[float]] = defaultdict(list)
            for _sc, ag, dec, _st in sub:
                by_dec[dec].append(ag)
            dec_mean = {d: float(np.mean(vs)) for d, vs in by_dec.items()}
            scores = np.array([r[0] for r in sub], dtype=np.float64)
            ages_resid = np.array([r[1] - dec_mean[r[2]] for r in sub], dtype=np.float64)
            res = stats.spearmanr(scores, ages_resid)
            rho = float(res.statistic)
            pval = float(res.pvalue)
            alpa = [r[1] for r in sub if r[0] < 0]
            madh = [r[1] for r in sub if r[0] == 0]
            purn = [r[1] for r in sub if r[0] > 0]
            note = (
                f"mean_age Alpa={np.mean(alpa):.1f} (n={len(alpa)}), "
                f"Madhya={np.mean(madh):.1f} (n={len(madh)}), "
                f"Purna={np.mean(purn):.1f} (n={len(purn)})"
            )
            return {
                "check": "5_Jaimini_3Pairs",
                "test": tid,
                "n": len(sub),
                "metric": f"era-resid Spearman rho={rho:+.4f}",
                "lift_pp": rho,
                "p_raw": pval,
                "note": note,
            }

        results.append(_eval_jaimini_subset(jaimini_rows, "Jaimini_3Pair_Full"))
        results.append(_eval_jaimini_subset([r for r in jaimini_rows if r[3]], "Jaimini_3Pair_Stable15m"))

        for tid in ("Sum4_Sat_Exact_Death", "Sum4_Sat_Exact_Pooled", "Sum4_Sat_Trine_Pooled"):
            results.append(_row_from_acc("6_Sum4_SaturnCycle", tid, c6_sum4[tid]))

        shift_comp_by_off: Dict[int, List[float]] = {o: [] for o in SHIFT_OFFSETS_MIN}
        shift_rule_hits: Dict[Tuple[int, str], List[int]] = {(o, r): [] for o in SHIFT_OFFSETS_MIN for r, _ in RULE_NAMES}
        prana_0_vs_m15 = [0, 0, 0, 0, 0]
        neg_means: List[float] = []
        pos_means: List[float] = []
        zero_vals: List[float] = []
        other_means: List[float] = []
        shift_errors = 0

        for ch in cases_t2:
            per_off_comp: Dict[int, float] = {}
            per_off_rules: Dict[int, Dict[str, int]] = {}
            ok = True
            for off in SHIFT_OFFSETS_MIN:
                try:
                    ev = _eval_btr_rules(ch.birth_utc + timedelta(minutes=off), ch.lat, ch.lon, ch.gender)
                except Exception:
                    ok = False
                    break
                per_off_rules[off] = ev
                vals = []
                for rn in COMPOSITE_RULES:
                    if rn.startswith("N3_") or rn == "N5_Shadvarga":
                        if not ev["binary_gender"]:
                            continue
                    vals.append(float(ev[rn]))
                per_off_comp[off] = float(np.mean(vals)) if vals else float("nan")
            if not ok:
                shift_errors += 1
                continue
            for off in SHIFT_OFFSETS_MIN:
                shift_comp_by_off[off].append(per_off_comp[off])
                for rn, _desc in RULE_NAMES:
                    if (rn.startswith("N3_") or rn == "N5_Shadvarga") and not per_off_rules[off]["binary_gender"]:
                        continue
                    shift_rule_hits[(off, rn)].append(per_off_rules[off][rn])
            neg_means.append(float(np.mean([per_off_comp[-15], per_off_comp[-10], per_off_comp[-5]])))
            pos_means.append(float(np.mean([per_off_comp[5], per_off_comp[10], per_off_comp[15]])))
            zero_vals.append(per_off_comp[0])
            other_means.append(
                float(
                    np.mean(
                        [
                            per_off_comp[-15], per_off_comp[-10], per_off_comp[-5],
                            per_off_comp[5], per_off_comp[10], per_off_comp[15],
                        ]
                    )
                )
            )
            _rec_mcnemar(prana_0_vs_m15, per_off_rules[0]["N1_Pranapada_DC"], per_off_rules[-15]["N1_Pranapada_DC"])

        diff_np = np.array(neg_means) - np.array(pos_means)
        t_np = stats.ttest_rel(neg_means, pos_means)
        results.append(
            {
                "check": "7_GlobalShift",
                "test": "Shift_Neg_vs_Pos_Composite",
                "n": len(diff_np),
                "metric": f"{float(np.mean(diff_np))*100.0:+.3f} pp (neg={float(np.mean(neg_means))*100.0:.2f}% vs pos={float(np.mean(pos_means))*100.0:.2f}%)",
                "lift_pp": float(np.mean(diff_np)) * 100.0,
                "p_raw": float(t_np.pvalue),
                "note": f"errors={shift_errors}",
            }
        )
        diff_0o = np.array(zero_vals) - np.array(other_means)
        t_0o = stats.ttest_rel(zero_vals, other_means)
        results.append(
            {
                "check": "7_GlobalShift",
                "test": "Shift_0_vs_MeanShift_Composite",
                "n": len(diff_0o),
                "metric": f"{float(np.mean(diff_0o))*100.0:+.3f} pp (0m={float(np.mean(zero_vals))*100.0:.2f}% vs rest={float(np.mean(other_means))*100.0:.2f}%)",
                "lift_pp": float(np.mean(diff_0o)) * 100.0,
                "p_raw": float(t_0o.pvalue),
                "note": "",
            }
        )
        results.append(_row_from_acc("7_GlobalShift", "Shift_0_vs_Neg15_Pranapada", prana_0_vs_m15))

    finally:
        ac.set_astro_modes(sid_mode=swe.SIDM_TRUE_CITRA, node_mode=swe.TRUE_NODE)
        ac.close_ephe()

    m_total = len(results)
    adjs = holm_bonferroni([r["p_raw"] for r in results])
    for r, a in zip(results, adjs):
        r["p_adj"] = a
        r["status"] = "DETECTED" if a < 0.05 else "NOT DETECTED"

    elapsed = time.time() - t0
    passes = sum(1 for r in results if r["p_adj"] < 0.05)

    lines: List[str] = []
    lines.append("# Phase 3 Exploratory Extension Report — zero-jyotish\n")
    lines.append("> **EXPLORATORY EXTENSION NOTICE:** Executed on the same `2026-02-08` `c_sample.xml` snapshot *after* inspecting `Track 1–3`. This is a separate multiplicity family (`M = " + str(m_total) + "`) and does not replace or alter the frozen `Track 1–3` reports.\n")
    lines.append(f"- **Dataset SHA-256:** `{ds_sha}`")
    lines.append(f"- **Ephemeris Mode:** `{ephe_mode}`")
    lines.append(f"- **AA Natal Cohort (post `time_unknown` filter):** `valid_aa={counts_t2.valid_aa}` (`dropped_time_unknown={counts_t2.dropped_time_unknown}`)")
    lines.append(f"- **Event-Timing Cohort:** `charts={len(charts_t1)}`, `paired_records={len(swap.records)}`, `seed=300001`")
    lines.append(f"- **SAV Integrity Gate:** `SAV == 337` asserted on all `{sav_verified}` Track 1 charts before scoring.")
    lines.append(f"- **Multiplicity Family:** `M = {m_total}` (single Holm-Bonferroni correction across all 7 checks)")
    lines.append(f"- **Holm-Bonferroni Passes (`p_adj < 0.05`):** `{passes} / {m_total}`")
    lines.append(f"- **Runtime:** `{elapsed:.2f}s`\n")

    lines.append("## Frozen Conventions (Specified Prior to Execution)\n")
    lines.append("- **Check 1 (`Lahiri + Mean Node`):** `swe.SIDM_LAHIRI` + `swe.MEAN_NODE`, Track 1 core (`42` tests, seed `300001`) and Track 2 (`12` tests, seed `200001`, `valid_aa=3628`).")
    lines.append("- **Check 2 (Non-Lagna `BNN` + Slow Transits):** `Lahiri + Mean Node`, single-karaka map (`Death->Saturn`, `Marriage->Venus`, `Divorce->Mars`, `ChildBirth->Jupiter`, `Career->Saturn`, `HealthCrisis->Mars`), whole-sign chains `1-5-9`, `2-12`, `7` from karaka sign, pooled across Track 1 paired events.")
    lines.append("- **Check 3 (`Paksha` Phase Gate):** `True Chitra + True Node`, `Shuklapaksha` if `(Moon - Sun) mod 360 < 180`, else `Krishnapaksha`; Vimshottari `F1, F2, F1_2` stratified on `Death` and `Pooled`.")
    lines.append("- **Check 4 (`Ashtakavarga`):** `True Chitra + True Node`, canonical BPHS Ch. 71–73 tables (individual BAV sums `48, 49, 39, 54, 56, 52, 39`; `SAV == 337` asserted per chart). Tests 6 transit rules: (1) `AV_Sat_BAV_Low_Death` (`Death`, transit Saturn BAV bindus `<= 3`), (2) `AV_Jup_BAV_High_Pos` (`Marriage`/`ChildBirth`/`Career`, transit Jupiter BAV bindus `>= 5`), (3) `AV_Zero_Rekha_Sat_Pooled` (all paired events, transit Saturn BAV bindus `== 0`), (4) `AV_Zero_Rekha_Any3_Pooled` (all paired events, transit Saturn, Jupiter, or Mars BAV bindus `== 0` in its own BAV), (5) `AV_Sat_Shodhya_Pinda_Death` (`Death`), and (6) `AV_Sat_Shodhya_Pinda_Pooled` (all paired events). `Saturn Shodhya Pinda` uses Trikona + Ekadhipatya Shodhana with canonical Rashi/Graha Gunakaras; trigger is transit Saturn in `{1, 5, 9}` from `((Shodhya_Pinda - 1) % 12) + 1` (1-indexed: remainder `1 -> Aries`, `...`, `0 -> Pisces`).")
    lines.append("- **Check 5 (`Jaimini Three-Pairs Longevity`):** `True Chitra + True Node`, adult `Death` (`age >= 12`; `n = 1,780` covers all adult deaths in `charts = 2,003`, including `age > 95` records excluded from the `1,696` `[1, 95]` paired swaps). Pairs: `(Lagna Lord, 8th Lord)`, `(Moon, Saturn)`, `(Lagna, Hora Lagna)`. Pair score: `C+C` or `F+D` -> `+1` (`Purna`), `F+F` or `C+D` -> `-1` (`Alpa`), `D+D` or `C+F` -> `0` (`Madhya`). Era-centered by subtracting 20-year birth-cohort mean death age. Reports full subset and `±15 min` sign-stable `Lagna/Hora Lagna` subset.")
    lines.append("- **Check 6 (4-Planet Sum + Saturn Cycle):** `True Chitra + True Node`, `sum_sign = lon_to_sign((Sun + Moon + Jupiter + Saturn) mod 360)`. Tests transit Saturn exact sign occupancy and `{1, 5, 9}` trine hits.")
    lines.append("- **Check 7 (Global Shift Test):** `True Chitra + True Node`, fixed offsets `Δt ∈ {-15, -10, -5, 0, +5, +10, +15} min` on `valid_aa=3628`. Composite = mean of `(N1_Pranapada_DC, N3_Shiva24_DC, N4_Gulika_D1_DC, N4_Gulika_D9_DC, N5_Shadvarga)`. Tests (1) paired comparison of negative `[-15,-10,-5]` vs positive `[+5,+10,+15]` composite offsets, (2) `0m` vs mean shifted composite, and (3) `Shift_0_vs_Neg15_Pranapada` (`0m` vs `-15m` `N1_Pranapada_DC`).\n")

    lines.append("## Summary Table — All Phase 3 Tests (`M = " + str(m_total) + "`)\n")
    lines.append("| Check | Test | N | Metric | p_raw | p_adj (Holm) | Status |")
    lines.append("|---|---|---:|---|---:|---:|---|")
    for r in results:
        lines.append(
            f"| `{r['check']}` | `{r['test']}` | {r['n']} | {r['metric']} | {r['p_raw']:.4g} | {r['p_adj']:.4g} | {r['status']} |"
        )
    lines.append("")

    lines.append("## Appendix A: Check 7 Hit-Rate Profile Across `Δt ∈ [-15, +15] min`\n")
    header = "| Rule | " + " | ".join(f"{o:+d}m" for o in SHIFT_OFFSETS_MIN) + " |"
    sep = "|---|" + "---:|" * len(SHIFT_OFFSETS_MIN)
    lines.append(header)
    lines.append(sep)
    for rn, _desc in RULE_NAMES:
        vals = " | ".join(f"{float(np.mean(shift_rule_hits[(o, rn)]))*100.0:.2f}%" for o in SHIFT_OFFSETS_MIN)
        lines.append(f"| `{rn}` | {vals} |")
    comp_vals = " | ".join(f"{float(np.mean(shift_comp_by_off[o]))*100.0:.2f}%" for o in SHIFT_OFFSETS_MIN)
    lines.append(f"| **`Composite_5`** | **{comp_vals.replace(' | ', '** | **')}** |")
    lines.append("")

    lines.append("## Appendix B: Check 5 Jaimini Band Mean Ages (Descriptive)\n")
    for r in results:
        if r["check"] == "5_Jaimini_3Pairs":
            lines.append(f"- `{r['test']}` (`n={r['n']}`): {r['note']}")
    lines.append("")

    lines.append("## Appendix C: Check 2 BNN Double-Chain Lift by Event Type (Descriptive)\n")
    lines.append("| Event Type | N | Lift (pp) | Real% | Placebo% | b / c |")
    lines.append("|---|---:|---:|---:|---:|---:|")
    for cat in ALL_CATEGORIES:
        s = summarize_paired_counts(*bnn_cat_desc[cat])
        lines.append(
            f"| `{cat}` | {s['n']} | {s['lift_pp']:+.2f} | {s['rate_r']:.2f}% | {s['rate_p']:.2f}% | {s['b']} / {s['c']} |"
        )
    lines.append("")

    out_path.parent.mkdir(parents=True, exist_ok=True)
    out_path.write_text("\n".join(lines) + "\n", encoding="utf-8")

    return {
        "m_total": m_total,
        "passes": passes,
        "runtime_s": elapsed,
        "sav_verified": sav_verified,
        "results": results,
    }


def main() -> int:
    parser = argparse.ArgumentParser(description="Run zero-jyotish Phase 3 exploratory extension checks.")
    parser.add_argument("--xml", required=True, help="Path to Astro-Databank XML dataset")
    parser.add_argument("--ephe", default=None, help="Directory containing Swiss Ephemeris .se1 files")
    parser.add_argument("--allow-moshier", action="store_true", help="Allow Moshier fallback if .se1 files absent")
    parser.add_argument("--out", default="reports/PHASE3_EXTENSION.md", help="Output Markdown report path")
    args = parser.parse_args()

    summary = run_phase3(Path(args.xml), Path(args.ephe) if args.ephe else None, Path(args.out), args.allow_moshier)
    print(
        f"PHASE3 DONE | M={summary['m_total']} | passes={summary['passes']} | "
        f"sav_verified={summary['sav_verified']} | runtime={summary['runtime_s']:.2f}s"
    )
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
