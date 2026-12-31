"""Track 2: Natal BTR Ablation (12 rules, +/-30m shifted control, seed=200001)."""

from __future__ import annotations

import math
import time
from datetime import datetime, timedelta
from typing import Dict, List, Sequence, Tuple

import numpy as np
from scipy import stats

from . import astro_core as ac
from .track1_eval import exact_mcnemar, holm_bonferroni, mde_delta_pp
from .xml_parser import BirthChart, NatalExtractionCounts

DEFAULT_TRACK2_SEED = 200001
SHIFT_MIN_ABS_SEC = 120
SHIFT_MAX_ABS_SEC = 1800
ALT_METERS = 100.0

RULE_NAMES: Tuple[Tuple[str, str], ...] = (
    ("N1_Pranapada_DC", "Pranapada (disc_center_refr): D1 Lagna in {1,5,7,9}"),
    ("N1_Pranapada_UL", "Pranapada (upper_limb_refr): D1 Lagna in {1,5,7,9}"),
    ("N2_Kunda", "Kunda (Geocentric Apparent Moon): Nakshatra trine {1,10,19}"),
    ("N3_Shiva24_DC", "Tattva Shiva24 (disc_center_refr): equal 24m/4.8m polarity"),
    ("N3_Shiva24_UL", "Tattva Shiva24 (upper_limb_refr): equal 24m/4.8m polarity"),
    ("N3_Siddhanta90_DC", "Tattva Siddhanta90 (disc_center_refr): 90m Aaroha/Avaroha"),
    ("N3_Siddhanta90_UL", "Tattva Siddhanta90 (upper_limb_refr): 90m Aaroha/Avaroha"),
    ("N4_Gulika_D1_DC", "Gulika D1 (start of Saturn part, disc_center_refr)"),
    ("N4_Gulika_D9_DC", "Gulika D9 (start of Saturn part, disc_center_refr)"),
    ("N4_Mandi_D1_DC", "Mandi D1 (end of Saturn part, disc_center_refr)"),
    ("N4_Mandi_D9_DC", "Mandi D9 (end of Saturn part, disc_center_refr)"),
    ("N5_Shadvarga", "Shadvarga (D1,D2,D3,D9,D12,D30) majority odd=M/even=F"),
)


def _generate_shifts(n: int, seed: int, min_abs: int = SHIFT_MIN_ABS_SEC, max_abs: int = SHIFT_MAX_ABS_SEC) -> List[int]:
    rng = np.random.default_rng(seed)
    span = max_abs - min_abs + 1
    out: List[int] = []
    for _ in range(n):
        mag = min_abs + int(rng.integers(0, span))
        sign = -1 if int(rng.integers(0, 2)) == 0 else 1
        out.append(sign * mag)
    return out


def _eval_btr_rules(t_utc: datetime, lat: float, lon: float, gender: str) -> Dict[str, int]:
    t_jd = ac.calc_julian_day(t_utc)
    cyc_dc = ac.resolve_sun_cycle(t_jd, lat, lon, ALT_METERS, ac.SUNRISE_DISC_CENTER_REFR)
    cyc_ul = ac.resolve_sun_cycle(t_jd, lat, lon, ALT_METERS, ac.SUNRISE_UPPER_LIMB_REFR)

    lagna_lon = ac.calculate_lagna(t_jd, lat, lon)
    moon_lon, _, _ = ac.calculate_planet(t_jd, "Moon")
    sun_dc, _, _ = ac.calculate_planet(cyc_dc.prev_sunrise_jd, "Sun")
    sun_ul, _, _ = ac.calculate_planet(cyc_ul.prev_sunrise_jd, "Sun")

    sr_dc = ac.jd_to_utc(cyc_dc.prev_sunrise_jd)
    sr_ul = ac.jd_to_utc(cyc_ul.prev_sunrise_jd)

    _, _, _, n1_dc = ac.eval_n1_pranapada(t_utc, sr_dc, sun_dc, lagna_lon)
    _, _, _, n1_ul = ac.eval_n1_pranapada(t_utc, sr_ul, sun_ul, lagna_lon)
    _, _, _, n2 = ac.eval_n2_kunda(lagna_lon, moon_lon)

    binary_gender = gender in ("M", "F")
    if binary_gender:
        s24_dc = ac.eval_tattva_shiva24(t_utc, sr_dc, lon, gender)[5]
        s24_ul = ac.eval_tattva_shiva24(t_utc, sr_ul, lon, gender)[5]
        s90_dc = ac.eval_tattva_siddhanta90(t_utc, sr_dc, lon, gender)[5]
        s90_ul = ac.eval_tattva_siddhanta90(t_utc, sr_ul, lon, gender)[5]
    else:
        s24_dc = s24_ul = s90_dc = s90_ul = False

    _g_jd, g_lon, _m_jd, m_lon, _part1 = ac.eval_gulika_mandi(cyc_dc, lat, lon)
    lag_d1 = ac.calculate_varga_sign(lagna_lon, 1)
    lag_d9 = ac.calculate_varga_sign(lagna_lon, 9)
    _, g_d1 = ac.is_auspicious_house(lag_d1, ac.calculate_varga_sign(g_lon, 1))
    _, g_d9 = ac.is_auspicious_house(lag_d9, ac.calculate_varga_sign(g_lon, 9))
    _, m_d1 = ac.is_auspicious_house(lag_d1, ac.calculate_varga_sign(m_lon, 1))
    _, m_d9 = ac.is_auspicious_house(lag_d9, ac.calculate_varga_sign(m_lon, 9))

    _signs, _odd, is_tie, n5_app, n5_hit = ac.eval_n5_shadvarga(lagna_lon, gender)

    return {
        "is_day": int(cyc_dc.is_day),
        "binary_gender": int(binary_gender),
        "n5_app": int(n5_app),
        "n5_tie": int(is_tie),
        "N1_Pranapada_DC": int(n1_dc),
        "N1_Pranapada_UL": int(n1_ul),
        "N2_Kunda": int(n2),
        "N3_Shiva24_DC": int(binary_gender and s24_dc),
        "N3_Shiva24_UL": int(binary_gender and s24_ul),
        "N3_Siddhanta90_DC": int(binary_gender and s90_dc),
        "N3_Siddhanta90_UL": int(binary_gender and s90_ul),
        "N4_Gulika_D1_DC": int(g_d1),
        "N4_Gulika_D9_DC": int(g_d9),
        "N4_Mandi_D1_DC": int(m_d1),
        "N4_Mandi_D9_DC": int(m_d9),
        "N5_Shadvarga": int(n5_app and n5_hit),
    }


def _summarize_cohort(pairs: Sequence[Tuple[Dict[str, int], Dict[str, int]]]) -> List[Dict]:
    rows: List[Dict] = []
    for rname, desc in RULE_NAMES:
        is_gendered = rname.startswith("N3_") or rname == "N5_Shadvarga"
        n = ht = hf = b = c = 0
        for rt, rf in pairs:
            if is_gendered and not rt["binary_gender"]:
                continue
            vt, vf = rt[rname], rf[rname]
            n += 1
            ht += vt
            hf += vf
            if vt == 1 and vf == 0:
                b += 1
            elif vt == 0 and vf == 1:
                c += 1
        p_two, p_one = exact_mcnemar(b, c)
        rate_t = (ht / n) * 100.0 if n > 0 else 0.0
        rate_f = (hf / n) * 100.0 if n > 0 else 0.0
        mde_05 = mde_delta_pp(n, b, c, alpha=0.05, power=0.80, two_sided=True)
        mde_12 = mde_delta_pp(n, b, c, alpha=0.05 / 12.0, power=0.80, two_sided=True)
        rows.append(
            {
                "rule": rname,
                "desc": desc,
                "n": n,
                "hit_true_pct": rate_t,
                "hit_fake_pct": rate_f,
                "lift_pp": rate_t - rate_f,
                "b": b,
                "c": c,
                "p_two": p_two,
                "p_one": p_one,
                "mde_05": mde_05,
                "mde_12": mde_12,
            }
        )
    adjs = holm_bonferroni([r["p_two"] for r in rows])
    for r, a in zip(rows, adjs):
        r["p_adj"] = a
        r["status"] = "DETECTED" if (a < 0.05 and r["lift_pp"] > 0) else "NOT DETECTED"
    return rows


def run_track2(
    cases: Sequence[BirthChart],
    counts: NatalExtractionCounts,
    dataset_sha256: str,
    ephe_mode: str,
    seed: int = DEFAULT_TRACK2_SEED,
) -> Tuple[str, Dict]:
    t0 = time.time()
    shifts = _generate_shifts(len(cases), seed)
    pairs_all: List[Tuple[Dict[str, int], Dict[str, int]]] = []
    pairs_mod5: List[Tuple[Dict[str, int], Dict[str, int]]] = []
    eval_errors = day_true = night_true = shad_tie_true = shad_tie_fake = 0

    for ch, sh in zip(cases, shifts):
        t_fake = ch.birth_utc + timedelta(seconds=sh)
        try:
            rt = _eval_btr_rules(ch.birth_utc, ch.lat, ch.lon, ch.gender)
            rf = _eval_btr_rules(t_fake, ch.lat, ch.lon, ch.gender)
        except Exception:
            eval_errors += 1
            continue
        if rt["is_day"]:
            day_true += 1
        else:
            night_true += 1
        if rt["n5_app"] and rt["n5_tie"]:
            shad_tie_true += 1
        if rf["n5_app"] and rf["n5_tie"]:
            shad_tie_fake += 1
        pairs_all.append((rt, rf))
        if ch.minute_mod5_nonzero:
            pairs_mod5.append((rt, rf))

    rows_all = _summarize_cohort(pairs_all)
    rows_mod5 = _summarize_cohort(pairs_mod5)
    elapsed = time.time() - t0

    lines: List[str] = []
    lines.append("# Track 2: Natal BTR Ablation Report — zero-jyotish\n")
    lines.append(f"- **Dataset SHA-256:** `{dataset_sha256}`")
    lines.append(f"- **Ephemeris Mode:** `{ephe_mode}` (Geocentric Apparent Sidereal, True Chitra Paksha `SIDM_TRUE_CITRA`, True Node, refraction `atpress=1013.25`, `attemp=15.0`)")
    lines.append(f"- **Shifted Control:** `t_fake = t_true + U[-30m, +30m]`, `|shift| >= 120s`, `seed={seed}`")
    lines.append(f"- **Cohort:** `valid_aa={counts.valid_aa}`, `eval_ok={len(pairs_all)}`, `eval_errors={eval_errors}`, `mod5_nonzero={len(pairs_mod5)}`, `day={day_true}`, `night={night_true}`, `shadvarga_ties_true={shad_tie_true}`, `shadvarga_ties_fake={shad_tie_fake}`")
    lines.append(f"- **Gender-Missing Split:** Binary `M`/`F` rules (`N3_*`, `N5_Shadvarga`) evaluate on `N_all={counts.gender_m + counts.gender_f}` (`unknown={counts.gender_unknown}` excluded).")
    lines.append(f"- **Runtime:** `{elapsed:.2f}s`\n")

    def write_table(title: str, rows: List[Dict]) -> None:
        lines.append(f"## {title}\n")
        lines.append("| Rule | N | Hit_True% | Hit_Fake% | Lift (pp) | b / c | p_two | p_one | p_adj (Holm M=12) | MDE α=0.05 | MDE α=0.05/12 | Status |")
        lines.append("|---|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---|")
        for r in rows:
            lines.append(
                f"| `{r['rule']}` | {r['n']} | {r['hit_true_pct']:.2f}% | {r['hit_fake_pct']:.2f}% | "
                f"{r['lift_pp']:+.2f} | {r['b']} / {r['c']} | {r['p_two']:.4g} | {r['p_one']:.4g} | "
                f"{r['p_adj']:.4g} | ±{r['mde_05']:.2f} pp | ±{r['mde_12']:.2f} pp | {r['status']} |"
            )
        lines.append("")

    write_table("1. All Valid AA (`birthYear >= 1800`)", rows_all)
    write_table("2. Subset: `minute % 5 != 0`", rows_mod5)

    lines.append("## 3. Rounding & Timing Precision Sensitivity Note\n")
    lines.append(
        "Even Rodden AA birth records are predominantly rounded to the nearest minute (or 5-minute multiple; "
        f"only `{len(pairs_mod5)}/{len(pairs_all)}` charts have `minute % 5 != 0`). "
        "Consequently, minute-level historical birth times introduce timing jitter that directly attenuates "
        "sub-minute and few-minute rules:"
    )
    lines.append("- **`N2_Kunda`** (`Lagna * 81 mod 360`): moves ~1 nakshatra every `~40s`; minute-level rounding randomizes the result completely.")
    lines.append("- **`N1_Pranapada`** (`15 palas = 30 deg`): moves ~1 sign every `~6m` (10°/2m); moderate attenuation on ±1–2m rounding.")
    lines.append("- **`N3_Shiva24`** (`24m` Maha / `4.8m` Sub): sensitive to ±2–5m rounding across Sub-Tattva polarity transitions.")
    lines.append("- **`N3_Siddhanta90`** (`6..30m` Maha / `24s..10m` Sub): shortest `Prithvi-Prithvi` Sub-Tattva lasts `24s`.")
    lines.append("- **`N4_Gulika` / `N4_Mandi` / `N5_Shadvarga`**: slower-moving sign boundaries; primarily bounded by Lagna ingress precision (~2h/sign in D1, ~13m/sign in D9).")
    lines.append("\nTherefore, null results on `N2_Kunda` (and partially `N1_Pranapada` / `N3_*`) from archival AA records **cannot** refute second-level claims in the absence of hospital stopwatch timestamps.\n")

    summary = {
        "eval_ok": len(pairs_all),
        "mod5_count": len(pairs_mod5),
        "eval_errors": eval_errors,
        "all_aa": rows_all,
        "mod5": rows_mod5,
        "runtime_s": elapsed,
    }
    return "\n".join(lines) + "\n", summary
