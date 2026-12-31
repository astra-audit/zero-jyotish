# zero-jyotish — Empirical Evaluation of Classical Jyotish Formulas on Rodden AA Data

This repository records a standalone Python experiment evaluating formalized classical Vedic astrological (Jyotish) rules and tabular Machine Learning models on public Astrodienst Astro-Databank (`Rodden AA`, `birth_year >= 1800`) birth and life-event records (`c_sample.xml`). We tested `117` single-significator event-timing rules (Vimshottari Dasha, K.N. Rao Chara Dasha, same-target Double Transit, Marakas, Savana 360-day Dasha, and `D7/D9/D10` Vargas) against symmetric pair-swapped date controls, `12` natal birth-time rectification rules against `±30m` shifted timestamps, and `36` cross-validated ML models (`229` Full vs `28–34` Compact features; `110`/`40` for longevity). Independent engine checks confirm NASA JPL Horizons (`DE441`) parity (`<= 0.1643"`), and an exploratory non-holdout Phase 3 extension (`M = 89` tests on the same snapshot, `0 / 89` Holm passes) probes `Lahiri + Mean Node`, `BNN`, `Paksha`, `Ashtakavarga`, `Jaimini Three-Pairs`, 4-planet sum, and a `±15m` global shift test. Across all tested rules and models, no hypothesis met the pre-specified thresholds: results are **`NOT DETECTED`** on adequately clustered slices (`Death`, `Marriage`, `All Events Pooled`, Track 2, Task B) within measured detection floors, and **`INCONCLUSIVE`** on small-N / high-MDE slices (`MDE >= 10 pp` in Track 1; `ChildBirth` and `Career` in Track 3).

---

## Executive Summary

Track 1 evaluates single-significator rules (house lord or occupant in D1/Varga, Chara Karaka Rashi Drishti, or same-target Double Transit); multi-factor Dasha × Transit × aspect confluence is untested.

| Component | Scope & Sample | Control Design | Observed Result | Observed Outcome |
|---|---|---|---|---|
| **Reference Regression Tests** | `10` synthetic (fictional) charts, `30` synthetic events (`tests/test_parity.py`, `tests/fixtures_10_charts.yaml`; zero Astro-Databank records; covers real-style synthetic events, not swapped placebo dates) | Swiss Ephemeris (`SWIEPH`) geocentric apparent sidereal (`SIDM_TRUE_CITRA`, `TRUE_NODE`, Whole Sign `'W'`, refracted sunrise `DC`/`UL`) | Max longitude/Lagna discrepancy `< 0.01 deg` (`10/10` charts); `30/30` exact Vimshottari `MD/AD/PAD` and K.N. Rao Chara `MD/AD`; exact dual-lord and sunrise agreement (`<= 2s`) | **PASS** *(synthetic `SWIEPH` parity)* |
| **Era Balance Diagnostics** | `2,306` paired events across `Death`, `Marriage`, `Divorce`, `ChildBirth`, `Career`, `HealthCrisis` (`tests/test_placebo_gate.py`) | Symmetric Birth-Cohort Pair-Swapping (unconditioned on survival at `t`; `\|Δbirth_year\| <= 5`, exact calendar-date exchange, `3×5` connected-component `GroupKFold`) | `ΔAge = 0`, `ΔYear = 0`, `KS_year p = 1.0000` (by construction); `KS_age p = 0.7618–0.9979`; `Era-only OOF AUC` inside `[0.488, 0.513]` on `Death`, `Marriage`, `Pooled`; outside `[0.48, 0.52]` on `ChildBirth` (`0.4340–0.5140`) and `Career` (`0.5106–0.5204`) | **Balanced on `Death`, `Marriage`, `Pooled`** (`ChildBirth` / `Career` `INCONCLUSIVE`) |
| **Track 1 — Event Timing Analysis** | `1,698` `Death`, `226` `Marriage`, `30` `Divorce`, `158` `ChildBirth`, `156` `Career`, `38` `HealthCrisis` paired events (`seed=300001..300005`) | Symmetric calendar-date pair-swapping (`5` seeds), exact McNemar + connected-component cluster check + separate Holm families (`M = 42` Core, `M = 75` Extended, `M = 14` 1-event-per-person) | `0 / 42` Core Holm passes (`>=3/5` seeds; `0 / 42` cluster-perm Holm), `0 / 75` Extended Holm passes (`seed=300001`), `0 / 14` `1-event-per-person` passes; `Death` `F2` MDE `±3.64 pp` nominal / `±5.30 pp` (`α/42`) / `±5.67 pp` (`α/117`) | **`NOT DETECTED`** (`Death`, `MDE < 10 pp`); **`INCONCLUSIVE`** (non-Death, `MDE >= 10 pp`) |
| **Track 2 — Natal BTR Ablation** | `3,632` valid AA charts (`3,612` binary `M`/`F` for Tattva/Shadvarga; `469` / `465` with `minute % 5 != 0`) | Paired shifted counterfactual `t_fake = t_true + U[-30m, +30m]`, `\|shift\| >= 120s`, `seed=200001`, exact McNemar + Holm (`M = 12`) | `0 / 12` passes in `All AA` (`p_adj = 0.9592..1`, Holm MDE `±1.84–4.48 pp`) and `0 / 12` passes in `minute % 5 != 0` (`p_adj = 0.07712..1`, Holm MDE `±5.00–12.88 pp`) | **`NOT DETECTED`** (`LOW INFORMATION` on fast timing rules) |
| **Track 3 — Non-Linear ML Ceiling** | Task A: `2,238` event pairs (`1,902` AA persons, `229` Full vs `28–34` Compact); Task B: `131` 1:1 birth-year matched longevity pairs (`<50y` vs `>=80y`) | `3×5` repeated connected-component `GroupKFold` (observed `OOF`), `1×5` split (`8 × 200` Task A & `4 × 200` Task B empirical nulls), `Era+Astro − Era ΔAUC`, `4-mode` Canary | No Task A cell passed `OOF > 0.55` & `WR p < 0.01` (`Death` OOF `0.4911–0.5089`, `Pooled` `0.4893–0.5106`); Task B `Full RF` (`0.5718`, `p_approx=0.04181`) yields approximate `200`-perm `1×5` paired-null `p_emp_two = 0.1443` (`p_holm4 = 0.5771`) | **`NOT DETECTED`** (`Death`, `Marriage`, `Pooled`, `Task B`, within measured detection floor on `Death`); **`INCONCLUSIVE`** (`ChildBirth`, `Career`) |
| **Engine & Ephemeris Validation** | `5` clean `1970+` AA records + `J2000.0` (`30` points); `3,688` raw valid `AA` records (`LMST` & XML `JD_UT`) | NASA JPL Horizons API (`DE441`), `swe.julday` vs `sbtime/@jd_ut`, `SWISSEPH` header + `SHA-256` (`sepl_18.se1`, `semo_18.se1`) | Max `\|Δ\| = 0.1643"` (Moon); `0` mismatches `>= 1 min` (max `0.0007 min`); global `LMST` mean `11.44h` (`51.0%` day / `49.0%` night) | **PASS** *(pre-1970 TZ relies on ADB)* |
| **Phase 3 Exploratory Extension (`M = 89`)** | Same `2026-02-08` snapshot (`valid_aa = 3,628`, `2,003` event-mapped charts, `2,298` paired events; non-holdout) | Single Holm-Bonferroni family (`M = 89`) across 7 checks (`Lahiri+Mean`, `BNN`, `Paksha`, `Ashtakavarga`, `Jaimini 3-Pairs`, 4-planet sum, `±15m` shift) | `SAV == 337` asserted on `2,003/2,003` charts; `0 / 89` passes (`p_adj = 0.8508..1`) | **`NOT DETECTED`** *(exploratory, non-holdout)* |

---

## Study Design & Verification Architecture

Every component of the standalone Python pipeline (`src/`) is covered by `22` automated `pytest` tests (`tests/`):

1. **Geocentric Apparent Sidereal Ephemeris (`src/astro_core.py`):** Uses `pyswisseph==2.10.3.2` (all 8 runtime and test dependencies pinned in `requirements.txt`; `SWIEPH` with standard Astrodienst `sepl_18.se1` and `semo_18.se1` files; fails closed with `FileNotFoundError` if `.se1` files are absent unless `--allow-moshier` is explicitly passed), True Chitra Paksha ayanamsha (`swe.SIDM_TRUE_CITRA`, Spica fixed at `180°` sidereal), True Lunar Node (`swe.TRUE_NODE`, `Ketu = (Rahu + 180°) mod 360`), Whole Sign houses (`'W'`), apparent sunrise/sunset with standard atmospheric refraction (`atpress = 1013.25 hPa`, `attemp = 15.0 °C`) in both disc-center (`DC`) and upper-limb (`UL`) modes, and round-to-nearest-second JD-to-UTC conversion (`round((jd - 2440587.5) * 86400.0)`).
2. **XML Parsing & Cohort Filtering (`src/xml_parser.py`):** Parses Astrodienst `c_sample.xml` (`SHA-256: 692a1e96f1e83ad702b2883e2196fde3f6ef835954a3efe4e8f30bf4650e0a0d`), requiring Rodden Rating `AA`, `birth_year >= 1800`, full `YYYY/MM/DD` event dates (month/year-only dates are excluded), valid `DDMM`/`DDMMSS` DMS bounds (`|lat| <= 90`, `|lon| <= 180`), and `T_cutoff` computed dynamically as `max(event_date)` in the supplied XML (inclusive through `23:59:59Z`; parser fails closed if no valid event dates exist; observed `T_cutoff = 2026-01-25` on the `2026-02-08` `c_sample.xml` export). Flags `minute % 5 != 0` on every chart. Upstream funnel: `5,866` XML entries → `3,692` `AA` → `3,688` raw valid `AA` (excludes `4` `time_unknown`, includes `60` pre-1800) → `3,628` updated / `3,632` frozen `1800+` natal charts → `2,003` updated / `2,006` frozen event-mapped charts → `2,480` accepted events → `2,306` frozen / `2,298` updated paired events.
3. **Reference Regression Tests (`tests/test_parity.py`):** Checks `10` purely synthetic (fictional) charts (`30` synthetic dated events) in `tests/fixtures_10_charts.yaml` (zero Astro-Databank records) against Swiss Ephemeris (`SWIEPH`) reference outputs: Lagna, all 9 Grahas, Ayanamsha, Pranapada (`DC`/`UL`), Kunda, Gulika, and Mandi agree within `< 0.01 deg`, with exact `30/30` Vimshottari `MD/AD/PAD`, `30/30` K.N. Rao Chara `MD/AD`, dual-lord resolutions (`Sco`/`Aqu`), and sunrise/sunset (`<= 2s`). Parity tests verify deterministic `SWIEPH` calculation logic, not swapped placebo dates.
4. **Symmetric Birth-Cohort Pair-Swapping Placebo (Unconditioned on Survival at `t`, `src/placebo.py`, `tests/test_placebo_gate.py`):** Pairs distinct individuals within birth-year cohorts (`|birth_year_A - birth_year_B| <= 5`) and exchanges their exact calendar event dates (`placebo_A = ev_B.date_utc`, `placebo_B = ev_A.date_utc`) without imposing `placebo_death < real_death`. Both swapped dates must satisfy category age bounds, `<= T_cutoff`, and (for non-Death events) precede each person's known death by `>= 30` days. Unmatched events fail closed (`EXCLUDED_NO_VALID_PLACEBO`). Unlike survival-analysis risk sets conditioned on survival at `t`, `849 / 1,698` (`50.00%`) of `Death` placebo dates fall after the individual's own recorded death, avoiding immortal-time/age asymmetry under paired exchange while assuming recurrent post-mortem *Maraka* windows do not mask an initial lethal window. In addition, `check_anti_contam=False` leaves `ANTI_CONTAM_DAYS = 180` unused, so swapped dates within `±5`-year cohorts can fall inside the same `6–20 yr` Vimshottari Mahadasha (`F1` discordant `b + c` is smaller than `F2` AD). Every swapped pair shares a `swap_pair_id` so Track 3 CV folds and the Track 1 cluster check group by Union-Find connected components of `(person_id, swap_pair_id)` with zero person or pair overlap.

### Era Balance Diagnostics (`seed=300001`, `3×5` Connected-Component `GroupKFold`)

Evaluated on the 6 non-astrological calendar covariates `[age_years, event_year, birth_year, age_years_sq, month_sin, month_cos]`. `ΔAge = 0.0000 yr`, `ΔYear = 0.0000 yr`, and `KS_year p = 1.0000` hold **by construction** of exact calendar-date exchange; only `KS_age p` and `Era-only OOF AUC` are non-trivial balance checks. Note that `All Events Pooled` in the Era gate (`2,306` pairs) includes all 6 Track 1 categories (`1,698 + 226 + 30 + 158 + 156 + 38`), whereas Task A `All Events Pooled` (`2,238` pairs) evaluates the 4 main categories (`Death`, `Marriage`, `ChildBirth`, `Career`).

| Slice | Pairs | Connected Groups | LogReg OOF | RF OOF | HGB OOF | ΔAge (yr) | KS_age p | ΔYear (yr) | KS_year p | Balance Status |
|---|---:|---:|---:|---:|---:|---:|---:|---:|---:|---|
| `Death` | 1698 | 849 | 0.5042 | 0.5046 | 0.5051 | +0.0000 | 0.7618 | +0.0000 | 1.0000 | Inside `[0.48, 0.52]` |
| `Marriage` | 226 | 84 | 0.5063 | 0.4895 | 0.4881 | +0.0000 | 0.9524 | +0.0000 | 1.0000 | Inside `[0.48, 0.52]` |
| `ChildBirth` | 158 | 41 | 0.5140 | 0.4723 | 0.4340 | +0.0000 | 0.9979 | +0.0000 | 1.0000 | `INCONCLUSIVE` |
| `Career` | 156 | 51 | 0.5106 | 0.5204 | 0.5199 | +0.0000 | 0.9585 | +0.0000 | 1.0000 | `INCONCLUSIVE` |
| `All Events Pooled` | 2306 | 784 | 0.5015 | 0.5128 | 0.5050 | +0.0000 | 0.9130 | +0.0000 | 1.0000 | Inside `[0.48, 0.52]` |

On slices adequately clustered for Era balance (`Death`, `Marriage`, `All Events Pooled`), `Era-only OOF AUC` lies inside `[0.488, 0.513]`. Task A reports point `ΔAUC` without CIs across all slices (`WR p` is unclustered across `2`-row swaps); on the primary single placebo draw (`seed=300001`), `ChildBirth` (`41` components; `HGB 0.4340`, `RF 0.4723`, 5-seed `RF 0.4023–0.5203`) and `Career` (`51` components; `RF 0.5204`, `HGB 0.5199`) fall outside `[0.48, 0.52]`, and both are marked **`INCONCLUSIVE`**.

---

## Track 1 — Event Timing Analysis

### Experimental Design
- **Cohort & Pairing:** Valid Rodden `AA` charts (`birth_year >= 1800`, `T_cutoff = 2026-01-25`, `0` evaluation errors, runtime `12.59s`). Paired event counts at primary seed `300001`: `Death` (`1,698` pairs / `849` swaps; `2` no partner, `96` age OOB), `Marriage` (`226` / `196` persons; `10` no partner, `4` age OOB), `Divorce` (`30`; `11` no partner), `ChildBirth` (`158` / `118` persons; `11` no partner), `Career` (`156`; `13` no partner, `7` age OOB), `HealthCrisis` (`38`; `20` no partner).
- **Operationalized Rule Sets (Unique Hypothesis Count `M = 117`):**
  - **Core Rules (`42` = `6 events × 7 formulas`):** `F1`/`F2`/`F3` = sidereal Vimshottari MD/AD/PAD signifies primary house (lord or occupant in D1; no aspect/karaka expansion); `F1_2 = F1 ∧ F2`; `F4`/`F5` = K.N. Rao Chara Dasha MD/AD sign matches or casts Jaimini Rashi Drishti onto the event's Chara Karaka; `F6` = same-target Double Transit (Jupiter and Saturn simultaneously occupy or cast Graha Drishti onto the same target sign at `12:00 UTC`). Evaluated across 5 independent placebo seeds (`300001..300005`).
  - **Extended Rules (`75` = `15 + 36 + 24`, reported on primary seed `300001` only; `src/track1_eval.py` computes all 5 seeds internally):** Block A Death Marakas (`15`: `Death_H2`, `Death_H7`, `Death_Maraka_H2H7` × `F1, F2, F3, F1_2, F6`); Block B 360-day Savana Vimshottari (`36`: `9` targets × `F1_sav, F2_sav, F3_sav, F1_2_sav`); Block C classical Vargas (`24`: `Marriage_D9`, `ChildBirth_D7`, `Career_D10` × `4` sidereal + `4` Savana formulas).
  - *Multiplicity Accounting:* Holm-Bonferroni `p_adj` is computed within separate families: `Core M = 42` per seed, `Extended M = 75` (seed `300001`), and `1-event-per-person M = 14`. Global MDE at `α = 0.05 / 117 = 0.00043` is reported alongside `α = 0.05 / 42`. Because `F1..F3`/`F1_2` and sidereal/Savana formulas are correlated, effective independent `M_eff < 117`.
- **Statistics:** Exact two-sided and one-sided binomial McNemar test on discordant pairs `(b, c)`, Clopper-Pearson exact `OR [95% CI]`, paired `Δpp [95% CI]`, step-down Holm-Bonferroni `p_adj`, plus a connected-component cluster-aware check (cluster-bootstrap 95% CI and component sign-flip permutation `p_cl`, `B = 2,000`). Threshold: `p_adj < 0.05` (and `>= 3/5` seeds for Core Rules).

### Key Track 1 Results — Primary Seed (`300001`, `All AA`)

Full tables (`42` Core + `42` `minute % 5 != 0` + `75` Extended + cluster-aware sensitivity) are in [reports/REPORT_TRACK1_EVENT_FORWARD.md](reports/REPORT_TRACK1_EVENT_FORWARD.md). Selected primary `All AA` rows:

| Target | Formula | N | Real% | Plac% | Δpp [95% CI] | b / c | OR [95% CI] | p_two | p_adj (Holm) |
|---|---|---:|---:|---:|---|---:|---|---:|---:|
| `Death` (H8) | `F1` (Vim MD) | 1698 | 19.32% | 19.55% | -0.24 [-2.54, +2.07] | 198 / 202 | 0.98 [0.80, 1.20] | 0.8808 | 1 |
| `Death` (H8) | `F2` (Vim AD) | 1698 | 18.49% | 19.08% | -0.59 [-3.13, +1.96] | 238 / 248 | 0.96 [0.80, 1.15] | 0.6831 | 1 |
| `Death` (H8) | `F1_2` (MD∧AD) | 1698 | 4.71% | 5.24% | -0.53 [-1.94, +0.88] | 70 / 79 | 0.89 [0.63, 1.24] | 0.5124 | 1 |
| `Death` (H8) | `F4` (Chara MD) | 1698 | 34.10% | 34.33% | -0.24 [-3.34, +2.87] | 359 / 363 | 0.99 [0.85, 1.15] | 0.9111 | 1 |
| `Death` (H8) | `F5` (Chara AD) | 1698 | 33.04% | 33.27% | -0.24 [-3.38, +2.90] | 368 / 372 | 0.99 [0.85, 1.15] | 0.9122 | 1 |
| `Death` (H8) | `F6` (Dbl Transit) | 1698 | 21.61% | 21.02% | +0.59 [-2.20, +3.38] | 297 / 287 | 1.03 [0.88, 1.22] | 0.7096 | 1 |
| `Death_H2` (Ext A) | `F1` (Maraka MD) | 1698 | 21.08% | 19.55% | +1.53 | 198 / 172 | 1.15 [0.94, 1.42] | 0.1936 | 1 |
| `Death_H7` (Ext A) | `F1` (Maraka MD) | 1698 | 20.44% | 17.84% | +2.59 | 221 / 177 | 1.25 [1.02, 1.53] | 0.031 | 1 |
| `Death_H7` (Ext A) | `F2` (Maraka AD) | 1698 | 17.84% | 19.91% | -2.06 | 223 / 258 | 0.86 [0.72, 1.04] | 0.121 | 1 |
| `Death_Maraka_H2H7` (Ext A) | `F1` (Maraka MD) | 1698 | 37.63% | 34.69% | +2.94 | 305 / 255 | 1.20 [1.01, 1.42] | 0.0383 | 1 |
| `Death_Maraka_H2H7` (Ext A) | `F6` (Dbl Transit) | 1698 | 34.81% | 35.39% | -0.59 | 362 / 372 | 0.97 [0.84, 1.13] | 0.7398 | 1 |
| `Marriage` (H7) | `F1` (Vim MD) | 226 | 17.70% | 15.93% | +1.77 [-2.65, +6.19] | 15 / 11 | 1.36 [0.59, 3.28] | 0.5572 | 1 |
| `Marriage` (H7) | `F5` (Chara AD) | 226 | 38.94% | 31.42% | +7.52 [-1.05, +16.10] | 58 / 41 | 1.41 [0.93, 2.16] | 0.1074 | 1 |
| `Marriage_D9` (Ext C) | `F2` (D9 AD) | 226 | 22.57% | 19.03% | +3.54 | 31 / 23 | 1.35 [0.76, 2.41] | 0.3409 | 1 |
| `ChildBirth` (H5) | `F3` (Vim PAD) | 158 | 13.29% | 21.52% | -8.23 [-16.26, -0.20] | 15 / 28 | 0.54 [0.27, 1.04] | 0.06599 | 1 |
| `ChildBirth_D7` (Ext C) | `F2_sav` (D7 Sav AD) | 158 | 27.22% | 18.35% | +8.86 | 32 / 18 | 1.78 [0.97, 3.35] | 0.06491 | 1 |
| `Career` (H10) | `F4` (Chara MD) | 156 | 37.82% | 29.49% | +8.33 [-1.23, +17.89] | 36 / 23 | 1.57 [0.90, 2.77] | 0.1175 | 1 |
| `Career_D10` (Ext C) | `F3` (D10 PAD) | 156 | 21.79% | 17.95% | +3.85 | 27 / 21 | 1.29 [0.70, 2.39] | 0.4709 | 1 |
| `Divorce` (H6) | `F6` (Dbl Transit) | 30 | 36.67% | 23.33% | +13.33 [-8.79, +35.46] | 8 / 4 | 2.00 [0.54, 9.08] | 0.3877 | 1 |
| `HealthCrisis` (H6) | `F5` (Chara AD) | 38 | 39.47% | 13.16% | +26.32 [+6.10, +46.54] | 14 / 4 | 3.50 [1.10, 14.60] | 0.03088 | 1 |

*Note on nominal `p < 0.05` rows:* Extended rules are reported on primary seed `300001` only (`src/track1_eval.py` computes all 5 seeds internally), which contains all nominal `Death` `p_two < 0.05` rows (`Death_H7 F1`: `p = 0.031`, `Death_Maraka_H2H7 F1`: `p = 0.0383`, `Death_H7 F1_sav`: `p = 0.02724`). MD-level Maraka point estimates sit at `+1.53` to `+2.94 pp`, inside the `±3.64 pp` nominal MDE (compatible with either sampling noise or a small effect below threshold; none survive Holm adjustment, `p_adj = 1`). In Core rules, `HealthCrisis F5` (`p = 0.03088` on `N = 38`, `14` connected groups) yields `p_cl = 0.1434` under cluster permutation and `med p_two = 0.8145` across 5 seeds.

### 5-Seed Replication, 1-Event-Per-Person & Cluster-Aware Sensitivity

- **5-Seed Core Rules (`300001..300005`, `M = 42`):** `0 / 42` rules achieved `p_adj < 0.05` in any seed (`0/5` across all 42 rows; median `p_adj = 1`). Isolated single-seed nominal `p_two < 0.05` rows (`Marriage F3` `min p=0.02257`, `Marriage F5` `min p=0.0352`, `ChildBirth F3` `min p=0.03355` negative direction, `Career F2` `min p=0.02006`, `Career F4` `min p=0.03002`, `HealthCrisis F5` `min p=0.03088`) yielded median `p_two = 0.211–0.8145` across the 5 seeds.
- **Repeated-Measures Sensitivity (`1-event-per-person`, first event only, 5-seed median, `M = 14`):** Retaining only the first event per person for `Marriage` (`N = 196`) and `ChildBirth` (`N = 118`) yields `0 / 14` passes (`med p_adj = 1` for all 14 rows; `Marriage F5` `med Δpp = +6.15`, `med p_two = 0.2513`; `ChildBirth F3` `med Δpp = -7.02`, `med p_two = 0.2005`).
- **Connected-Component Cluster-Aware Check (`seed=300001`, `B = 2,000`):** Grouping by Union-Find connected components of `(person_id, swap_pair_id)` to account for swap-pair coupling (`1 swap = 2 rows`) and within-person multiplicity yields `0 / 42` Core Holm passes (`min p_cl = 0.0330` on `ChildBirth F3`, negative direction; `Death_H7 F1` `p_cl = 0.0335`, `Death_Maraka_H2H7 F1` `p_cl = 0.0340`, `Death_H7 F1_sav` `p_cl = 0.0250`, none surviving multiplicity).

### Minimum Detectable Effects (MDE Power Summary, 80% Power)

Standard McNemar MDEs are computed post-hoc from observed discordant counts `(b + c)` on reference formula `F2` assuming independent pairs; they are optimistic under swap-pair and within-person clustering. Both within-family (`α = 0.05 / 42`) and global (`α = 0.05 / 117`) thresholds are shown:

| Event | Formula (ref) | N | Connected Groups (G) | Discordant (b+c) | MDE α=0.05 (nominal) | MDE α=0.01 | MDE α=0.05/42 (Core Holm) | MDE α=0.05/117 (Global) | MDE Band |
|---|---|---:|---:|---:|---:|---:|---:|---:|---|
| `Death` | `F2` | 1698 | 849 | 486 | ±3.64 pp (±19% rel) | ±4.44 pp | ±5.30 pp (±28% rel) | ±5.67 pp (±30% rel) | `MDE < 10 pp` |
| `Marriage` | `F2` | 226 | 84 | 67 | ±10.15 pp (±46% rel) | ±12.38 pp | ±14.79 pp (±67% rel) | ±15.81 pp (±72% rel) | `MDE >= 10 pp` |
| `Divorce` | `F2` | 30 | 11 | 10 | ±29.53 pp (±177% rel) | ±36.02 pp | ±43.04 pp (±258% rel) | ±46.00 pp (±276% rel) | `MDE >= 10 pp` |
| `ChildBirth` | `F2` | 158 | 41 | 39 | ±11.07 pp (±56% rel) | ±13.51 pp | ±16.14 pp (±82% rel) | ±17.25 pp (±88% rel) | `MDE >= 10 pp` |
| `Career` | `F2` | 156 | 51 | 42 | ±11.64 pp (±73% rel) | ±14.20 pp | ±16.96 pp (±106% rel) | ±18.13 pp (±113% rel) | `MDE >= 10 pp` |
| `HealthCrisis` | `F2` | 38 | 14 | 7 | ±19.51 pp (±185% rel) | ±23.79 pp | ±28.43 pp (±270% rel) | ±30.39 pp (±289% rel) | `MDE >= 10 pp` |

Only `Death` (`N = 1,698`) has `MDE < 10 pp` (`±3.64 pp` nominal, `±5.30 pp` at `α/42`, `±5.67 pp` at `α/117`). Non-Death MDEs (`±14.79` to `±43.04 pp` at `α/42`; `±15.81` to `±46.00 pp` at `α/117`) leave moderate and large effects unexcluded (`INCONCLUSIVE`).

---

## Track 2 — Natal Birth-Time Rectification Ablation

### Experimental Design
- **Cohort:** `N = 3,632` valid Rodden `AA` charts (`birth_year >= 1800`, `1,897` day / `1,735` night, `0` evaluation errors, runtime `10.44s`; `shadvarga_ties_true = 557`, `shadvarga_ties_fake = 465`). Only `469 / 3,632` (`12.9%`) have `minute % 5 != 0` (`465` with binary `M`/`F` gender). Binary gender rules (`N3_*`, `N5_Shadvarga`) evaluate `N = 3,612` (`20` unknown-gender charts excluded).
- **Shifted Counterfactual:** `t_fake = t_true + U[-30m, +30m]`, `|shift| >= 120s`, `seed = 200001`. Full report with per-rule MDEs: [reports/REPORT_TRACK2_NATAL_ABLATION.md](reports/REPORT_TRACK2_NATAL_ABLATION.md).

### Complete 12-Rule Results — All Valid AA (`birth_year >= 1800`, `0 / 12` Detected, `p_adj = 0.9592..1`)

| Rule | N | Hit_True% | Hit_Fake% | Lift (pp) | b / c | p_two | p_one | p_adj (Holm M=12) | MDE α=0.05/12 | Status |
|---|---:|---:|---:|---:|---:|---:|---:|---:|---:|---|
| `N1_Pranapada_DC` | 3632 | 32.43% | 34.44% | -2.01 | 809 / 882 | 0.07993 | 0.964 | 0.9592 | ±4.20 pp | `NOT DETECTED (LOW INFORMATION)` |
| `N1_Pranapada_UL` | 3632 | 33.73% | 35.10% | -1.38 | 829 / 879 | 0.2358 | 0.8914 | 1 | ±4.22 pp | `NOT DETECTED (LOW INFORMATION)` |
| `N2_Kunda` | 3632 | 11.59% | 11.51% | +0.08 | 374 / 371 | 0.9416 | 0.4708 | 1 | ±2.79 pp | `NOT DETECTED (LOW INFORMATION)` |
| `N3_Shiva24_DC` | 3612 | 52.33% | 52.77% | -0.44 | 945 / 961 | 0.7312 | 0.6515 | 1 | ±4.48 pp | `NOT DETECTED (LOW INFORMATION)` |
| `N3_Shiva24_UL` | 3612 | 51.69% | 52.55% | -0.86 | 931 / 962 | 0.4905 | 0.769 | 1 | ±4.47 pp | `NOT DETECTED (LOW INFORMATION)` |
| `N3_Siddhanta90_DC` | 3612 | 66.09% | 66.25% | -0.17 | 761 / 767 | 0.8982 | 0.5711 | 1 | ±4.01 pp | `NOT DETECTED (LOW INFORMATION)` |
| `N3_Siddhanta90_UL` | 3612 | 65.39% | 65.25% | +0.14 | 771 / 766 | 0.9187 | 0.4594 | 1 | ±4.02 pp | `NOT DETECTED (LOW INFORMATION)` |
| `N4_Gulika_D1_DC` | 3632 | 27.34% | 27.97% | -0.63 | 153 / 176 | 0.2251 | 0.9072 | 1 | ±1.85 pp | `NOT DETECTED` |
| `N4_Gulika_D9_DC` | 3632 | 32.54% | 32.19% | +0.36 | 798 / 785 | 0.763 | 0.3815 | 1 | ±4.06 pp | `NOT DETECTED` |
| `N4_Mandi_D1_DC` | 3632 | 27.70% | 27.40% | +0.30 | 168 / 157 | 0.5792 | 0.2896 | 1 | ±1.84 pp | `NOT DETECTED` |
| `N4_Mandi_D9_DC` | 3632 | 33.34% | 34.14% | -0.80 | 815 / 844 | 0.4918 | 0.7693 | 1 | ±4.16 pp | `NOT DETECTED` |
| `N5_Shadvarga` | 3612 | 42.44% | 43.41% | -0.97 | 418 / 453 | 0.2493 | 0.8887 | 1 | ±3.03 pp | `NOT DETECTED` |

### Complete 12-Rule Results — Non-Rounded Subset (`minute % 5 != 0`, `0 / 12` Detected, `p_adj = 0.07712..1`)

| Rule | N | Hit_True% | Hit_Fake% | Lift (pp) | b / c | p_two | p_one | p_adj (Holm M=12) | MDE α=0.05/12 | Status |
|---|---:|---:|---:|---:|---:|---:|---:|---:|---:|---|
| `N1_Pranapada_DC` | 469 | 29.00% | 35.18% | -6.18 | 100 / 129 | 0.06404 | 0.9764 | 0.7044 | ±11.96 pp | `NOT DETECTED (LOW INFORMATION)` |
| `N1_Pranapada_UL` | 469 | 31.13% | 33.48% | -2.35 | 99 / 110 | 0.4892 | 0.7967 | 1 | ±11.43 pp | `NOT DETECTED (LOW INFORMATION)` |
| `N2_Kunda` | 469 | 11.94% | 11.30% | +0.64 | 46 / 43 | 0.8323 | 0.4161 | 1 | ±7.46 pp | `NOT DETECTED (LOW INFORMATION)` |
| `N3_Shiva24_DC` | 465 | 49.68% | 49.89% | -0.22 | 130 / 131 | 1 | 0.5492 | 1 | ±12.88 pp | `NOT DETECTED (LOW INFORMATION)` |
| `N3_Shiva24_UL` | 465 | 47.31% | 49.89% | -2.58 | 118 / 130 | 0.4849 | 0.7954 | 1 | ±12.55 pp | `NOT DETECTED (LOW INFORMATION)` |
| `N3_Siddhanta90_DC` | 465 | 64.73% | 60.00% | +4.73 | 115 / 93 | 0.1452 | 0.07259 | 1 | ±11.50 pp | `NOT DETECTED (LOW INFORMATION)` |
| `N3_Siddhanta90_UL` | 465 | 61.94% | 61.29% | +0.65 | 102 / 99 | 0.8879 | 0.4439 | 1 | ±11.30 pp | `NOT DETECTED (LOW INFORMATION)` |
| `N4_Gulika_D1_DC` | 469 | 25.80% | 29.64% | -3.84 | 11 / 29 | 0.006427 | 0.9989 | 0.07712 | ±5.00 pp | `NOT DETECTED` |
| `N4_Gulika_D9_DC` | 469 | 31.77% | 31.34% | +0.43 | 106 / 104 | 0.945 | 0.4725 | 1 | ±11.45 pp | `NOT DETECTED` |
| `N4_Mandi_D1_DC` | 469 | 29.64% | 27.93% | +1.71 | 27 / 19 | 0.302 | 0.151 | 1 | ±5.36 pp | `NOT DETECTED` |
| `N4_Mandi_D9_DC` | 469 | 35.39% | 33.05% | +2.35 | 119 / 108 | 0.507 | 0.2535 | 1 | ±11.91 pp | `NOT DETECTED` |
| `N5_Shadvarga` | 465 | 42.15% | 42.37% | -0.22 | 52 / 53 | 1 | 0.5773 | 1 | ±8.17 pp | `NOT DETECTED` |

- **Lowest nominal p-value:** `N4_Gulika_D1_DC` on `minute % 5 != 0` (`p_two = 0.006427`, `11 / 29`, `Lift = -3.84 pp`, `p_adj = 0.07712`), in the negative direction.
- **Diagnostic on `shadvarga_ties_true = 557` vs `shadvarga_ties_fake = 465`:** The analytical uniform-Lagna tie rate is `13.87%` (`500.9` expected on `N = 3,612`). On `t_true`, the tie rate is `15.42%` (`15.48%` on `minute % 5 == 0` vs `15.05%` on `minute % 5 != 0`, ruling out 5-minute rounding). Across 5 independent shift seeds (`200001..200005`), `t_fake` ties span `465..540` (mean `512.8`, `14.20%`), indicating that the `557 vs 465` gap combines non-uniform northern-hemisphere diurnal Lagna density with finite-sample draw variance in `seed = 200001`. On `All AA`, 8 of 12 rules sit slightly below zero lift (`-0.17` to `-2.01 pp`, all non-significant); the higher tie count on `t_true` in `seed = 200001` lowers `N5_Shadvarga` hit rate (`-0.97 pp`) because ties score as `0`.
- **Time-Resolution Sensitivity (`LOW INFORMATION`):** Even non-rounded `Rodden AA` birth certificates are recorded to minute-level precision (`±1–5 min`). `N2_Kunda` (`~40s`/nakshatra) is randomized by minute-level rounding; `N1_Pranapada` (`~6m`/sign), `N3_Shiva24` (`4.8m` sub), and `N3_Siddhanta90` (`24s` min sub) are attenuated by `±1–5m` timing jitter. `N4_Gulika`, `N4_Mandi`, and `N5_Shadvarga` are bounded mainly by Lagna ingress (`~2h`/sign in D1, `~13m`/sign in D9).

---

## Track 3 — Non-Linear ML Information Ceiling

We trained fixed-hyperparameter `RandomForest` (`RF`), `HistGradientBoosting` (`HGB`), and `LogisticRegression` (`LogReg`) models on `229` astrological features (`230` in Pooled with `event_type`; `28–34` in manually pre-specified Compact subsets). Full report: [reports/REPORT_TRACK3_ML_CEILING.md](reports/REPORT_TRACK3_ML_CEILING.md).

### Task A — Event vs. Paired Placebo (`3×5` Connected-Component `GroupKFold`, `2,238` Pairs, `1,902` AA Persons)

Preprocessing (`OneHotEncoder`, `StandardScaler`) is fit inside training folds with `0` person overlap and `0` swap-pair overlap across all 15 folds (`0` NaN/Inf). Task A feeds raw Real (`y = 1`) and Placebo (`y = 0`) rows (natal columns are identical within each person's pair; pairwise-difference and conditional-logit models were not tested), reports point `ΔAUC` without CIs across all slices (`WR p` unclustered across `2`-row swaps), and bounds *pre-engineered* features (`>= +15 pp`, `Mode 3`) while having zero power on *un-engineered* raw-row cross-column interactions (`Mode 4 = 0.4845–0.4968`). Exact ties (`p_real == p_placebo`) are excluded from `WR_no_ties` and reported alongside `WR_half`.

| Slice | Set (p) | N_pairs | Grps | Model | Train AUC | OOF AUC ± SD | WR_no_ties (p) | ties | Era OOF | Era+Astro OOF | ΔAUC |
|---|---|---:|---:|---|---:|---:|---|---:|---:|---:|---:|
| `Death` | Full (229) | 1698 | 849 | RF | 0.9695 | 0.4911±0.0041 | 48.92% (p=0.3957) | 0 | 0.5046 | 0.4932 | -0.0114 |
| `Death` | Full (229) | 1698 | 849 | HGB | 0.9710 | 0.4968±0.0122 | 49.31% (p=0.5933) | 1 | 0.5051 | 0.4992 | -0.0059 |
| `Death` | Full (229) | 1698 | 849 | LogReg | 0.7621 | 0.4978±0.0074 | 49.16% (p=0.5123) | 0 | 0.5042 | 0.4977 | -0.0065 |
| `Death` | Compact (34) | 1698 | 849 | RF | 0.7283 | 0.5032±0.0114 | 50.33% (p=0.7894) | 2 | 0.5046 | 0.5053 | +0.0006 |
| `Death` | Compact (34) | 1698 | 849 | HGB | 0.7940 | 0.5089±0.0076 | 50.48% (p=0.7157) | 2 | 0.5051 | 0.5109 | +0.0058 |
| `Death` | Compact (34) | 1698 | 849 | LogReg | 0.6404 | 0.5031±0.0087 | 50.53% (p=0.6798) | 2 | 0.5042 | 0.5033 | -0.0010 |
| `Marriage` | Full (229) | 226 | 84 | RF | 0.9589 | 0.4800±0.0089 | 48.82% (p=0.7395) | 0 | 0.4895 | 0.4787 | -0.0108 |
| `Marriage` | Full (229) | 226 | 84 | HGB | 0.9997 | 0.4753±0.0130 | 45.13% (p=0.1623) | 0 | 0.4881 | 0.4779 | -0.0102 |
| `Marriage` | Full (229) | 226 | 84 | LogReg | 0.9959 | 0.5047±0.0019 | 50.15% (p=1) | 0 | 0.5063 | 0.5071 | +0.0008 |
| `Marriage` | Compact (30) | 226 | 84 | RF | 0.7470 | 0.4813±0.0036 | 48.96% (p=0.8412) | 2 | 0.4895 | 0.4770 | -0.0124 |
| `Marriage` | Compact (30) | 226 | 84 | HGB | 0.8218 | 0.4900±0.0058 | 51.72% (p=0.6879) | 3 | 0.4881 | 0.4806 | -0.0075 |
| `Marriage` | Compact (30) | 226 | 84 | LogReg | 0.8252 | 0.4530±0.0096 | 47.62% (p=0.5477) | 2 | 0.5063 | 0.4520 | -0.0542 |
| `ChildBirth` | Full (229) | 158 | 41 | RF | 0.9533 | 0.4521±0.0294 | 44.73% (p=0.2326) | 0 | 0.4723 | 0.4368 | -0.0355 |
| `ChildBirth` | Full (229) | 158 | 41 | HGB | 0.9999 | 0.4306±0.0148 | 44.94% (p=0.2326) | 0 | 0.4340 | 0.4259 | -0.0080 |
| `ChildBirth` | Full (229) | 158 | 41 | LogReg | 0.9989 | 0.5239±0.0039 | 52.74% (p=0.5777) | 0 | 0.5140 | 0.5226 | +0.0085 |
| `ChildBirth` | Compact (28) | 158 | 41 | RF | 0.6825 | 0.4979±0.0117 | 51.09% (p=0.8724) | 3 | 0.4723 | 0.4880 | +0.0158 |
| `ChildBirth` | Compact (28) | 158 | 41 | HGB | 0.7618 | 0.4968±0.0153 | 47.60% (p=0.6278) | 5 | 0.4340 | 0.4672 | +0.0332 |
| `ChildBirth` | Compact (28) | 158 | 41 | LogReg | 0.8633 | 0.5057±0.0128 | 51.38% (p=0.7497) | 1 | 0.5140 | 0.5061 | -0.0079 |
| `Career` | Full (229) | 156 | 51 | RF | 0.9565 | 0.5648±0.0175 | 57.07% (p=0.09238) | 1 | 0.5204 | 0.5518 | +0.0314 |
| `Career` | Full (229) | 156 | 51 | HGB | 0.9998 | 0.5529±0.0113 | 56.99% (p=0.1079) | 1 | 0.5199 | 0.5561 | +0.0362 |
| `Career` | Full (229) | 156 | 51 | LogReg | 0.9982 | 0.5365±0.0211 | 55.77% (p=0.1733) | 0 | 0.5106 | 0.5377 | +0.0271 |
| `Career` | Compact (28) | 156 | 51 | RF | 0.7066 | 0.5061±0.0281 | 50.22% (p=1) | 5 | 0.5204 | 0.5072 | -0.0132 |
| `Career` | Compact (28) | 156 | 51 | HGB | 0.7797 | 0.5171±0.0240 | 51.69% (p=0.7433) | 6 | 0.5199 | 0.5242 | +0.0043 |
| `Career` | Compact (28) | 156 | 51 | LogReg | 0.9087 | 0.5633±0.0048 | 56.36% (p=0.123) | 4 | 0.5106 | 0.5644 | +0.0539 |
| `All Events Pooled` | Full (230) | 2238 | 796 | RF | 0.9618 | 0.4951±0.0103 | 50.18% (p=0.8824) | 0 | 0.5032 | 0.4994 | -0.0037 |
| `All Events Pooled` | Full (230) | 2238 | 796 | HGB | 0.9578 | 0.5106±0.0011 | 51.22% (p=0.2624) | 2 | 0.5063 | 0.5124 | +0.0061 |
| `All Events Pooled` | Full (230) | 2238 | 796 | LogReg | 0.7264 | 0.5050±0.0055 | 49.96% (p=0.9831) | 0 | 0.5013 | 0.5049 | +0.0036 |
| `All Events Pooled` | Compact (34) | 2238 | 796 | RF | 0.7418 | 0.4940±0.0071 | 50.04% (p=1) | 13 | 0.5032 | 0.4984 | -0.0047 |
| `All Events Pooled` | Compact (34) | 2238 | 796 | HGB | 0.7787 | 0.4991±0.0033 | 50.27% (p=0.8156) | 15 | 0.5063 | 0.5037 | -0.0026 |
| `All Events Pooled` | Compact (34) | 2238 | 796 | LogReg | 0.5992 | 0.4893±0.0105 | 49.08% (p=0.3964) | 13 | 0.5013 | 0.4894 | -0.0119 |

Three `Career` cells (`N = 156`, `51` components) exceed `OOF > 0.55`: `Full RF` (`0.5648`, `WR p = 0.09238`), `Full HGB` (`0.5529`, `WR p = 0.1079`), and `Compact LogReg` (`0.5633`, `WR p = 0.123`). At `N = 156`, the `WR p < 0.01` gate has low power, and `Career` also misses `[0.48, 0.52]` on the primary Era balance draw (`RF 0.5204`, `HGB 0.5199`); both `Career` and `ChildBirth` are classified as **`INCONCLUSIVE`**. No Task A cell passed `OOF > 0.55` AND `WR p < 0.01`.

### Task B — 1:1 Birth-Year Matched Longevity (`<50y` vs `>=80y`, `131` Pairs, Pair-Grouped CV)

Matched cohort: `131` pairs (`262` AA charts, `|birth_year_diff| <= 3.0y`), grouped by `match_pair_id`. `Null OOF` is the 3-repeat mean OOF AUC under 1 random within-pair label flip per repeat; `BirthYear OOF` is trained on `["birth_year"]` alone; `p_approx` is the uncalibrated two-sided Hanley-McNeil approximation, superseded by the approximate 200-permutation `1×5` paired null (`1×5` pair-grouped CV) below (`HGB` was omitted from the Task B empirical null, leaving `Holm M = 4` across `LogReg`/`RF` Full+Compact; two-sided `p_emp` centers at `0.50` via `|AUC - 0.50|`, where finite-sample `Null Mean = 0.4958` on `Full RF`, and minimum achievable `p_adj` at `N_perms = 200` is `4 / 201 = 0.0199` so `p_adj < 0.05` is the operative Holm bar):

| Set (p) | Model | Train AUC | OOF AUC ± SD | Null OOF | BirthYear OOF | p_approx | 200-Perm Null `[p05, p95]` | p_emp (two-sided) | p_adj (Holm M=4) |
|---|---|---:|---:|---:|---:|---:|---|---:|---:|
| Full (110) | RF | 0.9197 | 0.5718±0.0096 | 0.5129 | 0.5006 | 0.04181 | `[0.4115, 0.5657]` (SD `0.0472`) | 0.1443 *(one-sided 0.0448)* | 0.5771 |
| Full (110) | HGB | 0.9982 | 0.5225±0.0154 | 0.5160 | 0.5000 | 0.5277 | — | — | — |
| Full (110) | LogReg | 0.9926 | 0.5364±0.0228 | 0.5354 | 0.5002 | 0.3067 | `[0.4203, 0.5784]` (SD `0.0477`) | 0.4179 | 1.0000 |
| Compact (40) | RF | 0.8038 | 0.4986±0.0276 | 0.4900 | 0.5006 | 0.9686 | `[0.4205, 0.5639]` (SD `0.0438`) | 0.9602 | 1.0000 |
| Compact (40) | HGB | 0.9405 | 0.4914±0.0342 | 0.4895 | 0.5000 | 0.8095 | — | — | — |
| Compact (40) | LogReg | 0.8623 | 0.4830±0.0304 | 0.5239 | 0.5002 | 0.6335 | `[0.4325, 0.5714]` (SD `0.0437`) | 0.6816 | 1.0000 |

`BirthYear OOF` (`0.5000–0.5006`) indicates birth-year balance. Under the approximate 200-permutation `1×5` paired null, `Full (110) RF` (`0.5718`) yields `p_emp_one = 0.0448`, `p_emp_two = 0.1443`, and `p_adj = 0.5771` (`NOT DETECTED`; small `N = 131` pairs produces wide null dispersion `[0.4115, 0.5657]`).

### Pipeline Diagnostics: Task A `8 × 200` Paired Null & 4-Mode Canary Controls

#### 1. Task A Empirical Paired-Null Distribution (`200` Permutations × 8 Covered Combinations)

Scope: `{Death, All Events Pooled} × {Compact, Full} × {LogReg, HGB}` (`1×5` connected-component `GroupKFold`, labels flipped within matched pairs). **`RF` (`0.4911` lowest Death-OOF), `Marriage`, `ChildBirth`, and `Career` are not covered** by the Task A paired null.

| Slice | Set (p) | Model | N_perms | Obs OOF | Mean OOF | SD | p05 | Median | p95 | Frac < 0.50 |
|---|---|---|---:|---:|---:|---:|---:|---:|---:|---:|
| `Death` | Compact (34) | LogReg | 200 | 0.5031 | 0.4994 | 0.0127 | 0.4805 | 0.4990 | 0.5211 | 53.5% |
| `Death` | Compact (34) | HGB | 200 | 0.5089 | 0.4999 | 0.0129 | 0.4794 | 0.4989 | 0.5215 | 52.0% |
| `Death` | Full (229) | LogReg | 200 | 0.4978 | 0.5005 | 0.0141 | 0.4746 | 0.5014 | 0.5226 | 46.0% |
| `Death` | Full (229) | HGB | 200 | 0.4968 | 0.4983 | 0.0132 | 0.4781 | 0.4983 | 0.5207 | 56.5% |
| `All Events Pooled` | Compact (34) | LogReg | 200 | 0.4893 | 0.4995 | 0.0118 | 0.4795 | 0.4994 | 0.5190 | 51.0% |
| `All Events Pooled` | Compact (34) | HGB | 200 | 0.4991 | 0.5005 | 0.0103 | 0.4843 | 0.5001 | 0.5172 | 48.5% |
| `All Events Pooled` | Full (230) | LogReg | 200 | 0.5050 | 0.5004 | 0.0120 | 0.4776 | 0.5013 | 0.5201 | 45.5% |
| `All Events Pooled` | Full (230) | HGB | 200 | 0.5106 | 0.4982 | 0.0110 | 0.4822 | 0.4974 | 0.5160 | 59.0% |

All 8 empirical null means lie inside `[0.4982, 0.5005]` (`p05–p95` spans `[0.4746, 0.5226]`), and all 8 covered observed OOF AUCs fall inside their corresponding `[p05, p95]` intervals.

#### 2. 4-Mode Canary Positive Controls (`Death`)

Synthetic binary indicators are defined as `c = y ^ flip`, where `flip ~ Bernoulli(1 - p)`: `+15%` means `P(c == y) = 0.65` (`+15` pp above `0.50`; `r = 0.30`), and `+5%` means `P(c == y) = 0.55` (`+5` pp above `0.50`; `r = 0.10`). For XOR modes, `x1 ~ Bernoulli(0.5)` and `x2 = x1 ^ y ^ flip15`.

| Mode | Model | Train AUC | OOF AUC ± SD | WR_no_ties (p) | ties | WR_half (p) |
|---|---|---:|---:|---|---:|---|
| Mode 1a: `Full+Univariate +15%` (`230` cols) | RF | 0.9224 | 0.6197±0.0107 | 61.60% (p=9.685e-22) | 0 | 61.60% (p=9.685e-22) |
| Mode 1a: `Full+Univariate +15%` (`230` cols) | HGB | 0.9409 | 0.6294±0.0035 | 62.33% (p=2.667e-24) | 0 | 62.33% (p=2.667e-24) |
| Mode 1a: `Full+Univariate +15%` (`230` cols) | LogReg | 0.8006 | 0.5891±0.0054 | 59.80% (p=7.752e-16) | 0 | 59.80% (p=7.752e-16) |
| Mode 1b: `Isolated XOR` (`2` cols) | RF | 0.6430 | 0.6256±0.0009 | 66.90% (p=9.565e-35) | 398 | 62.94% (p=8.762e-27) |
| Mode 1b: `Isolated XOR` (`2` cols) | HGB | 0.6431 | 0.6255±0.0007 | 66.82% (p=1.937e-34) | 398 | 62.88% (p=1.492e-26) |
| Mode 1b: `Isolated XOR` (`2` cols) | LogReg | 0.5068 | 0.4707±0.0068 | 46.56% (p=0.01354) | 398 | 47.37% (p=0.03076) |
| Mode 2: `Full+Univariate +5%` (`230` cols) | RF | 0.9663 | 0.5030±0.0122 | 50.20% (p=0.9034) | 0 | 50.20% (p=0.9034) |
| Mode 2: `Full+Univariate +5%` (`230` cols) | HGB | 0.9701 | 0.5123±0.0101 | 50.75% (p=0.5602) | 1 | 50.75% (p=0.5441) |
| Mode 2: `Full+Univariate +5%` (`230` cols) | LogReg | 0.7670 | 0.5094±0.0080 | 49.78% (p=0.8651) | 0 | 49.78% (p=0.8651) |
| Mode 3: `Upstream Raw v_md_lord_h8 +15%` (`229` cols) | RF | 0.9188 | 0.6364±0.0046 | 64.17% (p=6.844e-32) | 0 | 64.17% (p=6.844e-32) |
| Mode 3: `Upstream Raw v_md_lord_h8 +15%` (`229` cols) | HGB | 0.9375 | 0.6319±0.0033 | 63.15% (p=1.748e-27) | 0 | 63.14% (p=1.748e-27) |
| Mode 3: `Upstream Raw v_md_lord_h8 +15%` (`229` cols) | LogReg | 0.8071 | 0.6013±0.0060 | 60.76% (p=6.001e-19) | 0 | 60.76% (p=6.001e-19) |
| Mode 4: `High-Dim Full+XOR +15%` (`231` cols) | RF | 0.9699 | 0.4845±0.0077 | 48.72% (p=0.2967) | 0 | 48.72% (p=0.2967) |
| Mode 4: `High-Dim Full+XOR +15%` (`231` cols) | HGB | 0.9719 | 0.4946±0.0146 | 49.20% (p=0.528) | 1 | 49.20% (p=0.5441) |
| Mode 4: `High-Dim Full+XOR +15%` (`231` cols) | LogReg | 0.7622 | 0.4968±0.0080 | 49.25% (p=0.5441) | 0 | 49.25% (p=0.5441) |

- **Detected:** Post-matrix `+15%` univariate signal (`Mode 1a`: `RF = 0.6197`, `HGB = 0.6294`, `LogReg = 0.5891`), upstream raw-feature overwrite of `v_md_lord_h8` before encoding (`Mode 3`: `RF = 0.6364`, `HGB = 0.6319`, `LogReg = 0.6013`), and isolated 2-column XOR (`Mode 1b`: `RF = 0.6256`, `HGB = 0.6255`; linear `LogReg = 0.4707`).
- **Not Detected (Measured Detection Floor on `Death`):** A `+5%` univariate signal inside `230` columns (`Mode 2`: `OOF 0.5030–0.5123`, `WR p = 0.56–0.90`) and a pure 2-way XOR buried in `231` columns (`Mode 4`: `OOF 0.4845–0.4968`, `WR p = 0.30–0.54`) were **not detected**. This canary does **not** test feature computation on placebo dates or placebo pair-swap construction.

---

## Scope & Limitations

- **Track 1 Power & MDE per Slice:** At 80% power, only `Death` (`N = 1,698`) has `MDE < 10 pp` (`±3.64 pp` nominal / `±5.30 pp` at `α/42` / `±5.67 pp` at `α/117`). Non-Death Track 1 slices (`Marriage N = 226`, `ChildBirth N = 158`, `Career N = 156`, `HealthCrisis N = 38`, `Divorce N = 30`) have Holm MDEs from `±14.79` to `±43.04 pp` (`α/42`) and `±15.81` to `±46.00 pp` (`α/117`), leaving moderate and large effects unexcluded (`INCONCLUSIVE`). Standard McNemar MDE/CI is post-hoc and optimistic under clustering, and because `placebo.py` leaves `check_anti_contam=False` (`ANTI_CONTAM_DAYS = 180` unused), swapped dates within `±5`-year cohorts can fall in the same `6–20 yr` Vimshottari Mahadasha (`F1` discordant `b + c` is smaller than `F2` AD).
- **Task B Longevity (`N = 131` Pairs):** Reported separately from Track 1 pp-MDEs; small sample size yields wide 200-permutation null dispersion (`SD = 0.0437–0.0477`, `[p05, p95] ≈ [0.41, 0.58]`).
- **Operational House & Rule Choices:** Single-target house mappings (`Divorce → H6`, `Death → H8`, `Career → H10`) are explicit operational choices. Track 1 does not test Dasha × Transit × aspect confluence.
- **Rodden AA Minute Precision vs. Fast BTR Rules:** Only `469 / 3,632` charts have `minute % 5 != 0`, and recorded `Rodden AA` timestamps carry minute-level granularity (`±1–5m`). `N2_Kunda` (`~40s`), `N1_Pranapada` (`~6m`), `N3_Shiva24` (`4.8m`), and `N3_Siddhanta90` (`24s` min sub) are marked `LOW INFORMATION` on archival AA records.
- **Non-Canonical KP Operationalization:** Track 3 KP features use Whole Sign houses, True Chitra Paksha ayanamsha, and Star Lords only—not Placidus house cusps, KP Ayanamsha, or Sub-Lords.
- **ML Detection Floor & Formulation:** Track 3 bounds *pre-engineered* single-column indicators (`>= +15 pp`, `Mode 3`), but did not detect `+5%` univariate signals in `230` columns (`Mode 2`) and has zero power on *un-engineered* raw-row cross-column interactions (`Mode 4 = 0.4845–0.4968`, 2-way XOR in `231` columns on `Death`). Task A feeds raw rows (natal columns identical within pairs); pairwise-difference / conditional-logit models were not tested.
- **Dataset Provenance, Rounding & Sample Skew (`N = 3,632` valid AA):** `c_sample.xml` (`2026-02-08` snapshot) is predominantly Northern Hemisphere (`3,394` / `93.45%` North vs `238` / `6.55%` South), European/Americas (`Europe/Africa 2,309 / 63.57%`, `Americas 1,304 / 35.90%`, `East Asia/Oceania 18 / 0.50%`, `South Asia/India 1 / 0.03%`; top-5 `<country>`: `France 1,332`, `Italy 403`, `California 218`, `Belgium 135`, `Brazil 123`), male (`M = 2,877`, `F = 735`, `unknown = 20`), and concentrated in `1900–1949` (`1,819 / 50.08%`; `1800–1899: 662 / 18.23%`, `1950–1999: 1,137 / 31.31%`, `2000+: 14 / 0.39%`). Clock-minute rounding: `% 60 == 0: 1,506 (41.46%)`, `% 30 == 0: 2,020 (55.62%)`, `% 15 == 0: 2,419 (66.60%)`, `% 5 == 0: 3,163 (87.09%)`, `% 5 != 0: 469 (12.91%; paired Death = 111, Marriage = 51)`.
- **Calendar, TZ/DST/LMT & Right-Censoring:** All `3,632` valid AA charts carry `ccalendar='g'`; `ctimetype` breaks down as standard `'s'=2,473`, DST `'d'=595`, LMT `'l'=504`, war time `'w'=59`, `'u'=1` (`1,244 / 34.25%` pre-1920). `xml_parser.py` uses Astrodienst's precomputed `jd_ut` directly (no local TZ/DST recomputation). Accepted `Death` counts by year (`2020–2026`): `2020: 35`, `2021: 22`, `2022: 30`, `2023: 26`, `2024: 28`, `2025: 27`, `2026: 2` (through `2026-01-25`, right-censored).
- **Unmatched Control Confounders (`placebo.py`, `seed=300001`):** Swap partners are matched only on `|Δbirth_year| <= 5` (not sex, country, or latitude). Across all `1,153` swaps: `31.14%` sex mismatch, `83.26%` country mismatch, mean `|Δlat| = 10.81°` (median `6.58°`). On `Death` (`849` swaps): `26.62%` sex mismatch, `82.45%` country mismatch, mean `|Δlat| = 10.99°` (median `6.43°`). `Task B` (`131` pairs) matches 1:1 on `|Δbirth_year| <= 3.0y` only.
- **Pre-Specified vs. Post-Hoc Diagnostics:** Core Track 1 (`M=42`, 5 seeds), Track 2 (`M=12`), and Track 3 Task A/B CV models were the primary evaluation blocks; Extended Track 1 (`M=75`, 1 seed), post-hoc `b+c` MDE estimates, Track 1 connected-component cluster check, `shadvarga` 5-seed tie diagnostic, the `Task B` `200`-perm paired null, and the `M = 89` extension checks below are supplementary/post-hoc diagnostics.
- **Counter-Evidence Scope:** Untested variants and non-conforming critiques are outside release scope; see [Response & Counter-Evidence Policy](#open-challenge) below.
- **Untested Domains:** Beyond the primary `Track 1–3` runs and the supplementary `M = 89` extension checks (`Lahiri + Mean Node`, non-Lagna `BNN` + transits, `Paksha` gate, `Ashtakavarga` `BAV`/`0-Rekha`/`Shodhya Pinda`, `Jaimini Three-Pairs`, 4-planet sum, and `Δt = -15..+15m` shift test), this study does not test Kakshya, tight transit degree orbs, Arudha Padas (`A7`, Upapada), Argala, alternative dashas (Yogini, Narayana, Shoola, Kalachakra, Ashtottari), Shadbala / Bhava Bala, Tajika Varshaphala, classical Ayurdaya (`Pindayu`/`Amshayu`/`Naisargika`/`Jeevasarma`), KP/Raman ayanamshas, topocentric coordinates, Sripati/Placidus houses, or qualitative whole-chart synthesis.

---

## Engine & Time-Conversion Validation

Independent validation of `src/astro_core.py`, `src/xml_parser.py`, and the `.se1` ephemeris files is documented in [reports/ENGINE_VALIDATION.md](reports/ENGINE_VALIDATION.md):

- **NASA JPL Horizons API (DE441) Parity:** `5` anonymized clean `1970+` standard-time AA records (`g`/`s`, no DST/LMT/midnight) plus `J2000.0` (`JD 2451545.0`), `30` planetary points (`Sun`, `Moon`, `Mars`, `Jupiter`, `Saturn`) — all **PASS**, max `|Δ| = 0.1643"` (Moon). Using apparent ayanamsha (`swe.get_ayanamsa_ex_ut(jd, swe.FLG_SWIEPH)[1]`) reproduces direct `swe.calc_ut` to `0.000000"`.
- **`JD_UT` & Solar-Noon Sanity (`3,688` raw valid `AA` records out of `5,866` total XML entries / `3,692` `AA` entries; excludes `4` `time_unknown` records, includes `60` pre-1800 records → `3,688 - 60 = 3,628` for updated parser / Phase 3; frozen Track 1–3 retained the `4` `time_unknown` records = `3,632`):** `0` mismatches `>= 1 min` (`max |Δ| = 0.0007 min`, post-1970 `max = 0.0006 min`) between `swe.julday` and XML `sbtime/@jd_ut`. Global `LMST` mean is `11.44h` (`51.0%` day / `49.0%` night); no sign flip or systematic DST shift across Americas (`1,306`: `11.53h`), Europe/Africa (`2,363`: `11.42h`), or Southern Hemisphere (`238`: `11.54h`).
- **Ephemeris Provenance & Fetch Guard:** `pyswisseph 2.10.03` (pinned wheel `pyswisseph==2.10.3.2`) with JPL DE431 `.se1` headers (`sepl_18.se1` and `semo_18.se1` for `1800–2399 CE` are the only required files for the `1800+` audit; `Copyright Astrodienst AG, Switzerland, 2014. Ephemeris based on JPL Ephemeris DE431.`). `scripts/fetch_ephe.py` checks both the `b"SWISSEPH"` magic header and pinned `SHA-256` digests (failing closed on mismatch unless `--skip-hash` is passed).
- **Limitation:** Historical pre-1970 timezone/DST/LMT offsets rely on Astrodienst's precomputed `sbtime/@jd_ut`; no independent offline historical timezone atlas is bundled.

---

## Extension Checks (`M = 89`, Post-Track-1–3)

> **Non-Holdout Notice:** These seven checks (`src/phase3_ext.py`, full table in [reports/PHASE3_EXTENSION.md](reports/PHASE3_EXTENSION.md)) ran on the **same `2026-02-08` `c_sample.xml` snapshot** after inspecting `Track 1–3` (`valid_aa = 3,628`, `charts = 2,003`, `paired_records = 2,298`, single Holm-Bonferroni family `M = 89`, runtime `62.94s`). They are **not** an independent holdout and do not modify the frozen `Track 1–3` reports.

| Check | Scope & Key Integrity Rule | Tests | Key Result | Holm Passes (`p_adj < 0.05`) |
|---|---|---:|---|---:|
| **1a. `Lahiri + Mean Node` (Track 1)** | `swe.SIDM_LAHIRI` + `swe.MEAN_NODE`, `seed=300001` | 42 | All `p_adj = 0.8508..1` | `0 / 42` |
| **1b. `Lahiri + Mean Node` (Track 2)** | `valid_aa = 3,628`, `seed=200001` | 12 | All `p_adj = 1` | `0 / 12` |
| **2. Non-Lagna `BNN` + Slow Transits** | Single-karaka chains `1-5-9`, `2-12`, `7` (`Lahiri + Mean Node`) | 9 | Lift `-1.04` to `+1.35 pp`, all `p_adj = 1` | `0 / 9` |
| **3. `Paksha` Phase Gate (Vimshottari)** | `Shuklapaksha` / `Krishnapaksha` stratified `Death` & `Pooled` | 12 | All `p_adj = 1` | `0 / 12` |
| **4. `Ashtakavarga` (BPHS Ch. 71–73)** | `SAV == 337` asserted on all `2,003` charts; `BAV`, `0-Rekha`, `Shodhya Pinda` (`((SP-1) mod 12)+1`) | 6 | `Sat Shodhya Pinda` pooled `-1.13 pp` (`p_raw=0.3901`), Death `-0.18 pp` (`p_raw=0.9362`), `Zero-Rekha Sat` pooled `-0.78 pp` (`p_raw=0.01983`), all `p_adj = 1` | `0 / 6` |
| **5. `Jaimini Three-Pairs` Longevity** | Adult `Death` (`age >= 12`), era-centered death age | 2 | `rho = +0.0021` full (`n=1,780`); `+0.0034` `±15m`-stable (`n=675`) | `0 / 2` |
| **6. 4-Planet Sum + Saturn Cycle** | `(Sun+Moon+Jup+Sat) mod 360`, exact sign & trine `{1,5,9}` | 3 | `+1.31` to `+2.18 pp` (`p_raw=0.05606..0.1189`), all `p_adj = 1` | `0 / 3` |
| **7. Global Shift Test (`Δt = -15..+15m`)** | 7 fixed offsets, `valid_aa = 3,628`, 5-rule composite | 3 | `Neg_vs_Pos = +0.357 pp`, `p = 0.2072`, all `p_adj = 1` | `0 / 3` |
| **Total** | Single Holm-Bonferroni family (`M = 89`) | **89** | — | **`0 / 89`** |

---

## Audit of Unstated Assumptions, Minor Code Caveats & Explicit Non-Claims

- **Sample Geography & Era Skew:** Across `3,688` raw valid `AA` records (`3,632` with `birth_year >= 1800` in frozen `Track 1–3`), `99.5%` are Western (`Americas 1,306`, `Europe/Africa 2,363`, `Asia/Oceania 19`, `IST +5:30 = 0`, `Russia/USSR < 1919 = 0`).
- **Parser `time_unknown` Delta (`4` Records):** The frozen `Track 1–3` reports reflect `3,632` natal / `2,006` event-mapped charts before a `time_unknown == "1"` guard was added to `src/xml_parser.py`. The updated parser (tested by `tests/test_xml_parser.py`) and `src/phase3_ext.py` use `3,628` natal / `2,003` event-mapped charts (`~0.15%` difference; zero impact on conclusions).
- **Minor Implementation Choices:**
  - `ALT_METERS = 100.0` is fixed in `src/track2_eval.py` for sunrise/sunset calculations.
  - Event dates are timestamped at `12:00 UTC` (events occurring on the birth date when `birth_utc >= 12:00 UTC` fail `dt > birth_utc`).
  - `Akasha-Akasha -> Neutral` matches both `M` and `F` in `N3_Siddhanta90`.
  - `DAYS_PER_TROPICAL_YEAR = 365.24219878` in `src/xml_parser.py` vs. `365.25` in `src/placebo.py` and `src/track3_ml.py` (`< 0.002 yr` difference over `80` years).
  - `Task A` empirical paired null omits `RF` (covers `LogReg` and `HGB` on `Death` and `All Events Pooled`).
- **Explicit Non-Claims:** This audit does **not** claim to "disprove astrology" universally. It reports that across `42` primary and `75` extended event-timing rules (`Track 1`), `12` natal BTR rules (`Track 2`), `36` CV ML models (`Track 3`), and `89` exploratory extension tests (`Phase 3`) on `Astro-Databank AA`, no formalized rule cleared multiplicity-adjusted significance above its detectable effect size (`MDE`), while small event slices remain `INCONCLUSIVE`.

---

## Documented Uncertainties & Internal Disagreements in the Source Literature

> **Provenance Note:** The items below summarize uncertainties, measurement limits, formula conflicts, and practitioner-reported disagreements documented in classical and modern Jyotish, Nadi, and rectification reference texts (some excerpts derive from incomplete or unsigned editions, marked accordingly). They are recorded strictly for attribution and scope transparency, not polemics.

### (a) Birth-Time Definition & Precision Barriers
- **Competing definitions of birth:** Reference texts cite 7+ definitions of the birth moment (*Shirshodaya* / head appearance, *Bhupatana* / touching earth, cord cutting, first breath, first cry, placenta separation, and *Adhana* / conception), with disagreements documented between Dr. P.S. Sastri (*Rectification of Birth Time*), Prof. Andrew Dutta (*Birth Time Rectification through KP Astrology*), and *Secret of Kundalini* (unsigned excerpt edition).
- **Hospital rounding & minute-level noise:** Practical recording/rounding errors of `~3–15 min` affect ultra-fast divisions: `D-150` (`Nadiamsha`: `48 s` / `24 s` average spans; an OCR typo rendering `"48 minutes"` appears in one unsigned Nadi excerpt edition; P.V.R. Rayudu in *Interpretation of Varga Charts and Nadi Chart* and *Nadi Amshas in Vedic Astrology* rejects uniform `D-150` and notes the unknown origin of unequal `D-150` intervals of `~7 s–2 min`, while citing a *World Almanac* global rate of ~`9` births per `3 s`), `KP` cuspal sub-lords (`2.7–8.9 min`, arithmetic span of `40'–2°13'20"` at `~4 min/°`), and sensitive rectification shifts (e.g., *Sibly* chart: `0.5 min` shift altering progression timing by `~6` weeks).
- **Relevance to null findings:** Minute-level birth-time noise materially attenuates ultra-fast Lagna-dependent rules (`D-150`, `KP` sub-lords, `N2_Kunda`, `N1_Pranapada`), **but does not explain** null findings on non-Lagna `BNN` transits, `4`-planet sum, or `Vimshottari MD/AD`.

### (b) Ayanamsha, Almanac & Rectification Divergence
- **Ayanamsha spread:** `19–20` competing ayanamshas appear in the literature (`20°–23°` spread cited in *Brihat Jataka* commentary, edition not specified in excerpt).
- **Historical almanac & table errors:** Literature documents historical almanac errors up to `64 d 16 h` (Saturn), table errors up to `58 min` (*Uttara Kalamrita*), and `~2 min` calculation drift in worked `KP` examples (*Easy way to learn KP — Birth Time Rectification*, unsigned excerpt).
- **Rectification non-uniqueness:** Independent rectifications diverge by `3–20 min`; worked *Chandra Kala* / *CKV*-style checks produce non-unique solutions (e.g., `4` passing timestamps within `6 min`).

### (c) Formula Conflicts & Practitioner-Reported Failures
- **Longevity formulas:** *Brihat Jataka* commentary notes `32` Parashara longevity procedures; *Judgement of Longevity* (unsigned excerpt edition) lists `12` *Pindayurdaya* *harana* schools, yielding conflicting lifespans (e.g., `127` vs. `120y 5d` vs. `100` years) and an inverted `< 6` vs. `> 6` sign reduction between *BPHS* and *Sambhu Hora Prakasha*. Definitions of *Jaimini Three-Pairs* also conflict across sources.
- **Documented empirical misses & critiques:** *Uttara Kalamrita* drekkana longevity produced `44.27 yr` for a living subject aged `56+`. Sastri (*Rectification of Birth Time*) criticizes both the *Uttara Kalamrita* gender rule and *Nadi Rectification Tables* (e.g., J.C. Bose off by `~29–30 min`). Rayudu (*Nadi Amshas in Vedic Astrology*) documents *Dhruva Nadi* mismatches on his own chart. Practitioner-authored Nadi commentaries (including unsigned excerpt editions) likewise report recurring misses of deterministic dating rules and unresolved sample-size disagreements across case collections.

### (d) Still-Untested Formalizable Systems
Only systems **not** tested in `Track 1–3` or the `M = 89` extension are listed below:
- **Timing & longevity:** `Pindayurdaya` / `Amsayurdaya` / `Naisargika` / `Jeevasarma`, `KP` sub-lord timing, `D-150`, `Utpanna` / `Kshema` / `Adhana` dashas, and `Shula Dasa`.
- **Birth-time & gender rules:** `Kunda` variants, `Khati-Vikhati` (noting an OCR ambiguity `19` vs. `/9`), *Uttara Kalamrita* gender, `CKV`, `Shanmugham`, unidirectional 90-minute Tattva variants (outside the `90m+90m` Aaroha/Avaroha `N3_Siddhanta90` rule tested in Track 2 and Phase 3), and `mod 27` rules.

*(Already tested in the `M = 89` extension with **`0 / 89`** Holm passes: `Lahiri + Mean Node`, non-Lagna `BNN` + transits, `Shuklapaksha` / `Krishnapaksha` gate, `Ashtakavarga` [`BAV` / `0-Rekha` / `Shodhya Pinda`], `Jaimini Three-Pairs`, `4`-planet sum + Saturn cycle, and the `Δt = -15..+15m` global shift test.)*

### (e) Testable Claims vs. Non-Formalizable / Non-Falsifiable Scope Boundaries

| Category | Examples | Empirical Status |
|---|---|---|
| **Codifiable & testable rules** | Fixed ayanamsha/node/house definitions, `Vimshottari`/`Chara` dashas, `Ashtakavarga` (`SAV == 337`), `BNN` whole-sign chains, `Jaimini Three-Pairs`, `Pindayurdaya`/`KP` sub-lord formulas, fixed birth-time gender checks | Testable under preregistered `M`, paired controls, and multiplicity correction |
| **Non-formalizable / non-falsifiable scope boundaries** | Unbounded *desa-kaala-patra*, *post-hoc* birth-time rectification, `Adhan`/`Prashna` redirects, intuition/grace/meditation appeals, non-causal "mirror" framing, "mystical shastra" rejection of statistics, unmeasurable karma/*upayas*/lost tables | Outside empirical falsification |

---

## Anticipated Objections

1. **5-minute and whole-hour rounding in Rodden `AA` records:** Only `469 / 3,632` charts have `minute % 5 != 0` (`Death N = 111`, `Divorce N = 4` in Track 1), while `1,506 / 3,632` (`41.46%`) are recorded on the exact hour (`% 60 == 0`). We report the `minute % 5 != 0` subset separately in both Track 1 and Track 2. While Vimshottari/Chara MD and AD (`F1`, `F2`, `F4`, `F5`) are approximately invariant to `±5m` shifts, **±5 min Moon motion shifts Vimshottari boundaries by ~7.5–25 days (~17d mean across 6–20 yr MDs, exceeding shortest PADs starting at 5.5 days)**, and **Lagna changes sign in ~4% of charts under ±5 min jitter**—whereas `41.46%` exact-hour (`% 60 == 0`) timestamps at high European latitudes (`43°–52°N`) carry larger (`±15–30 min`, `~15–25%`) Whole-Sign Lagna boundary uncertainty (affecting house assignments and Chara Dasha). Fast BTR rules (`N2_Kunda`, `N1_Pranapada`, `N3_*`) are marked `LOW INFORMATION`.
2. **Alternative Ayanamshas, house systems, or multi-factor confluences:** This study evaluates a finite, explicitly documented operationalization (`SIDM_TRUE_CITRA`, Whole Sign, Vimshottari, K.N. Rao Chara Dasha, same-target Double Transit, `229` ML features, plus the `M = 89` Phase 3 extension). Alternative operationalizations—including Dasha × Transit confluences, Kakshya and alternative Ashtakavarga reductions (beyond the BAV transit-bindu thresholds, `0-Rekha`, and Saturn `Shodhya Pinda` checks in Phase 3), or Placidus/KP Sub-Lords—can be tested under the Open Challenge below.
3. **Qualitative human synthesis (*Desha-Kala-Patra*):** This experiment evaluates deterministic mathematical rules, not human practitioners or contextual interpretation.
4. **Western skew and heterogeneous `Death` causes in Astro-Databank:** Social milestones (`Marriage`, `Divorce`, `Career`) vary across cultures and historical eras. The largest slice, `Death` (`N = 1,698`), aggregates 10 `sevcode` labels—`Death, Cause unspecified`, `Death by Disease`, `Death by Heart Attack`, `Death by Accident`, `Death by Homicide`, `Death by Suicide`, `Other Death`, `Death by War or Terrorism`, `Death by Execution`, and `Death, Mysterious`—and therefore includes non-natural deaths alongside natural mortality.
5. **Absence of evidence vs. evidence of absence:** All results are reported as **`NOT DETECTED`** (paired with exact 95% CIs, nominal/Holm/global MDEs, and the `+5%` canary floor on `Death`) or **`INCONCLUSIVE`** (where `MDE >= 10 pp` or primary Era balance missed `[0.48, 0.52]`), so readers can inspect which effect sizes remain consistent with the data.

---

## Reproducibility & Repository Layout

### Repository Tree

```text
.
├── DATA_REPRODUCIBILITY.md
├── LICENSE
├── METHODS_DEFINITIONS.md
├── NOTICE
├── README.md
├── requirements.txt
├── run_all.py
├── reports/
│   ├── ENGINE_VALIDATION.md
│   ├── PHASE3_EXTENSION.md
│   ├── REPORT_TRACK1_EVENT_FORWARD.md
│   ├── REPORT_TRACK2_NATAL_ABLATION.md
│   └── REPORT_TRACK3_ML_CEILING.md
├── scripts/
│   └── fetch_ephe.py
├── src/
│   ├── __init__.py
│   ├── astro_core.py
│   ├── phase3_ext.py
│   ├── placebo.py
│   ├── track1_eval.py
│   ├── track2_eval.py
│   ├── track3_ml.py
│   └── xml_parser.py
└── tests/
    ├── __init__.py
    ├── fixtures_10_charts.yaml
    ├── test_parity.py
    ├── test_placebo_gate.py
    ├── test_stats_and_ml.py
    └── test_xml_parser.py
```

### Dataset Acquisition & Standalone Reproduction

Raw Astro-Databank XML data and Swiss Ephemeris `.se1` files are not redistributed in this repository (see [DATA_REPRODUCIBILITY.md](DATA_REPRODUCIBILITY.md)). Note on report provenance: frozen `reports/REPORT_TRACK{1,2,3}*.md` reflect the original `3,632`-chart (`2,006` event-mapped, `Death = 1,698`) snapshot plus standalone statistical addenda (`Track 1 §6.1` cluster inference, `Track 2 §3.1` / `LOW INFORMATION` tags, `Track 3 §0` & `§4.1` 4-model Task B empirical null), whereas `run_all.py` executes the core Track 1–3 pipeline on the updated `3,628`-chart (`2,003` event-mapped, `Death = 1,696`, excluding `4` `time_unknown` records) parser into `reports_rerun/` by default, and `src.phase3_ext` reproduces all numerical tables in `reports/PHASE3_EXTENSION.md` identically (only the wall-clock `Runtime` line varies):

```bash
# 1. Create isolated environment & install pinned dependencies
python3 -m venv .venv && source .venv/bin/activate
pip install -r requirements.txt

# 2. Fetch required Swiss Ephemeris .se1 files (sepl_18.se1, semo_18.se1) & download/verify c_sample.xml
python scripts/fetch_ephe.py --out ephe/
mkdir -p data && curl -fsSL https://www.astro.com/adbexport/c_sample.xml -o data/c_sample.xml
echo "692a1e96f1e83ad702b2883e2196fde3f6ef835954a3efe4e8f30bf4650e0a0d  data/c_sample.xml" | shasum -a 256 -c -

# 3. Run automated verification suite (22 tests: reference regression, parser, Era gate, stats & CV leakage)
python -m pytest tests/test_parity.py tests/test_xml_parser.py tests/test_placebo_gate.py tests/test_stats_and_ml.py -v

# 4. Run core Track 1-3 pipeline into non-clobbering directory (~87 min on 4 CPU cores; Track 1 + Track 2 finish in < 30s)
python run_all.py --xml data/c_sample.xml --ephe ephe/ --output-dir reports_rerun/ --n-perms 200

# 5. Run supplementary extension checks (~63s; write to non-clobbering directory, M = 89)
python -m src.phase3_ext --xml data/c_sample.xml --ephe ephe/ --out reports_rerun/PHASE3_EXTENSION.md

# Fast smoke check (~20 permutations instead of 200):
python run_all.py --xml data/c_sample.xml --ephe ephe/ --output-dir reports_rerun/ --n-perms 20
```

Full mathematical formulas, feature lists, and statistical definitions are documented in [METHODS_DEFINITIONS.md](METHODS_DEFINITIONS.md).

---

## Open Challenge

Any researcher or developer may test an alternative operationalization by submitting a reproducible, standalone Python implementation meeting all six criteria:

1. **Prospective Timestamped Preregistration:** Fixed rule definitions, feature list, and exact unique hypothesis count `M` timestamped publicly (e.g., OSF, Zenodo, or signed git commit) prior to evaluation on the holdout set.
2. **Deterministic Dataset & Code:** Standalone code executing cleanly on `c_sample.xml` (`SHA-256: 692a1e96f1e83ad702b2883e2196fde3f6ef835954a3efe4e8f30bf4650e0a0d`) or another public dataset with a verifiable cryptographic digest.
3. **Era Balance Requirement:** For any positive claim, non-astrological `Era-only` baseline OOF ROC-AUC must fall within `[0.48, 0.52]` under connected-component `(person_id, swap_pair_id)` grouped cross-validation (acknowledging that small-N slices exhibit higher sampling variance and therefore require adequate cluster count to substantiate a positive claim).
4. **Effect Size with 95% CI:** Positive incremental `ΔAUC = (Era + Astro) - Era` with lower 95% CI `> 0` for ML models, or `OR > 1.0` with lower 95% CI `> 1.0` (equivalently `Δpp > 0` with lower 95% CI `> 0`) for deterministic rules.
5. **Paired-Permutation & Multiplicity Threshold:** Paired-permutation `p_adj < 0.01` across all `M` tested hypotheses using `N_perm >= 10,000` paired permutations so the minimum attainable `1 / (N_perm + 1)` supports multiplicity adjustment.
6. **Disjoint Holdout Replication:** Independent replication on a withheld external sample of records not present in `c_sample.xml` and not used during rule selection or hyperparameter tuning.

Independently verified submissions meeting all six criteria will be documented at the top of this README.

---

### Response & Counter-Evidence Policy

- The author does not engage in debates, discussions, email/forum threads, interviews, panels, or conferences regarding this release. Arguments, appeals to tradition or authority, anecdotes, or claims of "wrong ayanamsha / house system / school / missing synthesis" without reproducible empirical evidence are out of scope and receive no response.
- The sole accepted form of counter-evidence is a permanent public link containing runnable code with exact dependency pins, timestamped prospective preregistration of rules, parameters, and `M` prior to evaluating an independent holdout outside the `2026-02-08` `c_sample.xml` slice, full dataset provenance (`SHA-256` where applicable), and complete numerical outputs satisfying the six `Open Challenge` criteria above (`Era` gate `[0.48, 0.52]` where applicable, directional `OR > 1` / `Δpp > 0` with lower 95% CI, `p_adj < 0.01`, `N_perm >= 10,000` for permutation tests, and cluster-aware inference).
- Non-conforming submissions are ignored without comment. Untested variants are untested specifications outside release scope, not rebuttals.

---

## Disclaimer

This software, methodology, and empirical report are provided "as is" for educational, scientific, and statistical research purposes. This project makes no claims regarding cultural heritage, philosophy, or personal belief systems. The authors assume no liability for any personal, financial, professional, or other decisions made based on these findings.

## License

Released under the **GNU Affero General Public License (AGPL-3.0-or-later)**, compatible with `pyswisseph`. See [LICENSE](LICENSE) and [NOTICE](NOTICE). Any third party may extend or challenge this audit exclusively via open code, frozen parameters, and verifiable data.
