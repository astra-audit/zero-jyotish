# Methods & Formal Definitions — zero-jyotish

All calculations execute in standalone Python (`src/`) using `pyswisseph==2.10.3.2`; all 8 runtime and test dependencies are pinned to exact versions in `requirements.txt` (`numpy==1.26.4`, `scipy==1.13.1`, `pandas==2.3.3`, `scikit-learn==1.6.1`, `PyYAML==6.0.3`, `joblib==1.5.3`, `pytest==8.4.2`).

---

## 1. Ephemeris & Coordinate Canon (`src/astro_core.py`)

| Parameter | Exact Definition |
|---|---|
| Ephemeris Mode | Geocentric Apparent Sidereal (`FLG_SWIEPH \| FLG_SIDEREAL \| FLG_SPEED`; no topocentric correction, no truepos) |
| Ayanamsha | True Chitra Paksha (`swe.SIDM_TRUE_CITRA`, Spica fixed at `180°` sidereal) |
| Lunar Nodes | True Node (`swe.TRUE_NODE`); `Ketu = (Rahu + 180°) mod 360` |
| House System | Whole Sign (`swe.houses_ex(jd, lat, lon, b'W', swe.FLG_SIDEREAL)`; `house = ((targetSign - lagnaSign + 12) % 12) + 1`) |
| Chara Dasha | K.N. Rao (9th-house direction rule, own-sign co-lord exclusion, BPHS Moolatrikona degree bounds, Ketu = `svakshetra` in Scorpio, Rahu = `svakshetra` in Aquarius) |
| Sunrise / Sunset | Apparent with standard atmospheric refraction (`atpress = 1013.25 hPa`, `attemp = 15.0 °C`), evaluated in both `disc_center_refr` (`DC`, `BIT_DISC_CENTER`) and `upper_limb_refr` (`UL`) modes |
| Dasha Year Lengths | Sidereal: `365.25636` days; Savana (`*_sav`): `360.0` days; Biological age bounds: `365.24219878` days in `xml_parser.py`, `365.25` days in `placebo.py` / `track3_ml.py` |
| JD → UTC Conversion | Round-to-nearest second: `round((jd - 2440587.5) * 86400.0)` |
| Coordinates | DMS `DDMM`/`DDMMSS` parsing with hard bounds (`\|lat\| <= 90`, `\|lon\| <= 180`) |
| Altitude Default | Track 1 & 3: `0.0 m`; Track 2: `100.0 m` |
| Missing `.se1` Behavior | Fail-closed: raises `FileNotFoundError` by default; `FLG_MOSEPH` fallback is disabled unless `allow_moshier=True` (`--allow-moshier`) is explicitly passed (emitting `RuntimeWarning`) |

---

## 2. Dataset Filtering & Event Taxonomy (`src/xml_parser.py`)

- **Inclusion:** Rodden Rating `AA`, `birth_year >= 1800`, valid DMS bounds (`|lat| <= 90`, `|lon| <= 180`), valid `jd_ut`, `time_unknown != "1"` (updated parser: `3,628` natal / `2,003` event-mapped charts; frozen Track 1–3 reports pre-date this filter at `3,632` / `2,006`).
- **Event Date Precision:** `_parse_event_date` requires all three positive integer fields (`iyear > 0`, `imonth > 0`, `iday > 0`) or a 3-part `YYYY/MM/DD` string. Month-only or year-only dates return `None` and are excluded (`dropped_undated_event`). All accepted event dates are evaluated at `12:00:00 UTC`.
- **Cutoff (`T_cutoff`):** Computed dynamically as `max(event_date)` in the supplied XML (inclusive through `23:59:59Z`; parser fails closed with `ValueError` if no valid event dates exist). On the tested `c_sample.xml` export (downloaded `2026-02-08`), the observed `T_cutoff` is `2026-01-25`.
- **Rounding Flag:** `minute_mod5_nonzero = (minute % 5 != 0)` recorded on every chart from raw `sbtime` clock minutes (falling back to UTC minute if unparseable).

### 2.1 Operational Event-to-House, Chara Karaka & Varga Mapping

House and karaka assignments below are explicit single-target operational choices (`Family : Adopted a child` and posthumous non-death events are excluded):

| Event Category | Exact `sevcode` Labels / Source | Primary House (`D1`) | Chara Karaka (8-karaka) | Extended Block C Varga | Age Bounds (yr) |
|---|---|---:|---|---|---|
| `Death` | 10 labels: `Death, Cause unspecified`, `Death by Disease`, `Death by Heart Attack`, `Death by Accident`, `Death by Homicide`, `Death by Suicide`, `Other Death`, `Death by War or Terrorism`, `Death by Execution`, `Death, Mysterious` | H8 | `AK` | — *(Block A tests `H2`, `H7`, `H2∪H7`)* | `[1, 95]` |
| `Marriage` | `Relationship : Marriage` | H7 | `DK` | `D9` (H7) | `[18, 75]` |
| `Divorce` | `Relationship : Divorce dates` | H6 | `GK` | — | `[19, 80]` |
| `ChildBirth` | `parent->child relationship` text matching `born: YYYY/MM/DD` | H5 | `PK` | `D7` (H5) | `[18, 50]` |
| `Career` | `Work : Prize`, `Work : Gain social status`, `Work : New Job` | H10 | `AmK` | `D10` (H10) | `[18, 75]` |
| `HealthCrisis` | 7 non-fatal labels: `Health : Medical procedure`, `Health : Accident (Non-fatal)`, `Health : Medical diagnosis`, `Health : Acute illness`, `Health : Job related injury`, `Health : Violent trauma`, `Health : Decumbiture` | H6 | `GK` | — | `[1, 95]` |

---

## 3. Core Astrological Definitions (`src/astro_core.py`, `src/track3_ml.py`)

- **Graha Drishti (`calc_drishti_houses`):** 1-indexed Whole Sign house offsets from the planet's sign: Mars `{4, 7, 8}`; Jupiter, Rahu, and Ketu `{5, 7, 9}`; Saturn `{3, 7, 10}`; Sun, Moon, Mercury, and Venus `{7}`.
- **Jaimini Rashi Drishti (`rashi_drishti_signs`):** Movable signs `{1, 4, 7, 10}` aspect all Fixed signs `{2, 5, 8, 11}` except the adjacent sign (`±1 mod 12`); Fixed signs aspect all Movable signs except the adjacent sign; Dual signs `{3, 6, 9, 12}` aspect the other three Dual signs. Self-aspect is `False`.
- **Chara Karaka (`calculate_charakarakas`):** 8-karaka scheme over `(Sun, Moon, Mars, Mercury, Jupiter, Venus, Saturn, Rahu)` sorted descending by degree in sign (`30 - deg` for Rahu), assigned in order `AK, AmK, BK, MK, PiK, PK, GK, DK`. Exact degree ties (if any) are resolved deterministically by Python's stable sort order of the input tuple above.
- **Divisional Charts (`calculate_varga_sign`):** Let `sign ∈ {1..12}` and `deg ∈ [0, 30)`:
  - `D2` (Hora): odd sign `deg < 15 → Leo (5)`, else `Cancer (4)`; even sign `deg < 15 → Cancer (4)`, else `Leo (5)`.
  - `D3` (Drekkana): `part = floor(deg / 10)`, `sign + 4 * part`.
  - `D7` (Saptamsha): `part = floor(deg / (30/7))`; start = `sign` (odd) or `sign + 6` (even), result = `start + part`.
  - `D9` (Navamsha): `part = floor(deg / (30/9))`; start = `1` (`{1,5,9}`), `10` (`{2,6,10}`), `7` (`{3,7,11}`), `4` (`{4,8,12}`), result = `start + part`.
  - `D10` (Dashamsha): `part = floor(deg / 3)`; start = `sign` (odd) or `sign + 8` (even), result = `start + part`.
  - `D12` (Dwadashamsha): `part = floor(deg / 2.5)`, result = `sign + part`.
  - `D30` (Trimshamsha): odd sign `0–5° → Ari (1)`, `5–10° → Aqu (11)`, `10–18° → Sag (9)`, `18–25° → Gem (3)`, `25–30° → Lib (7)`; even sign `0–5° → Tau (2)`, `5–12° → Vir (6)`, `12–20° → Pis (12)`, `20–25° → Cap (10)`, `25–30° → Sco (8)`.
- **Dignity Tables:**
  - *Degree-level BPHS dignity (`bphs_dignity`, used in K.N. Rao dual-lord tie-breaking):* `uchcha = 5`, `moolatrikona = 4`, `svakshetra = 3`, `sama = 2`, `neecha = 1`. Exaltation/Moolatrikona/Own/Debilitation: Sun (`Ari`, `Leo 0–20°`, `Leo 20–30°`, `Lib`); Moon (`Tau 0–3°`, `Tau 3–30°`, `Can`, `Sco`); Mars (`Cap`, `Ari 0–12°`, `Ari 12–30° / Sco`, `Can`); Mercury (`Vir 0–15°`, `Vir 15–20°`, `Vir 20–30° / Gem`, `Pis`); Jupiter (`Can`, `Sag 0–10°`, `Sag 10–30° / Pis`, `Cap`); Venus (`Pis`, `Lib 0–15°`, `Lib 15–30° / Tau`, `Vir`); Saturn (`Lib`, `Aqu 0–20°`, `Aqu 20–30° / Cap`, `Ari`); Rahu (`Gem`, —, `Aqu`, `Sag`); Ketu (`Sag`, —, `Sco`, `Gem`).
  - *Sign-level dignity code (`dignity_code_by_sign`, used in Track 3 ML features):* `5 = exalted`, `3 = own sign`, `2 = neutral`, `1 = debilitated` (same sign assignments as above without Moolatrikona degree split).
- **BNN Trines & Flanks (`src/track3_ml.py`):** `trine = 1` iff `(s1 - s2 + 12) % 12 ∈ {0, 4, 8}`; `flank = 1` iff `(s1 - s2 + 12) % 12 ∈ {1, 11}`.
- **Angular Harmonics (`src/track3_ml.py`):** 1st-order `math.cos((lon_a - lon_b) * π / 180)` and `math.sin((lon_a - lon_b) * π / 180)`.
  - *Task A (`5 × 7 × 2 = 70` cols):* transit planets `('Saturn', 'Jupiter', 'Rahu', 'Ketu', 'Mars')` vs natal points `('Sun', 'Moon', 'Lagna', 'Venus', 'Mars', 'Jupiter', 'Saturn')`.
  - *Task B (`C(6, 2) × 2 = 30` cols):* all unordered pairs of `('l1', 'l8', 'sat', 'moon', 'mars', 'rahu')`.

---

## 4. Track 1: Timing Formulas (`F1–F6`, `F1_2`, `F*_sav`, Marakas, Vargas)

Total nominal hypothesis count: **`M = 117`** = **`42`** Core Rules (`6 events × 7 formulas`, Holm family `M = 42` per seed) + **`75`** Extended Rules (`15` Death Marakas + `36` 360-day Savana + `24` Vargas `D9/D7/D10`, Holm family `M = 75` on seed `300001`). The `1-event-per-person` sensitivity uses Holm family `M = 14`. Global MDE at `α = 0.05 / 117 = 0.00043` is reported alongside `α = 0.05 / 42`.

### 4.1 Vimshottari MD / AD / PAD Calculation

```text
order = [Ketu(7), Venus(20), Sun(6), Moon(10), Mars(7), Rahu(18), Jupiter(16), Saturn(19), Mercury(17)]
nakSpan = 360° / 27
remDeg  = normalizeDeg(moonLon) mod nakSpan
balanceFrac = (nakSpan - remDeg) / nakSpan
seed = floor(normalizeDeg(moonLon) / nakSpan) mod 9
elapsedYears = (evDate - birthUTC).total_seconds() / (86400.0 * yearDays)

For birth Mahadasha (i == 0):
  spanMD = fullMD * balanceFrac
  inMD   = (fullMD - spanMD) + elapsedYears   # Antardashas are not compressed into birth balance
For subsequent Mahadashas (i >= 1):
  spanMD = fullMD
  inMD   = elapsedYears - curr

AD duration  = fullMD * years[adIdx] / 120.0
PAD duration = adYears * years[padIdx] / 120.0
```

### 4.2 Binary Hit Definitions (`src/track1_eval.py`)

- **`Signifies(p, target)`:** `True` iff `p == lord(PrimaryHouse)` **OR** `p.House == PrimaryHouse` in D1 (no Graha Drishti, no karaka union, no secondary houses).
- **`F1` / `F2` / `F3`:** `Signifies(Vimshottari_{MD,AD,PAD}, target)` using sidereal year `365.25636` days.
- **`F1_2`:** `F1 ∧ F2`.
- **`F4` / `F5` (K.N. Rao Chara Dasha MD / AD):**
  - MD direction follows the 9th-house rule from Lagna (Vishama-pada 9th `{Ari, Tau, Gem, Lib, Sco, Sag}` → direct; Sama-pada → reverse).
  - Dual-lord resolution for Scorpio (`Mars/Ketu`) and Aquarius (`Saturn/Rahu`) applies K.N. Rao's own-sign co-lord exclusion, followed by tie-breakers: (1) co-occupancy count of other classical planets, (2) degree-level BPHS dignity, (3) degree in sign (`30 - d` for nodes).
  - AD starts from the adjacent sign in the MD sign's Vishama/Sama direction, with the MD sign itself last.
  - Hit iff active sign equals the target Chara Karaka sign **OR** casts Jaimini Rashi Drishti onto it.
- **`F6` (Same-Target Double Transit, `12:00 UTC`):** Hit iff transit Saturn AND Jupiter simultaneously occupy or cast Graha Drishti onto the same target sign (either `PrimaryHouse` sign or its natal lord's sign).
- **Extended Block A — Death Marakas:** `Death_H2` (`[2]`), `Death_H7` (`[7]`), `Death_Maraka_H2H7` (`[2, 7]`; `F6` requires Saturn and Jupiter to simultaneously hit the same sign among `{H2, lord(H2), H7, lord(H7)}`).
- **Extended Block B — 360-Day Savana Vimshottari (`F*_sav`):** Identical to `F1–F3`, `F1_2` using `yearDays = 360.0`.
- **Extended Block C — Classical Vargas:** `D9(H7)` for `Marriage_D9`, `D7(H5)` for `ChildBirth_D7`, `D10(H10)` for `Career_D10` across all 4 sidereal and 4 Savana Vimshottari formulas.

### 4.3 Track 1 Inference & Cluster-Aware Check

- Primary test: Exact two-sided and one-sided binomial McNemar (`binomtest(b, b+c, 0.5)`), Clopper-Pearson exact 95% CI for paired `OR = b/c`, paired `Δpp` 95% CI, step-down Holm-Bonferroni `p_adj`, and post-hoc 80%-power MDE (`α = 0.05`, `0.01`, `0.05/42`, `0.05/117`) computed from observed `(b + c)`.
- Because symmetric pair-swapping couples 2 rows per swap (`1 swap = 2 rows`) and some individuals contribute multiple events, standard McNemar CI/MDE assumes independent pairs and is optimistic under clustering. We therefore also compute a **connected-component cluster-aware check** (`cluster_diff_inference` over Union-Find connected components of `(person_id, swap_pair_id)`): paired cluster-bootstrap 95% CI (`B = 2,000`) and component-level sign-flip permutation `p_cl`.

---

## 5. Track 2: Natal BTR Hit Criteria (`N1–N5`, `src/track2_eval.py`)

- **Shifted Control:** `t_fake = t_true + U[-30m, +30m]`, `|shift| >= 120s`, `seed = 200001`.
- **Sample Size:** `N = 3,632` valid AA charts (`469` with `minute % 5 != 0`). Gender-dependent rules (`N3_*`, `N5_Shadvarga`) evaluate binary `M`/`F` only (`N = 3,612`; `465` with `minute % 5 != 0`; `20` unknown-gender charts excluded).
- **Auspicious House Helper:** `is_auspicious_house(signA, signB)` is `True` iff `((signA - signB + 12) % 12) + 1 ∈ {1, 5, 7, 9}`.

| Rule ID | Formula / Definition | Sunrise Mode |
|---|---|---|
| `N1_Pranapada_DC` / `_UL` | `vighati = (t - activeSR).sec / 24.0`; `ppTheta = (vighati / 15.0) * 30°`; `signOffset = 0°` (Chara), `240°` (Sthira), `120°` (Dvisvabhava) from Sun's sign at sunrise; `ppLon = normDeg(sunSunriseLon + ppTheta + signOffset)`. Hit iff `is_auspicious_house(lagnaD1Sign, ppSign)`. | `DC` / `UL` |
| `N2_Kunda` | `kundaLon = normDeg(lagnaLon * 81.0)`. Hit iff `(kundaNak - moonNak + 27) mod 9 == 0` (trine `{1, 10, 19}`). | — |
| `N3_Shiva24_DC` / `_UL` | `120m` (`7200s`) cycle: 5 equal `24m` (`1440s`) Maha-Tattvas × 5 equal `4.8m` (`288s`) Sub-Tattvas. | `DC` / `UL` |
| `N3_Siddhanta90_DC` / `_UL` | `180m` (`10800s`) cycle: `90m` Aaroha (`Prithvi=6m, Apas=12m, Tejas=18m, Vayu=24m, Akasha=30m`) + `90m` Avaroha (reversed). Sub-tattvas divide Maha proportionally (`weight / 90m`). | `DC` / `UL` |
| `N4_Gulika_D1_DC` / `_D9_DC` | Start of Saturn's 1/8th part: `offset = (6 - w) % 7` (Day) or `(2 - w) % 7` (Night), `w = Sun=0..Sat=6`. `gulikaJD = bracketStart + offset * (dur / 8)`. Hit iff `is_auspicious_house(lagnaSign, gulikaSign)` in `D1` or `D9`. | `DC` |
| `N4_Mandi_D1_DC` / `_D9_DC` | End of Saturn's 1/8th part: `mandiJD = bracketStart + (offset + 1) * (dur / 8)`. Hit iff `is_auspicious_house(lagnaSign, mandiSign)` in `D1` or `D9`. | `DC` |
| `N5_Shadvarga` | Lagna signs in `{D1, D2, D3, D9, D12, D30}`. Odd signs (`1,3,5,7,9,11`) = `M`; even = `F`. Hit iff `oddCount >= 4` (`M`) or `oddCount <= 2` (`F`). Tie (`3/3`) = miss (`0`). | — |

### 5.1 Tattva Rules (`src/astro_core.py`)

- **Base Circle:** `[Prithvi, Apas, Tejas, Vayu, Akasha]` (cyclic forward rotation).
- **`VaraMahaOrder(weekday)`** (LMT-aligned at birth longitude):
  - Sun / Tue: `Tejas → Vayu → Akasha → Prithvi → Apas`
  - Mon / Fri: `Apas → Tejas → Vayu → Akasha → Prithvi`
  - Wed: `Prithvi → Apas → Tejas → Vayu → Akasha`
  - Thu: `Akasha → Prithvi → Apas → Tejas → Vayu`
  - Sat: `Vayu → Akasha → Prithvi → Apas → Tejas`
- **Polarity:** `Prithvi, Apas → F`; `Tejas, Vayu → M`; `Akasha → Neutral` (inherits Maha polarity when Sub).
- **`BORDER_PASS` (polarity-flipping):** Awarded only when distance to a sub-tattva boundary `<= 2.0s` **and** probing `0.5s` inside the adjacent sub-tattva flips effective polarity to match `expectedGender`. Same-polarity adjacent boundaries return `MISMATCH`.

---

## 6. Symmetric Birth-Cohort Pair-Swapping Placebo (Unconditioned on Survival at `t`, `src/placebo.py`)

1. **Partner-Matching Algorithm:** Within each event category, events passing category age bounds are sorted by `(birth_year, u)` where `u ~ U[0, 1)` from `np.random.default_rng(seed)`. Iterating greedily through the sorted list, each unused event `A` scans unused subsequent events `B` with `birth_year_B - birth_year_A <= 5` and `person_id_B != person_id_A`.
2. **Exact Calendar-Date Swap & Post-Mortem Window Caveat:** Candidate pair `(A, B)` is valid iff both `placebo_A = ev_B.date_utc` and `placebo_B = ev_A.date_utc` satisfy category age bounds, `<= T_cutoff`, and (for non-Death events) precede each individual's known death by `>= 30` days. One valid partner is chosen uniformly at random; unmatched events fail closed (`excluded_no_valid_placebo`). Unlike survival-analysis risk sets conditioned on survival at `t` (`T_i >= t`), no `placebo_death < real_death` restriction is imposed: by construction, `50.00%` (`849 / 1,698`) of `Death` placebo dates fall after the person's own recorded death, avoiding immortal-time/age asymmetry under paired exchange while assuming recurrent post-mortem *Maraka* windows do not mask an initial lethal window. In addition, `check_anti_contam=False` leaves `ANTI_CONTAM_DAYS = 180` disabled, so swapped dates within `±5`-year birth cohorts and narrow event-age bands can fall within the same `6–20 yr` Vimshottari Mahadasha (`F1` discordant `b + c` is smaller than `F2` AD).
3. **By-Construction vs. Non-Trivial Balance Properties:**
   - `ΔYear = 0.0000`, `ΔAge = 0.0000`, and `KS_year p = 1.0000` hold **by construction** (exact exchange of calendar dates between paired individuals).
   - `KS_age p` and `Era-only OOF AUC` are the non-trivial balance diagnostics.
4. **Connected-Component Grouping:** Every swapped pair shares a `swap_pair_id`. In Track 3 cross-validation (and the Track 1 cluster check), folds/clusters are grouped by Union-Find connected components of `(person_id, swap_pair_id)` with zero person or pair overlap.

---

## 7. Track 3: Feature Sets, ML Protocol & Evaluation Gates (`src/track3_ml.py`)

- **Task A Full (`229` features; `230` in Pooled with `event_type`):**
  - Vimshottari MD/AD/PAD: `planet_id`, houses from Lagna and Moon, `lord_h1..h12`, sign-level dignity, star-lord houses from Lagna and Moon, `ad_from_md`.
  - K.N. Rao Chara MD/AD: house from Lagna, houses and Jaimini Rashi Drishti vs `AK/AmK/DK/PK/GK`.
  - Event-date transits (`12:00 UTC`) of `{Sat, Jup, Rahu, Ketu, Mars}`: houses from Lagna and Moon, `cos/sin` angular harmonics vs 7 natal points (`Sun, Moon, Lagna, Ven, Mars, Jup, Sat`), BNN trines and flanks vs 6 natal points (`Jup, Sat, Ven, Mars, Moon, Lagna`).
  - Event Vargas `D9(H7)`, `D7(H5)`, `D10(H10)` for MD/AD.
  - Note: Task A feeds raw feature vectors for Real (`y = 1`) and Placebo (`y = 0`) rows (pairwise-difference or conditional-logit formulations were not tested), reports point `ΔAUC` without CIs across all slices (`WR p` unclustered across `2`-row swaps), and bounds *pre-engineered* single-column indicators (`>= +15 pp`, `Mode 3`) while having zero power on *un-engineered* raw-row cross-column interactions (`Mode 4 = 0.4845–0.4968`).
- **Task A Compact (`build_compact_task_a_cols`):** Manually pre-specified domain subsets (no data-driven selection). Common base (`10` cols): `v_md_planet_id`, `v_ad_planet_id`, `v_pad_planet_id`, `v_md_house_lagna`, `v_ad_house_lagna`, `v_md_dignity`, `v_ad_dignity`, `v_md_starlord_house_lagna`, `v_ad_starlord_house_lagna`, `v_ad_from_md`.
  - `Death` (`34` cols = `10` base + `v_{md,ad,pad}_lord_h{8,2,7}`, `c_{cmd,cad}_house_from_AK`, `c_{cmd,cad}_rashi_drishti_AK`, `tr_{sat,jup}_house_{lagna,moon}`, `tr_{rahu,mars}_house_lagna`, `tr_sat_bnn_trine_{lagna,moon,sat}`, `tr_jup_bnn_trine_{lagna,moon}`).
  - `Marriage` (`30` cols = `10` base + `v_{md,ad,pad}_lord_h7`, `c_{cmd,cad}_house_from_DK`, `c_{cmd,cad}_rashi_drishti_DK`, `vg_d9_{md,ad}_house`, `vg_d9_{md,ad}_lord_h7`, `tr_{jup,sat}_house_{lagna,moon}`, `tr_rahu_house_lagna`, `tr_{jup,sat}_bnn_trine_{ven,lagna}`).
  - `ChildBirth` (`28` cols = `10` base + `v_{md,ad,pad}_lord_h5`, `c_{cmd,cad}_house_from_PK`, `c_{cmd,cad}_rashi_drishti_PK`, `vg_d7_{md,ad}_house`, `vg_d7_{md,ad}_lord_h5`, `tr_{jup,sat}_house_{lagna,moon}`, `tr_jup_bnn_trine_{jup,lagna}`, `tr_sat_bnn_trine_lagna`).
  - `Career` (`28` cols = `10` base + `v_{md,ad,pad}_lord_h10`, `c_{cmd,cad}_house_from_AmK`, `c_{cmd,cad}_rashi_drishti_AmK`, `vg_d10_{md,ad}_house`, `vg_d10_{md,ad}_lord_h10`, `tr_{sat,jup}_house_{lagna,moon}`, `tr_sat_bnn_trine_{sat,lagna}`, `tr_jup_bnn_trine_lagna`).
  - `All Events Pooled` (`34` cols = `10` base + `c_{cmd,cad}_rashi_drishti_{AK,AmK,DK,PK,GK}`, `vg_d9_{md,ad}_lord_h7`, `vg_d7_{md,ad}_lord_h5`, `vg_d10_{md,ad}_lord_h10`, `tr_{sat,jup}_house_{lagna,moon}`, `tr_{sat,jup}_bnn_trine_{lagna,moon}`; note: `full_a` excluded `event_type` when `build_compact_task_a_cols` constructed Pooled Compact, so all frozen Pooled Compact tables use `34` features).
- **Task B Longevity (`131` 1:1 birth-year matched pairs, `<50y` vs `>=80y`, `|diff| <= 3.0y`):** `110` Full features (`D1/D9/D30` planet houses/dignities, longevity lord houses `[1, 8, 2, 7, 3, 10]`, benefic/malefic counts in `[1, 6, 8, 12, 2, 7]`, pairwise `cos/sin` of `[L1, L8, Saturn, Moon, Mars, Rahu]`, BNN trines). `Compact` (`40` cols = `nat_d1_{sat,jup,mars,rahu,moon,sun}_{house,dignity}`, `nat_{d9,d30}_{sat,mars,rahu,jup}_dignity`, `nat_d1_lord_h{1,8,2,7}_house`, `nat_d1_h{1,8,12}_malefic_cnt`, `nat_d1_h{1,8}_benefic_cnt`, `nat_ang_{cos,sin}_{l1_l8,l1_sat,l8_sat}`, `nat_bnn_trine_{sat_lagna,sat_moon,jup_lagna,mars_lagna,rahu_lagna}`).
- **Era Controls (`6` features):** `[age_years, event_year, birth_year, age_years_sq, month_sin, month_cos]`.
- **ML Models & Fixed Hyperparameters (No Tuning):** `3×5` repeated connected-component `GroupKFold` (`seeds = 200001..200003`), `OneHotEncoder(handle_unknown='ignore', dtype=np.float32)` and `StandardScaler` fit inside train folds only. Fixed hyperparameters: `RF(n_estimators=200, max_depth=8, min_samples_leaf=20)`, `HGB(max_depth=4, min_samples_leaf=30, l2_regularization=5.0)`, `LogReg(C=0.1, max_iter=1000)`. Exact ties are excluded from primary binomial win-rate (`WR_no_ties`) and reported alongside `WR_half`.
- **Task B Metrics:** `Null OOF` is the 3-repeat mean OOF AUC under a single random within-pair label flip per repeat (`seed + 200`). `BirthYear OOF` is the 3×5 pair-grouped OOF AUC using only `birth_year`. `p_approx` is the two-sided Hanley-McNeil normal-approximation p-value (uncalibrated for CV/pairing) and is supplemented by an approximate 200-permutation `1×5` paired null (`p_emp_one`, `p_emp_two`).
- **Thresholds:** Track 1/2 use Holm-adjusted `p_adj < 0.05` (and `>= 3/5` seeds in Track 1). Track 3 Task A uses `OOF AUC > 0.55` AND paired win-rate `p < 0.01`. For Task B, at `N_perms = 200` with `Holm M = 4`, the minimum achievable `p_adj` is `4 / 201 = 0.0199`, so `p_adj < 0.05` (with unadjusted `p_emp < 0.01`) is the operative Holm bar at `N_perms = 200`, whereas the `Open Challenge` requires `N_perm >= 10,000` to evaluate `p_adj < 0.01`.
- **Canary Positive Controls (4 modes on `Death`):** Binary synthetic columns `c = y ^ flip`, where `flip ~ Bernoulli(1 - p)`:
  1. Mode 1a: `Full+Univariate +15%` (`230` cols, `p = 0.65`, i.e., `+15` pp above `0.50` chance); Mode 1b: `Isolated XOR` (`x1 ~ Bernoulli(0.5)`, `x2 = x1 ^ y ^ flip15`, `2` cols).
  2. Mode 2: `Full+Univariate +5%` (`230` cols, `p = 0.55`, `+5` pp above `0.50`).
  3. Mode 3: Upstream raw-feature overwrite (`v_md_lord_h8 = y ^ flip15`, `229` cols) applied before matrix encoding.
  4. Mode 4: High-dimensional `Full+XOR +15%` (`231` cols, appending `x1, x2` to all `229` features).
- **Empirical Paired Nulls (`1×5` split vs. `3×5` observed — approximate, not exact matched-CV):**
  - *Task A:* `200` within-pair label permutations (`1×5` connected-component `GroupKFold`, vs. `3×5` for observed `OOF`) across 8 combinations: `{Death, All Events Pooled} × {Compact, Full} × {LogReg, HGB}` (`RF`, `Marriage`, `ChildBirth`, and `Career` were not included in the Task A paired null).
  - *Task B:* `200` within-pair label permutations (`1×5` pair-grouped `GroupKFold`, vs. `3×5` for observed `OOF`) on `Full` and `Compact` `RF` and `LogReg` (`N = 131` pairs; `HGB` was omitted from the Task B empirical null, yielding `Holm M = 4`, and two-sided `p_emp` centers at `0.50` via `|AUC - 0.50|`, where finite-sample `Null Mean = 0.4958` on `Full RF`). A single `1×5` split carries slightly higher fold-split variance than a 3-repeat average; `p_emp` and `[p05, p95]` are therefore approximate bounds.
