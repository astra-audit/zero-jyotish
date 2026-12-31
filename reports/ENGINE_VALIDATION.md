# Engine & Ephemeris Validation Report — `zero-jyotish`

This report summarizes independent astronomical ephemeris validation, Julian-day time reconciliation, solar-noon physical sanity checks, and ephemeris binary integrity verification for `src/astro_core.py` and `src/xml_parser.py`.

## Summary

| Check | Scope | Result | Threshold | Status |
|---|---|---|---|---|
| **NASA JPL Horizons API (DE441) Parity** | `5` anonymized clean `1970+` AA records + `J2000.0`, `5` bodies (`30` points) | Max `abs(Δ) = 0.1643"` (Moon); `0.000000"` vs direct `swe.calc_ut` | `< 5.0"` (planets/Sun), `< 15.0"` (Moon) | **PASS** |
| **`JD_UT` Time Reconciliation** | `3,688` raw valid `AA` records (`swe.julday` vs XML `sbtime/@jd_ut`) | `0` mismatches `>= 1 min`; max `abs(Δ) = 0.0007 min` (post-1970 max `0.0006 min`) | `< 1.0 min` | **PASS** |
| **`JD_UT` 6-Case Cross-Check** | `CASE-1..CASE-5` + `J2000.0` | Max `abs(Δ) = 0.000640 min` | `< 0.01 min` | **PASS** |
| **Solar-Noon Sanity Check** | `3,688` raw valid `AA` records (`LMST`) | Global mean `11.44h` (`51.0%` day / `49.0%` night) | No sign flip / systematic DST shift | **PASS** |
| **Ephemeris Binary Integrity** | `sepl_18.se1`, `semo_18.se1` (`1800–2399 CE`) | `SWISSEPH` magic header + pinned `SHA-256` verified; DE431 provenance confirmed | Reject HTML / corrupt / mismatched payloads | **PASS** |

---

## 1. NASA JPL Horizons API (DE441) Cross-Check

- **Swiss Ephemeris C Library:** `2.10.03` (`SWIEPH` mode; Python binding pinned as `pyswisseph==2.10.3.2`)
- **Core Module:** `src/astro_core.py` (True Chitra Paksha `swe.SIDM_TRUE_CITRA`, geocentric apparent sidereal longitude)
- **External Reference:** `https://ssd.jpl.nasa.gov/api/horizons.api` (`EPHEM_TYPE=OBSERVER`, `CENTER='500@399'`, `QUANTITIES='31'`, `OBJ_DATA=NO`, ephemeris source `DE441`)
- **Sample Selection:** `5` anonymized clean `Astro-Databank AA` records (`birth_year >= 1970`, `ccalendar='g'`, `ctimetype='s'`, local time strictly inside `(03:00, 21:00)`) plus public epoch `J2000.0` (`2000-01-01 12:00:00 UTC`, `JD 2451545.0`). Zero biographical or identifying fields are retained.

### 1.1 Anonymized Cases & `sbtime/@jd_ut` vs `swe.julday`

| Case | Source | `JD_UT` (`sbtime/@jd_ut`) | `swe.julday` (UT) | `abs(Δ)` (min) | Check (`< 0.01 min`) |
|---|---|---:|---:|---:|---|
| `CASE-1` | ADB AA (anonymized, `1970+`, `g`/`s`) | `2444401.636111` | `2444401.63611111` | `0.000160` | **PASS** |
| `CASE-2` | ADB AA (anonymized, `1970+`, `g`/`s`) | `2441370.270833` | `2441370.27083333` | `0.000480` | **PASS** |
| `CASE-3` | ADB AA (anonymized, `1970+`, `g`/`s`) | `2440919.975694` | `2440919.97569444` | `0.000640` | **PASS** |
| `CASE-4` | ADB AA (anonymized, `1970+`, `g`/`s`) | `2441985.031250` | `2441985.03125000` | `0.000000` | **PASS** |
| `CASE-5` | ADB AA (anonymized, `1970+`, `g`/`s`) | `2442372.309028` | `2442372.30902778` | `0.000320` | **PASS** |
| `J2000.0` | Public epoch (`2000-01-01 12:00:00 UTC`) | `2451545.000000` | `2451545.00000000` | `0.000000` | **PASS** |

### 1.2 Summary by Body (Tropical Longitude Deltas in Arcseconds)

| Body | Threshold (`<`) | `core + ayan_ex` Mean (`"`) | `core + ayan_ex` Max (`"`) | `core + ayan_mean` Mean (`"`) | `core + ayan_mean` Max (`"`) | Direct `swe.calc_ut` Mean (`"`) | Direct `swe.calc_ut` Max (`"`) | Status (`ayan_ex`) |
|---|---:|---:|---:|---:|---:|---:|---:|---|
| **Sun** | `5.0"` | `0.0469"` | `0.0551"` | `13.1407"` | `15.6628"` | `0.0469"` | `0.0551"` | **PASS** |
| **Moon** | `15.0"` | `0.1163"` | `0.1643"` | `13.0479"` | `15.6122"` | `0.1163"` | `0.1643"` | **PASS** |
| **Mars** | `5.0"` | `0.0471"` | `0.0522"` | `13.1445"` | `15.6680"` | `0.0471"` | `0.0522"` | **PASS** |
| **Jupiter** | `5.0"` | `0.0229"` | `0.0696"` | `13.1644"` | `15.6867"` | `0.0229"` | `0.0696"` | **PASS** |
| **Saturn** | `5.0"` | `0.0430"` | `0.0968"` | `13.1633"` | `15.6905"` | `0.0430"` | `0.0968"` | **PASS** |

### 1.3 Technical Note: Apparent vs. Mean Ayanamsha (Nutation)

`src/astro_core.py` computes exact **apparent** geocentric sidereal longitudes (`FLG_SWIEPH | FLG_SIDEREAL | FLG_SPEED`). When reconstructing tropical longitude for comparison against JPL Horizons `ObsEcLon`:

- `swe.get_ayanamsa_ex_ut(jd, swe.FLG_SWIEPH)[1]` returns the **apparent** ayanamsha (including nutation in longitude `Δψ`). Adding it to the sidereal output reproduces direct `swe.calc_ut(jd, body, swe.FLG_SWIEPH)` to `0.000000"` and matches JPL Horizons DE441 to `<= 0.1643"`.
- `swe.get_ayanamsa_ut(jd)` returns the **mean** ayanamsha (omitting `Δψ`, which oscillates up to `±17.2"`). Adding it to apparent sidereal longitude introduces an expected `-Δψ` offset (`13.0479"`–`13.1644"` mean across these 6 epochs).

### 1.4 Per-Case Detailed Comparison (30 Points)

| Case | `JD_UT` | Body | JPL `ObsEcLon` (°) | `core + ayan_ex` (°) | `Δ` `ayan_ex` (`"`) | `Δ` `ayan_mean` (`"`) | `Δψ` (`"`) | `abs(Δ)` `swe.calc_ut` (`"`) | `abs(core_ex - swe)` (`"`) |
|---|---:|---|---:|---:|---:|---:|---:|---:|---:|
| `CASE-1` | `2444401.636111` | Sun | `80.3487507` | `80.3487608` | `+0.0363"` | `+11.0602"` | `-11.0239"` | `0.0363"` | `0.000000"` |
| `CASE-1` | `2444401.636111` | Moon | `57.5448773` | `57.5448483` | `-0.1043"` | `+10.9195"` | `-11.0239"` | `0.1043"` | `0.000000"` |
| `CASE-1` | `2444401.636111` | Mars | `164.6700143` | `164.6700267` | `+0.0448"` | `+11.0686"` | `-11.0239"` | `0.0448"` | `0.000000"` |
| `CASE-1` | `2444401.636111` | Jupiter | `153.2239023` | `153.2239004` | `-0.0068"` | `+11.0171"` | `-11.0239"` | `0.0068"` | `0.000000"` |
| `CASE-1` | `2444401.636111` | Saturn | `170.5220785` | `170.5220868` | `+0.0300"` | `+11.0538"` | `-11.0239"` | `0.0300"` | `0.000000"` |
| `CASE-2` | `2441370.270833` | Sun | `333.2465651` | `333.2465804` | `+0.0551"` | `-15.2011"` | `+15.2562"` | `0.0551"` | `0.000000"` |
| `CASE-2` | `2441370.270833` | Moon | `76.7379766` | `76.7380222` | `+0.1643"` | `-15.0919"` | `+15.2562"` | `0.1643"` | `0.000000"` |
| `CASE-2` | `2441370.270833` | Mars | `38.0458857` | `38.0459002` | `+0.0522"` | `-15.2040"` | `+15.2562"` | `0.0522"` | `0.000000"` |
| `CASE-2` | `2441370.270833` | Jupiter | `272.8070944` | `272.8070947` | `+0.0010"` | `-15.2552"` | `+15.2562"` | `0.0010"` | `0.000000"` |
| `CASE-2` | `2441370.270833` | Saturn | `60.0465277` | `60.0465499` | `+0.0798"` | `-15.1764"` | `+15.2562"` | `0.0798"` | `0.000000"` |
| `CASE-3` | `2440919.975694` | Sun | `246.8324518` | `246.8324653` | `+0.0487"` | `-7.7402"` | `+7.7889"` | `0.0487"` | `0.000000"` |
| `CASE-3` | `2440919.975694` | Moon | `254.2092734` | `254.2092911` | `+0.0638"` | `-7.7251"` | `+7.7889"` | `0.0638"` | `0.000000"` |
| `CASE-3` | `2440919.975694` | Mars | `205.4172291` | `205.4172426` | `+0.0486"` | `-7.7402"` | `+7.7889"` | `0.0486"` | `0.000000"` |
| `CASE-3` | `2440919.975694` | Jupiter | `230.9016795` | `230.9016852` | `+0.0205"` | `-7.7684"` | `+7.7889"` | `0.0205"` | `0.000000"` |
| `CASE-3` | `2440919.975694` | Saturn | `47.7416236` | `47.7416297` | `+0.0221"` | `-7.7668"` | `+7.7889"` | `0.0221"` | `0.000000"` |
| `CASE-4` | `2441985.031250` | Sun | `215.9563957` | `215.9564103` | `+0.0525"` | `-15.6628"` | `+15.7153"` | `0.0525"` | `0.000000"` |
| `CASE-4` | `2441985.031250` | Moon | `254.5283554` | `254.5283840` | `+0.1031"` | `-15.6122"` | `+15.7153"` | `0.1031"` | `0.000000"` |
| `CASE-4` | `2441985.031250` | Mars | `30.1345862` | `30.1345993` | `+0.0473"` | `-15.6680"` | `+15.7153"` | `0.0473"` | `0.000000"` |
| `CASE-4` | `2441985.031250` | Jupiter | `303.8251080` | `303.8251160` | `+0.0286"` | `-15.6867"` | `+15.7153"` | `0.0286"` | `0.000000"` |
| `CASE-4` | `2441985.031250` | Saturn | `94.6122729` | `94.6122798` | `+0.0248"` | `-15.6905"` | `+15.7153"` | `0.0248"` | `0.000000"` |
| `CASE-5` | `2442372.309028` | Sun | `238.0967510` | `238.0967662` | `+0.0548"` | `-15.2143"` | `+15.2691"` | `0.0548"` | `0.000000"` |
| `CASE-5` | `2442372.309028` | Moon | `315.7736438` | `315.7736818` | `+0.1370"` | `-15.1321"` | `+15.2691"` | `0.1370"` | `0.000000"` |
| `CASE-5` | `2442372.309028` | Mars | `226.0113062` | `226.0113207` | `+0.0522"` | `-15.2169"` | `+15.2691"` | `0.0522"` | `0.000000"` |
| `CASE-5` | `2442372.309028` | Jupiter | `338.4933467` | `338.4933497` | `+0.0109"` | `-15.2582"` | `+15.2691"` | `0.0109"` | `0.000000"` |
| `CASE-5` | `2442372.309028` | Saturn | `108.5304940` | `108.5304954` | `+0.0049"` | `-15.2642"` | `+15.2691"` | `0.0049"` | `0.000000"` |
| `J2000.0` | `2451545.000000` | Sun | `280.3689092` | `280.3689187` | `+0.0342"` | `+13.9657"` | `-13.9315"` | `0.0342"` | `0.000000"` |
| `J2000.0` | `2451545.000000` | Moon | `223.3237860` | `223.3237512` | `-0.1252"` | `+13.8063"` | `-13.9315"` | `0.1252"` | `0.000000"` |
| `J2000.0` | `2451545.000000` | Mars | `327.9632921` | `327.9633026` | `+0.0377"` | `+13.9692"` | `-13.9315"` | `0.0377"` | `0.000000"` |
| `J2000.0` | `2451545.000000` | Jupiter | `25.2530685` | `25.2530878` | `+0.0696"` | `+14.0011"` | `-13.9315"` | `0.0696"` | `0.000000"` |
| `J2000.0` | `2451545.000000` | Saturn | `40.3956366` | `40.3956635` | `+0.0968"` | `+14.0283"` | `-13.9315"` | `0.0968"` | `0.000000"` |

---

## 2. `JD_UT` & Historical Time Reconciliation

Across all `3,688` raw valid `AA` records in `c_sample.xml` (out of `5,866` total XML entries / `3,692` `AA` entries; requires `time_unknown != "1"`, valid `HH:MM`, coordinates, and `jd_ut`, and includes `60` pre-1800 records excluded by the `birth_year >= 1800` study filter → `3,688 - 60 = 3,628`):

- **`swe.julday(yr, mo, dy, t_hr - off_h(stmerid), cal)` vs. XML `sbtime/@jd_ut` (verifies internal XML arithmetic consistency against Astrodienst's stored `stmerid`, not external historical timezone ground truth):**
  - All `3,688` raw valid `AA`: `0` mismatches `>= 1 min`; `max |Δ| = 0.0007 min` (`~0.04 s`, consistent with 6-decimal Julian-day rounding).
  - Post-1970 subset (`503` records): `0` mismatches `>= 1 min`; `max |Δ| = 0.0006 min`.
- **6-case check (`CASE-1..CASE-5` + `J2000.0`):** `max |Δ| = 0.000640 min`.

---

## 3. Solar-Noon Physical Sanity Check

Computed as Local Mean Solar Time `LMST = ((JD_UT + 0.5 + lon/360) % 1) * 24` across all `3,688` raw valid `AA` records:

| Band | `n` | Mean | Median | Std | Day (`06–18h`) | Night (`18–06h`) |
|---|---:|---:|---:|---:|---:|---:|
| **ALL** | 3,688 | `11.44h` | `11.00h` | `6.84h` | `1,880 (51.0%)` | `1,808 (49.0%)` |
| **Americas (`lon < -30`)** | 1,306 | `11.53h` | `11.03h` | `6.86h` | `673 (51.5%)` | `633 (48.5%)` |
| **Europe/Africa (`-30 <= lon < 45`)** | 2,363 | `11.42h` | `10.95h` | `6.82h` | `1,198 (50.7%)` | `1,165 (49.3%)` |
| **Asia/Oceania (`lon >= 45`)** | 19 | `8.44h` | `6.03h` | `6.61h` | `9 (47.4%)` | `10 (52.6%)` |
| **South Hemisphere (`lat < 0`)** | 238 | `11.54h` | `10.88h` | `6.66h` | `132 (55.5%)` | `106 (44.5%)` |

No longitude/timezone sign flip or systematic DST shift signature is present across Americas, Europe/Africa, or the Southern Hemisphere. (Asia/Oceania has only `n = 19` records.)

---

## 4. Ephemeris Provenance & Binary Integrity

- **Engine:** `pyswisseph 2.10.03` (Python binding `pyswisseph==2.10.3.2`).
- **Required `.se1` files (JPL DE431):** `sepl_18.se1` and `semo_18.se1` (`1800–2399 CE`) are the only required `.se1` files for the `1800+` audit. Each valid binary header carries the verbatim Astrodienst notice:
  > `Copyright Astrodienst AG, Switzerland, 2014. Ephemeris based on JPL Ephemeris DE431.`
- **Fetch guard (`scripts/fetch_ephe.py`):** Verifies both the `b"SWISSEPH"` magic header and pinned `SHA-256` digests on `.se1` files, failing closed on HTML error pages, corrupt binaries, or hash mismatches unless `--skip-hash` is explicitly passed.

---

## 5. Known Limitation — Historical Timezone Atlas

`c_sample.xml` does not include IANA timezone identifiers. Historical pre-1970 timezone, daylight saving time (`DST`), war time, and local mean time (`LMT`) offsets rely on Astrodienst's precomputed `sbtime/@jd_ut` values. No independent offline historical timezone atlas is bundled in this repository.
