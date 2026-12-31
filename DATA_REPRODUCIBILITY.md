# Data & Reproducibility Guide — zero-jyotish

The raw Astro-Databank export (`c_sample.xml`) and Swiss Ephemeris data files (`*.se1`) are omitted from this package for licensing and redistribution compliance. Once those two public inputs are fetched, the Python pipeline executes end-to-end standalone with no proprietary dependencies.

---

## Source & Export Format

- **Source:** Astrodienst Astro-Databank (`https://www.astro.com/astro-databank/Main_Page`)
- **Sample export URL:** `https://www.astro.com/adbexport/c_sample.xml`
- **XML schema docs:** `https://www.astro.com/astro-databank/Help:XML_export_format`
- **License terms:** `https://www.astro.com/astro-databank/License`
- **Snapshot & SHA-256 Caveat:** Because `c_sample.xml` is a live Astrodienst export that may be updated upstream over time, exact numerical reproduction requires the snapshot downloaded on `2026-02-08` (observed `max(event_date)` `T_cutoff = 2026-01-25`) matching the digest below:
  ```text
  692a1e96f1e83ad702b2883e2196fde3f6ef835954a3efe4e8f30bf4650e0a0d  c_sample.xml
  ```

---

## Step 1: Install Python Dependencies

```bash
python3 -m venv .venv
source .venv/bin/activate
pip install -r requirements.txt
```

Tested environment (`requirements.txt` exact pins): Python `3.9+` with `pyswisseph==2.10.3.2`, `numpy==1.26.4`, `scipy==1.13.1`, `pandas==2.3.3`, `scikit-learn==1.6.1`, `PyYAML==6.0.3`, `joblib==1.5.3`, and `pytest==8.4.2`.

---

## Step 2: Fetch Ephemeris Files & Verify Dataset

1. **Swiss Ephemeris (`.se1` files — `sepl_18.se1` and `semo_18.se1` for `1800–2399 CE`):**
   ```bash
   python scripts/fetch_ephe.py --out ephe/
   ```
   `scripts/fetch_ephe.py` verifies both the `SWISSEPH` binary header and pinned `SHA-256` digests (`sepl_18.se1` and `semo_18.se1` are the only `.se1` files required for the `1800+` audit; fails closed on mismatch unless `--skip-hash` is explicitly passed). By default, `src/astro_core.py` fails closed and raises `FileNotFoundError` if `.se1` files are missing. Built-in Moshier ephemeris (`FLG_MOSEPH`) is disabled unless `--allow-moshier` (`allow_moshier=True`) is explicitly passed. Standard `.se1` files can also be obtained directly from Astrodienst (`https://www.astro.com/swisseph/` or `https://github.com/aloistr/swisseph`).

2. **Astro-Databank XML (`c_sample.xml`):**
   Download in accordance with Astrodienst terms of use and verify the SHA-256 digest:
   ```bash
   mkdir -p data && curl -fsSL https://www.astro.com/adbexport/c_sample.xml -o data/c_sample.xml
   echo "692a1e96f1e83ad702b2883e2196fde3f6ef835954a3efe4e8f30bf4650e0a0d  data/c_sample.xml" | shasum -a 256 -c -
   ```
   *(On Linux, use `sha256sum -c -`.)*

---

## Step 3: Run Verification Tests & Full Pipeline

```bash
# 1. Automated test suite (22 tests: reference regression, XML parser, Placebo Era gate, stats & CV leakage)
python -m pytest tests/test_parity.py tests/test_xml_parser.py tests/test_placebo_gate.py tests/test_stats_and_ml.py -v

# 2. Core Track 1-3 execution into non-clobbering directory (~87 min on 4 CPU cores; Track 1 + Track 2 finish in < 30s)
python run_all.py --xml data/c_sample.xml --ephe ephe/ --output-dir reports_rerun/ --n-perms 200

# 3. Supplementary Phase 3 extension checks (~63s; write to non-clobbering directory)
python -m src.phase3_ext --xml data/c_sample.xml --ephe ephe/ --out reports_rerun/PHASE3_EXTENSION.md
```

Note on reference regression tests (`tests/test_parity.py`): these tests verify ephemeris, divisional, and Dasha calculations on real-style synthetic birth/event dates in `tests/fixtures_10_charts.yaml` (not on swapped placebo dates), and skip cleanly if `.se1` files are absent unless `ZERO_JYOTISH_ALLOW_MOSHIER=1` is set.

For a faster smoke check, pass `--n-perms 20` (default is `--n-perms 200`). Core execution writes into `reports_rerun/` (`--output-dir` / `--out`):
- `REPORT_TRACK1_EVENT_FORWARD.md` (`~13s`)
- `REPORT_TRACK2_NATAL_ABLATION.md` (`~10s`)
- `REPORT_TRACK3_ML_CEILING.md` (`~87 min` on 4 cores including `8 × 200` Task A empirical null permutations and `4-mode` Canary controls)

---

## Three-Level Reproducibility

1. **Code & Ephemeris Parity (`22` `pytest` tests, Immediate):** Run `pytest` against the bundled synthetic fixtures (`tests/fixtures_10_charts.yaml`, `10` fictional charts / `30` synthetic events), XML parser edge cases, stats helpers, and local `.se1` files (`sepl_18.se1`, `semo_18.se1`) to verify deterministic `SWIEPH` calculation parity.
2. **Snapshot Pipeline & Frozen Report Provenance (Requires `2026-02-08` `c_sample.xml`):** Frozen `reports/REPORT_TRACK{1,2,3}*.md` reflect the original `3,632`-chart (`2,006` event-mapped, `2,306` paired events, `Death = 1,698`) snapshot prior to the `time_unknown == "1"` parser filter, plus standalone statistical addenda (`Track 1 §6.1` cluster inference, `Track 2 §3.1` tie diagnostic and `LOW INFORMATION` tags, and `Track 3 §0` Era Gate & `§4.1` 4-model Task B empirical null). Running `run_all.py` on the updated parser evaluates `3,628` natal / `2,003` event-mapped charts (`2,298` paired events, `Death = 1,696`, excluding `4` `time_unknown` records) and reproduces the core Track 1–3 pipeline into `reports_rerun/`, while `python -m src.phase3_ext` reproduces all numerical tables in `reports/PHASE3_EXTENSION.md` (`M = 89`) identically (only the wall-clock `Runtime` line varies).
3. **Independent Replication (Live Export):** Downloading the current live `c_sample.xml` from Astrodienst allows independent replication; exact counts may shift due to upstream additions or edits.

## Package Contents

- `LICENSE` — GNU Affero General Public License v3.0 (`GNU AGPL-3.0-or-later`).
- `NOTICE` — Copyright notice, third-party attributions (`pyswisseph`, `.se1` / JPL DE431), non-redistribution, synthetic fixtures, and non-affiliation notice.
- `README.md` — Experimental summary, funnel, tables, diagnostics, scope, Open Challenge, and Response Policy.
- `METHODS_DEFINITIONS.md` — Formal definitions of astronomical conventions, Track 1/2/3 rules, placebo pairing, and statistical procedures.
- `DATA_REPRODUCIBILITY.md` — Dataset provenance, SHA-256 verification, and 3-step reproduction guide (this file).
- `requirements.txt` — Pinned Python dependencies (`8` packages).
- `run_all.py` — Unified CLI runner for the core Track 1–3 pipeline (`--output-dir` defaults to `reports_rerun/`).
- `scripts/fetch_ephe.py` — Helper to download required Swiss Ephemeris `.se1` files (`sepl_18.se1`, `semo_18.se1`) with magic-header and SHA-256 verification.
- `src/` — Standalone Python modules (`xml_parser.py`, `astro_core.py`, `placebo.py`, `track1_eval.py`, `track2_eval.py`, `track3_ml.py`, `phase3_ext.py`).
- `tests/` — Automated `22`-test suite: reference regression (`fixtures_10_charts.yaml`, `test_parity.py`), XML parser (`test_xml_parser.py`), Placebo Era Gate (`test_placebo_gate.py`), and statistics/CV leakage tests (`test_stats_and_ml.py`).
- `reports/` — Frozen Track 1–3 reports (`REPORT_TRACK1_EVENT_FORWARD.md`, `REPORT_TRACK2_NATAL_ABLATION.md`, `REPORT_TRACK3_ML_CEILING.md`), ephemeris validation (`ENGINE_VALIDATION.md`), and exploratory Phase 3 extension (`PHASE3_EXTENSION.md`).

## Redistribution Notice

No full Astro-Databank XML export (`c_sample.xml`), Swiss Ephemeris `.se1` data files, virtual environments, cache directories, or compiled binaries are included in this release. Neither `c_sample.xml` nor `.se1` files are offered for private transfer. For regression testing, `tests/fixtures_10_charts.yaml` contains `10` purely synthetic (fictional) birth records (`30` synthetic dated events, zero Astro-Databank entries) with reference values computed via Swiss Ephemeris (`SWIEPH`) under the documented coordinate canon. See `NOTICE` for full attribution and non-affiliation terms.
