# Phase 3 Exploratory Extension Report — zero-jyotish

> **EXPLORATORY EXTENSION NOTICE:** Executed on the same `2026-02-08` `c_sample.xml` snapshot *after* inspecting `Track 1–3`. This is a separate multiplicity family (`M = 89`) and does not replace or alter the frozen `Track 1–3` reports.

- **Dataset SHA-256:** `692a1e96f1e83ad702b2883e2196fde3f6ef835954a3efe4e8f30bf4650e0a0d`
- **Ephemeris Mode:** `SWIEPH`
- **AA Natal Cohort (post `time_unknown` filter):** `valid_aa=3628` (`dropped_time_unknown=4`)
- **Event-Timing Cohort:** `charts=2003`, `paired_records=2298`, `seed=300001`
- **SAV Integrity Gate:** `SAV == 337` asserted on all `2003` Track 1 charts before scoring.
- **Multiplicity Family:** `M = 89` (single Holm-Bonferroni correction across all 7 checks)
- **Holm-Bonferroni Passes (`p_adj < 0.05`):** `0 / 89`
- **Runtime:** `62.94s`

## Frozen Conventions (Specified Prior to Execution)

- **Check 1 (`Lahiri + Mean Node`):** `swe.SIDM_LAHIRI` + `swe.MEAN_NODE`, Track 1 core (`42` tests, seed `300001`) and Track 2 (`12` tests, seed `200001`, `valid_aa=3628`).
- **Check 2 (Non-Lagna `BNN` + Slow Transits):** `Lahiri + Mean Node`, single-karaka map (`Death->Saturn`, `Marriage->Venus`, `Divorce->Mars`, `ChildBirth->Jupiter`, `Career->Saturn`, `HealthCrisis->Mars`), whole-sign chains `1-5-9`, `2-12`, `7` from karaka sign, pooled across Track 1 paired events.
- **Check 3 (`Paksha` Phase Gate):** `True Chitra + True Node`, `Shuklapaksha` if `(Moon - Sun) mod 360 < 180`, else `Krishnapaksha`; Vimshottari `F1, F2, F1_2` stratified on `Death` and `Pooled`.
- **Check 4 (`Ashtakavarga`):** `True Chitra + True Node`, canonical BPHS Ch. 71–73 tables (individual BAV sums `48, 49, 39, 54, 56, 52, 39`; `SAV == 337` asserted per chart). Tests 6 transit rules: (1) `AV_Sat_BAV_Low_Death` (`Death`, transit Saturn BAV bindus `<= 3`), (2) `AV_Jup_BAV_High_Pos` (`Marriage`/`ChildBirth`/`Career`, transit Jupiter BAV bindus `>= 5`), (3) `AV_Zero_Rekha_Sat_Pooled` (all paired events, transit Saturn BAV bindus `== 0`), (4) `AV_Zero_Rekha_Any3_Pooled` (all paired events, transit Saturn, Jupiter, or Mars BAV bindus `== 0` in its own BAV), (5) `AV_Sat_Shodhya_Pinda_Death` (`Death`), and (6) `AV_Sat_Shodhya_Pinda_Pooled` (all paired events). `Saturn Shodhya Pinda` uses Trikona + Ekadhipatya Shodhana with canonical Rashi/Graha Gunakaras; trigger is transit Saturn in `{1, 5, 9}` from `((Shodhya_Pinda - 1) % 12) + 1` (1-indexed: remainder `1 -> Aries`, `...`, `0 -> Pisces`).
- **Check 5 (`Jaimini Three-Pairs Longevity`):** `True Chitra + True Node`, adult `Death` (`age >= 12`; `n = 1,780` covers all adult deaths in `charts = 2,003`, including `age > 95` records excluded from the `1,696` `[1, 95]` paired swaps). Pairs: `(Lagna Lord, 8th Lord)`, `(Moon, Saturn)`, `(Lagna, Hora Lagna)`. Pair score: `C+C` or `F+D` -> `+1` (`Purna`), `F+F` or `C+D` -> `-1` (`Alpa`), `D+D` or `C+F` -> `0` (`Madhya`). Era-centered by subtracting 20-year birth-cohort mean death age. Reports full subset and `±15 min` sign-stable `Lagna/Hora Lagna` subset.
- **Check 6 (4-Planet Sum + Saturn Cycle):** `True Chitra + True Node`, `sum_sign = lon_to_sign((Sun + Moon + Jupiter + Saturn) mod 360)`. Tests transit Saturn exact sign occupancy and `{1, 5, 9}` trine hits.
- **Check 7 (Global Shift Test):** `True Chitra + True Node`, fixed offsets `Δt ∈ {-15, -10, -5, 0, +5, +10, +15} min` on `valid_aa=3628`. Composite = mean of `(N1_Pranapada_DC, N3_Shiva24_DC, N4_Gulika_D1_DC, N4_Gulika_D9_DC, N5_Shadvarga)`. Tests (1) paired comparison of negative `[-15,-10,-5]` vs positive `[+5,+10,+15]` composite offsets, (2) `0m` vs mean shifted composite, and (3) `Shift_0_vs_Neg15_Pranapada` (`0m` vs `-15m` `N1_Pranapada_DC`).

## Summary Table — All Phase 3 Tests (`M = 89`)

| Check | Test | N | Metric | p_raw | p_adj (Holm) | Status |
|---|---|---:|---|---:|---:|---|
| `1_LahiriMean_T1` | `LM_Death_F1` | 1696 | +0.94 pp (19.52% vs 18.57%, b/c=212/196) | 0.4578 | 1 | NOT DETECTED |
| `1_LahiriMean_T1` | `LM_Death_F2` | 1696 | -0.29 pp (18.46% vs 18.75%, b/c=237/242) | 0.855 | 1 | NOT DETECTED |
| `1_LahiriMean_T1` | `LM_Death_F3` | 1696 | -0.24 pp (20.05% vs 20.28%, b/c=252/256) | 0.8941 | 1 | NOT DETECTED |
| `1_LahiriMean_T1` | `LM_Death_F1_2` | 1696 | +0.41 pp (4.66% vs 4.25%, b/c=72/65) | 0.6084 | 1 | NOT DETECTED |
| `1_LahiriMean_T1` | `LM_Death_F4` | 1696 | +0.12 pp (33.49% vs 33.37%, b/c=351/349) | 0.9699 | 1 | NOT DETECTED |
| `1_LahiriMean_T1` | `LM_Death_F5` | 1696 | +0.12 pp (33.90% vs 33.79%, b/c=368/366) | 0.9706 | 1 | NOT DETECTED |
| `1_LahiriMean_T1` | `LM_Death_F6` | 1696 | +0.83 pp (21.52% vs 20.70%, b/c=284/270) | 0.5808 | 1 | NOT DETECTED |
| `1_LahiriMean_T1` | `LM_Marriage_F1` | 228 | -2.19 pp (17.54% vs 19.74%, b/c=18/23) | 0.5327 | 1 | NOT DETECTED |
| `1_LahiriMean_T1` | `LM_Marriage_F2` | 228 | +4.82 pp (21.49% vs 16.67%, b/c=35/24) | 0.1925 | 1 | NOT DETECTED |
| `1_LahiriMean_T1` | `LM_Marriage_F3` | 228 | +4.39 pp (22.37% vs 17.98%, b/c=43/33) | 0.3019 | 1 | NOT DETECTED |
| `1_LahiriMean_T1` | `LM_Marriage_F1_2` | 228 | +0.88 pp (4.82% vs 3.95%, b/c=10/8) | 0.8145 | 1 | NOT DETECTED |
| `1_LahiriMean_T1` | `LM_Marriage_F4` | 228 | -2.19 pp (35.53% vs 37.72%, b/c=41/46) | 0.6683 | 1 | NOT DETECTED |
| `1_LahiriMean_T1` | `LM_Marriage_F5` | 228 | +1.32 pp (37.28% vs 35.96%, b/c=59/56) | 0.8522 | 1 | NOT DETECTED |
| `1_LahiriMean_T1` | `LM_Marriage_F6` | 228 | -4.82 pp (20.61% vs 25.44%, b/c=34/45) | 0.2604 | 1 | NOT DETECTED |
| `1_LahiriMean_T1` | `LM_Divorce_F1` | 28 | +7.14 pp (25.00% vs 17.86%, b/c=4/2) | 0.6875 | 1 | NOT DETECTED |
| `1_LahiriMean_T1` | `LM_Divorce_F2` | 28 | -3.57 pp (21.43% vs 25.00%, b/c=4/5) | 1 | 1 | NOT DETECTED |
| `1_LahiriMean_T1` | `LM_Divorce_F3` | 28 | -3.57 pp (7.14% vs 10.71%, b/c=2/3) | 1 | 1 | NOT DETECTED |
| `1_LahiriMean_T1` | `LM_Divorce_F1_2` | 28 | +3.57 pp (14.29% vs 10.71%, b/c=3/2) | 1 | 1 | NOT DETECTED |
| `1_LahiriMean_T1` | `LM_Divorce_F4` | 28 | +0.00 pp (25.00% vs 25.00%, b/c=7/7) | 1 | 1 | NOT DETECTED |
| `1_LahiriMean_T1` | `LM_Divorce_F5` | 28 | -25.00 pp (17.86% vs 42.86%, b/c=4/11) | 0.1185 | 1 | NOT DETECTED |
| `1_LahiriMean_T1` | `LM_Divorce_F6` | 28 | +7.14 pp (28.57% vs 21.43%, b/c=6/4) | 0.7539 | 1 | NOT DETECTED |
| `1_LahiriMean_T1` | `LM_ChildBirth_F1` | 152 | -0.66 pp (12.50% vs 13.16%, b/c=10/11) | 1 | 1 | NOT DETECTED |
| `1_LahiriMean_T1` | `LM_ChildBirth_F2` | 152 | -1.97 pp (19.74% vs 21.71%, b/c=18/21) | 0.7493 | 1 | NOT DETECTED |
| `1_LahiriMean_T1` | `LM_ChildBirth_F3` | 152 | -11.84 pp (14.47% vs 26.32%, b/c=13/31) | 0.00956 | 0.8508 | NOT DETECTED |
| `1_LahiriMean_T1` | `LM_ChildBirth_F1_2` | 152 | -2.63 pp (1.97% vs 4.61%, b/c=2/6) | 0.2891 | 1 | NOT DETECTED |
| `1_LahiriMean_T1` | `LM_ChildBirth_F4` | 152 | -1.32 pp (32.24% vs 33.55%, b/c=28/30) | 0.8957 | 1 | NOT DETECTED |
| `1_LahiriMean_T1` | `LM_ChildBirth_F5` | 152 | +4.61 pp (34.87% vs 30.26%, b/c=37/30) | 0.4638 | 1 | NOT DETECTED |
| `1_LahiriMean_T1` | `LM_ChildBirth_F6` | 152 | +1.97 pp (22.37% vs 20.39%, b/c=23/20) | 0.7608 | 1 | NOT DETECTED |
| `1_LahiriMean_T1` | `LM_Career_F1` | 156 | +3.21 pp (17.31% vs 14.10%, b/c=17/12) | 0.4583 | 1 | NOT DETECTED |
| `1_LahiriMean_T1` | `LM_Career_F2` | 156 | +6.41 pp (19.87% vs 13.46%, b/c=24/14) | 0.1433 | 1 | NOT DETECTED |
| `1_LahiriMean_T1` | `LM_Career_F3` | 156 | -1.92 pp (16.03% vs 17.95%, b/c=22/25) | 0.7709 | 1 | NOT DETECTED |
| `1_LahiriMean_T1` | `LM_Career_F1_2` | 156 | +1.28 pp (3.85% vs 2.56%, b/c=4/2) | 0.6875 | 1 | NOT DETECTED |
| `1_LahiriMean_T1` | `LM_Career_F4` | 156 | +4.49 pp (37.18% vs 32.69%, b/c=34/27) | 0.4426 | 1 | NOT DETECTED |
| `1_LahiriMean_T1` | `LM_Career_F5` | 156 | +1.28 pp (30.13% vs 28.85%, b/c=31/29) | 0.8974 | 1 | NOT DETECTED |
| `1_LahiriMean_T1` | `LM_Career_F6` | 156 | -2.56 pp (17.31% vs 19.87%, b/c=21/25) | 0.6587 | 1 | NOT DETECTED |
| `1_LahiriMean_T1` | `LM_HealthCrisis_F1` | 38 | -5.26 pp (18.42% vs 23.68%, b/c=3/5) | 0.7266 | 1 | NOT DETECTED |
| `1_LahiriMean_T1` | `LM_HealthCrisis_F2` | 38 | +2.63 pp (13.16% vs 10.53%, b/c=4/3) | 1 | 1 | NOT DETECTED |
| `1_LahiriMean_T1` | `LM_HealthCrisis_F3` | 38 | +10.53 pp (26.32% vs 15.79%, b/c=8/4) | 0.3877 | 1 | NOT DETECTED |
| `1_LahiriMean_T1` | `LM_HealthCrisis_F1_2` | 38 | +0.00 pp (2.63% vs 2.63%, b/c=1/1) | 1 | 1 | NOT DETECTED |
| `1_LahiriMean_T1` | `LM_HealthCrisis_F4` | 38 | -13.16 pp (36.84% vs 50.00%, b/c=8/13) | 0.3833 | 1 | NOT DETECTED |
| `1_LahiriMean_T1` | `LM_HealthCrisis_F5` | 38 | +26.32 pp (39.47% vs 13.16%, b/c=14/4) | 0.03088 | 1 | NOT DETECTED |
| `1_LahiriMean_T1` | `LM_HealthCrisis_F6` | 38 | -5.26 pp (23.68% vs 28.95%, b/c=7/9) | 0.8036 | 1 | NOT DETECTED |
| `1_LahiriMean_T2` | `LM_N1_Pranapada_DC` | 3628 | -1.68 pp (32.52% vs 34.21%, b/c=812/873) | 0.1438 | 1 | NOT DETECTED |
| `1_LahiriMean_T2` | `LM_N1_Pranapada_UL` | 3628 | -1.24 pp (33.60% vs 34.84%, b/c=814/859) | 0.282 | 1 | NOT DETECTED |
| `1_LahiriMean_T2` | `LM_N2_Kunda` | 3628 | +0.85 pp (11.33% vs 10.47%, b/c=365/334) | 0.2565 | 1 | NOT DETECTED |
| `1_LahiriMean_T2` | `LM_N3_Shiva24_DC` | 3608 | -0.11 pp (52.36% vs 52.47%, b/c=940/944) | 0.9449 | 1 | NOT DETECTED |
| `1_LahiriMean_T2` | `LM_N3_Shiva24_UL` | 3608 | -0.61 pp (51.64% vs 52.25%, b/c=939/961) | 0.63 | 1 | NOT DETECTED |
| `1_LahiriMean_T2` | `LM_N3_Siddhanta90_DC` | 3608 | +0.50 pp (66.10% vs 65.60%, b/c=769/751) | 0.6628 | 1 | NOT DETECTED |
| `1_LahiriMean_T2` | `LM_N3_Siddhanta90_UL` | 3608 | -0.25 pp (65.44% vs 65.69%, b/c=756/765) | 0.8375 | 1 | NOT DETECTED |
| `1_LahiriMean_T2` | `LM_N4_Gulika_D1_DC` | 3628 | -0.66 pp (27.40% vs 28.06%, b/c=144/168) | 0.1928 | 1 | NOT DETECTED |
| `1_LahiriMean_T2` | `LM_N4_Gulika_D9_DC` | 3628 | -0.55 pp (32.41% vs 32.97%, b/c=780/800) | 0.6327 | 1 | NOT DETECTED |
| `1_LahiriMean_T2` | `LM_N4_Mandi_D1_DC` | 3628 | +0.52 pp (27.73% vs 27.21%, b/c=163/144) | 0.3043 | 1 | NOT DETECTED |
| `1_LahiriMean_T2` | `LM_N4_Mandi_D9_DC` | 3628 | -0.33 pp (33.30% vs 33.63%, b/c=825/837) | 0.7873 | 1 | NOT DETECTED |
| `1_LahiriMean_T2` | `LM_N5_Shadvarga` | 3608 | +0.19 pp (42.43% vs 42.24%, b/c=418/411) | 0.8349 | 1 | NOT DETECTED |
| `2_BNN_LahiriMean` | `BNN_159_Jup` | 2298 | -0.61 pp (24.24% vs 24.85%, b/c=428/442) | 0.6594 | 1 | NOT DETECTED |
| `2_BNN_LahiriMean` | `BNN_159_Sat` | 2298 | +0.17 pp (24.54% vs 24.37%, b/c=425/421) | 0.9179 | 1 | NOT DETECTED |
| `2_BNN_LahiriMean` | `BNN_159_Rahu` | 2298 | +1.35 pp (26.24% vs 24.89%, b/c=463/432) | 0.316 | 1 | NOT DETECTED |
| `2_BNN_LahiriMean` | `BNN_159_Ketu` | 2298 | +0.39 pp (25.54% vs 25.15%, b/c=447/438) | 0.788 | 1 | NOT DETECTED |
| `2_BNN_LahiriMean` | `BNN_212_Jup` | 2298 | -0.04 pp (16.71% vs 16.75%, b/c=314/315) | 1 | 1 | NOT DETECTED |
| `2_BNN_LahiriMean` | `BNN_212_Sat` | 2298 | +0.70 pp (20.06% vs 19.36%, b/c=367/351) | 0.5756 | 1 | NOT DETECTED |
| `2_BNN_LahiriMean` | `BNN_7_Jup` | 2298 | -1.04 pp (7.92% vs 8.96%, b/c=167/191) | 0.2241 | 1 | NOT DETECTED |
| `2_BNN_LahiriMean` | `BNN_7_Sat` | 2298 | +0.65 pp (7.79% vs 7.14%, b/c=161/146) | 0.4243 | 1 | NOT DETECTED |
| `2_BNN_LahiriMean` | `BNN_Any_DoubleJupSat` | 2298 | -0.09 pp (25.76% vs 25.85%, b/c=428/430) | 0.9728 | 1 | NOT DETECTED |
| `3_Paksha_Vimshottari` | `Pooled_Shukla_F1` | 1164 | +1.89 pp (19.24% vs 17.35%, b/c=150/128) | 0.2078 | 1 | NOT DETECTED |
| `3_Paksha_Vimshottari` | `Pooled_Shukla_F2` | 1164 | -0.60 pp (18.64% vs 19.24%, b/c=157/164) | 0.7378 | 1 | NOT DETECTED |
| `3_Paksha_Vimshottari` | `Pooled_Shukla_F1_2` | 1164 | -0.17 pp (4.12% vs 4.30%, b/c=43/45) | 0.9152 | 1 | NOT DETECTED |
| `3_Paksha_Vimshottari` | `Pooled_Krishna_F1` | 1134 | -1.15 pp (17.81% vs 18.96%, b/c=110/123) | 0.4318 | 1 | NOT DETECTED |
| `3_Paksha_Vimshottari` | `Pooled_Krishna_F2` | 1134 | +1.50 pp (19.14% vs 17.64%, b/c=162/145) | 0.3612 | 1 | NOT DETECTED |
| `3_Paksha_Vimshottari` | `Pooled_Krishna_F1_2` | 1134 | +0.88 pp (4.94% vs 4.06%, b/c=48/38) | 0.3318 | 1 | NOT DETECTED |
| `3_Paksha_Vimshottari` | `Death_Shukla_F1` | 860 | +2.79 pp (19.88% vs 17.09%, b/c=124/100) | 0.1242 | 1 | NOT DETECTED |
| `3_Paksha_Vimshottari` | `Death_Shukla_F2` | 860 | -1.05 pp (18.95% vs 20.00%, b/c=118/127) | 0.6094 | 1 | NOT DETECTED |
| `3_Paksha_Vimshottari` | `Death_Shukla_F1_2` | 860 | +0.70 pp (4.77% vs 4.07%, b/c=38/32) | 0.5504 | 1 | NOT DETECTED |
| `3_Paksha_Vimshottari` | `Death_Krishna_F1` | 836 | -1.67 pp (18.66% vs 20.33%, b/c=84/98) | 0.3353 | 1 | NOT DETECTED |
| `3_Paksha_Vimshottari` | `Death_Krishna_F2` | 836 | +0.48 pp (17.94% vs 17.46%, b/c=117/113) | 0.8432 | 1 | NOT DETECTED |
| `3_Paksha_Vimshottari` | `Death_Krishna_F1_2` | 836 | +0.12 pp (4.55% vs 4.43%, b/c=33/32) | 1 | 1 | NOT DETECTED |
| `4_Ashtakavarga` | `AV_Sat_BAV_Low_Death` | 1696 | -0.47 pp (58.20% vs 58.67%, b/c=399/407) | 0.8053 | 1 | NOT DETECTED |
| `4_Ashtakavarga` | `AV_Jup_BAV_High_Pos` | 536 | +3.73 pp (57.28% vs 53.54%, b/c=127/107) | 0.2141 | 1 | NOT DETECTED |
| `4_Ashtakavarga` | `AV_Zero_Rekha_Sat_Pooled` | 2298 | -0.78 pp (0.96% vs 1.74%, b/c=18/36) | 0.01983 | 1 | NOT DETECTED |
| `4_Ashtakavarga` | `AV_Zero_Rekha_Any3_Pooled` | 2298 | -0.52 pp (2.61% vs 3.13%, b/c=51/63) | 0.3029 | 1 | NOT DETECTED |
| `4_Ashtakavarga` | `AV_Sat_Shodhya_Pinda_Death` | 1696 | -0.18 pp (24.17% vs 24.35%, b/c=311/314) | 0.9362 | 1 | NOT DETECTED |
| `4_Ashtakavarga` | `AV_Sat_Shodhya_Pinda_Pooled` | 2298 | -1.13 pp (23.85% vs 24.98%, b/c=410/436) | 0.3901 | 1 | NOT DETECTED |
| `5_Jaimini_3Pairs` | `Jaimini_3Pair_Full` | 1780 | era-resid Spearman rho=+0.0021 | 0.9304 | 1 | NOT DETECTED |
| `5_Jaimini_3Pairs` | `Jaimini_3Pair_Stable15m` | 675 | era-resid Spearman rho=+0.0034 | 0.9288 | 1 | NOT DETECTED |
| `6_Sum4_SaturnCycle` | `Sum4_Sat_Exact_Death` | 1696 | +1.83 pp (9.20% vs 7.37%, b/c=139/108) | 0.05606 | 1 | NOT DETECTED |
| `6_Sum4_SaturnCycle` | `Sum4_Sat_Exact_Pooled` | 2298 | +1.31 pp (9.36% vs 8.05%, b/c=188/158) | 0.1189 | 1 | NOT DETECTED |
| `6_Sum4_SaturnCycle` | `Sum4_Sat_Trine_Pooled` | 2298 | +2.18 pp (25.33% vs 23.15%, b/c=450/400) | 0.09277 | 1 | NOT DETECTED |
| `7_GlobalShift` | `Shift_Neg_vs_Pos_Composite` | 3628 | +0.357 pp (neg=37.98% vs pos=37.63%) | 0.2072 | 1 | NOT DETECTED |
| `7_GlobalShift` | `Shift_0_vs_MeanShift_Composite` | 3628 | -0.417 pp (0m=37.39% vs rest=37.80%) | 0.2281 | 1 | NOT DETECTED |
| `7_GlobalShift` | `Shift_0_vs_Neg15_Pranapada` | 3628 | -1.96 pp (32.44% vs 34.40%, b/c=882/953) | 0.1022 | 1 | NOT DETECTED |

## Appendix A: Check 7 Hit-Rate Profile Across `Δt ∈ [-15, +15] min`

| Rule | -15m | -10m | -5m | +0m | +5m | +10m | +15m |
|---|---:|---:|---:|---:|---:|---:|---:|
| `N1_Pranapada_DC` | 34.40% | 32.83% | 33.43% | 32.44% | 33.30% | 33.57% | 32.17% |
| `N1_Pranapada_UL` | 34.10% | 32.86% | 34.98% | 33.77% | 34.23% | 33.54% | 32.33% |
| `N2_Kunda` | 10.97% | 10.78% | 11.99% | 11.60% | 10.86% | 10.42% | 10.28% |
| `N3_Shiva24_DC` | 52.05% | 52.08% | 52.44% | 52.36% | 52.13% | 53.80% | 52.47% |
| `N3_Shiva24_UL` | 52.99% | 53.02% | 51.86% | 51.64% | 53.05% | 53.55% | 52.19% |
| `N3_Siddhanta90_DC` | 67.18% | 66.71% | 66.57% | 66.10% | 66.52% | 66.93% | 67.16% |
| `N3_Siddhanta90_UL` | 66.44% | 66.77% | 66.24% | 65.44% | 66.21% | 67.66% | 67.24% |
| `N4_Gulika_D1_DC` | 27.95% | 28.11% | 27.89% | 27.37% | 26.96% | 26.68% | 26.49% |
| `N4_Gulika_D9_DC` | 33.41% | 34.48% | 34.21% | 32.50% | 31.97% | 32.80% | 33.99% |
| `N4_Mandi_D1_DC` | 26.90% | 27.12% | 27.37% | 27.73% | 27.56% | 27.73% | 27.87% |
| `N4_Mandi_D9_DC` | 33.10% | 33.54% | 34.18% | 33.38% | 31.84% | 33.21% | 32.28% |
| `N5_Shadvarga` | 42.16% | 41.91% | 43.04% | 42.41% | 43.49% | 42.52% | 42.66% |
| **`Composite_5`** | **37.95%** | **37.84%** | **38.15%** | **37.39%** | **37.53%** | **37.84%** | **37.50%** |

## Appendix B: Check 5 Jaimini Band Mean Ages (Descriptive)

- `Jaimini_3Pair_Full` (`n=1780`): mean_age Alpa=72.1 (n=676), Madhya=71.6 (n=410), Purna=72.0 (n=694)
- `Jaimini_3Pair_Stable15m` (`n=675`): mean_age Alpa=72.5 (n=250), Madhya=71.8 (n=163), Purna=71.8 (n=262)

## Appendix C: Check 2 BNN Double-Chain Lift by Event Type (Descriptive)

| Event Type | N | Lift (pp) | Real% | Placebo% | b / c |
|---|---:|---:|---:|---:|---:|
| `Death` | 1696 | -0.59 | 25.83% | 26.42% | 315 / 325 |
| `Marriage` | 228 | +3.95 | 23.68% | 19.74% | 40 / 31 |
| `Divorce` | 28 | -21.43 | 17.86% | 39.29% | 2 / 8 |
| `ChildBirth` | 152 | -0.66 | 28.95% | 29.61% | 31 / 32 |
| `Career` | 156 | +3.21 | 25.00% | 21.79% | 33 / 28 |
| `HealthCrisis` | 38 | +2.63 | 31.58% | 28.95% | 7 / 6 |

