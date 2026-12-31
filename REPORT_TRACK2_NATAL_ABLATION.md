# Track 2: Natal BTR Ablation Report — zero-jyotish

- **Dataset SHA-256:** `692a1e96f1e83ad702b2883e2196fde3f6ef835954a3efe4e8f30bf4650e0a0d`
- **Ephemeris Mode:** `SWIEPH` (Geocentric Apparent Sidereal, True Chitra Paksha `SIDM_TRUE_CITRA`, True Node, refraction `atpress=1013.25`, `attemp=15.0`)
- **Shifted Control:** `t_fake = t_true + U[-30m, +30m]`, `|shift| >= 120s`, `seed=200001`
- **Cohort:** `valid_aa=3632`, `eval_ok=3632`, `eval_errors=0`, `mod5_nonzero=469`, `day=1897`, `night=1735`, `shadvarga_ties_true=557`, `shadvarga_ties_fake=465`
- **Gender-Missing Split:** Binary `M`/`F` rules (`N3_*`, `N5_Shadvarga`) evaluate on `N_all=3612` (`unknown=20` excluded).
- **Runtime:** `10.44s`

## 1. All Valid AA (`birthYear >= 1800`)

| Rule | N | Hit_True% | Hit_Fake% | Lift (pp) | b / c | p_two | p_one | p_adj (Holm M=12) | MDE α=0.05 | MDE α=0.05/12 | Status |
|---|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---|
| `N1_Pranapada_DC` | 3632 | 32.43% | 34.44% | -2.01 | 809 / 882 | 0.07993 | 0.964 | 0.9592 | ±3.17 pp | ±4.20 pp | `NOT DETECTED (LOW INFORMATION)` |
| `N1_Pranapada_UL` | 3632 | 33.73% | 35.10% | -1.38 | 829 / 879 | 0.2358 | 0.8914 | 1 | ±3.19 pp | ±4.22 pp | `NOT DETECTED (LOW INFORMATION)` |
| `N2_Kunda` | 3632 | 11.59% | 11.51% | +0.08 | 374 / 371 | 0.9416 | 0.4708 | 1 | ±2.11 pp | ±2.79 pp | `NOT DETECTED (LOW INFORMATION)` |
| `N3_Shiva24_DC` | 3612 | 52.33% | 52.77% | -0.44 | 945 / 961 | 0.7312 | 0.6515 | 1 | ±3.39 pp | ±4.48 pp | `NOT DETECTED (LOW INFORMATION)` |
| `N3_Shiva24_UL` | 3612 | 51.69% | 52.55% | -0.86 | 931 / 962 | 0.4905 | 0.769 | 1 | ±3.37 pp | ±4.47 pp | `NOT DETECTED (LOW INFORMATION)` |
| `N3_Siddhanta90_DC` | 3612 | 66.09% | 66.25% | -0.17 | 761 / 767 | 0.8982 | 0.5711 | 1 | ±3.03 pp | ±4.01 pp | `NOT DETECTED (LOW INFORMATION)` |
| `N3_Siddhanta90_UL` | 3612 | 65.39% | 65.25% | +0.14 | 771 / 766 | 0.9187 | 0.4594 | 1 | ±3.04 pp | ±4.02 pp | `NOT DETECTED (LOW INFORMATION)` |
| `N4_Gulika_D1_DC` | 3632 | 27.34% | 27.97% | -0.63 | 153 / 176 | 0.2251 | 0.9072 | 1 | ±1.40 pp | ±1.85 pp | `NOT DETECTED` |
| `N4_Gulika_D9_DC` | 3632 | 32.54% | 32.19% | +0.36 | 798 / 785 | 0.763 | 0.3815 | 1 | ±3.07 pp | ±4.06 pp | `NOT DETECTED` |
| `N4_Mandi_D1_DC` | 3632 | 27.70% | 27.40% | +0.30 | 168 / 157 | 0.5792 | 0.2896 | 1 | ±1.39 pp | ±1.84 pp | `NOT DETECTED` |
| `N4_Mandi_D9_DC` | 3632 | 33.34% | 34.14% | -0.80 | 815 / 844 | 0.4918 | 0.7693 | 1 | ±3.14 pp | ±4.16 pp | `NOT DETECTED` |
| `N5_Shadvarga` | 3612 | 42.44% | 43.41% | -0.97 | 418 / 453 | 0.2493 | 0.8887 | 1 | ±2.29 pp | ±3.03 pp | `NOT DETECTED` |

## 2. Subset: `minute % 5 != 0`

| Rule | N | Hit_True% | Hit_Fake% | Lift (pp) | b / c | p_two | p_one | p_adj (Holm M=12) | MDE α=0.05 | MDE α=0.05/12 | Status |
|---|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---|
| `N1_Pranapada_DC` | 469 | 29.00% | 35.18% | -6.18 | 100 / 129 | 0.06404 | 0.9764 | 0.7044 | ±9.04 pp | ±11.96 pp | `NOT DETECTED (LOW INFORMATION)` |
| `N1_Pranapada_UL` | 469 | 31.13% | 33.48% | -2.35 | 99 / 110 | 0.4892 | 0.7967 | 1 | ±8.64 pp | ±11.43 pp | `NOT DETECTED (LOW INFORMATION)` |
| `N2_Kunda` | 469 | 11.94% | 11.30% | +0.64 | 46 / 43 | 0.8323 | 0.4161 | 1 | ±5.64 pp | ±7.46 pp | `NOT DETECTED (LOW INFORMATION)` |
| `N3_Shiva24_DC` | 465 | 49.68% | 49.89% | -0.22 | 130 / 131 | 1 | 0.5492 | 1 | ±9.73 pp | ±12.88 pp | `NOT DETECTED (LOW INFORMATION)` |
| `N3_Shiva24_UL` | 465 | 47.31% | 49.89% | -2.58 | 118 / 130 | 0.4849 | 0.7954 | 1 | ±9.49 pp | ±12.55 pp | `NOT DETECTED (LOW INFORMATION)` |
| `N3_Siddhanta90_DC` | 465 | 64.73% | 60.00% | +4.73 | 115 / 93 | 0.1452 | 0.07259 | 1 | ±8.69 pp | ±11.50 pp | `NOT DETECTED (LOW INFORMATION)` |
| `N3_Siddhanta90_UL` | 465 | 61.94% | 61.29% | +0.65 | 102 / 99 | 0.8879 | 0.4439 | 1 | ±8.54 pp | ±11.30 pp | `NOT DETECTED (LOW INFORMATION)` |
| `N4_Gulika_D1_DC` | 469 | 25.80% | 29.64% | -3.84 | 11 / 29 | 0.006427 | 0.9989 | 0.07712 | ±3.78 pp | ±5.00 pp | `NOT DETECTED` |
| `N4_Gulika_D9_DC` | 469 | 31.77% | 31.34% | +0.43 | 106 / 104 | 0.945 | 0.4725 | 1 | ±8.66 pp | ±11.45 pp | `NOT DETECTED` |
| `N4_Mandi_D1_DC` | 469 | 29.64% | 27.93% | +1.71 | 27 / 19 | 0.302 | 0.151 | 1 | ±4.05 pp | ±5.36 pp | `NOT DETECTED` |
| `N4_Mandi_D9_DC` | 469 | 35.39% | 33.05% | +2.35 | 119 / 108 | 0.507 | 0.2535 | 1 | ±9.00 pp | ±11.91 pp | `NOT DETECTED` |
| `N5_Shadvarga` | 465 | 42.15% | 42.37% | -0.22 | 52 / 53 | 1 | 0.5773 | 1 | ±6.17 pp | ±8.17 pp | `NOT DETECTED` |

*Lowest nominal p-value disclosure:* `N4_Gulika_D1_DC` on `minute % 5 != 0` (`p_two = 0.006427`, `11 / 29`, `Lift = -3.84 pp`, `p_adj = 0.07712`) is the lowest nominal two-sided p-value in the Track 2 dataset and is in the negative direction (`Hit_True < Hit_Fake`).

## 3. Diagnostic Notes: Shadvarga Ties & Timing Precision

### 3.1 Cause of `shadvarga_ties_true = 557` vs `shadvarga_ties_fake = 465`
- Across `[0°, 360°)` uniform sidereal Lagna, the analytical `N5_Shadvarga` 3/3 tie rate is `13.87%` (expected `500.9` on `N = 3,612`).
- On recorded `t_true`, the tie rate is `557 / 3,612 = 15.42%`, and is nearly identical between rounded (`minute % 5 == 0`: `487 / 3,147 = 15.48%`) and non-rounded (`minute % 5 != 0`: `70 / 465 = 15.05%`) records, ruling out 5-minute clock rounding as the cause.
- Re-running the shifted control across 5 independent shift seeds (`200001..200005`) yields `shadvarga_ties_fake = 465, 507, 527, 525, 540` (mean `512.8`, `14.20%`). Thus, the `557 vs 465` difference reflects a combination of non-uniform northern-hemisphere diurnal Lagna density (obliquity of the ecliptic increases occupancy of signs of long ascension whose Shadvarga tie fraction differs from uniform) and finite-sample draw variance in `seed = 200001` (`465` at the lower end of the 5-seed range).
- On `All AA`, 8 of 12 rules show slightly negative point estimates (`-0.17` to `-2.01 pp`), all within sampling noise (`p_two = 0.080..0.942`, `p_adj = 0.959..1.000`); the higher tie count on `t_true` in `seed = 200001` directly lowers `N5_Shadvarga` hit rate (`-0.97 pp`, `p_two = 0.2493`) because 3/3 ties are scored as misses (`0`).

### 3.2 Rounding & Timing Precision Sensitivity (`LOW INFORMATION` Rules)
Even Rodden AA birth records are predominantly recorded to the nearest minute or 5-minute multiple (`469 / 3,632 = 12.9%` have `minute % 5 != 0`). Minute-level archival timestamps attenuate sub-minute and few-minute rules:
- **`N2_Kunda`** (`Lagna * 81 mod 360`): moves ~1 nakshatra every `~40s`; minute-level rounding randomizes the result completely.
- **`N1_Pranapada`** (`15 palas = 30 deg`): moves ~1 sign every `~6m` (`10° / 2m`); attenuated by `±1–2m` rounding.
- **`N3_Shiva24`** (`24m` Maha / `4.8m` Sub): sensitive to `±2–5m` rounding across Sub-Tattva polarity transitions.
- **`N3_Siddhanta90`** (`6..30m` Maha / `24s..10m` Sub): shortest `Prithvi-Prithvi` Sub-Tattva lasts `24s`.
- **`N4_Gulika` / `N4_Mandi` / `N5_Shadvarga`**: slower-moving sign boundaries; primarily bounded by Lagna ingress precision (`~2h`/sign in D1, `~13m`/sign in D9).

Accordingly, `N2_Kunda` (and partially `N1_Pranapada` / `N3_*`) are labeled `LOW INFORMATION` alongside `NOT DETECTED`: archival AA records do not test exact-second birth-time claims.
