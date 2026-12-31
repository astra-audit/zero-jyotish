# Track 3: Non-Linear ML Information-Ceiling Report — zero-jyotish

- **Dataset SHA-256:** `692a1e96f1e83ad702b2883e2196fde3f6ef835954a3efe4e8f30bf4650e0a0d`
- **Ephemeris Mode:** `SWIEPH` (Geocentric Apparent Sidereal, True Chitra Paksha `SIDM_TRUE_CITRA`, True Node)
- **Placebo Engine:** Symmetric Birth-Cohort Pair-Swapping (unconditioned on survival at `t`; `seed=300001`, `|birth_year_A - birth_year_B| <= 5`, exact calendar-date exchange)
- **Validation Scheme:** `3x5` Repeated Connected-Component `GroupKFold` grouped by `(person_id, swap_pair_id)` (`0` person AND `0` swap-pair overlap across all 15 folds)
- **Task A Dataset:** `2,238` pairs (`4,476` rows, `1,902` unique AA persons, `229` Jyotish features, `0` NaN/Inf; excludes `Divorce = 30` and `HealthCrisis = 38` which are included in the `2,306`-pair Era gate pooled table)
- **Task B Matched Dataset:** `131` 1:1 birth-year matched pairs (`262` rows, `|diff| <= 3.0y`, `110` Full / `40` Compact Jyotish features)
- **Era Controls:** `age_years, event_year, birth_year, age_years_sq, month_sin, month_cos`
- **Runtime:** `5190.2s` (Task A + 8×200 Task A paired null + 4-mode Canary) + `546.9s` (Task B 200-perm paired null)

## 0. Placebo Era Gate Diagnostics (`seed=300001`, `3x5` Connected-Component `GroupKFold`)

Note: `ΔAge = 0.0000 yr`, `ΔYear = 0.0000 yr`, and `KS_yr p = 1.0000` hold **by construction** of exact symmetric calendar-date exchange; only `KS_age p` and `Era-only OOF AUC` are non-trivial balance checks. The `All Events Pooled` row here (`2,306` pairs) includes all 6 Track 1 categories (`Death 1,698 + Marriage 226 + Divorce 30 + ChildBirth 158 + Career 156 + HealthCrisis 38 = 2,306`), whereas Task A `All Events Pooled` (`2,238` pairs) evaluates the 4 main categories (`Death + Marriage + ChildBirth + Career`).

| Slice | Pairs | Grps | LogReg | RF | HGB | ΔAge (yr) | KS_age p | ΔYear (yr) | KS_yr p | Balance Status |
|---|---:|---:|---:|---:|---:|---:|---:|---:|---:|---|
| Death | 1698 | 849 | 0.5042 | 0.5046 | 0.5051 | +0.0000 | 0.7618 | +0.0000 | 1.0000 | Inside `[0.48, 0.52]` |
| Marriage | 226 | 84 | 0.5063 | 0.4895 | 0.4881 | +0.0000 | 0.9524 | +0.0000 | 1.0000 | Inside `[0.48, 0.52]` |
| ChildBirth | 158 | 41 | 0.5140 | 0.4723 | 0.4340 | +0.0000 | 0.9979 | +0.0000 | 1.0000 | `INCONCLUSIVE` (outside `[0.48, 0.52]`) |
| Career | 156 | 51 | 0.5106 | 0.5204 | 0.5199 | +0.0000 | 0.9585 | +0.0000 | 1.0000 | `INCONCLUSIVE` (outside `[0.48, 0.52]`) |
| All Events Pooled | 2306 | 784 | 0.5015 | 0.5128 | 0.5050 | +0.0000 | 0.9130 | +0.0000 | 1.0000 | Inside `[0.48, 0.52]` |

On slices adequately clustered for Era balance (`Death`, `Marriage`, `All Events Pooled`), all `Era-only OOF AUCs` fall inside `[0.488, 0.513]`. Task A reports point `ΔAUC` without CIs across all slices (`WR p` unclustered across `2`-row swaps); on the primary single placebo draw (`seed=300001`), `ChildBirth` (`41` components; `HGB 0.4340`, `RF 0.4723`, 5-seed `RF 0.4023–0.5203`) and `Career` (`51` components; `RF 0.5204`, `HGB 0.5199`) fall outside `[0.48, 0.52]`, and both slices are therefore classified as **`INCONCLUSIVE`**.

## 1. 4-Mode Canary Positive Controls (`Death`)

Synthetic binary indicators are defined as `c = y ^ flip`, where `flip ~ Bernoulli(1 - p)`: `+15%` means `P(c == y) = 0.65` (`+15` pp above `0.50` chance; `r = 0.30`), and `+5%` means `P(c == y) = 0.55` (`+5` pp above `0.50`; `r = 0.10`). For XOR modes, `x1 ~ Bernoulli(0.5)` and `x2 = x1 ^ y ^ flip15` (`P(x1 ^ x2 == y) = 0.65`).

| Mode | Model | Train AUC | OOF AUC ± SD | WR_no_ties (p) | ties | WR_half (p) |
|---|---|---:|---:|---|---:|---|
| Mode 1a: Full+Univariate +15% (230p) | RF | 0.9224 | 0.6197±0.0107 | 61.60% (p=9.685e-22) | 0 | 61.60% (p=9.685e-22) |
| Mode 1a: Full+Univariate +15% (230p) | HGB | 0.9409 | 0.6294±0.0035 | 62.33% (p=2.667e-24) | 0 | 62.33% (p=2.667e-24) |
| Mode 1a: Full+Univariate +15% (230p) | LogReg | 0.8006 | 0.5891±0.0054 | 59.80% (p=7.752e-16) | 0 | 59.80% (p=7.752e-16) |
| Mode 1b: Isolated XOR (2p) | RF | 0.6430 | 0.6256±0.0009 | 66.90% (p=9.565e-35) | 398 | 62.94% (p=8.762e-27) |
| Mode 1b: Isolated XOR (2p) | HGB | 0.6431 | 0.6255±0.0007 | 66.82% (p=1.937e-34) | 398 | 62.88% (p=1.492e-26) |
| Mode 1b: Isolated XOR (2p) | LogReg | 0.5068 | 0.4707±0.0068 | 46.56% (p=0.01354) | 398 | 47.37% (p=0.03076) |
| Mode 2: Full+Univariate +5% (230p) | RF | 0.9663 | 0.5030±0.0122 | 50.20% (p=0.9034) | 0 | 50.20% (p=0.9034) |
| Mode 2: Full+Univariate +5% (230p) | HGB | 0.9701 | 0.5123±0.0101 | 50.75% (p=0.5602) | 1 | 50.75% (p=0.5441) |
| Mode 2: Full+Univariate +5% (230p) | LogReg | 0.7670 | 0.5094±0.0080 | 49.78% (p=0.8651) | 0 | 49.78% (p=0.8651) |
| Mode 3: Upstream Raw v_md_lord_h8 +15% (229p) | RF | 0.9188 | 0.6364±0.0046 | 64.17% (p=6.844e-32) | 0 | 64.17% (p=6.844e-32) |
| Mode 3: Upstream Raw v_md_lord_h8 +15% (229p) | HGB | 0.9375 | 0.6319±0.0033 | 63.15% (p=1.748e-27) | 0 | 63.14% (p=1.748e-27) |
| Mode 3: Upstream Raw v_md_lord_h8 +15% (229p) | LogReg | 0.8071 | 0.6013±0.0060 | 60.76% (p=6.001e-19) | 0 | 60.76% (p=6.001e-19) |
| Mode 4: High-Dim Full+XOR +15% (231p) | RF | 0.9699 | 0.4845±0.0077 | 48.72% (p=0.2967) | 0 | 48.72% (p=0.2967) |
| Mode 4: High-Dim Full+XOR +15% (231p) | HGB | 0.9719 | 0.4946±0.0146 | 49.20% (p=0.528) | 1 | 49.20% (p=0.5441) |
| Mode 4: High-Dim Full+XOR +15% (231p) | LogReg | 0.7622 | 0.4968±0.0080 | 49.25% (p=0.5441) | 0 | 49.25% (p=0.5441) |

*Canary scope:* Modes 1a, 1b, and 3 recover `+15%` univariate signals and an isolated 2-column XOR interaction (`p <= 10^-15`). Mode 2 (`+5%` univariate in `230` cols: `OOF 0.5030–0.5123`, `WR p = 0.56–0.90`) and Mode 4 (2-way XOR in `231` cols: `OOF 0.4845–0.4968`, `WR p = 0.30–0.54`) were **not detected**. This canary does **not** test feature computation on placebo dates or placebo pair-swap construction.

## 2. Empirical Paired-Null Distribution (`200` Permutations, 8 Task A Combinations)

Scope: covers `{Death, All Events Pooled} × {Compact, Full} × {LogReg, HGB}` (`1×5` connected-component `GroupKFold`, vs. `3×5` for observed `OOF`; single split carries slightly higher fold-split variance, making `[p05, p95]` approximate rather than exact matched-CV bounds). **`RF` (including `Death Full RF = 0.4911`), `Marriage`, `ChildBirth`, and `Career` are not covered** by the Task A paired null.

| Slice | Set (p) | Model | N_perms | Obs OOF | Mean OOF | SD | p05 | Median | p95 | Frac < 0.50 | Time (s) |
|---|---|---|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| Death | Compact (34) | LogReg | 200 | 0.5031 | 0.4994 | 0.0127 | 0.4805 | 0.4990 | 0.5211 | 53.5% | 47.3 |
| Death | Compact (34) | HGB | 200 | 0.5089 | 0.4999 | 0.0129 | 0.4794 | 0.4989 | 0.5215 | 52.0% | 393.9 |
| Death | Full (229) | LogReg | 200 | 0.4978 | 0.5005 | 0.0141 | 0.4746 | 0.5014 | 0.5226 | 46.0% | 159.7 |
| Death | Full (229) | HGB | 200 | 0.4968 | 0.4983 | 0.0132 | 0.4781 | 0.4983 | 0.5207 | 56.5% | 1229.8 |
| All Events Pooled | Compact (34) | LogReg | 200 | 0.4893 | 0.4995 | 0.0118 | 0.4795 | 0.4994 | 0.5190 | 51.0% | 38.3 |
| All Events Pooled | Compact (34) | HGB | 200 | 0.4991 | 0.5005 | 0.0103 | 0.4843 | 0.5001 | 0.5172 | 48.5% | 346.1 |
| All Events Pooled | Full (230) | LogReg | 200 | 0.5050 | 0.5004 | 0.0120 | 0.4776 | 0.5013 | 0.5201 | 45.5% | 207.5 |
| All Events Pooled | Full (230) | HGB | 200 | 0.5106 | 0.4982 | 0.0110 | 0.4822 | 0.4974 | 0.5160 | 59.0% | 1335.2 |

All 8 covered observed OOF AUCs fall inside their corresponding empirical `[p05, p95]` null intervals.

## 3. Task A — `3x5` Connected-Component GroupKFold OOF Table

Note on formulation: Task A trains classifiers on raw Real (`y = 1`) and Placebo (`y = 0`) rows (natal columns are identical within each person's pair; pairwise-difference and conditional-logit models were not tested). The swap placebo is interpersonal (`849 / 1,698 = 50.00%` of `Death` placebo dates fall after the individual's own recorded death), not an intra-person life-timeline shift.

| Slice | Set (p) | N_pairs | Grps | Model | Train AUC | OOF AUC ± SD | WR_no_ties (p) | ties | WR_half | Null OOF | Era OOF | Era+Astro OOF | ΔAUC |
|---|---|---:|---:|---|---:|---:|---|---:|---:|---:|---:|---:|---:|
| Death | Full (229) | 1698 | 849 | RF | 0.9695 | 0.4911±0.0041 | 48.92% (p=0.3957) | 0 | 48.92% | 0.4958 | 0.5046 | 0.4932 | -0.0114 |
| Death | Full (229) | 1698 | 849 | HGB | 0.9710 | 0.4968±0.0122 | 49.31% (p=0.5933) | 1 | 49.31% | 0.5071 | 0.5051 | 0.4992 | -0.0059 |
| Death | Full (229) | 1698 | 849 | LogReg | 0.7621 | 0.4978±0.0074 | 49.16% (p=0.5123) | 0 | 49.16% | 0.5069 | 0.5042 | 0.4977 | -0.0065 |
| Death | Compact (34) | 1698 | 849 | RF | 0.7283 | 0.5032±0.0114 | 50.33% (p=0.7894) | 2 | 50.33% | 0.4977 | 0.5046 | 0.5053 | +0.0006 |
| Death | Compact (34) | 1698 | 849 | HGB | 0.7940 | 0.5089±0.0076 | 50.48% (p=0.7157) | 2 | 50.48% | 0.4976 | 0.5051 | 0.5109 | +0.0058 |
| Death | Compact (34) | 1698 | 849 | LogReg | 0.6404 | 0.5031±0.0087 | 50.53% (p=0.6798) | 2 | 50.53% | 0.4961 | 0.5042 | 0.5033 | -0.0010 |
| Marriage | Full (229) | 226 | 84 | RF | 0.9589 | 0.4800±0.0089 | 48.82% (p=0.7395) | 0 | 48.82% | 0.4918 | 0.4895 | 0.4787 | -0.0108 |
| Marriage | Full (229) | 226 | 84 | HGB | 0.9997 | 0.4753±0.0130 | 45.13% (p=0.1623) | 0 | 45.13% | 0.5142 | 0.4881 | 0.4779 | -0.0102 |
| Marriage | Full (229) | 226 | 84 | LogReg | 0.9959 | 0.5047±0.0019 | 50.15% (p=1) | 0 | 50.15% | 0.5074 | 0.5063 | 0.5071 | +0.0008 |
| Marriage | Compact (30) | 226 | 84 | RF | 0.7470 | 0.4813±0.0036 | 48.96% (p=0.8412) | 2 | 48.97% | 0.4981 | 0.4895 | 0.4770 | -0.0124 |
| Marriage | Compact (30) | 226 | 84 | HGB | 0.8218 | 0.4900±0.0058 | 51.72% (p=0.6879) | 3 | 51.70% | 0.5098 | 0.4881 | 0.4806 | -0.0075 |
| Marriage | Compact (30) | 226 | 84 | LogReg | 0.8252 | 0.4530±0.0096 | 47.62% (p=0.5477) | 2 | 47.64% | 0.5072 | 0.5063 | 0.4520 | -0.0542 |
| ChildBirth | Full (229) | 158 | 41 | RF | 0.9533 | 0.4521±0.0294 | 44.73% (p=0.2326) | 0 | 44.73% | 0.5012 | 0.4723 | 0.4368 | -0.0355 |
| ChildBirth | Full (229) | 158 | 41 | HGB | 0.9999 | 0.4306±0.0148 | 44.94% (p=0.2326) | 0 | 44.94% | 0.5126 | 0.4340 | 0.4259 | -0.0080 |
| ChildBirth | Full (229) | 158 | 41 | LogReg | 0.9989 | 0.5239±0.0039 | 52.74% (p=0.5777) | 0 | 52.74% | 0.5007 | 0.5140 | 0.5226 | +0.0085 |
| ChildBirth | Compact (28) | 158 | 41 | RF | 0.6825 | 0.4979±0.0117 | 51.09% (p=0.8724) | 3 | 51.05% | 0.5065 | 0.4723 | 0.4880 | +0.0158 |
| ChildBirth | Compact (28) | 158 | 41 | HGB | 0.7618 | 0.4968±0.0153 | 47.60% (p=0.6278) | 5 | 47.68% | 0.5122 | 0.4340 | 0.4672 | +0.0332 |
| ChildBirth | Compact (28) | 158 | 41 | LogReg | 0.8633 | 0.5057±0.0128 | 51.38% (p=0.7497) | 1 | 51.37% | 0.4872 | 0.5140 | 0.5061 | -0.0079 |
| Career | Full (229) | 156 | 51 | RF | 0.9565 | 0.5648±0.0175 | 57.07% (p=0.09238) | 1 | 57.05% | 0.5467 | 0.5204 | 0.5518 | +0.0314 |
| Career | Full (229) | 156 | 51 | HGB | 0.9998 | 0.5529±0.0113 | 56.99% (p=0.1079) | 1 | 56.94% | 0.5041 | 0.5199 | 0.5561 | +0.0362 |
| Career | Full (229) | 156 | 51 | LogReg | 0.9982 | 0.5365±0.0211 | 55.77% (p=0.1733) | 0 | 55.77% | 0.5076 | 0.5106 | 0.5377 | +0.0271 |
| Career | Compact (28) | 156 | 51 | RF | 0.7066 | 0.5061±0.0281 | 50.22% (p=1) | 5 | 50.21% | 0.5047 | 0.5204 | 0.5072 | -0.0132 |
| Career | Compact (28) | 156 | 51 | HGB | 0.7797 | 0.5171±0.0240 | 51.69% (p=0.7433) | 6 | 51.60% | 0.4901 | 0.5199 | 0.5242 | +0.0043 |
| Career | Compact (28) | 156 | 51 | LogReg | 0.9087 | 0.5633±0.0048 | 56.36% (p=0.123) | 4 | 56.20% | 0.5068 | 0.5106 | 0.5644 | +0.0539 |
| All Events Pooled | Full (230) | 2238 | 796 | RF | 0.9618 | 0.4951±0.0103 | 50.18% (p=0.8824) | 0 | 50.18% | 0.5049 | 0.5032 | 0.4994 | -0.0037 |
| All Events Pooled | Full (230) | 2238 | 796 | HGB | 0.9578 | 0.5106±0.0011 | 51.22% (p=0.2624) | 2 | 51.21% | 0.4995 | 0.5063 | 0.5124 | +0.0061 |
| All Events Pooled | Full (230) | 2238 | 796 | LogReg | 0.7264 | 0.5050±0.0055 | 49.96% (p=0.9831) | 0 | 49.96% | 0.5021 | 0.5013 | 0.5049 | +0.0036 |
| All Events Pooled | Compact (34) | 2238 | 796 | RF | 0.7418 | 0.4940±0.0071 | 50.04% (p=1) | 13 | 50.04% | 0.4980 | 0.5032 | 0.4984 | -0.0047 |
| All Events Pooled | Compact (34) | 2238 | 796 | HGB | 0.7787 | 0.4991±0.0033 | 50.27% (p=0.8156) | 15 | 50.27% | 0.4950 | 0.5063 | 0.5037 | -0.0026 |
| All Events Pooled | Compact (34) | 2238 | 796 | LogReg | 0.5992 | 0.4893±0.0105 | 49.08% (p=0.3964) | 13 | 49.08% | 0.4984 | 0.5013 | 0.4894 | -0.0119 |

*Disclosure of `Career` cells > `0.55`:* Three `Career` cells (`N = 156` pairs, `51` connected components) exceed `OOF > 0.55`: `Full RF` (`0.5648`, `WR p = 0.09238`), `Full HGB` (`0.5529`, `WR p = 0.1079`), and `Compact LogReg` (`0.5633`, `WR p = 0.123`). At `N = 156`, the `WR p < 0.01` gate has low statistical power, and `Career` also falls outside `[0.48, 0.52]` on the primary Era balance draw (`RF = 0.5204`, `HGB = 0.5199`); `Career` is therefore classified as **`INCONCLUSIVE`**.

## 4. Task B — Birth-Year Matched Longevity (`3x5` Pair-Grouped GroupKFold)

Matched cohort: **`N_matched_pairs = 131`** (`262` AA charts, `<50y` vs `>=80y`, `|birth_year_diff| <= 3.0y`).
- `Null OOF`: 3-repeat mean OOF AUC under 1 random within-pair label flip per repeat (`seed + 200`).
- `BirthYear OOF`: 3×5 pair-grouped OOF AUC trained on `["birth_year"]` alone.
- `p_approx`: two-sided Hanley-McNeil normal-approximation p-value (uncalibrated for pairing/CV); superseded below by the approximate 200-permutation `1×5` paired null (`HGB` was omitted from the Task B empirical null, leaving `Holm M = 4` across `LogReg`/`RF` Full+Compact; two-sided `p_emp` centers at `0.50` via `|AUC - 0.50|`, where finite-sample `Null Mean = 0.4958` on `Full RF`, and at `N_perms = 200` minimum achievable `p_adj = 4 / 201 = 0.0199` so `p_adj < 0.05` is the operative Holm bar).

| Set (p) | Model | Train AUC | OOF AUC ± SD | Null OOF | BirthYear OOF | p_approx |
|---|---|---:|---:|---:|---:|---:|
| Full (110) | RF | 0.9197 | 0.5718±0.0096 | 0.5129 | 0.5006 | 0.04181 |
| Full (110) | HGB | 0.9982 | 0.5225±0.0154 | 0.5160 | 0.5000 | 0.5277 |
| Full (110) | LogReg | 0.9926 | 0.5364±0.0228 | 0.5354 | 0.5002 | 0.3067 |
| Compact (40) | RF | 0.8038 | 0.4986±0.0276 | 0.4900 | 0.5006 | 0.9686 |
| Compact (40) | HGB | 0.9405 | 0.4914±0.0342 | 0.4895 | 0.5000 | 0.8095 |
| Compact (40) | LogReg | 0.8623 | 0.4830±0.0304 | 0.5239 | 0.5002 | 0.6335 |

### 4.1 Task B Empirical Paired-Null (`200` Permutations, `N = 131` Pairs, `1×5` Pair-Grouped CV)

| Set (p) | Model | N_perms | Obs OOF | Null Mean | Null SD | p05 | Median | p95 | p_emp (one-sided) | p_emp (two-sided) | p_adj (Holm M=4) |
|---|---|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| Full (110) | RF | 200 | 0.5718 | 0.4958 | 0.0472 | 0.4115 | 0.4969 | 0.5657 | 0.0448 | 0.1443 | 0.5771 |
| Full (110) | LogReg | 200 | 0.5364 | 0.5002 | 0.0477 | 0.4203 | 0.5029 | 0.5784 | 0.1940 | 0.4179 | 1.0000 |
| Compact (40) | RF | 200 | 0.4986 | 0.4964 | 0.0438 | 0.4205 | 0.4976 | 0.5639 | 0.4876 | 0.9602 | 1.0000 |
| Compact (40) | LogReg | 200 | 0.4830 | 0.5015 | 0.0437 | 0.4325 | 0.4992 | 0.5714 | 0.6617 | 0.6816 | 1.0000 |

Under the approximate 200-permutation `1×5` paired null (`Null SD = 0.0472` vs. uncalibrated Hanley-McNeil `SE`), `Full (110) RF` (`OOF = 0.5718`) yields `p_emp_one = 0.0448`, `p_emp_two = 0.1443`, and `p_adj = 0.5771` (`NOT DETECTED`; small `N = 131` pairs yields wide null dispersion `[0.4115, 0.5657]`).

## 5. Evaluation Threshold Summary

- **Status:** **`NOT DETECTED`** (`Death`, `Marriage`, `All Events Pooled`, `Task B` — within measured detection floor on `Death`) | **`INCONCLUSIVE`** (`ChildBirth`, `Career` — primary Era OOF outside `[0.48, 0.52]` and small connected-component counts).
- No Task A cell satisfied `OOF ROC-AUC > 0.55` AND `Paired WR p < 0.01`, and no Task B model satisfied unadjusted `p_emp < 0.01` or `Holm p_adj < 0.05` (minimum achievable `p_adj = 4 / 201 = 0.0199` at `N_perms = 200`).
