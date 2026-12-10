# Approach B on data simulated from our model: result

Run 2026-11-29 under analyses/RECONCILE_B_RULES.md (sha256 86d25baa..., fixed 11:09 MST before any
simulated approach B number existed). After-primary analysis. Script analyses/reconcile_b.py, log
analyses/reconcile_b.log, numbers results/reconcile_b.json.

## Checks before the counted run
- The vectorised estimator reproduces reconcile.json part B on the real data exactly (46 used, 3 left
  out, ratio 0.8170, median width 38.14 deg).
- Simulator check, dev seed 21900: at 300 replicates it failed (max difference 0.090), the size
  Monte Carlo noise gives at 300 (per-row error up to 0.029). At 2000 dev replicates it passed (mean
  0.0049, max 0.035); standardised differences have mean 0.01 and SD 0.99; per-spacecraft detection
  shares agree to 0.0004. The simulator was not changed.
- Counted simulator check (seed 21000, 2000 replicates): mean 0.0048, max 0.034. PASSED.

## Counted result (fixed width, 2000 replicates)
| | value |
|---|---|
| median ratio returned by approach B | 0.947 (95% for the median 0.939 to 0.953) |
| central 95% of ratios | 0.72 to 1.23 |
| observed 0.817: percentile | 13th |
| B1 (observed inside central 95%) | yes |
| B2 (median and its upper end below 0.95) | **no** (0.953) |

**Verdict (as fixed): "consistent, not explained: approach B's answer is ordinary scatter around a
ratio near 1; its narrowing is not a selection effect of this model".**
Approach B is biased slightly low at fixed width (about 5%; 67% of replicates below 1), but 0.82
needs scatter as well: it is a 1-in-7 outcome.

## Reported only: approach B when the width truly grows
| true ratio | B median | B central 95% | share of B <= 0.817 | eruptions used (median) |
|---|---|---|---|---|
| 1.00 | 0.95 | 0.72 to 1.23 | 13.5% | 39 |
| 1.10 | 0.98 | 0.72 to 1.27 | 9.4% | 41 |
| 1.24 | 1.05 | 0.79 to 1.37 | 4.1% | 43 |
| 1.50 | 1.14 | 0.89 to 1.49 | 0.7% | 46 |
| 2.00 | 1.27 | 0.97 to 1.67 | 0.1% | 49 |
Approach B is strongly attenuated: a true doubling reads as 1.27. Read through our model, its 0.82
argues against ratios of 1.24 and above (4% and less), in agreement with our bound (1.10, 0.97 to 1.24).

## Reported only: A2, detection gap beyond 90 deg when only s1 changes
Observed 0.469 (95% 0.355 to 0.576). Predicted at ratio 1.00 / 1.10 / 1.24 / 1.50 / 2.00:
0.382 / 0.431 / 0.488 / 0.565 / 0.654 (strength and all else held at the fit). The detections match a
ratio near 1.2 best and exclude a doubling; fixed width is just inside.

## Not pre-set, found while reading the result (reconcile_b_sample_check.json, same draws)
- Eruptions seen by all three spacecraft: observed 49 (46 used + 3 left out); simulated median 42
  (95% 32 to 53), 11% reach 49.
- By speed third: observed 6 / 12 / 31, simulated means 6.5 / 12.8 / 22.8. The **fastest third**
  is seen everywhere more often than the fixed-width model allows: 31 lies outside the simulated 95%
  range (16 to 30), reached in 1.4% of replicates.
- Median fitted width: observed 38.1, simulated median 41.8 (95% 37.4 to 48.1), 5% at or below.
- The same signal as the fast 150-180 deg bin in reconcile.json part A (0.68 against 0.50): fast
  eruptions reach far spacecraft more often than a Gaussian of fixed width allows, while the
  curvature of their intensity profiles (approach B; our fit) shows no widening. One signal seen
  three ways, not three independent findings.

## Limits (stated in the rules in advance)
Point estimate of theta only; near-normal noise as fitted; lower-limit catalog values not simulated.
