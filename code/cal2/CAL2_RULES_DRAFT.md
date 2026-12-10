# Calibration of the headline estimator as it is actually used: rules  [DRAFT, not yet locked]

Written 2026-12-04, after every stage in the register, before any data set of this stage is generated.
AFTER-PRIMARY STAGE; synthetic data only; every number is report only. Owner's instruction (2026-12-04):
fix the dimensions whose fixes read "stated, not solved"; for this one, "calibrations are of a single-unit
fit while the real estimator is best-of-five, and no cusped-core scenario exists".

## Why

Two limits of the methodological record are stated in the paper and can be removed by simulation.
1. The real estimator fits from five equivalent units (shifts -1, -0.5, 0, 0.5, 1 of ln I) and keeps the
   lowest loss; the calibrations of parts Q and G (conf stage) and of the power at the fitted noise fitted
   each synthetic data set from the single unit shift = 0. The paper states the difference; it does not
   measure it.
2. The paper's preferred description of the profile is a cusped core (shape exponent p = 1.28, robust
   stage) with a faint far component (model T), yet the headline estimator assumes a Gaussian core and no
   far component, and no synthetic scenario has checked its size, bias and coverage when the truth has that
   shape at the fitted noise. The pre-submission panel asked for exactly this (roadmap item 3).

## Design (real geometry: 435 eruptions, 1,015 rows, the primary detection limits)

Part A: the single-unit calibration, re-done as best-of-five on the SAME data sets.
  The 100 data sets of conf part Q are regenerated bit for bit: robust_model.simulate_g with the truth =
  the frozen primary theta, s1 = 0, p = 2, rng = default_rng([26700, rep]), rep = 1..100, the same code path
  (the regeneration is checked: the first data set's y must reproduce the stored row's s1_uncorrected when
  fitted at shift 0; if it does not, STOP and show the owner). Each data set is fitted two ways, each from
  all five units with the lowest finite loss kept (real_data.fit_best):
    A-plain      the frozen estimator on the uncorrected data (the headline estimator's size)
    A-corrected  the part P-z de-projection (lambda_min 30, z recomputed, base law at V_cat), as part Q did
  Reported, for each way: declaration rate (|s1/se| > 1.96), median and 95% range of s1 and of the ratio
  over the gap, the median bias, the share of data sets whose chosen unit is not shift 0, the median and
  maximum |s1(five) - s1(single)| against the stored single-unit rows, and the median loss improvement.
  Paired comparison: for each data set, declared(five) against declared(single), as a 2x2 table.

Part B: size, bias and coverage under the preferred profile at the fitted noise.
  Truth = the model-T fit of the real data (tail stage, 15 parameters, loss 1683.15) with two changes:
  s1 = 0 (fixed core width) and the core exponent p = 1.2753 (the robust stage's free-shape fit; the
  Gaussian has p = 2). Generator simulate_gt, written for this stage: the model-G core raised to the power
  p/2 plus the model-T far component via logaddexp, the model-T noise (tau_event, tau_within, outlier
  share), the per-eruption centre and width spreads, v2 selection by redrawing until one row detects.
  Unit test before any counted run: with p = 2 and t0 = -inf the generator reproduces tail_model.simulate
  variant V2 draw for draw at the same seed; with p = 2 it reproduces tail_model.simulate variant T.
  200 data sets, rng = default_rng([26800, rep]); each fitted with the frozen Gaussian estimator from all
  five units, lowest loss kept.
  Reported: declaration rate (size); median and 95% range of s1 and of the ratio over the gap Z_GAP =
  2.192; median bias; coverage of the ratio's nominal 95% interval of the truth 1.00; the widening factor
  k_B = max(1, SD of s1 across valid sets / median se) that would make the interval honest; share of valid
  fits; and the median a1 and s0, to see what a Gaussian fit does to the level and width when the core is
  cusped and a floor is present.

Part C: power under the preferred profile.
  As part B with s1 = 0.10 (the slope the fitted-noise power check of C4 used), 100 data sets, rng =
  default_rng([26900, rep]). Reported: power (declaration rate), median s1, median ratio.

## Bars and reading rules (fixed now)

Part A. The five-unit rates REPLACE the single-unit rates in the paper wherever those are quoted (Sec 4,
Sec 5.5, Sec 8), whatever they are; the paired table is reported. If the five-unit A-plain declaration rate
exceeds 8% (the tail stage's size bar), the paper states that the headline estimator is over-sized at the
fitted noise by that amount and gives the k factor from part B beside the primary interval.
Part B. Size at most 8%: "correctly sized under the preferred profile". Between 8% and 15%: "mildly
over-sized; the interval widened by k_B is reported beside the primary one". Above 15%: "the primary
interval is not trustworthy under the preferred profile; the paper reports the widened interval as the
one to quote and says why". Coverage labels as in the fpe stage: at least 0.92 calibrated, 0.85 to 0.92
approximate, below 0.85 not calibrated. Median bias of s1 larger in magnitude than one third of the
primary standard error (0.0287 / 3 = 0.0096) is reported as a bias, with its sign, in Sec 4 and Sec 8.
Part C. Power at least 80% (the confirmation's bar): "a slope of 0.10 would be detected under the preferred
profile"; otherwise the power is reported as the number it is.
Whatever parts B and C give, the primary verdict (C1) is not changed by this stage; what changes is the
calibration statement attached to it and, if k_B > 1, the interval quoted beside it.

## Compute and locking

GPUs 1 to 7, two workers per GPU (the conf stage ran two per GPU), rows written to a resumable JSONL as in
conf/run_conf.py. Estimated 2,500 fits of about 85 s: about 4 hours. Before any data set is generated, this
file is renamed CAL2_RULES.md and hashed; run_cal2.py refuses to run on a hash mismatch and writes the code
hash into every row. Outputs: rows_a_*.jsonl, rows_b_*.jsonl, rows_c_*.jsonl, CAL2_RESULT.json, copied to
the paper's results/ as cal2_CAL2_RESULT.json.
