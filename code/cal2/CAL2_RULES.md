# Calibration of the headline estimator as it is used, and under the profiles the data fitted: rules

Written 2026-12-04 after every stage in the register, revised the same day from an adversarial review of the draft
(CAL2_RULES_DRAFT.md, kept), and locked BEFORE any counted data set is generated. AFTER-PRIMARY STAGE; synthetic
data only; every number is report only. Owner's instruction (2026-12-04): fix the dimensions whose fixes read
"stated, not solved"; for this one, "calibrations are of a single-unit fit while the real estimator is best-of-five,
and no cusped-core scenario exists" (readiness.json, methodological_soundness; the roadmap item 3 of
reviews/REVIEW_2026-11-30.md asked for the calibration half: "calibrate the headline estimator under cusp + far
component at fitted noise, >= 200 null sets").

## Why

1. The real estimator fits from five equivalent units (shifts -1, -0.5, 0, 0.5, 1 of ln I; real_data.STARTS) and
   keeps the lowest finite loss; conf part Q fitted each synthetic data set from the single unit shift = 0. The
   register (readiness.json) states the difference; the manuscript does not; this stage measures it for the primary
   estimator on part Q's own data sets. It does NOT measure it for the C25, model-T or model-G calibrations (see
   Limits), unless Part A2 is run.
2. The paper's descriptions of the profile that the data prefer, a cusped core (shape exponent p = 1.28, robust
   stage) and a faint far component (model T; asymmetric about the footpoint in variant TEW, which the paper calls
   the right shape), were never used as truths for the headline Gaussian-core estimator. This stage calibrates it
   under each of those fitted descriptions, as fitted, not under a spliced hybrid (the draft's splice, model T's
   levels with p = 1.28, is a profile no fit produced, under which the far component is inert inside 180 degrees;
   it is dropped).

## Common definitions

Geometry: the primary inputs (435 eruptions, 1,015 rows, robust_model.primary()) with the estimated detection
limits of gate.tensors; eruptions never detected within 5,000 redraws are dropped as in conf/run_q.py
(real_data.subset on kept) and their count is reported per data set. Fit: each data set is fitted from all five
units of real_data.STARTS, each fit being real_data.fit_one through robust_model.frozen_fit, the lowest finite loss
kept, exactly as real_data.fit_best does for the real data ("best-of-five"). Validity: the chosen unit converged
with a finite loss, se(s1) finite and positive, no parameter on a bound other than real_data.HARMLESS. Declared:
valid and |s1/se| > 1.96. Every rate is reported over valid sets AND over all sets with invalid fits counted once
as declared and once as not declared; the valid share and the bounds hit are reported per part; if the valid share
in any part is below 0.95 the part is labelled "calibration failure under [truth]" and no size or coverage label is
attached. Gaps: A-plain, B and C use the primary gap 2.1924 (real_result.json z_gap); A-corrected uses the
de-projected gap returned by conf_model.projected_geo (2.1873, the stored rows' field), as part Q did. Every rate is
printed with its Wilson 95% interval; a rate near 8% carries about 2 points of uncertainty on 200 sets and about 3
on 100, and every bar applies to the point estimate, as in every earlier stage. Error rows are retried by rerunning
the same command (the store skips only non-error rows); CAL2_RESULT.json carries "attempted", "errors" and
"complete" per part and no rate is read unless complete is true or the shortfall is stated beside it. Monte Carlo
provenance (numpy, torch, Python versions) is written into CAL2_RESULT.json.

## Part A: the single-unit calibration of part Q, re-done as best-of-five on the SAME data sets

The 100 data sets of conf part Q are regenerated: robust_model.simulate_g with truth = the frozen primary theta
(real_result.json results.primary.theta, in the unit frame of the primary limits), s1 := 0, log p := ln 2, rng =
default_rng([26700, rep]), rep = 0..99, exactly the job index of conf/run_q.py; the set of regenerated reps must
equal the set of reps in the stored rows_q file (STOP otherwise). Regeneration check: rep 0 is fitted first and
alone; the shift-0 try of A-plain must reproduce the stored s1_uncorrected to |difference| <= 1e-5 and the stored se
to <= 1e-4 (same-unit GPU fits reproduce to about 1e-14; different units differ by up to 5e-7); outside these the
run STOPS and the owner is shown the numbers. The same check is a reported column for every later rep; a failing
set is excluded from the paired tables and named.
  A-plain      best-of-five on the uncorrected data (the headline estimator's size at the fitted noise)
  A-corrected  best-of-five after the part P-z de-projection (conf_model.projected_geo at lambda_min 30, z
               recomputed, base law at V_cat), as part Q did
Reported for each: declaration rate; median and 95% range of s1 and of the ratio; median bias; k_A = max(1, SD of
s1 over valid sets / median se) from Part A's own rows; the share of sets in which the best loss improves on the
shift-0 loss by more than 1e-6 (below that a tie is numerical noise; the five units of the primary fit differ in
loss by about 1e-10); the median and maximum loss improvement; the median and maximum |s1(five) - s1(shift 0)|; the
chosen unit per row (not summarised). Paired tables: two 2x2 tables, A-plain against the stored z_uncorrected flag
and A-corrected against the stored z flag, over sets valid in both fits; discordant sets listed with both z values.
From the five-unit A-corrected fits, replacing the corresponding single-unit numbers of tables/numbers.tex (QjRate,
QjRatePlain, QjRatioMed, QjShare, QjShareZ, QjNullZHi): the median ratio; the share of valid sets with ratio >=
1.1445 (the real P-z ratio) and with z >= 2.2015 (the real P-z z); the 2.5th, 95th and 97.5th percentiles of z.
Reading rules. The five-unit numbers are quoted as the calibration of the estimator as used in Section
sec:projection (part Q) only; the single-unit rates stay in the results table with the paired tables and the words
"single-unit, superseded". CONF_RULES part Q's registered rule is re-evaluated on the five-unit A-corrected rate
over valid sets: at most 0.15, reading (i) ("the published bound is conservative with respect to projection
errors", subject to the Precedence paragraph); above 0.15, reading (ii) (part P is a diagnostic that does not
qualify the bound); the reading that follows from the five-unit rate is the one the paper states, and if it
changes, the paper says so in one sentence. Size: if the five-unit A-plain rate exceeds 8% (stricter than the
estimator's registered 10% of PLAN.md rule A; chosen now; with 100 sets a true 5% size exceeds 8% about one time in
sixteen, so the bar errs toward calling the estimator over-sized), the paper states that at the fitted noise under
the Gaussian truth the headline estimator declares a width change in X% of null data sets against a nominal 5%,
and quotes beside the primary interval the interval widened by k_A; at or below 8% it states the measured rate and
that no widening is needed; k_A is reported either way. Sec 4's C4 numbers (sim_realnoise, seed 9000, 442
eruptions, its own limit calibration) are NOT replaced; Sec 4 gains the sentence "its data sets were fitted from one
unit; Part A measured the single-to-five-unit difference on part Q's null (median |delta s1| = .., maximum = ..)".

## Part A2 (run if compute allows after Parts A, B and C; otherwise the residual is written): the C25 calibration
## as used

The C25 null N0 (100 sets, rng = default_rng([23000, rep]) through c25/power.py's generator and scenario limits) is
refitted with the C25 estimator from all five units (the data shifted by each unit as c25/real_c25.py fit_at does),
lowest loss kept. Reported: c_five = max(1.96, 95th percentile of |z_late|), k_five = max(1, SD/median se), the
paired declarations against the stored single-start rows. Rule: the registered c = 1.96 and k = 1.087 stand;
c_five and k_five are reported beside them in Section sec:c25; if the real z = 2.55 is below c_five, the paper
states that the 2018-2023 declaration does not survive the estimator as used and the "unresolved" reading is
reinforced; otherwise that it survives. If A2 is not run, the paper and the register say: "the single-unit/five-unit
difference is measured for the primary estimator only; for C25, model T and model G it is not".

## Parts B1, B2, B4: size, bias and coverage of the headline estimator under the profiles the data fitted

Generator: simx/simulate_x.py (tested by simx/test_simx.py before any counted run, STOP on failure: at p = 2, dt = 0
it reproduces tail_model.simulate variant T with identical detection flags and |delta y| <= 1e-6, the EPS = 1e-6
deg^2 core regularisation of model G; with the far component off it reproduces robust_model.simulate_g exactly in
flags and to 1e-12 in y; at p = 2 with the far component off, variant V2). Truths, each with the core slope s1 := 0
and nothing else changed, all in the unit frame of the primary limits (no shift is applied to a0; the stored
vectors already carry a0 in that frame):
  B1  "the far component as fitted (model T)": tail_real_tail_result.json primary.theta, 15 parameters
      (a0 -0.3626, a1 1.9050, s0 -0.1464, offset20 -0.3417, log_tau_event 1.0125, log_tau_within -0.0200,
      log_centre_sd 3.0428, sc1 -0.4317, sc2 -0.7759, log_width_sd -1.3712, outlier_share 0.0192, t0 -9.9768,
      t1 1.6027, log_W 6.3969); p = 2, dt = 0. rng = default_rng([27000, rep]), rep = 0..199.
  B2  "the cusp as fitted (model G)": robust/rows_stage2.jsonl, variant "p free", shift 0.0 (loss 1687.5335964,
      within 2e-7 of the best unit's), 13 parameters (a0 0.204603, a1 1.728868, s0 -0.622381, offset20 -0.332354,
      log_tau_event 0.994950, log_tau_within -0.616145, log_centre_sd 3.104945, sc1 -0.362575, sc2 -0.632203,
      log_width_sd -1.476016, outlier_share 0.4 (its harmless upper bound), log_p 0.243223, p = 1.275353); far
      component off, dt = 0. rng = default_rng([27010, rep]), rep = 0..199.
  B4  "the asymmetric far component as fitted (variant TEW)": fpe/real_fpe_result.json TEW.best.theta, 16
      parameters (shift 0.0, a0 already in the catalog unit; log_W 4.5221 = 92 deg, dt +1.4026); p = 2.
      rng = default_rng([27020, rep]), rep = 0..199.
Pre-run check for every truth (before its counted sets): the overall detection share and the share by speed third
and 30-degree distance band are computed by simulation (20 practice sets, rng = default_rng([27190 + k, rep])) and
printed beside the observed table (overall 709 of 1,015 = 0.6985; the tail stage's detection_table); if the overall
share differs from the observed by more than 0.03, a0 is re-solved by bisection to the observed share (the tail
stage's method) and the change is recorded in this file as a revision before the counted run; the comparison is
reported in the paper. Each counted set is fitted best-of-five with the frozen Gaussian-core estimator.
Reported per truth: declaration rate r over valid sets (and over all sets, both ways); median and 95% range of s1
and of the ratio over 2.1924; the median bias b of s1 (truth 0); k_B = max(1, SD(s1) over valid sets / median se);
coverage of the truth (ratio 1.00) by three intervals on the same sets: nominal (= 1 - r by construction; reported
as such, not as a second check), k_B-widened, and bias-shifted (s1 - b +/- 1.96 se); the median a1, s0 and
WIDTH exp(s0), to show what a Gaussian fit does to level and width under each truth; the simulated detection count
against the real 709 of 1,015 (median and 95% range); the valid share and bounds hit.

## Part C: power under the far component as fitted

As B1 with s1 := 0.10 (the slope C4 reported under the Gaussian truth, 91%), 100 sets, rng = default_rng([27100,
rep]), rep = 0..99. Reported: power (declaration rate, with its Wilson interval), median s1, median ratio.

## Bars and reading rules for B and C (fixed now)

Size labels per truth, applied to the point estimate: r <= 8% "correctly sized" (nominal coverage >= 0.92);
8% < r <= 15% "mildly over-sized" (0.85 <= coverage < 0.92); r > 15% "over-sized" (coverage < 0.85). Bias label:
|b| <= 0.0096 (a third of the primary standard error 0.0287) "no material bias"; |b| > 0.0096 "biased", sign stated.
Consequences, written into Section sec:primary beside C1, into Section sec:limits and into the LEDGER row of C1,
whenever any truth's size label is not "correctly sized" or its bias label is "biased":
  "under [truth] the Gaussian-core estimator's slope is biased by b (n standard errors) and declares in r% of null
  sets; the bias-corrected pooled ratio is exp((0.0418 - b) x 2.192) with interval exp((0.0418 - b +/- 1.96 k_B x
  0.0287) x 2.192), reported beside the registered bound, which holds under the Gaussian profile", followed by one
  sentence naming the driver: spread if k_B > 1.1 and |b| <= 0.0096, bias if |b| > 0.0096 and k_B <= 1.1, both
  otherwise. A positive b is written as "under [truth] a Gaussian fit overstates s1 by b; the primary point estimate
  is not read as evidence of widening"; a negative b as "under [truth] a Gaussian fit understates s1 by |b|; the
  adjusted upper bound is the one to read". No other sentence about the sign is allowed. The measured coverages
  decide which interval the paper quotes beside the registered one: the first of (bias-shifted, k_B-widened) whose
  coverage is at least 0.85; if neither reaches 0.85, the paper states that the pooled core-width bound is not
  calibrated under that truth and quotes the model-T core ratio 0.88 (0.71 to 1.08) as the estimate under the far
  component. The headline statement's calibration is the WORST outcome across B1, B2 and B4. The registered
  verdict of C1 (not declared) is unchanged by this stage because it is a non-declaration; if a bias-corrected
  interval excludes 1.00 on either side the same sentence says so.
Power (Part C): reported as the number it is. If it is below 0.80 (the C25/C25T power bar; the confirmation held
s1 = 0.20 to 80% and only reported 0.10) or more than 10 points below C4's 91%, the Sec 4 sentence "would have been
found about nine times in ten" gains "under the Gaussian profile; under the far component as fitted about X times
in ten", Table tab_power gains the row, and the LEDGER row C4 is amended.

## Precedence for the clause "conservative with respect to projection" (identical paragraph in CONE_RULES.md)

The clause (05-results.tex sec:projection reading paragraph, 08-discussion.tex sec:limits, 09-conclusions.tex, and
00-abstract-long.tex if reinstated) survives only if ALL of: cal2 Part A's five-unit A-corrected declaration rate is
at most 0.15 (CONF_RULES part Q's rule re-evaluated); the cone Delta interval does not lie below 0; the part P and
threed directions are unchanged (all de-projections move the slope up or leave it). cal2 Part A is run and read
BEFORE the cone reading paragraph is written. If cal2 gives reading (ii), the clause is withdrawn and K4 and the
point-source regressions are labelled "diagnostic" in the table. If the clause falls on Delta alone (interval
containing 0 with Delta < 0), it is replaced in all places by "the de-projections do not agree on the direction;
the bound is stated at catalog speeds"; if the Delta interval lies below 0, by "the measured cone speeds move the
ratio down". 05-results.tex line "We state it here, in the abstract and in Section limits" is corrected whatever
happens: the live abstract does not carry it.

## Limits stated in advance

Synthetic only: nothing here says which profile the real data have. The truths are point estimates of fits the
paper calls report-only or descriptive: t1 = 1.60 has 95% interval -0.02 to 3.22 and failed the tail stage's power
gate; model T's W sits on its 600-degree bound (a flat floor); TEW's W sits 0.022 above its 90-degree lower bound
with se 0.91 and its dt has se 0.39 to 1.58 across units. Noise, levels and spreads come from the fits that produced
each truth; limits are fixed per row; no footpoint errors (the fpe stage showed they move p toward 2 and mimic a far
excess), no projection error in the speeds (cusp x projection untested); the 89 unknown-status cells are treated as
absent. Part A measures the single-to-five-unit difference for the 12-parameter primary estimator only, whose five
real starts agree to 1e-8 in s1; the C25 (behind the paper's only declared result), tail LR threshold (5.04), part G
and C4 calibrations stay single-unit unless A2 runs, and the paper labels each "single-unit fit" in the register.
With 100 sets a rate carries about 3 points of uncertainty, with 200 about 2. The coverage labels restate the size
bars for a truth of zero; the coverages that add information are those of the widened and bias-shifted intervals.

## Compute, order and locking

Practice (may change the code, never these rules): rng = default_rng([27090, rep]) for Part A's regeneration path
(reps 0..3, no stored pairing), [27190 + k, rep] for the pre-run detection-share sets of B1 (k = 0), B2 (1), B4 (2)
and C (3), [27290, rep] for a 4-set dry run of each part; plus simx/test_simx.py. The code (run_cal2.py,
CAL2_RULES.md, simx/simulate_x.py, simx/test_simx.py, robust/robust_model.py, tail/tail_model.py,
conf/conf_model.py, v2/model.py, v2/gate.py, v2/real_data.py, br_censored/model.py, rows.npz) is then hashed into
CAL2_CODE.sha256; run_cal2.py refuses to run on a mismatch of either hash; the store files are named by the code
hash (rows_A_<hash>.jsonl, rows_B1_, rows_B2_, rows_B4_, rows_C_, rows_A2_) so rows from another code version
cannot be appended. Every result file records an "inputs" block with the sha256 of conf/rows_q_*.jsonl,
paper_apj/results/real_result.json, tail_real_tail_result.json, robust/rows_stage2.jsonl and
fpe/real_fpe_result.json. Any revision after practice is appended to this file as a numbered revision before the
counted run. Order: Part A first (all GPUs); then B1, B2, B4, C (GPUs 1 to 4, two workers each); A2 last if run.
Estimated: A 1,000 single-unit fits, B 3,000, C 500, of about 40 s each at two workers per GPU; A2 about 500 C25
fits of 100 to 180 s. Before launch every GPU in CAL2_GPUS must show at least 8 GB free, else it is dropped from the
list. Outputs: CAL2_RESULT.json, copied to the paper's results/ as cal2_CAL2_RESULT.json with cal2_CAL2_RULES.md,
both added to results/MANIFEST.sha256; make_tables.py gains a Ca* block.
