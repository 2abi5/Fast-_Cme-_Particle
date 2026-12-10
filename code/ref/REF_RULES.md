# Referee checks: quadrature, random detection limits, added-observer censoring, early-period bias: rules

Written 2026-12-09, after a referee report on the 2026-12-04 manuscript, and locked BEFORE any computation of this
stage. AFTER-PRIMARY STAGE; every number is report only. Four parts, each answering one numbered request of that
report. Nothing here may change a registered verdict; what it may change is a calibration statement, and part A may
change which fit is quoted, under the rule stated there.

## Part A: does the fixed integration grid resolve the integral at the real noise?

Why. The three per-eruption effects are integrated on an evenly spaced grid of NODES = (23, 61, 45) nodes within a
radius of 4.5 standard units (model.even_grid), so the spacing in the strength effect is 9/22 = 0.409. Appendix B
reports that this grid moves s1 by at most 0.0004 against reference grids of about 104,000 and 187,000 nodes, but
that check was run during development, where tau_event/tau_within = 1.15/0.69 = 1.67. The real data give
2.73/1.00 = 2.73, so the conditional spread of the strength effect is narrower and the same spacing samples the
integrand less finely; for an eruption with K detections it is about [1 + K (tau_e/tau)^2]^(-1/2), 0.21 at K = 3.

Grids (all through model.even_grid, span 4.5):
  G0 = (23, 61, 45), radius 4.5   the frozen grid, the one every reported estimate uses
  G1 = (45, 61, 45), radius 4.5   the strength axis doubled
  G2 = (45, 121, 89), radius 4.5  all three axes doubled
  G3 = (23, 61, 45), radius 5.5   the truncation radius widened
Computations, in this order:
 A1. At the STORED theta of the primary fit, of model T and of model C25T, recompute the per-eruption log
     likelihood on each grid and report: the total loss on each grid; the largest per-eruption difference from G0,
     as max_e |exp(ll_G1(e) - ll_G0(e)) - 1|, for G1, G2 and G3; and the number of nodes each grid leaves after
     the radius cut. No refit: this isolates quadrature from the optimizer.
 A2. Refit the primary on the real data with G1 and with G2, from all five equivalent units with the lowest finite
     loss kept, exactly as the frozen estimator does on G0, and report s1, its standard error, the chosen unit and
     the loss against the frozen fit (s1 = +0.0418, se = 0.0287, loss 1697.76850760).
 A3. Report the same refit for model T on G1 (15 parameters, the tail-stage estimator at the stored unit).
Reading rules, on |delta s1| = |s1(G1) - s1(G0)| from A2, and likewise for G2:
  (A-i)  at most 0.0029 (a tenth of the primary standard error): "the frozen grid resolves the integral at the
         real noise", with the measured delta and the per-eruption figure of A1; Appendix B gains that number.
  (A-ii) 0.0029 to 0.0144 (half a standard error): "the grid moves s1 by delta, less than half a standard error";
         the frozen value remains the quoted estimate and the finer-grid value is reported beside it in Sec 5.1
         and Appendix B.
  (A-iii) above 0.0144: "the frozen grid does not resolve the integral at the real noise"; the finer-grid refit
         becomes the quoted primary estimate, the frozen one is reported beside it, every downstream number that
         depends on the primary theta is flagged as computed on G0, and the deviation is recorded in the register.
  Whatever the outcome, A1's per-eruption figures and A2's losses are reported.

## Part B: random event-to-event detection limits

Why. Each spacecraft's censoring threshold is its weakest detection over 15 years. If the true threshold varies
between events, that sample minimum estimates the quiet tail of the threshold distribution rather than a typical
threshold, so the censored term over-constrains typical non-detections. The validation suite tested constant,
once-stepped and speed-dependent limits, never random event-to-event variation.

Design. Truth = the frozen primary theta with s1 := 0 and the core exponent p = 2 (robust_model.simulate_g, the
generator of the earlier null calibrations). For each data set the per-row true limit is L_ej = l_j + e_ej with
e_ej ~ N(0, sigma_L^2) independent per (eruption, spacecraft) row, l_j the stored per-spacecraft limit;
sigma_L = 0.3 and 0.6 in natural-log units (that is, thresholds typically a factor 1.35 and 1.8 either way).
100 data sets each, rng = numpy.random.default_rng([27500, rep]) for 0.3 and ([27510, rep]) for 0.6, rep 0..99.
Each data set is then fitted by the frozen estimator exactly as the real data are: the limit it uses is the one
gate.tensors estimates from that data set's own weakest detection per spacecraft, not the true L_ej.
Reported per sigma_L: the share of valid fits; the declaration rate with its Wilson 95% interval; the median and
95% range of s1 and of the ratio over the gap 2.1924; the median bias; k = max(1, SD(s1)/median se); the nominal
and bias-shifted coverage of the truth; and, as the mechanism, the median difference between the estimated limit
and the mean true limit per spacecraft.
Reading rules. If the declaration rate at either sigma_L exceeds 10% (the estimator's registered size bar, PLAN.md
rule A), the paper states that random event-to-event limits inflate the size to that value and names the
sample-minimum threshold as a bias source with the measured sign and size, in Sec 4 and the limitations;
at or below 10% it states the measured rates and that the mechanism does not inflate the size at these amplitudes.
Either way the measured limit gap is reported. No verdict changes.

## Part C: the added observers' censoring level

Why. For Solar Orbiter and Parker Solar Probe non-detections the censoring limit is the catalog's listed pre-event
background, while the catalog's own criterion for a detection is a significant increase above that background, so
the limit may sit below the level at which a detection would have been called, and those non-detections lie
preferentially at large connection angles.

Design. The counted fits of model C25 and of model C25T are repeated with the added rows' NON-DETECTION limits
raised by ln 2 and by ln 3 (a factor 2 and 3 in intensity); detections keep their values and their limits, and no
primary row changes. Five equivalent units, lowest finite loss kept, started from the counted theta, exactly as
the counted fits did (real_c25.fit_best, real_c25t equivalent).
Reported per raise and per model: s1_late, its standard error, z, the late ratio with the stage's registered
widening factor, the loss, the chosen unit, any parameter on a bound, and the number of added non-detections whose
raised limit now exceeds a detected value at the same spacecraft (a consistency count, reported, not an exclusion).
Reading rules. For C25: if |z| stays above the registered c = 1.96 under both raises, "the declared widening of
2018-2023 does not rest on the level at which the added non-detections are censored"; if it falls below under
either, "the declaration depends on that level", and the already-registered reading of 2018-2023 as unresolved is
reinforced in Sec 7 and the conclusions. For C25T the late core ratio is reported for both raises beside the
counted 0.93 (0.54 to 1.61) and is described, not tested.

## Part D: the Gaussian-core bias on the headline (2009-2017) geometry

Why. The calibration of 2026-12-04 measured the Gaussian-core estimator's upward bias under the fitted profiles on
the pooled 2009-2023 geometry, while the registered rules make 2009-2017 the headline, where the observers were
spread more widely. The bias of the headline estimator is therefore not yet measured, and the companion interval
quoted beside the pooled bound conditions on the pooled geometry.

Design. Truth = the stored model-T fit (15 parameters) with s1 := 0, simulated through simx/simulate_x.py on the
2009-2017 eruptions only (the pre-set R5 early subset; real_data.subset on year <= 2017) with that subset's own
limits, and fitted on that subset by the frozen Gaussian-core estimator from all five units, lowest loss kept.
200 data sets, rng = numpy.random.default_rng([27520, rep]), rep 0..199. Validity as the primary fit defines it.
Reported: the share of valid fits; the declaration rate with its Wilson interval; the median and 95% range of s1
and of the ratio over the early gap; the median bias b; k; the nominal, k-widened and bias-shifted coverage of the
truth; and the early bound's bias-corrected companion, exp((s1_early - b +/- 1.96 k se_early) * gap_early), with
s1_early, se_early and gap_early taken from the stored R5 2009-2017 fit.
Reading rules. The size and bias labels of the 2026-12-04 calibration apply unchanged (size at most 8% correctly
sized, 8 to 15% mildly over-sized, above 15% over-sized; |b| at most 0.0096 no material bias). The early
companion replaces the pooled companion wherever the paper quotes a companion for the 2009-2017 bound, including
the abstract; the pooled companion stays with the pooled bound. If the early bias is smaller than the pooled one,
the paper says so in one sentence, because it is evidence that the wider observer separation of 2009-2017 makes
the headline estimator less sensitive to the profile's far part.

## What this stage cannot do (stated before any number)

Part A tests the quadrature of the model as written; it says nothing about the model's form. Part B varies the
threshold randomly and independently of the event, which is the simplest departure and not the only one; a
threshold correlated with the event's own background, or with the solar cycle, is not simulated. Part C raises the
added limits by a fixed factor; the true per-event detection threshold of a significant-increase criterion is not
known and is not recoverable from the published catalog. Part D uses the same model-T truth as the pooled
calibration and so inherits its conditioning on t1 = 1.60; it does not propagate the far component's uncertainty,
which is why the joint model-T fit remains the number the paper quotes for the profile the data prefer.

## Compute and locking

Before any computation this file is hashed to REF_RULES.sha256 and the code to REF_CODE.sha256; run_ref.py refuses
to run unless both match. Practice, which may change the code but never these rules, uses rng seeds [27590, rep]
and four replicates per part. GPUs: REF_GPUS (default 1,2,3,4,5,6,7), REF_PER_GPU (default 2); every GPU must show
at least 8 GB free, and part A runs one worker at a time because grid G2 is large. Rows go to resumable JSONL
stores named by the code hash. Every result file carries an "inputs" block with the sha256 of real_result.json,
tail_real_tail_result.json, c25_real_result.json, c25t_real_result.json and rows.npz. Outputs: REF_RESULT.json,
copied to the paper as results/ref_REF_RESULT.json with ref_REF_RULES.md, both added to results/MANIFEST.sha256;
scripts/make_tables.py gains an Rf* block. No number of this stage is typed into the paper by hand.
