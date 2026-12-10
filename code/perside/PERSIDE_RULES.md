# Per-side extent and reach, with a calibration of the side-asymmetric fit: rules

Written 2026-12-04 after the fpe stage (variant TEW), revised the same day from an adversarial review of the draft
(PERSIDE_RULES_DRAFT.md, kept), and locked BEFORE any per-side quantity or calibration set is computed.
AFTER-PRIMARY STAGE; functionals of a stored fit plus a synthetic calibration; every number is report only.
Owner's instruction (2026-12-04): fix the dimensions whose fixes read "stated, not solved"; the readiness record
names "the per-side extent remain[s] undone" (experimental_completeness). The contribution dimension cannot be
raised by this stage: its demotion of C28/C29 was executed on 2026-12-04 and stands.

## Why

Variant TEW of the fpe stage estimated a side difference in the far amplitude, dt = +1.40 (standard error 0.51 in
the fitted unit, 0.39 to 1.58 across equivalent units; likelihood ratio 19.0 on one degree of freedom against model
T; report only, no registered test). The extent ladder and the reach decomposition of Section sec:extent were
computed from the symmetric model T, whose single amplitude is a compromise between two different numbers. This
stage computes the extent and the reach on each side, and, because the TEW fit was never validated on synthetic
data, calibrates "asymmetry declared" under symmetric truths and measures the coverage of the per-side intervals
under the asymmetric truth.

## Inputs

The stored TEW best fit: fpe/real_fpe_result.json, TEW.best.theta, 16 parameters, shift 0.0; real_fpe.py restores a0
by th[0] -= shift before storing, so the stored vector is in the catalog unit (ln I / UNIT, UNIT = 1e-3), which at
shift 0.0 coincides with the fitted unit. Its cluster-robust covariance is recomputed by
fpe_model.sandwich_cov(theta_fit, data, fine, "EW") ("EW" is the fpe code's name for variant TEW; the likelihood
is fpe_model.log_terms_ew), with theta_fit = theta (shift 0.0), on data, fine = v2.on_device(
real_data.estimator_inputs(plan['primary'], 0.0), device), plan from test_tail.real_inputs(), exactly as
real_fpe.inputs_at does. STOP rules before anything else: -sum(log_terms_ew(theta_fit, data, fine)) must reproduce
TEW.best.loss = 1673.675621144994 to 1e-6; the recomputed standard errors must reproduce TEW.best.se on all 16
parameters to 1e-3 relative; the median of data['limit'] must equal ln 0.1 + shift to 1e-9. Free parameters: at the
stored theta no parameter is on a bound (TEW.best.problem_bounds and harmless_bounds are empty), so all 16 are free
(fpe_model.free_indices); log_W = 4.5221 lies 0.022 above its lower bound ln 90 = 4.4998 with se 0.91, so about half
the draws fall below the bound and are clipped to W = 90 degrees; the clipped share at each bound of log_W and dt is
reported beside every interval, and no alternative treatment (holding log_W, reflecting or truncating) is run.
Only TEW.best (shift 0.0) is evaluated for intervals; the thetas of the other four units enter only the UNIT RANGE
report below and no per-side number from them may be quoted as "the" result.

## Quantities (the fpe definitions, evaluated on each side)

Signed distance d = wrap(shift - L - OFFSET - 20 offset20) as in the TEW likelihood; side + is d > 0, side - is
d < 0. Mean profile on side s: g_s(d; z) = exp(-d^2 / 2 w(z)^2) + exp(t0 + s dt + t1 z) exp(-d^2 / 2 W^2), d >= 0,
evaluated at each third's MEAN z and mean CME speed, the fpe constants study.SLOW = (z -1.114237, 492.4138 km/s)
and study.FAST = (z 1.078178, 1474.3611 km/s) (the cut points z <= -0.406179 and z > 0.510264 define membership
only), with the per-eruption effects at zero (the median eruption) and the reference spacecraft (craft 0).
1. EXTENT E_q(s, z): the d in [0, 180] where g_s(d; z) / g_s(0; z) = q, q in {0.5, 0.1, 0.01, 1e-3, 1e-4};
   censored at 180 when the profile never falls to q (reported, never hidden); the fast/slow ratio per side.
   CORE-DETERMINED rungs: for each side, third and q, f_q(s, z) = far(E_q) / g_s(E_q), the far component's share of
   the profile at the extent, is reported; a rung is core-determined when f_q < 0.1 on BOTH sides at both thirds.
   The core-only extent (fpe_model.extent with core_only=True, side-independent) and |E_q(s) - E_q^core| are
   reported as columns. Only at core-determined rungs may the fast/slow ratio be read as the core-width ratio; the
   shallowest q at which either side is not core-determined is named in the text. The far amplitudes exp(t0 + s dt
   + t1 z) at both thirds are reported beside the ladder.
2. REACH A(s, z, V): the d in [0, 180] where ln I_s(d; z, V) = ln 0.1 = -2.302585, the fpe threshold in the
   catalog unit, the unit of the stored limits and of the stored theta (the value -1.80 belongs to the model-T fit
   at shift 0.5 and is not used); the fpe decomposition (full, level only, core only, floor only) on each side.
3. BETWEEN SIDES, per third: A(+) - A(-) in degrees and E_q(+) / E_q(-) at each q, computed WITHIN each parameter
   draw (the same draw on both sides) before percentiles are taken.
4. UNIT RANGE (report only): every per-side and between-side point estimate is also evaluated at the stored theta
   of each of the other four TEW units (TEW.starts), with each fit's convergence flag (two did not converge), and
   the range is reported.
Censoring: every per-side reach and extent carries its 180-degree flag; for A(+) - A(-) and E_q(+) / E_q(-) the
output records the share of draws censored on each side; when the point estimate on either side is censored the
difference or ratio is reported as a bound ("at least" or "at most", with 180 inserted) and its interval is
labelled "from clipped draws"; a reach with the footpoint intensity below the limit (peak_below) is 0, "below the
limit at the footpoint". The paper quotes a bound as a bound.
Intervals: 20,000 draws, rng = numpy.random.default_rng([27300, 1]), via fpe_model.draws(theta, cov, free, 20000,
rng, "EW") (multivariate normal, method 'eigh'), clipped to the EW bounds; 2.5th and 97.5th percentiles; the same
draws serve every quantity. Labels and widening come from the calibration below, not from the symmetric model's
study; until the calibration is complete, every interval is "not calibrated for this model (raw percentiles)".

## Calibration (counted before any real per-side value is read; the real geometry, 435 eruptions, 1,015 rows,
## the primary limits of gate.tensors)

Generator: simx/simulate_x.py (shared with the cal2 stage, tests in simx/test_simx.py, STOP on failure). Estimator:
exactly the real_fpe.py chain at the single unit shift 0.0: tail_model.estimate(data, rough, fine, "T",
with_v2_fine=False) then fpe_model.estimate_ew(data, rough, fine, theta_T), so that every replicate yields the
TEW theta, se, loss and the model-T loss (LR = 2 (loss_T - loss_EW)).
  E0  truth = the stored model-T primary fit (tail_real_tail_result.json primary.theta; p = 2, dt = 0): 60 sets,
      rng = default_rng([27400, rep]), rep = 0..59. The null of "asymmetry declared".
  E1  truth = the stored TEW best fit (p = 2, dt = +1.4026): 60 sets, rng = default_rng([27401, rep]), rep = 0..59.
      Coverage under the asymmetric truth.
  E20 truth = the model-T primary fit with an independent per-row footpoint error of sd 20 degrees
      (fpe_model.perturb, the fpe stage's artefact scenario), dt = 0: 30 sets, rng = default_rng([27402, rep]),
      rep = 0..29. Whether footpoint errors manufacture a side difference.
Reported: in E0 and E20 the share of sets with |dt/se| > 1.96 and the 95th percentile of LR against T (the null
calibration of "asymmetry declared"; the symmetric far-component declaration needed a threshold of 5.04 rather than
3.84); in E1 the coverage of the nominal 95% intervals of A(+) - A(-) at the fastest third, of E_0.001(+)/E_0.001(-)
at the fastest third and of dt, the medians and 95% ranges of dt, t0, t1 and W, the share of fits with log_W on
its lower bound; validity (converged, finite se of dt) in every scenario. Labels by the fpe X6 thresholds on the
E1 coverage of A(+) - A(-) at the fastest third: at least 0.92 "calibrated", 0.85 to 0.92 "approximate (coverage
c)", below 0.85 "not calibrated (coverage c)" with the point estimates standing; k = max(1, SD of the point
estimates across E1 / (median half-width / 1.96)) for the reach difference and for the extent ratio at q = 1e-3,
applied as real_fpe.widen does (about the point estimate; ratios in log space) whenever the label is not
"calibrated". Stop rule: at least 95% valid fits in E0 and E1, else the real per-side intervals are not computed
and the stage reports the calibration only.

## Statements (exactly one of each kind applies; written into the paper with the numbers)

Asymmetry (from E0): (N1) the real LR 19.0 exceeds E0's 95th percentile and the real |dt/se| exceeds 1.96 in
fewer than 5% of E0 sets: "the side difference exceeds what a symmetric far component produces in 95% of
synthetic data sets; it is a declaration at the nominal level, under a model whose far component sits on its width
bound"; (N2) otherwise: "the side difference is within what a symmetric far component produces; the asymmetry is
not declared". E20 is reported in the same sentence: "footpoint errors of 20 degrees produce |dt/se| > 1.96 in X%
of sets". Under (N2) the per-side numbers are reported as a sensitivity analysis of Section sec:extent, not as
two sides of the Sun.
Core-width conclusion per side: at core-determined rungs "the extent ratio restates the core-width ratio"; at the
others "on side s the far component shapes the extent already at q = ..., where the fast/slow ratio is R_s
(interval)". If at any q >= 1e-3 on either side the fast/slow extent ratio's widened interval lies wholly above 1,
Section sec:extent's sentences "The shape does not widen at any depth we can measure" and "The far component
matters, then, about four decades below the peak, and not above" are replaced by: "The core does not widen. On the
side where the far component is stronger, the fastest third's profile extends farther than the slowest below
q = X, because the far component there is larger and grows with speed (t1 = ..., not declared); this is the far
component, not the core, under a fit whose asymmetry is [declared at the nominal level / not declared]".
Reach per side, per third: (R1) both uncensored: "the median eruption of the fastest third is detectable out to
A(+) on one side and A(-) on the other"; (R2) one censored: "on the stronger side it is detectable at every
longitude (reach >= 180 degrees); the difference between the sides is at least X degrees", derived rows printed
with >=; (R3) both censored: "both sides reach 180 degrees; no difference is measurable"; (R4) peak_below on a
side: "below the limit at the footpoint".
Between sides (uncensored case): (S1) the interval of A(+) - A(-) excludes 0: "the fastest third's reach differs
between the sides by D (interval), under a fit whose asymmetry is [N1/N2 wording]"; (S2) includes 0: "the per-side
reaches are A+ and A-; their difference (interval) is not resolved by this fit; the symmetric reach of Table
tab:reach stands as the reported value". With dt > 0 the point estimate has A(+) >= A(-) by monotonicity; the
question is the size.
Units: (U1) the sign of A(+) - A(-) at the fastest third is the same at all five TEW units: the range is reported;
(U2) otherwise: "the between-side difference is not robust to the equivalent unit and is not reported as a number".
First censored rung, per side, fastest third: (D1) no rung censored on either side: "both per-side profiles fall to
1e-4 of their peak within 180 degrees"; (D2) the same first q on both sides: "the far component holds the profile
up at q = ... on both sides"; (D3) shallower on one side: "on the stronger side the far component matters at
q = q_s, on the other at q = q_o (or at no rung down to 1e-4)". When E_q is censored on one side the ratio
E_q(+)/E_q(-) is a bound; when both are censored it is not reported.
East or west: side + is d > 0, i.e. shift - L > OFFSET + 20 offset20: the observer's Parker footpoint (shift
degrees west of the observer) lies west of the best-connected longitude, so the SOURCE LIES EAST OF THE FOOTPOINT;
side - has the source west of the footpoint. This mapping rests on the inventory's documented convention (relative
longitude = flare minus observer, positive west, ADDENDUM.md items 3 and 4) and on the frozen definition of d
(br_censored/model.py connection_distance). It may be written into the paper ONLY if the cone stage's sign
confirmation passed (cone_match.json: r > 0 and the registered sign wins); otherwise the sides stay "+" and "-".
The paper never writes that the asymmetry is established; it writes (N1) or (N2).

## Limits stated in advance

(a) Every per-side quantity conditions on a model the paper does not claim is right; under (N2) they are a
sensitivity analysis of Section sec:extent. (b) W sits 0.022 log units above the 90-degree bound set in FPE rev. 1
to keep the far component broad, with se 0.91: about half the draws are clipped there, so every far-dependent
interval is one-sided in W and is as much a property of the bound as of the data. (c) The two sides share W and t1
by construction; only the amplitude differs; the profile has a step of exp(2 dt) at d = 0. (d) "Side" is defined
relative to the fitted connection longitude OFFSET + 20 offset20 (offset20 = -0.51, se 0.12), itself uncertain by
about 2.4 degrees. (e) The coverage study has 60 sets per scenario (the fpe precedent for F0), so a coverage of 0.92
carries about 3.5 points of uncertainty. (f) The calibration uses the real geometry, fixed limits, no projection
error and no unknown-status cells. (g) The direction naming depends on another stage's empirical check. (h) The
asymmetry's physical reading (Van Hollebeke 1975; Cane 1988; Dalla 2025 are directional) is attempted only under
(N1) and only if the side is named.

## Compute, order and locking

Before the counted run this file is hashed (PERSIDE_RULES.sha256), the code is hashed (PERSIDE_CODE.sha256:
run_perside.py, calib_perside.py, test_perside.py, PERSIDE_RULES.md, fpe/fpe_model.py, fpe/study.py,
fpe/real_fpe_result.json, fpe/study_confirm_summary.json, tail/tail_model.py, tail/test_tail.py,
simx/simulate_x.py, v2/real_data.py, v2/model.py, v2/gate.py, br_censored/model.py), and run_perside.py and
calib_perside.py refuse to run unless both match and test_perside.py passes. Until then the code may change, never
these rules. Before locking, run_perside.py may be exercised only on model_T.theta_fit of real_fpe_result.json with
dt = 0 appended, where both sides must reproduce the stored model_T extent, reach and reach_diff point values to
1e-6, and on synthetic thetas, never on TEW.best.theta for intervals (a smoke test on 2026-12-04 before the draft
review printed the point extent at q = 1e-4 for the fastest third on each side, 180 censored and 150.3 degrees, and
nothing else; recorded here). Order: after the cone match step (sign confirmation) and after cal2 Part A has
started; the calibration runs on GPUs 5 to 7, one worker each (CALIB_GPUS), the model-T and EW fits taking about
90 s and 160 to 265 s per set; the per-side run needs one GPU for the covariance (about a minute). Every result
file records an "inputs" block with the sha256 of real_fpe_result.json, study_confirm_summary.json,
tail_real_tail_result.json and cone/match.json. Outputs: CALIB_RESULT.json and PERSIDE_RESULT.json, copied to the
paper's results/ as perside_CALIB_RESULT.json, perside_PERSIDE_RESULT.json and perside_PERSIDE_RULES.md, each added
to results/MANIFEST.sha256; make_tables.py gains a Ps* block and writes tables/tab_perside.tex; the per-side panel
goes into Appendix B ("Extent and reach") with the statements above, Section sec:extent gains at most two
sentences, and Table tab:reach a footnote; the register gains one row (after-primary count + 1). readiness.json is
not edited by this stage.
