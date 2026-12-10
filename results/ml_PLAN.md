# Plan: top ML venue paper (NeurIPS / ICML)

Written 2026-11-29, after the real-data result (`../br_censored/v2/REAL_RESULT.md`).

## Claim

Interpretable, physics-structured neural networks trained on scientific catalogs can
learn **false mechanisms** when the catalog has detection limits (censoring) and
lists only detected events (selection). A training objective that models censoring,
selection and per-event variation removes the false mechanism, and an
identifiability test run before training says which mechanisms the data can
separate at all.

Case study: solar energetic particles at several spacecraft. Our own earlier
transformer, trained on detection flags, learned detection windows of 73, 98 and
153 degrees for slow, middle and fast eruptions: "faster eruptions spread wider".
The corrected likelihood on the real intensities gives a width ratio of 1.10
(0.97 to 1.24), while strength rises steeply with speed.

## Contributions to build

1. **Failure mode, shown with ground truth** (phase 1): on synthetic data with the
   real geometry and the real fitted noise, the flag-trained transformer reports
   widening when there is none. Also intensity-trained neural baselines with
   naive losses (detections only; censoring without selection).
2. **Theory** (phase 2): (a) at fixed physical width the detection extent grows
   like w * sqrt(2 (A - L)), so any spread read from detections tracks strength;
   (b) from detection flags alone, width is identified only jointly with the
   noise scale; censored values break this; (c) the bias from ignoring selection.
3. **Method** (phase 3): a physics-structured transformer whose outputs (per-event
   strength, width, centre) enter the censored, selection-corrected marginal
   likelihood, with random effects integrated numerically. Ablations of each
   component. Pre-set comparison with the parametric model on held-out,
   forward-in-time data, and synthetic recovery of nonlinear truths.
4. **Generality** (phase 4): a second domain or a released benchmark of censored,
   selection-biased multi-observer catalogs. Decided after phase 3.

## Rules of the road

- Every phase has pass marks fixed and hashed before it runs; failures are kept.
- The real-data primary result is frozen; new real-data analyses are labelled as
  made after seeing it. The sealed post-September-2025 sample stays sealed.
- Stop or pivot if phase 1 fails: then there is no failure mode to fix.

## Honest risks

- Censored and truncated likelihoods with random effects are classical
  statistics; the ML contribution must come from the failure mode in neural
  models, the identifiability test and the neural method, not the likelihood.
- Our earlier transformer did not beat simple models on accuracy; the method's
  value may be correctness rather than accuracy, which some reviewers discount.
- One domain may be judged too narrow for a main track.

## Status 2026-11-29

- Phase 1 PASSED all three fixed rules (PHASE1_RESULT.md): with no width change the
  flag-trained transformer reports fast/slow ratio 1.73 (1.53 to 2.02) in 100 of 100
  data sets; the corrected likelihood gives 0.99 (declares 8%); with a real change
  (true ratio about 1.55) it gives 1.54 and declares 100%.
- Phase 1b PASSED (PHASE1B_RESULT.md): fitting detected values only reverses the
  bias (0.58 when the truth is 1.0, 0.76 when it is 1.55); censoring without the
  selection correction is close under no change (0.96) but too small under a real
  one (1.21).
- Real-noise check of the corrected method: size 6%, power 91% at slope 0.10.
- Phase 3b FAILED its fixed rule Q1 (PHASE3B_RESULT.md): on real held-out years the
  network forecasts worse than the straight-line model fitted on all training years
  (-0.090 per eruption, 95% -0.155 to -0.027). Most of the gap is the 20% held out
  for early stopping in small training sets (77 to 377 eruptions); the network's own
  corrections add nothing (-0.035, -0.098 to +0.024). The speed terms do help
  (+0.100 over the base law). The network trained on all real eruptions learns a
  width ratio of 1.05. Consequence: the paper cannot claim better real-data accuracy.
- Phase 3c FAILED its fixed rule Q2 (PHASE3C_RESULT.md): refitting on all training
  years for the early-stopped number of steps still forecasts worse than the
  straight-line model (-0.052, 95% -0.123 to +0.014). Early stopping chose 0 steps
  in 2 of 6 blocks; wherever the network moved, held-out years got worse.
  Conclusion: on 435 real eruptions the neural corrections add no forecasting value;
  the paper's contribution must rest on the failure mode, the identifiability
  analysis and the corrected objective, not on neural accuracy.
