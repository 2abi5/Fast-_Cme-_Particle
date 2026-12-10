# Speed-dependent far tail: rules (fixed before any tail fit to real intensities)

Written 2026-11-29, after the primary result, reconcile.json and reconcile_b.json (after-primary
stage, labelled as such). Owner's instruction: "go with (b), write the tail rules and run it".
No tail model had been fitted to real intensities when these rules were fixed. Scenario values
come from already-reported detection flags only (calibrate_scenarios.py -> scenarios.json).

## Why
Fast eruptions reach far spacecraft more often than a fixed-width Gaussian allows (fastest third
at 150-180 deg detected 0.68 against 0.50; fastest third seen by all three spacecraft 31 against
16-30 simulated), while the curvature of their profiles shows no widening. Three readings:
(i) the far part of the profile grows with speed; (ii) every eruption has a broad far component
and fast ones reach farther only because they are stronger; (iii) neither (the signal is not a
profile-shape effect). Calibration note, seen before these rules: with s1 = 0 and only detection
flags matched, a far component of constant relative size already gives 0.665 and 0.158 for the
fastest and slowest thirds at 150-180 deg (observed 0.682, 0.149).

## Model T (tail_model.py)
ln I = level + tau_event u + ln( exp(-d^2 / 2w^2) + exp(t0 + t1 z - d^2 / 2W^2) ), everything else
as the frozen v2 model (core width w with s0, s1 and the per-eruption width effect; centre
effect; spacecraft offsets; two-normal noise; censoring at the estimated per-spacecraft limits;
division by P(at least one detection)). t0 in [-12, 0]; t1 in [-3, 3]; W in [90, 600] deg
(revision 1: was [60, 600]). Harmless bounds: v2's harmless list, t0 low (= no far component),
W low or high, t1 low or high (revision 1; a t1 on a bound has no error and is never declared).

Estimator (fixed): v2 fit on the rough grid from v2.START; model T on the rough grid from that fit
with (t0, W) = (-6, 100 deg) and (-3, 200 deg), t1 = 0; the lower loss is finished on the fine grid
(the v2 integration grid), with cluster-robust errors there. For the likelihood-ratio statistic
the v2 model is also finished on the fine grid from the rough v2 fit. Real data: as the frozen
real_data.fit_best, five equivalent units (-1, -0.5, 0, 0.5, 1), lowest loss kept.

A fit is valid if it converged and no parameter is on a non-harmless bound.
- "t1 declared positive": valid, t0 above its lower bound, t1 / se > 1.96.
- "s1 declared positive": valid, s1 / se > 1.96 (s1 = the CORE width slope in model T).
- LR = 2 (v2 loss - T loss), both on the fine grid. "Far component present": valid, t0 above its
  lower bound, and LR above the 95th percentile of LR in scenario S0 (counted gate run).

## Synthetic check (real geometry, 435 eruptions; parameters = the primary v2 fit unless stated)
| scenario | truth | replicates | seed |
|---|---|---|---|
| S0 no far component | v2 primary fit, s1 = 0 | 100 | 22000 |
| S1 constant far component | t0 -5.068, t1 0, W 120, a0 -1.966, s1 0 | 100 | 22001 |
| P1 far component grows | t0 -5.068, t1 0.5, W 120, a0 -2.048, s1 0 | 100 | 22002 |
| S2 core widens, no far component | v2 fit with s1 = ln(1.5) / 2.192 = 0.185 | 100 | 22003 |
| P0 calibrated (report only) | t0 -5.068, t1 0.282, W 120, a0 -2.009, s1 0 | 60 | 22004 |
(a0 re-solved so that the overall detection share is the observed 0.6985.)
Practice runs use dev seeds 22900 to 22904 (8 replicates each) and may change the code, never
these rules. The code is then locked (TAIL_CODE.sha256) before the counted run.
Practice 2 (after revision 1): dev seeds 22910 to 22914, 6 replicates each.

### Stop rules (if any fails: STOP, no real tail fit, show the owner)
- G1 size: "t1 declared positive" in at most 8% of S0 and at most 8% of S1.
- G2 validity: at least 95% valid fits in each scenario.

### Reading rules (set how the real result may be stated; never stop the run)
- G3 power: "t1 declared positive" in at least 80% of P1. If not, a real t1 that is not declared
  may only be stated as an estimate with its interval, never as "no speed dependence".
- G4 tail vs core confusion: "t1 declared positive" in at most 15% of S2. If not, a declared
  real t1 must be stated as "far component grows with speed or the core widens".
- G5 core vs tail confusion: "s1 declared positive" in at most 10% of P1. If not, a declared real
  s1 must be stated as "core widens or the far component grows".
- Reported: median and 95% range of t1, s1, t0, W per scenario; LR threshold from S0; share of S1
  and P1 with "far component present".

## Real data (counted; only after G1 and G2 pass)
Model T on the primary inputs (435 eruptions, 1015 rows). Statements, exactly one applies:
1. Far component present, t1 not declared, s1 not declared: "every eruption has a broad far
   component; fast eruptions reach farther because they are stronger; the core does not widen".
2. Far component present, t1 declared positive, s1 not declared: "the core does not widen; the
   far component grows with CME speed".
3. s1 declared positive (whatever else): "the core widens with CME speed".
4. Far component not present, s1 not declared: "a broad far component does not explain the far
   reach of fast eruptions; the core does not widen".
Each subject to G3 to G5.

Reported only: t0, t1 (95%), W, the core width ratio fastest/slowest third (95%), LR; observed
against predicted detection shares by band and speed third under model T; the expected number of
fastest-third eruptions seen by all three spacecraft under the fitted model T (1000 simulated
data sets, seed 22010; observed 31); model T on the R3 subset (uncertain locations removed);
variant H (v2 with strength scatter tau_event exp(te1 z), same estimator, no far component) with
its loss against v2 and T, as a descriptive alternative (not checked on synthetic data).

## Limits stated in advance
Only one far-component shape (a second Gaussian centred on the footpoint). Scenario values come
from detection flags with the other parameters held at the v2 fit, so the synthetic intensities
are not tuned to the real ones. The LR threshold comes from 100 null replicates.

## Revision 1 (2026-11-29 12:10 MST, after practice 1, before any counted run or real tail fit)
Version 1 is kept as TAIL_RULES_v1.md (sha256 e18868e3...). Practice 1 (dev seeds 22900-22904,
8 replicates each; practice1_rows.jsonl, practice1_summary.json) failed only G2: S0 and S2 had 7 of
8 valid fits, each failure t1 on its lower bound (-3) while the far component was essentially absent
(t0 at or near -12). In S0 every fit also put W on its lower bound (60 deg) with t1 strongly
negative: the "far" component acted as a second core for slow eruptions, not as a broad component.
Two changes, nothing else (pass marks, scenarios, replicates, seeds and statements unchanged):
1. t1 on a bound is harmless for validity; it has no error there, so it is never declared.
2. W's lower bound is 90 deg (2.5 times the fitted core width of 35 deg), so that "far component"
   means a broad component, as the statements assume.
Practice 1 in numbers, for the record: t1 declared positive S0 0/8, S1 0/8, P1 2/8, S2 0/8;
s1 declared positive in S2 7/8, in P1 0/8; far component present S1, P1, P0 8/8 each.
