# C25TS: the counted synthetic study of model C25T re-run on the resolved grid G1

Addendum to `../c25t/C25T_RULES.md` (sha256 in `../c25t/C25T_RULES.sha256`) and to
`../c25tg/C25TG_RULES.md`. Written and hashed 2026-12-09, before any fit of this stage.

## Why this stage exists

The counted synthetic study of stage c25t (`study_confirm_summary.json`, 2026-11-30) ran every fit on the
frozen integration grid `gate.integration_grid()` = `even_grid(23, 61, 45)`. The referee check of the
quadrature (stage `ref`, part A) measured that this grid misintegrates model C25T by 3.25 in loss, and the
real fit was therefore refitted on the resolved grid G1 = `even_grid(45, 61, 45)` in stage c25tg, where its
registered class moved from "neither" to "far only". That class was read against thresholds (c_s, c_t) and
widening factors (k_s, k_t) calibrated on the coarse grid: the bar and the quantity measured against it come
from two different quadratures. The paper states this as an open caveat (Section 6, "Two cautions").

This stage removes the caveat by re-running the counted study on G1, so that the thresholds and the real fit
share one quadrature.

## Fixed before any fit of this stage: everything except the grid

Identical to stage c25t, by reuse of its code and inputs:

- the design: the same eruptions, observers and added-observer rows (`c25_inputs.primary`, `added_geometry`);
- the truths: E1 (0, 0), E2 (s1_late = 0.159, t1 = 0), E3 (0, 1.603), E4 (0.159, 1.603), with the far
  component's t0 = -9.977 and W = 600 deg;
- the per-scenario SolO and PSP detection limits of `../c25t/calib.json`, reused byte-identical (its sha256 is
  recorded in `C25TS_INPUTS.sha256`). The calibration is NOT re-run: `calibrate` is refused by this stage's
  runner, because re-calibrating would change the design and not only the quadrature;
- the seeds and counts of the counted run: E1 seed 24000 x 100 data sets, E2 24001 x 60, E3 24002 x 60,
  E4 24003 x 60, 280 in all, each data set simulated from the same seed pair [seed, replicate];
- the estimator, its bounds, its start grid `gate.start_grid()` = `even_grid(15, 41, 17)`, and the C25-model
  fits of the E1 and E3 data sets that measure how often a model without a far component declares a late
  widening;
- the summary rule: c_s and c_t are the 95th percentiles of z_s and z_t over the valid E1 fits, each floored
  at 1.96; k_s and k_t are the standard deviation of the E1 estimates over the median standard error, each
  floored at 1;
- the two stop rules: S1, the valid share is at least 0.95 in every scenario; S2, the median bias of s1_late
  is at most 0.04 in absolute value in E1 and E3;
- the four reading rules: D1, the core slope is declared in at least 80% of E2 data sets; D2, the far slope in
  at least 80% of E3; D3, the core slope is declared in at most 15% of E3; D4, the far slope in at most 15%
  of E2;
- the four statements of `C25T_RULES.md` and the class-to-statement map (core only -> 1, far only -> 2,
  both -> 3, neither -> 4), with their fixed wording, including the opening clause "In a follow-up analysis of
  observations already examined (not independent confirmation)".

## The one change

Every fit of this study integrates over G1 = `even_grid(45, 61, 45)`, the same span (4.5) and radius (4.5) as
the frozen grid and the same grid stage c25tg used for the real fit, in place of `gate.integration_grid()`.
This applies to the C25T fits and to the C25-model fits alike. `study_g1.py` is a copy of `../c25t/study.py`
whose only substantive change is that swap; `DIFF.txt` holds the full diff and is part of the locked code.

## Declared before the run

1. If S1 or S2 fails on G1, this stage reports a calibration only. No statement about the real fit may be
   made from it, the paper keeps the c25tg reading with its caveat, and the failure is reported in the paper.
2. If S1 and S2 pass, the real fit of stage c25tg is re-read against the G1 thresholds exactly as
   `C25T_RULES.md` prescribes, from the z values already in `../c25tg/C25TG_REAL_RESULT.json`. No value of
   the real fit is re-estimated in this stage and no real value is read for the first time here.
3. The class that re-reading gives selects one of the four fixed statements, and that class and statement
   supersede the coarse-grid reading wherever the paper states them. If the class is not "far only", the
   paper's Section 6 and its conclusions change to the superseding statement, against this paper's
   convenience if need be.
4. The qualifications that `C25T_RULES.md` attaches to the statements are re-evaluated with the G1 values of
   D1 to D4: in particular, statement 2 is qualified if the core slope is found too rarely in E2 (D1 fails) or
   if a core slope is too often read as a far slope (D4 fails).
5. Every power and share the paper quotes from the synthetic study (the E2 core power, the E1 and E3 shares in
   which model C25 declares a late widening, the class shares of Table 6 and Figure 6a) is taken from the G1
   study once it is complete, and the coarse-grid values are reported beside them where they differ.
6. The headline of the paper (the early-period width bound and the detection-sensitivity reconciliation) does
   not depend on this stage, by the precedence rule already registered in `C25_RULES.md`: a declared late
   widening restricts the width bound to the early period, which is where the abstract and the conclusions
   already put it. This stage cannot move the headline, whichever way it comes out.

## What may not change

No new scenario, no change of seeds or counts, no change to the estimator, its bounds or its start grid, no
re-calibration of the detection limits, no re-reading of any real quantity, and no change to the four
statements. The practice phase (seeds 24900-24903, 5 data sets each) exists to check that the code runs on
this grid; nothing from it may be reported.

## Record

`C25TS_CODE.sha256` is locked before the counted run and the runner refuses to start the counted phase if the
code differs. Any departure from these rules is written to `DEVIATIONS.md` with the time it happened and what
was done, as in the earlier stages.
