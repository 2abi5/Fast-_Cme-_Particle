# Model T on a resolved integration grid: rules (addendum closing part A3 of the ref stage)

Written 2026-12-09 and locked before any fit. AFTER-PRIMARY STAGE; report only, except as rule 2 below allows.

## Why

Part A3 of the ref stage registered a refit of model T on the finer grid and was never implemented, so it never
ran; the gap is recorded in that stage's deviations. It matters because part A found two different things on the
frozen grid of 23 strength nodes: for the primary fit the integral is resolved (the width slope moves by 0.000086
when the strength axis is doubled), while for model C25T the frozen grid misintegrates by 3.25 in loss AND the
counted fit turned out to be an optimum of the coarse quadrature rather than of the likelihood. Model T sits
between them: part A1 measured its loss at the stored theta as 1683.1548 on the frozen grid and 1683.1392 on the
doubled one, a difference of 0.0156, with a worst per-eruption change of 1.1%. What part A1 cannot say is whether
the stored theta is still the optimum when the integral is resolved, which is exactly how the C25T problem showed
itself. Model T supplies the far component, the pooled core ratio the abstract now quotes and the truth of the
calibration scenarios, so the question is worth closing.

## Fits

Grid G1 = model.even_grid(45, 61, 45, span 4.5, radius 4.5), as in part A.
  T1 (registered A3): the tail-stage estimator (tail_model.estimate, variant T, with_v2_fine as real_tail runs it)
      at the stored unit, shift 0.5, on G1.
  T5 (report only): the same from all five equivalent units of real_data.STARTS, lowest finite loss kept, as the
      counted stage ran it.
Reported for each: theta, standard errors, loss, the chosen unit, convergence, the bounds hit, the core width slope
s1 and the core width ratio over the gap 2.192; and, for comparison, the stored frozen-grid values (loss
1683.1547763072158, s1 -0.060602, se 0.048329, core ratio 0.8756) and the stored theta's loss on G1 (1683.139159,
from results/ref_A_RESULT.json).

## Reading rules

1. OPTIMUM CHECK, the question part A1 could not answer. If the best G1 loss is not below the stored theta's loss
   on G1 (1683.139159) by more than 0.01, the stored fit is also an optimum of the resolved likelihood and the
   paper says so. If it is lower by more than 0.01, the stored fit is an optimum of the coarse quadrature, as
   model C25T's was, and rule 2 applies.
2. If rule 1 finds a better optimum, every model-T number the paper quotes is recomputed from the G1 fit under a
   further addendum written before that recomputation, and the deviation is recorded; nothing is silently replaced.
3. GRID SENSITIVITY, on |delta s1| between the G1 fit and the stored fit, with the bars of part A2 rescaled to
   model T's own standard error of 0.048329: at most 0.0048 (a tenth) means the grid resolves model T's width
   slope and the paper reports the measured shift; 0.0048 to 0.0242 (half) means the shift is reported beside the
   stored value; above 0.0242 the G1 value is the one quoted, under rule 2's addendum.
4. Whatever the outcome, T1's and T5's losses and slopes are reported in the appendix paragraph that carries part A.

## What this stage cannot do

It tests one finer grid, chosen because part A's convergence sequence for model C25T was flat from 33 nodes on; it
does not establish that 45 nodes resolve every model. It does not re-run model T's synthetic study, so the far
component's declaration threshold and the calibration scenarios keep the grid they were computed on.

## Compute and locking

Before any fit this file is hashed to TMG_RULES.sha256 and the code to TMG_CODE.sha256; run_tmg.py refuses to run
unless both match. One worker per GPU; six fits of a few minutes each. Output: TMG_RESULT.json, copied to the
paper as results/tmg_TMG_RESULT.json with the rules file, both added to results/MANIFEST.sha256, and read by
scripts/make_tables.py for the numbers the appendix quotes.
