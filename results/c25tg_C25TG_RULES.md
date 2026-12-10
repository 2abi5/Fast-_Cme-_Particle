# Model C25T on a resolved integration grid: rules

Written 2026-12-09 after part A of the ref stage, and locked before any fit of this stage. AFTER-PRIMARY STAGE;
report only, except that it may replace the C25T numbers the paper quotes, under the rule below.

## Why

Part A of the ref stage measured the integration grid's quadrature error at the stored fits. For the primary fit
it is negligible (the width slope moves by 0.000086 when the strength axis is doubled) and for model T and model
C25 it is small (losses move by 0.016 and 0.024). For model C25T it is not: at the stored theta the loss moves
from 1755.5500 on the frozen grid of 23 strength nodes to 1758.7959 on 45 nodes, and a convergence sequence at
23, 29, 33, 45 and 65 nodes gives 1755.5500, 1759.0949, 1758.8143, 1758.7959 and 1758.8052, so the refined values
agree with each other to about 0.02 while the frozen grid is low by about 3.25. Model C25T has eruptions seen by
up to five spacecraft, where the conditional spread of the strength effect is narrowest and a fixed node spacing
samples it least well; this is the mechanism the referee named and the model they named.
A single-unit diagnostic refit then showed that the FITTED parameters are nearly grid-independent (s1_late
+0.0066 on the frozen grid against +0.0028 on the doubled one, core ratios 1.015 and 1.006), but that the stored
solution is not an optimum of the better-integrated likelihood: on 45 nodes the stored theta gives 1758.796 while
a plain refit reaches 1755.843. The stored C25T fit therefore exploits the coarse grid's error, and every number
the paper takes from it is grid-dependent.

## Grid

G1 = model.even_grid(45, 61, 45, span 4.5, radius 4.5), 60,705 nodes after the cut. Chosen because the
convergence sequence above is flat from 33 nodes on, so 45 resolves the integral, and because its row-by-node
tensors fit in 16 GB for this model's 1,073 rows. No other grid is fitted.

## Fits

The C25T family exactly as the counted stage ran it (c25t_model.estimate from c25t's own start grid, the five
equivalent units of real_data.STARTS, the lowest finite loss kept, each fit started as real_c25t started it),
with G1 in place of the frozen grid:
  full                        all parameters free
  E1 (s1_late = 0, t1 = 0)    both slopes fixed
  E2 (t1 = 0)                 the far slope fixed
  E3 (s1_late = 0)            the core slope fixed
  profile t1 = -1.0, 0.8, 1.6, 2.4 and profile s1_late = 0.08, 0.159, 0.24   for the trade-off figure
Reported for each: theta, standard errors, loss, the chosen unit, validity, the bounds hit, and the likelihood
ratio against the full fit; and for the full fit the late core ratio with the C25T stage's registered widening
factor and its calibrated interval.

## Reading rules (fixed now)

1. Whichever fit of each kind has the lowest finite loss on G1 replaces the stored one wherever the paper quotes
   a C25T number: the late core ratio of Section 7.3, the likelihood ratios of Section 7.3.4, Figure 6(b) and the
   C25T row of the late-period table. The frozen-grid numbers are reported beside them, once, with the measured
   loss discrepancy, so a reader can see what the grid did.
2. The C25T stage's registered classification of the late period (its four outcomes, from which the paper's
   "unresolved" reading follows) is re-evaluated on the G1 fits by that stage's own rule, unchanged. Whatever it
   gives is what the paper says. If it changes, the paper states the change in one sentence in Section 7.3 and in
   the conclusions, and the register records that a reported classification moved because of the grid.
3. If any G1 fit is invalid or ends on a non-harmless bound, it is reported as invalid and not interpreted, and
   the stored fit of that kind stays with the note that its grid is not resolved.
4. Nothing in this stage touches the primary fit, model T, model C25 or the headline bound: part A measured their
   grids as adequate, and no number of theirs is recomputed here.

## What this stage cannot do

It does not revisit the synthetic study that calibrated C25T's declaration rates (the 28% and 35% over-sizing
figures), which was run on the frozen grid; those remain as they are, and the paper says so. It does not search
for other optima beyond the five equivalent units the counted stage used. It cannot say whether any other model
of the paper has a grid-dependent optimum that the stored-theta check of part A would not reveal.

## Compute and locking

Before any fit this file is hashed to C25TG_RULES.sha256 and the code to C25TG_CODE.sha256; run_c25tg.py refuses
to run unless both match. One worker per GPU (the fits are large), GPUS from C25TG_GPUS (default 1,2,3,4,5,6,7);
rows go to a resumable JSONL named by the code hash. Estimated 55 fits of about 230 s, under an hour on seven
GPUs. Outputs: C25TG_RESULT.json, copied to the paper as results/c25tg_C25TG_RESULT.json with the rules file,
both added to results/MANIFEST.sha256; scripts/make_tables.py reads the new file for every C25T macro it already
defines, so no number is typed by hand.
