# Development log (practice seeds only; cannot decide any rule)

## Round 1 (seed 1000, 100 data sets per scenario) - model_round1.py
Per-eruption centre shift, spacecraft offsets, cluster-robust errors.
False width change: N0 .03, N1 .03, N2 .05, N3 .08, **N4 .23**, N5 .06, N6 .05, N7 .07, **N8 .44**.
Power: P1 1.00 (median s1 .200), P2 .99 (median s1 **.126**).
Diagnosis: random per-eruption width is not modelled. With selection on
detection, it produces a negative speed slope in width (N4 -0.022, N8 -0.034).

## Round 2
Change: add a random per-eruption log-width effect (third quadrature dimension),
inside the same selection correction.
Integration: 12 x 15 x 7 nodes (the centre dimension was limiting; error 0.50 -> 0.005).

## Round 3 (seed 1000, 100 data sets per scenario) - model_round3.py, gate_round3.py
Round 2 result: false width change N4 .188, N6 .125, N8 .219 (dev2.log).
Diagnosis: the integration grid was too coarse, mainly in the width direction.
Eruptions seen far from the footpoint have a sharp likelihood in width.
Against a 104k-node reference (checked against a 187k-node one: they agree to
0.0001), the round-2 grid moved s1 by up to 0.113 and GH 20x23x13 by up to
0.118, about six standard errors. The earlier unit test only bounded the total
log likelihood and passed anyway.
Change (numerics only; model, test statistic and pass marks unchanged): evenly
spaced 23 x 61 x 45 grid cut at radius 4.5 (largest s1 shift 0.0004 on the same
cases). Each fit starts from a 15 x 41 x 17 solution. Runs on GPUs; every fit is
saved as it finishes. New test: test_grid_does_not_move_the_width_slope (fails
on the round-2 grid, passes now).
Same 80 data sets as the round-2 error check (seed 2000): false width change
N4 .000, N8 .075; spread of s1 matches the reported error.

Round 3 full result (seed 1000, 100 per scenario, dev3.log): 1 of 1200 fits not
converged. False width change: N0 .02, N1 .05, N2 .05, N3 .07, N4 .07,
**N5 .12**, N6 .04, N7 .09, **N8 .11**. Power P1 1.00 (median s1 .202),
P2 1.00 (median s1 .190). **Not frozen.**
The same data sets gave N5 .03 in round 2, so the old grid had hidden this.
Two different problems (mean and SD of s1/se, null truth):
N5 -0.52 and 1.08 (a lean, from the heavy-tailed noise: N0 differs only in the
noise and has no lean); N7 -0.14 and 1.12; N8 -0.08 and 1.22 (errors too small).
Next: 300 new data sets each for N5, N7, N8 (seed 3000, dev3_extra.log).

300 new data sets each (seed 3000, dev3_extra.log), pooled with seed 1000 (400):
N5 .095 (95% .070-.128), lean -0.43 +/- 0.05; N7 .050; N8 .090, spread of s1/se
1.17. Still not frozen. Working threshold for freezing (stricter than, and not a
change to, the 10% rule): practice rates of about .08 or lower, because a true
rate of .09 passes the 500-set test only 81% of the time and .10 only 54%.

## Round 4 (planned change)
Reason: the heavy-tailed noise gives s1 a lean in N5.
Change: within-spacecraft noise becomes a mix of two normals: share 1 - e with
SD tau, share e with SD 3 tau; e estimated in [0.001, 0.4]. This is not the
Student t used to simulate N5. The change is prompted by a simulated nuisance,
which limits what passing that scenario shows.
Files: model_round4.py, gate_round4.py. 13 tests pass. About 8 GB GPU memory per
fit, so one process per GPU. Also fixed: the file of saved fits is now named with
a fingerprint of code and input data, so a changed version cannot silently reuse
old fits (no earlier result was affected: each had started a new file).
Same 100 N5 data sets as round 3: false width change .12 -> .07, mean of s1/se
-0.52 -> -0.16, paired change in s1 +0.0046 +/- 0.0007, learned outlier share
(median) .062.

Round 4 full result (seed 1000, 100 per scenario, dev4.log): 1200 of 1200
converged. False width change: N0 .02, N1 .05, N2 .05, N3 .07, N4 .07, N5 .07,
N6 .04, N7 .09, **N8 .14** (.11 in round 3 on the same sets; 3 sets differ net).
Power P1 1.00 (median s1 .202), P2 1.00 (.189), P_small 1.00 (.102). Not frozen.
Cause of N8's excess spread: the hidden per-spacecraft detection limits. Their
three values (re-drawn from the seeds) explain R^2 .26 of s1/se over 400 round-3
N8 sets (chance 95th percentile .019) and .36 over the 100 round-4 sets; with
that part removed the spread of s1/se falls from 1.17 to 1.00 and from 1.28 to
1.03. In N6 (limits only) the same R^2 is about .06.

## Round 5 (planned change)
The estimator is no longer told one common detection limit. It estimates each
spacecraft's limit as that spacecraft's weakest detected value. Real instruments
also differ, so real data need this too. Prompted by a simulated nuisance.
Files: model_round5.py, gate_round5.py. 14 tests pass.
Same 100 N8 data sets as round 4: false width change .14 -> .06 (95% about
.03-.12), spread of s1/se 1.28 -> 1.07, share explained by the hidden limits
.36 -> .07. Mean of s1/se -0.10 -> -0.21.

Round 5 full result (seed 1000, 100 per scenario, dev5.log): 1200 of 1200
converged. False width change: N0 .02, N1 .04, N2 .04, N3 .06, N4 .06, N5 .07,
N6 .03, N7 .08, N8 .06. Power P1 1.00 (median s1 .202), P2 1.00 (.182),
P_small 1.00 (.102). Against round 4 on the same sets the mean of s1/se moved
down by about .03 to .11 (N0 -.05 +/- .005): a small effect of estimating the
limits. A larger lean seen in a partial N0 summary was not a like-for-like
comparison.

## Check on unused practice data before freezing (seed 4000)
Rule written before the run, with the code unchanged from round 5: 200 new data
sets for each of N0 to N8 and 100 for each of P1 and P2. Freeze only if every
null has a false width change of .08 or lower, P1 and P2 are detected at least
.80 of the time, and their median s1 is within .07 of .20. Otherwise do not
freeze; investigate and record.

Result of that check (dev5_new4000.log, 2,000 fits, 1 not converged: N3 #27, no
width change declared): false width change N0 .060, N1 .060, N2 .035, N3 .070,
N4 .040, N5 .080 (16 of 200), N6 .060, N7 .050, N8 .065. Power P1 1.00 (median
s1 .205), P2 1.00 (.180). **The freeze rule is met.**

## Frozen for confirmation (2026-11-27)
Code is round 5, unchanged. Hashes in code.sha256. Tests: 14 pass. Seed 20261128
had not been used. One run, 500 data sets per scenario; it alone decides rules A
to D of PLAN.md. If the run is interrupted, the same command resumes the missing
fits; each data set depends only on the seed, scenario and number. A fit that
does not converge is counted as it comes out.

Interruption: the confirmation run ended without a result about 02:56 on 2026-11-28 with 5119 of 6000 fits saved. No error in confirm.log; cause unknown. Saved lines checked (readable, no duplicates; scores not read); all hashes match. Resumed detached with the same code, seed and command at 02:57, 881 fits.

Confirmation finished 2026-11-28 03:59: all four rules pass. See CONFIRMATION_RESULT.md.
