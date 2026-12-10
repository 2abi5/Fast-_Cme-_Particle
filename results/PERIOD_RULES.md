# Does the width slope differ between 2009-2017 and 2018-2023? (rules fixed before running)

Written 2026-11-29, after the primary result. Reason: the report-only R5 fits disagree
(width ratio 1.04 for 2009-2017, 1.72 for 2018-2023), but the late fit ends with the outlier
share on its bound, a within-event noise of 0.37 (1.00 overall), a standard error of 0.029
where the simulation check gives about 0.065 for that subset, and observers whose footpoints
are a median 18 degrees apart in 2021-2023 (148 in 2009-2014). Separate fits let the noise
model differ by period; this test shares it.

**Joint model.** Strength a = a0_p + a1_p z and log width s = s0_p + s1_p z, with p = early
(eruption year 2017 or before) or late (2018 or after). Everything else is shared: footpoint
offset, event and within-event noise, centre and width spread, outlier share, spacecraft
levels, the frozen bounds, the detection limits, the selection correction and the grid.
Fitted by L-BFGS-B (rough then fine grid, float64) from five equivalent units on the real
data, one start in the simulation. Eruption-clustered sandwich errors, bound parameters held
fixed (as in the frozen code).

**Statistic.** D = s1_late - s1_early. A period difference is declared if |D / se(D)| > 1.96.

**Calibration (synthetic, seed 14000, real geometry, every nuisance at the real primary fit
as in sim_realnoise.py):** 100 data sets with no width slope in either period (false
difference rate), and 100 with s1 = 0.20 in the late period only (power).

**Reading, fixed now:**
- If the calibration false rate is above 10%: the test is unreliable; report inconclusive.
- Else, if the real D is declared: report evidence that the width-speed slope differs
  between the periods, with both slopes and their intervals, and qualify the pooled result.
- Else: report no evidence of a period difference once the noise model is shared, with
  the late-period slope and its interval from the joint fit.
