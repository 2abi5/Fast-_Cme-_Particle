# Sensitivity of the width result to the profile's far tails (rules fixed before running)

Written 2026-11-29, after the primary result (an after-primary analysis, labelled as such).
Reason: the fit check showed more detections than predicted 135-180 degrees from the
footpoint (0.337 against 0.286) and fewer at 45-90 (0.788 against 0.829), so the Gaussian
profile may be too thin in its tails. Does the width conclusion depend on them?

Method: the frozen estimator (real_data.fit_best, five starts) on the real sample, keeping
only spacecraft cases whose nominal distance from the footpoint, |wrap(shift - L - OFFSET)|,
is below a cut. Eruptions left without a detection are dropped (a geometry-based
exclusion, so the selection correction stays valid). Cuts: 135 and 90 degrees.

Reading, fixed now: the width result is called sensitive to the tails if either cut
declares a width change (|s1/se| > 1.96), or if either fit is not interpretable.
Otherwise C1 is reported as holding without the far tails. Both s1 values and intervals
are reported in every case.
