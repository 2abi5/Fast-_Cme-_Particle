# Reproducing both earlier approaches on our data (rules fixed before running)

Written 2026-11-29, after the primary result (after-primary analyses, labelled as such).
Distances are nominal: |wrap(shift - L - OFFSET)| in degrees, from the frozen geometry.
Speed thirds are the eruptions' z thirds, as in real_data.width_ratio.

## A. The detection-based approach (as in Kihara+2020, Richardson+2026)
Observed detection share by distance band (0-30, 30-60, 60-90, 90-120, 120-150, 150-180
degrees) for the slowest and fastest thirds of eruptions, with 95% Wilson intervals.
Prediction at a FIXED width: the frozen primary fit with s1 set to 0, the probability of a
detection given that the eruption is in the sample (real_data.detection_shares).

Key quantity: share detected beyond 90 degrees, fastest third minus slowest third.
**Rule A:** the widening in detection statistics is explained by strength at fixed width if
the predicted difference lies inside the 95% interval of the observed difference (bootstrap
over eruptions, 10,000 draws, seed 20261129).

## B. The fitted-width approach (as in Richardson+2014, von Rosenvinge+2015)
Eruptions detected by all three spacecraft. For each, the exact three-point Gaussian in
nominal distance, ln I = A - (d - c)^2 / (2 w^2); eruptions whose three points give no
Gaussian (curvature of the wrong sign) are counted and left out. Then ordinary least squares
of ln w on z, with a 95% bootstrap interval over eruptions (10,000 draws, seed 20261129),
converted to a fastest/slowest-third ratio with this subset's z gap, and the correlation of w
with CME speed (as reported by Richardson+2014).
**Reported only:** slope, interval, ratio, correlation, number of eruptions used and left out.
