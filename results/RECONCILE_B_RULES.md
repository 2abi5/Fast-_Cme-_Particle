# Does our model predict the fitted-width answer? (rules fixed before running)

Written 2026-11-29, after reconcile.json (after-primary analysis, labelled as such).
No simulated approach B number had been computed when these rules were fixed.

## Question
Approach B (Richardson+2014; von Rosenvinge+2015) on our data gave a width ratio of 0.82
(0.62 to 1.08) from 46 eruptions seen by all three spacecraft (reconcile.json, part B).
Does the frozen primary fit, with the width held FIXED (s1 = 0), make approach B report
narrowing for faster CMEs? Expected mechanism: keeping only eruptions detected at all three
spacecraft favours weak (slow) eruptions whose far points happen to sit high, which flattens
their fitted Gaussians.

## Simulation (the generative form of model.event_log_likelihood)
- Geometry: the primary analysis inputs (435 eruptions, 1015 rows, the same spacecraft per
  eruption, the same z, speeds, footpoint shifts and longitudes).
- Parameters: theta of the primary fit in results/real_result.json, with s1 replaced as stated.
- Per eruption: strength effect tau_event * u, centre shift centre_sd * c, width effect
  exp(width_sd * w), with u, c, w independent standard normals. Width = WIDTH exp(s0 + s1 z)
  exp(width_sd w). Distance = wrap(shift - L - OFFSET - 20 offset20 - centre_sd c).
  Mean = SLOPE speed + a0 + a1 z + spacecraft offset (0, sc1, sc2 for L1, STEREO-A, STEREO-B)
  + tau_event u - distance^2 / (2 width^2).
- Noise per row: normal(0, tau_within) with probability 1 - outlier_share, else
  normal(0, 3 tau_within).
- Detection limits: the per-spacecraft limits the estimator uses on the real data (each
  spacecraft's weakest detection). A row is detected when its value is above its limit.
- Catalog selection: each eruption is redrawn until at least one spacecraft detects it, up to
  5000 draws; eruptions never detected are dropped and counted.

## Simulator check (must pass before any approach B number is read)
Over the fixed-width replicates, the share of replicates in which each row is detected is
compared with real_data.detection_shares at the same theta (the likelihood's own answer).
Pass: mean absolute difference over rows <= 0.015 and largest difference <= 0.06.
If it fails, the script stops before computing approach B; the fix is recorded and the check
is rerun with the next unused seed.

## Estimator (identical to reconcile.py part B)
Eruptions with exactly three rows, one per spacecraft, all detected. Nominal signed distance
wrap(shift - L - OFFSET). Exact three-point quadratic in distance for ln I; wrong curvature
(gamma >= 0) left out and counted. Ordinary least squares of ln w on z; ratio =
exp(slope * gap), with the gap between the subset's fastest and slowest z thirds.

## Runs
- Fixed width (s1 = 0): 2000 replicates, seed 21000 (unused before; checked 2026-11-29).
- Report only, truths with widening: ratios 1.10, 1.24, 1.50, 2.00 with
  s1 = ln(ratio) / 2.192 (the full-sample z gap), all else as fitted; 1000 replicates each,
  seeds 21001 to 21004.

## Rules (fixed width)
- **B1 consistent:** the observed ratio 0.817 lies inside the central 95% of the replicate ratios.
- **B2 biased:** the median replicate ratio is below 0.95, and so is the upper end of its 95%
  interval (bootstrap over replicates, 10,000 draws, seed 21000).
- Verdict, stated exactly:
  - B1 and B2: "explained: at fixed width approach B is expected to report narrowing
    (median ratio X), and 0.82 is a typical outcome".
  - B1 only: "consistent, not explained: approach B's answer is ordinary scatter around a
    ratio near 1; its narrowing is not a selection effect of this model".
  - not B1: "not consistent: our fitted model does not reproduce approach B's answer".

## Reported only
- Percentile of 0.817 among the fixed-width replicates.
- Per run: median and 2.5 to 97.5% range of the ratio, share of replicates with ratio
  <= 0.817, share with ratio < 1, median number of eruptions used (observed 46), median
  number left out for wrong curvature (observed 3), median of the median width (observed 38 deg),
  overall detection share (observed 709 / 1015), eruptions dropped by the selection.
- A2 (deterministic, no simulation): the beyond-90-degree detection gap (fastest minus slowest
  third) predicted by real_data.detection_shares when only s1 changes, at ratios 1.00, 1.10,
  1.24, 1.50, 2.00 (observed 0.469, 95% 0.355 to 0.576).

## Limits stated in advance
The simulation uses the point estimate of theta (no parameter uncertainty) and the fitted
near-normal noise; the real far tail of fast eruptions is heavier than the model's (reconcile.json
part A, 150 to 180 deg), and the real catalog's lower-limit values are not simulated.
