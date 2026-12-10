# Can width be told apart from strength? Synthetic gate

Written 2026-11-27 before any run. **Synthetic intensities only.** Real geometry
and CME speeds; no real particle intensity is read.

## Model: Bruno and Richardson as the base, with corrections

From Bruno and Richardson (2021, arXiv 2101.04234), peak intensities at 25 MeV,
equatorial form, natural logarithms:

    footpoint shift S : Parker spiral from 2.5 solar radii (their Eqs. 15-16),
                        equatorial rotation 2.972 microrad/s
    peak offset       : 33.8 - 5.11 ln(25) = 17.4 deg  (footpoint west of the CME)
    base width        : 40.5 - 0.52 ln(25) = 38.8 deg
    speed slope       : 0.00255 * 2.5^0.0901 per km/s, in the strength only

For spacecraft j of eruption e, with L the source longitude relative to it:

    d_j      = wrap(S_j - L_j - 17.4 - offset)
    ln I_j   = slope * V_e + a(e) - d_j^2 / (2 [38.8 exp(s(e))]^2) + u_e + noise

`a(e)` is a correction to strength, `s(e)` to width. With both zero (and offset
zero) this is their longitude and speed law. `u_e` is shared by all spacecraft of
an eruption. A non-detection means ln I below the limit. Because the catalog lists
only eruptions detected somewhere, each eruption's likelihood is divided by the
chance of at least one detection. `u_e` is integrated numerically.

The source longitude and one catalog speed stand in for their CME direction and
DONKI speed.

## Gate (parametric version first)

a(e) = a0 + a1 z, s(e) = s0 + s1 z, with z the standardized ln speed. If a
correct parametric model cannot separate a1 from s1, a transformer cannot.

Test for a width change: likelihood ratio for s1 = 0. The cut-off is the 95th
percentile of that ratio under scenario H0 (the same size data).

| Scenario | Truth |
|---|---|
| H0 | the base law exactly (a1 = 0, s1 = 0) |
| H1 | width grows with speed: s1 = 0.20 (about 1.55 times from slow to fast third) |
| H2 | strength grows faster than the base law, width does not: a1 = 0.50 |
| H3 | as H0, plus a centre shift per eruption, normal(0, 20 deg), not in the model |

Assumed noise: shared effect SD 1.15 (0.5 dex), per-spacecraft SD 0.69 (0.3 dex).
The detection limit is set so that about 71% of kept observations are detections,
and is treated as known. 200 data sets per scenario, seed 20261127.

Two estimators: **intensity** (values for detections, limits for non-detections)
and **detection only** (yes or no).

## Rules, for the intensity estimator

- G1: H1 power at least 80%.
- G2: H2 false width-change rate at most 10%.
- G3: H3 false width-change rate at most 15%.
- G4: median estimate of s1 in H1 within 0.07 of 0.20.

All four must pass before a transformer is built on this likelihood or any real
intensity is considered. A pass would not show the method works on real data:
thresholds differ by instrument and background, and the noise values are assumed.
