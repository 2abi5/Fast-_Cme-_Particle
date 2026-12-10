# Cone-model (DONKI) CME speeds: rules  [DRAFT, not yet locked]

Written 2026-12-04, after the threed stage (THREED_RESULT.json) and before any matching or fit of this stage.
AFTER-PRIMARY STAGE on data already examined; every number is report only. Owner's instruction (2026-12-04):
fix the three dimensions whose fixes read "stated, not solved"; for this one, "the matched-subset analysis
still cannot separate projection from deceleration".

## Why

The threed stage replaced the catalog's plane-of-sky speeds with HELCATS HIGeoCAT speeds fitted to STEREO
Heliospheric Imager tracks. Those speeds are measured beyond the corona (tens of solar radii and more) and
include deceleration, so the median ratio 0.89 of de-projected to catalog speed mixes two things: the
geometric projection of a plane-of-sky measurement and the slowing of the CME between the coronagraph and
the Heliospheric Imager fields. The paper says so and cannot separate them. A cone-model fit to coronagraph
images measures a de-projected speed at the SAME heights as the catalog's plane-of-sky speed, so the
difference between cone and catalog speed is projection (plus method), and the difference between the
Heliospheric Imager speed and the cone speed is deceleration (plus method). This stage adds the cone speeds.

## Source

CCMC DONKI "CME Analysis" records, retrieved 2026-12-04 from https://ccmc.gsfc.nasa.gov/DONKI/WS/get/CMEAnalysis
in 60-day windows from 2009-01-01 to 2023-12-31 with mostAccurateOnly=false, speed=0, halfAngle=0; 92 raw
JSON files, 6,479 analyses of 5,296 CMEs, sha256 of every file in data/donki_raw/MANIFEST.json. The raw files
are never edited. Fields used: associatedCMEID, associatedCMEstartTime (first appearance in the coronagraph
field), isMostAccurate, speed (cone-model, km/s), longitude and latitude (Stonyhurst/HEEQ, Earth at 0;
[AUTHOR CHECK] confirm against the DONKI documentation, the same check the TEW convention already carries),
halfAngle (cone half-width, degrees), type, catalog, measurementTechnique, speedMeasuredAtHeight,
submissionTime. DONKI starts in 2010, so the 2 eruptions of 2009 cannot match.

## Matching (fixed before any fit)

For each of the 435 eruptions, with the anchor time from the inventory (observations.csv, anchor_utc, the
catalog's solar-event hour), exactly as the threed stage did:
- candidates are analyses with isMostAccurate true, a parseable associatedCMEstartTime, speed > 0 and a
  longitude;
- the CME start time must lie within 4 hours of the anchor (primary window; 2 and 6 hours reported as
  sensitivity);
- where the eruption has a near-Earth row, |wrap(longitude_DONKI - lambda_E)| <= 60 degrees, lambda_E the
  source longitude relative to Earth from that row (conf_model.earth_longitude); for eruptions with no
  near-Earth row the direction test is skipped (28 eruptions in the threed stage);
- among the surviving CMEs the one nearest in time wins; where that CME carries more than one most-accurate
  analysis (125 of 5,296 CMEs do), its speed is the median of their speeds and its half-angle the median of
  theirs, and the spread between them is reported as an empirical uncertainty.
Reported: how many eruptions match in each window; how many candidates the direction test removes; the
distribution of |CME start - anchor|; the years and speed thirds the matched subset covers against the full
sample (the threed subset was biased to fast eruptions: 23% of the slowest third, 54% of the fastest); the
distribution of speedMeasuredAtHeight and measurementTechnique among matches; and the intersection with the
threed match (eruptions with both a cone and a Heliospheric Imager speed).

## Fits (the frozen v2 estimator, five equivalent units, lowest loss kept)

All on the MATCHED SUBSET, so that the speed source is the only thing that changes:
  K1  catalog speeds (the control)
  K2  cone speed in z only, the base-law term at the catalog speed (PRIMARY comparison with K1)
  K3  cone speed in both z and the base-law term
  K4  the part P point-source de-projection (lambda_min = 30 degrees, z only) on the same subset (report only)
On the INTERSECTION with the threed match (eruptions that have both speeds), z only, report only:
  J1  catalog speeds        J2  cone speeds        J3  Heliospheric Imager SSE speeds
Half-angle split (report only), on the matched subset divided at the MEDIAN cone half-angle of the matched
eruptions (the cut is the median so that both halves have the same size; the fixed cut of 45 degrees is
reported as well):
  H1  narrow half, catalog speeds     H2  narrow half, cone speeds
  H3  wide half, catalog speeds       H4  wide half, cone speeds
Reported for every fit: s1, its standard error, z, the width ratio over the thirds of that fit's own z with
its own gap, a1, the loss, the chosen unit, and any parameter on a bound. A fit that does not converge or
ends on a non-harmless bound is reported as invalid and is not interpreted.

## Diagnostics (report only, computed from the matched rows, no fit)

- Pearson correlation of ln V_cat and ln V_cone; median V_cone / V_cat with a 95% bootstrap interval over
  eruptions (10,000 draws, seed 20261204).
- PROJECTION: regression of ln(V_cone / V_cat) on ln sin|lambda_E| over matched eruptions with a near-Earth
  row, |lambda_E| clipped to [5, 175] degrees as in the threed stage. A pure plane-of-sky projection of a
  radial point source gives slope -1; no longitude dependence gives 0.
- DECELERATION: on the intersection, median V_SSE / V_cone with a 95% bootstrap interval, and the regression
  of ln(V_SSE / V_cone) on ln sin|lambda_E| (expected near 0 if deceleration does not depend on where the
  source sits).
- The same two regressions with V_cat replaced by the point-source-corrected speed (part P, lambda_min 30),
  so the paper can say how much of the catalog's longitude dependence that crude correction removes.

## Reading rules (fixed now; one of these is what the paper may say)

For the primary comparison (K1 against K2), the same four outcomes the threed stage registered:
  (a) K2 declares (|s1/se| > 1.96) and K1 does not: de-projected speeds show a width change that the
      plane-of-sky speeds hide; the paper reports a declared width-speed dependence on the matched subset
      under cone speeds, as an after-primary, report-only result, in Section 5.5, the abstract and the
      conclusions, and the pooled bound's status as "conservative with respect to projection" is replaced by
      that statement.
  (b) neither declares: cone-model speeds do not uncover a width change; the bound stands and the
      "conservative with respect to projection" statement stands if ratio(K2) >= ratio(K1), and is withdrawn
      (replaced by "projection does not change the bound") if ratio(K2) < ratio(K1).
  (c) both declare: the matched subset itself shows a widening, whatever the speed source; the paper
      reports it as a property of the matched (brighter, faster) eruptions and compares the subset's K1 with
      the full sample's primary fit.
  (d) K1 declares and K2 does not: the plane-of-sky speeds show a change that cone speeds do not; projection
      in the catalog speed is then the likelier source of the subset's slope, stated as such.
A fifth outcome, invalid K1 or K2, is reported as "the stage could not be read" with the reason.
For the diagnostics:
  - the projection slope is reported with its interval and read as the fraction of a pure projection it
    represents (slope / -1); "consistent with pure projection" only if -1 lies inside its 95% interval,
    "no measurable longitude dependence" only if 0 does;
  - the deceleration ratio is reported with its interval; "deceleration is measurable" only if the interval
    excludes 1.
The paper's sentence "the matched-subset analysis cannot separate projection from deceleration" is replaced
by the two measured numbers (projection slope, deceleration ratio) whatever they are.
Half-angle fits are described, not tested: no statement about a difference between the halves is made unless
both halves' fits are valid and their s1 estimates differ by more than 1.96 times the root-sum-square of
their standard errors, in which case "the width-speed slope differs between narrow and wide CMEs at the
nominal 5% level in this report-only split" may be written, with the caveat that the split was one of two
(median, 45 degrees) and nothing is adjusted for that.

## What this stage cannot do (to be stated)

DONKI speeds come from several analysts and techniques (SWPC_CAT, StereoCAT) over 14 years; they are
operational products, not a uniform catalog. The matched subset is not random: DONKI analyses the CMEs that
space-weather forecasters cared about. The 2 eruptions of 2009 and any eruption without a DONKI analysis
within 4 hours are absent. A cone fit assumes a symmetric cone; a flux-rope (GCS) fit would differ.

## Compute and locking

CPU for matching and diagnostics; GPUs for the fits (one worker per GPU, the same multiprocessing pattern
as the threed stage; GPUs 1 to 7). Before any fit, this file is renamed CONE_RULES.md and hashed to
CONE_RULES.sha256; run_cone.py refuses to run if the hash does not match; the code hash of run_cone.py,
the frozen modules and the raw-data manifest is written into every output. Outputs: match.json, fits.json,
CONE_RESULT.json, then results/cone_CONE_RESULT.json and cone_match.json copied to the paper.
