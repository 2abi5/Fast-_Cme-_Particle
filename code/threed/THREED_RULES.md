# Deprojected CME speeds: rules

Written 2026-12-02, after parts P and Q of ../conf/CONF_RULES.md and before any fit of this stage.
AFTER-PRIMARY STAGE on data already examined; every number is report only. Owner's instruction:
"run the 3D speeds test".

## Why

Part P corrected the catalog's plane-of-sky speeds with a point-source radial de-projection,
V_corr = V_cat / sin(max(|lambda_E|, lambda_min)), and the width ratio rose from 1.10 to 1.145 with
z = 2.20. Part Q showed that the correction does not manufacture that: on 100 fixed-width null data sets
it declared in 10% and produced a ratio that large in 3%. The correction is still a crude model: it treats
the CME as a point moving radially, ignores angular width and latitude, and therefore overcorrects, most
strongly near disk center. This stage replaces the model with measured deprojected speeds.

## Source

HELCATS HIGeoCAT V06 (https://www.helcats-fp7.eu/catalogues/data/HCME_WP3_V06.json), downloaded
2026-12-02, sha256 in data/SOURCES.sha256. It lists 2386 CMEs of 2007 to 2026 tracked in STEREO
Heliospheric Imager data, each fitted with three geometries (fixed phi FP, self-similar expansion SSE,
harmonic mean HM); every fit gives a speed with an error, a propagation direction in HEEQ longitude and an
extrapolated launch time. KINCAT (GCS fits of coronagraph images, same site, 122 CMEs of 2007 to 2013) was
downloaded as well and is NOT used for a fit: only 23 of our 435 eruptions fall within 4 hours of one of
its CMEs, too few. The CCMC DONKI cone-model speeds, the other candidate source, are not reachable from
this machine (kauai.ccmc.gsfc.nasa.gov times out on IPv4 and IPv6) and the NASA mirror caps a key-free
request at 60 days and 50 requests a day, which the 15-year window would exceed.

## Matching (fixed before any fit)

For each of the 435 eruptions, with anchor time from the inventory (observations.csv, anchor_utc):
- candidates are HIGeoCAT rows with a parseable SSE launch time and SSE speed;
- the launch time must lie within 4 hours of the anchor (primary window; 2 and 6 hours are reported as
  sensitivity);
- where the eruption has a near-Earth row, the fitted direction must satisfy
  |wrap(SSE HEEQ longitude - lambda_E)| <= 60 degrees, with lambda_E the source longitude relative to
  Earth; for the 28 eruptions with no near-Earth row the direction test is skipped;
- among the survivors the row with the smallest |launch - anchor| wins.
The same CME is often listed once per STEREO spacecraft. That is kept as information: the spread of the
matched speeds of duplicate rows (same anchor, both spacecraft) is reported as an empirical uncertainty on
a deprojected speed, and the primary match remains the nearest in time.
Reported: how many eruptions match in each window, how many matches the direction test removes, the
distribution of |launch - anchor|, and the years the matched subset covers.

## Fits (the frozen v2 estimator, five equivalent units, lowest loss kept)

All on the MATCHED SUBSET, so that the speed source is the only thing that changes:
  T1  catalog speeds (the control)
  T2  SSE speed in z only, the base-law term at the catalog speed (PRIMARY comparison with T1)
  T3  SSE speed in both z and the base-law term
  T4  the part P de-projection (lambda_min = 30 degrees, z only) on the same subset (report only)
  T5  FP speed in z only (report only)
  T6  HM speed in z only (report only)
Reported for each: s1, its standard error, z, the width ratio over the thirds of that fit's own z with its
own gap, a1, the loss, and any parameter on a bound. A fit that does not converge, or that ends on a
non-harmless bound, is reported as invalid and is not interpreted.

## Diagnostics (report only, computed from the matched rows, no fit)

- Pearson correlation of ln V_cat and ln V_SSE, and the median of V_SSE / V_cat.
- The regression of ln(V_SSE / V_cat) on ln sin|lambda_E| over the matched eruptions with a near-Earth row.
  If the catalog speed is a plane-of-sky projection of the same quantity HIGeoCAT measures, that slope is
  about -1; a slope near 0 says the two catalogs differ for reasons other than projection.
- The spread of duplicate (two-spacecraft) matches.

## Reading rules

- If T2 declares a width change (|s1/se| > 1.96) and T1 does not, the paper reports that the width-speed
  dependence is visible with deprojected speeds and hidden by projected ones; the headline bound is then
  stated as a bound at catalog speeds and this result is the projection qualification in the abstract,
  replacing part P's weaker version.
- If neither T1 nor T2 declares, the paper reports that measured deprojected speeds do not uncover a width
  change, part P's declaration is attributed to its point-source overcorrection, and the projection clause
  in the abstract is dropped in favour of this test.
- If both declare, the subset itself shows a widening; that is reported as a property of the matched subset
  and not as a speed-source effect.
- Whatever happens, the diagnostics above are reported, since the regression slope says whether the two
  speed catalogs differ by projection at all.

## Limits stated in advance

HIGeoCAT speeds are heliospheric: they are fitted to Heliospheric Imager tracks beyond the corona and
therefore include deceleration, while the catalog speed and the base law of Bruno and Richardson are
coronal plane-of-sky speeds. T2 and T3 therefore change the physical quantity as well as removing the
projection, and T3 additionally changes what the base law's speed term means. The matched subset requires
that STEREO's Heliospheric Imagers tracked the CME, which is not a random condition, and T1 is the control
for exactly that. One fitted geometry (SSE) is primary and the other two are report only, fixed here before
any fit. No result of this stage can change the registered primary result.
