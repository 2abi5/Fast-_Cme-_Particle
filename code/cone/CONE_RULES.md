# Cone-model (DONKI) CME speeds: rules

Written 2026-12-04 after the threed stage (THREED_RESULT.json), revised the same day from an adversarial review of
the draft (CONE_RULES_DRAFT.md, kept for the record; the review's findings are in the session journal and summarised
in ../../paper_apj/LEDGER.md), and locked BEFORE the match step. AFTER-PRIMARY STAGE on data already examined; every
number is report only. Owner's instruction (2026-12-04): fix the dimensions whose fixes read "stated, not solved";
for this one, "the matched-subset analysis still cannot separate projection from deceleration" (readiness.json,
claim_evidence) and "GCS/cone 3D speeds ... remain undone" (experimental_completeness).

## Why

The threed stage replaced the catalog's plane-of-sky speeds with HELCATS HIGeoCAT speeds fitted to STEREO
Heliospheric Imager tracks, which are measured beyond the corona and include deceleration, so its median ratio 0.89
of de-projected to catalog speed mixes projection with deceleration; the paper says so (05-results.tex, the "Why the
model overcorrected" paragraph; 08-discussion.tex sec:limits) and cannot separate them. A cone-model fit to
coronagraph images gives a de-projected speed at overlapping coronagraph heights (DONKI records 6 to 16 solar radii
where it records a height at all, about a third of analyses; CDAW fits 2 to 30), so both speeds are coronal, unlike
the Heliospheric Imager speeds: the difference between cone and catalog speed is projection PLUS METHOD, and the
difference between the Heliospheric Imager speed and the cone speed is deceleration PLUS METHOD. This stage measures
both differences and, for the first, uses the cone geometry itself to predict how much projection a cone of the
recorded half-angle should show, so that the method offset can be estimated where the geometry predicts none.

## Source

CCMC DONKI "CME Analysis" records, retrieved 2026-12-04 from https://ccmc.gsfc.nasa.gov/DONKI/WS/get/CMEAnalysis in
60-day windows from 2009-01-01 to 2023-12-31 (mostAccurateOnly=false, speed=0, halfAngle=0): 92 raw JSON files,
sha256 of every file in data/donki_raw/MANIFEST.json; the raw files are never edited. The service lists one record
per feature code, so the 6,479 records are de-duplicated on the analysis `link` before anything else, leaving 6,377
distinct analyses (5,311 flagged most accurate) of 5,242 CMEs. DONKI starts in 2010, so the 2 eruptions of 2009
cannot match. Fields used: associatedCMEID, associatedCMEstartTime (first appearance in the coronagraph field),
isMostAccurate, speed (cone model, km/s), longitude and latitude (HEEQ/Stonyhurst, Earth at 0, positive toward
solar west, DONKI's documented convention; DONKI writes 999 for a missing direction), halfAngle (cone half-width,
degrees), featureCode (LE leading edge, SH shock, others), measurementTechnique, speedMeasuredAtHeight, dataLevel,
note, type, catalog. Longitude sign: the inventory's relative longitude is the catalog's "flare minus observer"
longitude, positive west (parker_multisc_inventory/ADDENDUM.md items 3 and 4, with its own sign check against NASA
positions), the same sense as DONKI's HEEQ longitude. The sign is fixed here, from documentation, and is never
changed after a match count has been seen; the match report carries an empirical confirmation with a STOP rule
(below).

## Matching (fixed before the match step)

For each of the 435 eruptions, with the anchor time from the inventory (observations.csv, anchor_utc, the
catalog's solar-event hour; all anchors are on the hour):
1. Candidate analyses: distinct (by link), isMostAccurate true, a parseable associatedCMEstartTime, speed > 0, a
   longitude inside [-180, 180] degrees (95 most-accurate analyses of 2014 to 2017 carry 999 and are not
   candidates; counted), measurementTechnique other than "Plane-of-sky" (15 most-accurate analyses; counted).
   Within a CME, if analyses with a feature code other than SH exist, SH analyses are dropped; a CME whose only
   candidate analyses are SH is matched but FLAGGED shock-front (count reported; see Fits for the consequence).
   A halfAngle outside (0, 90] is treated as missing for the half-angle split (1 analysis).
2. A CME's speed, half-angle and longitude are the medians over its candidate analyses; where there is more than
   one (62 CMEs after de-duplication), the max/min speed spread is reported as an empirical uncertainty.
3. PRIMARY WINDOW: CME start time in [anchor - 1 h, anchor + 4 h] (the first appearance follows the eruption; the
   hour before allows for the anchor being rounded to the hour). The symmetric +/- 4 h window of the threed stage
   is reported as the comparability sensitivity, and 2 h and 6 h symmetric windows as counts; no fit is run on any
   window but the primary. Reported: the signed distribution of (CME start - anchor) and the number of eruptions
   the symmetric rule would have assigned to a different CME.
4. Direction test, where the eruption has a near-Earth row: |wrap(longitude_DONKI - lambda_E)| <= 60 degrees,
   lambda_E the source longitude relative to Earth from that row (conf_model.earth_longitude); eruptions with no
   near-Earth row skip the test (28 in the threed stage). Among survivors the CME nearest in time wins; ties in
   |start - anchor| are broken by the lexicographically smaller associatedCMEID.
5. Single-viewpoint flag: an analysis whose note matches, case-insensitive,
   single|only|triangulation not possible|one.coronagraph|one viewpoint|source region was used
   took its direction from the source region (365 of 5,311 most-accurate analyses); for those the direction test
   is not evidence and the de-projection is model-based. The flagged share of the match is reported and every
   projection regression and ratio is reported with and without flagged eruptions.
6. SIGN CONFIRMATION (STOP rule): over all time-window candidates before the direction test, with lambda_E known,
   the Pearson correlation r of the CME longitude with lambda_E and the share within 60 degrees under the registered
   sign and under the flipped sign (|wrap(-longitude - lambda_E)|). If r <= 0 or the flipped share exceeds the
   registered share, the stage STOPS and the owner is shown the numbers; otherwise the registered sign is confirmed
   and the result closes the Sec 6.4 AUTHOR CHECK on the catalog's convention (see the perside stage).
Reported: counts in each window; candidates the direction test removes; |start - anchor| quantiles; coverage of the
matched subset against the full sample by speed third, by year and by period (2009-2017 against 2018-2023); the
|lambda_E| distribution of matched against unmatched eruptions; the distributions of speedMeasuredAtHeight,
measurementTechnique and dataLevel among matches; the half-angle distribution; the intersection with the threed
match (the primary match intersected with the threed matched set; how many threed matches fall outside the
asymmetric window is reported, and the intersection under both windows); the sha256 of threed/match.json.

## Fits (the frozen v2 estimator; five equivalent units, lowest finite loss kept, unless stated)

z is standardised within each fit's own eruptions from the first row of each eruption (ddof 0), as in the threed
stage, except for H1 to H4 (below). A fit is made only if its subset holds at least 30 eruptions; otherwise the
variant is written to fits.json as an error row "not fitted (n)" and no statement is made about it; the run never
stops or stalls on a variant (a guard failure is an error row). A fit that does not converge, has a non-finite or
non-positive se of s1, or ends on a bound other than real_data.HARMLESS is invalid and is not interpreted.
  K1  catalog speeds on the matched subset (the control)
  K2  cone speed in z only, the base-law term at the catalog speed (PRIMARY comparison with K1)
  K3  cone speed in both z and the base-law term (described only)
  K4  the part P point-source de-projection (lambda_min 30 degrees, z only) on the same subset (described only)
  K0  the UNMATCHED eruptions, catalog speeds (the complement; described, and used in outcome (c))
  K1e, K2e  the matched eruptions with anchor in 2009-2017 (the paper's headline period), catalog and cone speeds
  J1, J2, J3  the intersection with the threed match: catalog, cone and Heliospheric Imager SSE speeds, z only
  H1 to H4  the half-angle split at the MEDIAN cone half-angle of the matched eruptions with a half-angle (ties go
      to the narrow half, so the halves are only approximately equal): H1 narrow/catalog, H2 narrow/cone, H3
      wide/catalog, H4 wide/cone. For these four, z is standardised with the mean and standard deviation of ln V
      over the WHOLE matched subset for that speed source (the constants of K1 for catalog speeds, of K2 for cone
      speeds), so that the halves' slopes are per common unit; the ratio over thirds uses each half's own gap.
      The number of matched eruptions at or above and below 45 degrees is reported as counts only; no fit is run at
      that cut. The median split is what this stage offers for the readiness item "halo-width split"; a half-angle
      above the median is NOT a halo and the paper does not call it one; the recorded item (the catalog's CDAW
      halo flag, 51% of the catalog's CMEs) stays open because the inventory carries no width or halo column.
  Shock-front flag: if the shock-front-flagged eruptions exceed 10% of the match, K2 is refitted without them
  (K2s, described only).
Reported for every fit: s1, se, z, the width ratio over the thirds of that fit's own z with its own gap and its
95% interval, a1, s0 and the width at the mean speed WIDTH exp(s0), the loss, the chosen unit, bounds hit, validity.
Ratios are compared across fits; s1 values are not compared with the primary fit's (different standardisation).

PAIRED CONTRAST (the only test of a difference between speed sources): Delta = s1(K2) - s1(K1) with a 95%
percentile interval from a cluster bootstrap over the matched eruptions, B = 200 resamples with replacement
(a resampled eruption enters as a new eruption with all its rows), rng = numpy.random.default_rng([20261205, b]),
both fits refit on each resample at the single unit shift = 0 (labelled "single-unit; the single-to-five-unit
difference is measured by cal2 Part A"). Delta and its interval are always reported, with 1.96 se(K2) converted to
a ratio over K2's gap as the smallest change K2 could have declared, and 2.80 se(K1) as the minimum detectable
|s1| at 80% power.

NULL CALIBRATION (before the real fits are read): 100 data sets are simulated on the matched subset's geometry
and estimated limits (gate.tensors) by robust_model.simulate_g from the truth = the real K1 fit's 12 parameters
with s1 := 0 and log p := ln 2 (the recipe of conf/run_q.py), rng = default_rng([28000, rep]), rep = 0..99; on each,
K1 (z from catalog speeds) and K2 (z from cone speeds) are fitted at the single unit shift = 0. Reported: each
declaration rate with its Wilson 95% interval, the rate of each pattern (a) to (d) below, and SD(s1)/median se for
each. Bar, as confirmation rule A: each declaration rate at most 10%; if exceeded, every declaration of this stage
is labelled "nominal, uncalibrated at this sample size" and outcome (a) cannot be stated.

## Diagnostics (report only; computed from the matched rows; a regression or bootstrap needs at least 20 points,
## else "not computed (n)")

One generator, default_rng(20261204), consumed in this order: V_cone / V_cat on the matched set; then on the
intersection V_SSE / V_cone, V_SSE / V_cat, V_cone / V_cat; each interval is the 2.5th and 97.5th percentile of
10,000 resampled medians over eruptions. Pearson correlations of the ln speeds are reported.
PROJECTION, with the cone geometry. For each matched eruption with a near-Earth row and |lambda_E| <= 90 degrees
(the catalog speed is then plausibly an Earth-view plane-of-sky speed; beyond 90 degrees the catalog's speed comes
from STEREO and lambda_E is the wrong angle, so those eruptions form a separate far-side group, reported with the
label "measuring viewpoint unknown", with a second version using the angle to the STEREO spacecraft nearer the
source in the inventory as the presumed viewpoint; no projection statement rests on the far-side group):
  f = sin(min(|lambda_E| + omega, 90 degrees)), omega the matched half-angle, the plane-of-sky factor a cone of
  that width predicts for its fastest front.
  (i) group |lambda_E| + omega < 90: regress ln(V_cat / V_cone) on ln f by ordinary least squares with the
      classical standard error; pure cone projection gives slope +1 and intercept 0.
  (ii) group |lambda_E| + omega >= 90, where the cone predicts V_cat = V_cone: the median ln(V_cone / V_cat) with
      its bootstrap interval is the METHOD OFFSET between the catalogs; it is subtracted from group (i)'s ratios
      before any projection statement is made, and reported on its own.
  (iii) the point-source regression of ln(V_cone / V_cat) on ln sin|lambda_E| (|lambda_E| clipped to [5, 175]) is
      reported for continuity with the threed stage, labelled "the wrong null for wide CMEs", with no reading;
      likewise ln(V_cone / V_corr) and, on the intersection, ln(V_SSE / V_corr) on ln sin|lambda_E|, V_corr the
      part P point-source correction at lambda_min 30, described only.
HI-TO-CORONA RATIO (the quantity the paper has called deceleration): V_SSE / V_cone on the intersection, median with
interval; its Pearson correlation; and the regression of ln(V_SSE / V_cone) on ln V_cone (slope, se, interval).

## Reading rules (fixed now; exactly one statement of each kind applies)

A declaration is |s1/se| > 1.96 on a valid fit and is read WITH ITS SIGN.
Primary comparison, K1 against K2 (the three outcomes the threed stage registered, THREED_RULES.md, plus the
fourth, which occurred there without a registered consequence and is registered here, plus sign and validity cases):
  (e) K1 or K2 invalid or not fitted: "the stage could not be read", with the reason; nothing else is stated.
  (f) K1 and K2 both declare with opposite signs: "the two speed sources disagree in sign on the same eruptions";
      no further consequence is drawn.
  (a-) K2 declares with s1 < 0 (whatever K1): "cone speeds declare a narrowing on the matched subset"; the
      "conservative with respect to projection" clause is withdrawn everywhere (see Precedence) and replaced by
      "the measured de-projection moves the ratio down".
  (a) K2 declares with s1 > 0 and K1 does not: reported as such, in Section~\ref{sec:projection}, the limitations
      and the conclusions (the 168-word abstract is not changed: it carries no robustness check by the owner's
      decision of 2026-12-03; 00-abstract-long.tex only if reinstated). The words "hide" or "uncover" may be used
      only if the Delta interval excludes 0; otherwise: "the difference between the two speed sources, Delta = x
      (y to z), is not resolved". The "conservative" clause is replaced by this statement. K2e is then read: if
      K2e does not declare, the pooled-subset declaration is attributed to the period mix and the 2009-2017
      headline sentence is unchanged; if K2e declares and K1e does not, the headline sentence gains "at
      plane-of-sky speeds" and Section~\ref{sec:projection} carries the early-period cone result; if K1e and K2e
      both declare, the headline period itself shows a widening on the matched subset and Section~\ref{sec:shown}
      says so.
  (b) neither declares: "cone-model speeds do not uncover a width change", written with 1.96 se(K2) in ratio units
      as the smallest change the stage could have declared, compared with the threed SSE slope 0.066 and the
      point-source slope 0.070; written as "no evidence of", never as "no". The "conservative" clause follows the
      Precedence paragraph.
  (c) both declare with s1 > 0: the paper prints K0 beside K1 and the primary fit's width ratio (ratios with
      intervals; s1 not compared), states that the pooled bound then rests on eruptions DONKI did not analyse, and
      replaces the "conservative" clause with "on the DONKI-analysed majority a widening is declared with either
      speed source"; if K0 also declares, the paper says the pooled null is not reproduced in either part and
      reports that as unexplained. K1e/K2e are read as in (a).
  (d) K1 declares with s1 > 0 and K2 does not: both estimates and both standard errors are printed, with 1.96
      se(K2) in ratio units. If the Delta interval lies below 0: "projection in the plane-of-sky speed is a
      candidate source of the subset's slope". Otherwise: "the cone speeds carry more scatter (se X against Y) and
      the subset loses the power to declare; nothing about projection follows, and the catalog-speed declaration
      stands as the subset's result". The word "likelier" is never written.
Projection, from group (i) with the method offset removed; the interval is slope +/- 1.96 se; exactly one:
  (P1) interval contains +1 and not 0: "consistent with cone projection";
  (P2) contains 0 and not +1: "no measurable projection beyond the method offset";
  (P3) contains both: "the matched subset cannot tell cone projection from none (interval)";
  (P4) contains neither and lies within (0, 1): "about f of the projection a cone predicts, f = slope (interval)";
  (P5) lies below 0 or above 1: "outside the projection range (interval), not read as a fraction".
  The method offset is always printed beside it, as a factor with its interval.
HI-to-corona ratio; exactly one of (H1) interval entirely below 1: "Heliospheric Imager speeds are lower than the
cone speeds by a factor r (a to b)"; (H2) entirely above 1: "Heliospheric Imager speeds exceed the cone speeds";
(H3) contains 1: "the two are not distinguished on this intersection". The word "deceleration" may be written only
if the slope of ln(V_SSE / V_cone) on ln V_cone is negative with 0 outside its 95% interval ("the ratio falls with
speed, as drag toward the ambient wind predicts: deceleration plus method"); otherwise the ratio is "a
speed-independent offset between the two methods, which this stage cannot attribute to deceleration".
Half-angle split: described. One contrast is registered: H4 - H2 (cone speeds). It may be written as "the
width-speed slope differs between narrow and wide CMEs at the nominal 5% level in this report-only split" only if
both fits are valid and |s1(H4) - s1(H2)| > 1.96 RSS(se); the minimum detectable |Delta| at 80% power, 2.80 RSS, is
reported with it; H1 and H3 are listed without a test; WIDTH exp(s0) per half is reported with the same RSS
comparison so the paper can say whether the SEP core width at the mean speed differs between the halves.
J1 to J3, K3, K4 and K2s are described only: their s1, intervals and ratios appear in the table and no comparative
or causal statement is made from them; K4 may be set beside K2 in one sentence ("the point-source correction gives
x against y for the measured cone speeds on the same eruptions").

## Precedence for the clause "conservative with respect to projection" (identical paragraph in CAL2_RULES.md)

The clause (05-results.tex sec:projection reading paragraph, 08-discussion.tex sec:limits, 09-conclusions.tex, and
00-abstract-long.tex if reinstated) survives only if ALL of: cal2 Part A's five-unit A-corrected declaration rate is
at most 0.15 (CONF_RULES part Q's rule re-evaluated); the cone Delta interval does not lie below 0; the part P and
threed directions are unchanged (all de-projections move the slope up or leave it). cal2 Part A is run and read
BEFORE the cone reading paragraph is written. If cal2 gives reading (ii), the clause is withdrawn and K4 and the
point-source regressions are labelled "diagnostic" in the table. If the clause falls on Delta alone (interval
containing 0 with Delta < 0), it is replaced in all places by "the de-projections do not agree on the direction;
the bound is stated at catalog speeds"; if the Delta interval lies below 0, by "the measured cone speeds move the
ratio down". 05-results.tex line "We state it here, in the abstract and in Section limits" is corrected whatever
happens: the live abstract does not carry it.

## Paper text this stage changes, whatever the numbers

05-results.tex sec:projection: the sentence "the operational cone-model speeds could not be retrieved in bulk" is
replaced by a description of the DONKI cone speeds (retrieved 2026-12-04 in 60-day windows); the "Why the model
overcorrected" paragraph's deceleration sentence is replaced by the measured HI-to-corona ratio and its statement;
the reading paragraph gains the cone result and the Precedence outcome. 08-discussion.tex sec:limits: the sentence
that Heliospheric Imager fits include deceleration is replaced by the measured numbers. 09-conclusions.tex: the
clause per Precedence. The appendix register gains one row (after-primary count + 1) and the deviations paragraph
notes that the DONKI source became reachable after THREED_RULES.md recorded it as not. readiness.json is NOT
edited by this stage: the owner makes one edit after all three stages land.

## What this stage cannot do (stated before any number)

DONKI speeds are real-time operational products (dataLevel 0 for 4,733 of 5,311 most-accurate analyses) by several
analysts and two techniques, with the technique unrecorded for 2010-2016 and the measurement height unrecorded for
about two thirds of analyses, so "overlapping heights" is checked only where a height is recorded. The stage
supplies 3D speeds for the matched eruptions of 2010-2023, not for the whole sample, and the HI-to-corona ratio only
for the intersection with the Heliospheric Imager match: both are subsets selected by what forecasters and the
imagers covered, which favours fast, Earth- or mission-directed CMEs, so the matched subset is enriched where
projection is largest. K1 controls that selection within the subset but not the period mix (K1e/K2e address it).
Cone speeds carry their own error, which is not corrected, so K2's slope is attenuated relative to K1's by an amount
this stage does not estimate beyond the multi-analysis spread. Single-viewpoint analyses take their direction from
the source region. A cone fit assumes a symmetric cone; a flux-rope fit would differ. The 2 eruptions of 2009 and
any eruption without a candidate inside the window are absent. The recorded "halo-width split" (CDAW halo flag) is
not what the half-angle split measures and stays open.

## Compute, order and locking

Order across stages: cone match (CPU, this file locked first) -> perside and cal2 locked -> cal2 Part A -> cone
fits, bootstrap and null calibration -> cal2 B/C -> perside calibration and per-side run. Before the match step
this file is hashed to CONE_RULES.sha256 and run_cone.py checks the hash in every mode. The code hash covers
run_cone.py, CONE_RULES.md, data/donki_raw/MANIFEST.json, conf/conf_model.py, robust/robust_model.py,
c25/c25_inputs.py, v2/real_data.py, v2/model.py, v2/gate.py, br_censored/model.py, ml_venue/real_values.npz and
rows.npz; every output also records an "inputs" block with the sha256 of threed/match.json and of the inventory
observations.csv. GPUs: CONE_GPUS (default 5,6,7), CONE_PER_GPU (default 2). Outputs: match.json, fits.json,
boot.jsonl, null.jsonl, CONE_RESULT.json; copied to the paper as results/cone_match.json, cone_fits.json,
cone_CONE_RESULT.json and cone_CONE_RULES.md, each added to results/MANIFEST.sha256; make_tables.py gains a Cn*
block reading them as the Td* block reads the threed files. No per-eruption cone number is typed by hand.
