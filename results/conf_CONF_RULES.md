# Calibration refinements and confound checks: rules

Written 2026-12-02, after the pre-submission panel (../../paper_apj/reviews/REVIEW_2026-11-30.md) and after the
footpoint-error stage. AFTER-PRIMARY STAGE on data already examined: none of this is a confirmatory test, and
no verdict of the paper can be changed by it except as the reading rules below allow. Owner's instruction:
"run the remaining analyses". Fixed before any number of this stage was computed.

Five parts, each answering a named item of the panel's roadmap:
S  SIMEX with 50 refits per point and an extrapolation variance (item 8).
G  the shape model's size and interval coverage on 200 null data sets (item 8).
P  a longitude-dependent (projection) speed-error model (items 8 and 9).
I  speed-dependent intercalibration of Solar Orbiter and Parker Solar Probe, and dropping each of them (item 9).
C  the excluded (eruption, observer) cells by speed third and distance band (item 9).

Nothing in ../v2, ../c25, ../tail, ../robust or ../fpe is modified. The frozen estimators are imported.

## Part S: SIMEX with 50 refits and an extrapolation variance

As ../robust/ROBUST_RULES.md Part A, with B = 50 instead of 8: ln V is perturbed by
sqrt(lambda) * sigma * N(0,1) per eruption, sigma in {0.1, 0.2, 0.3, 0.4}, lambda in {0.5, 1.0, 1.5, 2.0},
and each copy is refitted with the FROZEN v2 estimator (real_data.fit_one, five equivalent units).
Seeds: 26500 + 100 i_sigma + 10 i_lambda + b, b = 0 to 49 (the earlier stage used the 25000 series).
lambda = 0 is the frozen primary fit itself (s1 = 0.0417511327, a1 = 1.6807500542).
Extrapolation, as the earlier stage: a quadratic through the means at lambda = 0, 0.5, 1.0, 1.5, 2.0,
evaluated at lambda = -1.
Extrapolation variance (new): for each b, the same quadratic through that b's four values plus the lambda = 0
fit, giving 50 extrapolated values per sigma; we report their median, standard deviation (SD_path) and 2.5th
and 97.5th percentiles. SD_path is the simulation error of the correction, not the estimator's uncertainty.
Combined, pre-specified: se_total = sqrt((correction_factor * se_primary)^2 + SD_path^2), and the width ratio
interval exp((s1_simex +- 1.96 se_total) * 2.192).
Reading rules
- If SD_path exceeds a quarter of correction_factor * se_primary for any sigma, the SIMEX intervals are
  reported with the combined se above and called approximate (they are called approximate either way).
- The corrected s1 of the earlier stage stands as reported; this part refines its uncertainty only.

## Part G: the shape model's size and coverage on 200 null data sets

Truth G0 as ../robust/ROBUST_RULES.md: the primary 12-parameter fit with s1 = 0 and shape exponent p = 1.2,
200 replicates, seed 26600, simulated and fitted by the frozen model-G code (robust_model.simulate_g and
robust_model.estimate_g, p free).
Reported: share of valid fits; share declaring a width change (|s1/se| > 1.96); median bias of s1; coverage of
the nominal 95% interval of the width ratio (truth ratio 1); SD of s1 and median standard error.
Reading rules
- The paper quotes the measured size and coverage beside the shape-free interval.
- If coverage is below 0.90, the shape-free interval is widened by k_G = max(1, SD(s1) / median se) and the
  widened interval is the one quoted, with the factor stated.
- The sentence "the shape the data prefer gives a tighter bound" stays out of the paper whatever happens.

## Part P: a longitude-dependent (projection) speed-error model

Catalog speeds are plane-of-sky (Section 2.3 of the paper). For a radial, point-like CME from heliographic
longitude lambda_E relative to the Sun-Earth line, the measured speed is V_true sin|lambda_E|, so
  V_corr = V_cat / sin(max(|lambda_E|, lambda_min)),  lambda_min in {15, 30} degrees.
lambda_E is the eruption's source longitude relative to Earth, taken from its near-Earth row (craft L1);
the 28 eruptions of 435 with no near-Earth row keep their catalog speed, and that count is reported.
Two variants, both refitted with the FROZEN estimator (five equivalent units, lowest loss kept):
  P-both  V_corr enters both the base law's speed term and z;
  P-z     V_corr enters z only, the base-law term keeps V_cat.
Reported: s1 and its standard error, the width ratio over the thirds of the corrected z (with that variant's
own gap), a1, the loss, and whether any parameter is on a non-harmless bound. Report only: no declaration.
Limits stated in advance: a point-source radial de-projection ignores CME angular width and latitude, so it
overcorrects, most strongly near disk center, which is what lambda_min guards; the base law of
Bruno and Richardson was calibrated on catalog speeds, so P-both changes what its speed term means.
Reading rule: if |s1| exceeds 1.96 standard errors in either variant at either lambda_min, the paper reports
that projection errors can produce a width-speed slope of that size and the pooled bound is qualified
accordingly; if not, the paper reports that de-projecting the speeds does not uncover a width change.

## Part I: speed-dependent intercalibration, and dropping each added observer

I1 Model C25 with the added observers' levels given a shared speed term: for Solar Orbiter and Parker Solar
   Probe rows the level becomes sc_craft + beta z, beta free in [-1.5, 1.5], every other term as C25.
   Start: the counted C25 fit with beta = 0. beta on a bound is harmless.
I2 Model C25 with the Parker Solar Probe rows removed.
I3 Model C25 with the Solar Orbiter rows removed.
Reported for each: s1_late, its standard error, z = s1_late/se, the interval widened by the registered
k = 1.087 and compared with the registered critical value c = 1.96 of the C25 calibration (report only:
that calibration belongs to the registered test, not to these variants), beta and its standard error, the
loss, and validity.
Reading rules
- If z falls below c in I1, the paper states that the declared 2018-2023 widening does not survive a
  speed-dependent intercalibration of the added observers, and the already-reported "unresolved" reading of
  that period is reinforced.
- If z stays at or above c in I1, the paper states that the widening survives that confound.
- I2 and I3 are reported as the two observers' separate contributions; neither can establish anything.

## Part C: the excluded cells

For the 435 analysis eruptions, the (eruption, observer) cells that the catalog leaves unusable (data gap or
elevated background) are counted by speed third and by 30 degree band of nominal distance from the footpoint,
using the inventory's own geometry (observations.csv: usable = 0). Counting only; no intensity is involved.

## Practice, locking and the counted run

Practice uses seeds 26590 (S), 26690 (G) and the real variants of P, I and C, with 4 replicates for S and G,
and may change the code, never these rules. The code is then locked (CONF_CODE.sha256) before the counted
run. Validity: a fit that does not converge, or that ends on a non-harmless bound, is reported as invalid and
is not interpreted. Every number of this stage is report only unless a reading rule above says otherwise.

## Revision 1 (2026-12-02, before any number of this stage was computed)

Version 1 is kept as CONF_RULES_v1.md (sha256 c3a1ce560a1db5f1...). It quoted the registered C25 calibration
constants from memory as c = 2.034 and k = 1.195. The counted C25 power check gives c = 1.96 (its 95th
percentile of z in the null scenario fell below 1.96, so the rule's max() returned 1.96) and k = 1.087
(results/c25_power_confirm_summary.json, printed in the paper as CtfCrit and CtfK). Part I now quotes those.
Nothing else changed, and no fit of this stage had been run.

## Revision 2 (2026-12-02, after the practice run, before the counted run)

Version 2 (revision 1 applied) is kept as CONF_RULES_v2.md. The practice run (76 jobs, no errors) showed two
things that needed fixing in the rules themselves, so they are fixed here, before any counted number exists.
Scenarios, seeds, replicate counts, variants and every reading rule are unchanged except as stated.

1. Part S, the combined standard error. Version 1 set
   se_total = sqrt((correction_factor * se_primary)^2 + SD_path^2). The reported SIMEX estimate extrapolates
   the MEANS over the B refits, so its simulation error is SD_path / sqrt(B), not SD_path; with B = 4 in the
   practice run SD_path was of the same size as the primary standard error, which would have made the
   combined interval mostly simulation noise. The combination is therefore
     se_total = sqrt((correction_factor * se_primary)^2 + (SD_path / sqrt(B))^2),
   and SD_path, SD_path / sqrt(B) and the conservative interval built from SD_path are all reported beside
   it. The reading rule compares SD_path / sqrt(B), not SD_path, with a quarter of
   correction_factor * se_primary.
2. Part C, which cells count as excluded. Version 1 used the inventory's `usable` column. That column means
   "detected and ready for the inventory's own geometry", not "excluded from this analysis": of 1160 primary
   cells it marks 714 of the 736 detections and none of the 331 non-detections, which our analysis uses as
   censored cases. The excluded cells are those whose detection status is unknown, the inventory's
   `detected == "unknown"` (93 primary cells). Part C reports the counts of all three statuses by speed third
   and distance band, and states that this count is smaller than the catalog census of 216 data gaps and 70
   elevated-background cells because the inventory omits cells that have no geometry at all.
3. Parts P, I and C are deterministic given the data, so the practice run already produced their values. The
   counted run repeats them and the result file reports whether it reproduced them exactly; nothing about
   them is re-chosen after seeing them.

## Revision 3 (2026-12-02, adding part Q, written before any part Q number existed)

The practice run of part P gave a width-speed slope that reaches 1.96 standard errors in three of its four
variants (the fourth ended on a non-harmless bound and is not interpreted). Part P's own reading rule then
says the paper "reports that projection errors can produce a width-speed slope of that size". That sentence
is ambiguous between two readings, and the data can separate them, so this revision adds the test rather
than leaving the reading to argument:
(i) the published, plane-of-sky speeds attenuate a real width-speed dependence, and de-projecting recovers
    part of it; or
(ii) the correction, which is a deterministic function of the source longitude relative to Earth and
    therefore correlated with the connection distance that identifies the width, manufactures a slope.

### Part Q: does the projection correction manufacture a slope when there is none?

100 data sets are simulated from the frozen primary fit with s1 = 0 (fixed width) on the real geometry and
the real catalog speeds, by the frozen simulator used for the power check at the fitted noise
(gate.simulate through real_data, as ../robust Part B does for the shape model), seed 26700. Each is then
treated exactly as part P treats the real data: the speeds are de-projected at lambda_min = 30 degrees with
z recomputed and the base-law term left at the catalog speed (the P-z variant, the one whose real fit is
valid and has the larger z), and refitted with the frozen estimator at the single unit shift = 0.
Reported: the share of valid fits, the share with |s1/se| > 1.96, the median and 95% range of s1 and of the
implied ratio, and the median bias against the truth of zero.
Reading rules
- If the declaration rate is above 0.15, reading (ii) is the one the data support: the paper states that the
  de-projection can manufacture a slope of the observed size, part P is reported as a diagnostic that does
  not qualify the bound, and the limitation about projection errors stays qualitative.
- If the declaration rate is at most 0.15, reading (i) is the one the data support: the paper states that
  de-projecting the speeds raises the width ratio to the value part P gives and that the published bound is
  therefore conservative with respect to projection errors, and the pooled bound is qualified accordingly in
  the abstract and the limitations.
- Either way part Q's own numbers are reported, and the single-unit fit of part Q (against part P's
  five-unit fit) is stated as a difference between them.
