# Out-of-sample test of the 2018-2023 widening on unseen Solar Orbiter and Parker Solar Probe peaks

Written 2026-11-30. Approved by the owner on 2026-11-30: "yes" (asked: approve the draft with the three
choices: prediction test A vs B as primary; lower limits as detections, dropped as report-only; validation and
power bars as written). Hashed in C25X_RULES.sha256. Nothing below had been run when it was hashed. Owner's direction (2026-11-30, "yes"):
build the missing no-event / no-data information and the detection limits ourselves from public raw data, without
touching any event peak, and test on the SOLER events that are not in SERPENTINE.

## What is new here, and what is not
New: the SolO and PSP ~25 MeV peaks of SOLER v0.5 events that are not in SERPENTINE (49 events, 2022-2023; at least 28
matched to eruptions of the v2 sample). Not new: those eruptions' L1 and STEREO-A rows (used in the primary fit), and
every SERPENTINE value. So this is an OUT-OF-SAMPLE PREDICTION test on new SolO/PSP observations, not a fully
independent replication. Seen so far from SOLER: see SEALED.md (column names, dates, encodings; no values).

## Question
Does the C25 fit (late width ratio 1.42, from the 34 SERPENTINE eruptions) predict the unseen SolO/PSP peaks of the new
eruptions better than the same model with no late widening?

## Data (fixed now)
1. Events: SOLER events not matched to a SERPENTINE event (within 26 h, as already counted).
2. Matching to v2 eruptions (closest first, one to one, within 3 h): SOLER anchor = flare time if given; else the
   first-appearance time of the linked SOLER CME (CME_IDX); else no match (dropped, counted).
3. Eligibility (as rule E of C25): matched eruption detected at L1 and STA in the primary catalog, and SOLER's own L1
   and STA rows show a 25 MeV event (a flux value with a peak time). Only L1/STA fields are read for this.
4. Rows: SolO and PSP for each eligible eruption, positions from SOLER (distance, Carrington longitude, relative to the
   flare / linked CME source), wind measured else L1 else 400 km/s (as C25), Parker spiral footpoints.
5. Row status, using SOLER plus our own raw-data products (computed BEFORE any SOLER SolO/PSP field is read):
   - detection: SOLER flux without prefix and with a peak time;
   - lower limit (">=" or "=>"): treated as a detection at that value (report-only: dropped);
   - blank: a non-detection, censored at OUR background, if OUR coverage says the instrument had data, else missing.
6. Our raw-data products (CDAWeb HAPI; SolO SOLO_L2_EPD-HET-{SUN,ASUN,NORTH,SOUTH}-RATES@0 H_Flux bins 19-24
   = 25.09-41.18 MeV; PSP PSP_ISOIS-EPIHI_L2-HET-RATES3600 A_H_Flux bins 8-9 = 26.91-38.05 MeV, the SERPENTINE channels):
   - coverage: share of valid hours in [t0, t0 + 72 h]; "had data" if >= 80%. Only the validity mask is kept; no
     value from this window is stored or printed;
   - background: median of the hourly band flux in [t0 - 24 h, t0 - 1 h] (SolO: mean of the four sectors; PSP: A side).
   t0 = the SOLER anchor time of rule 2.
7. Validation BEFORE use, on SERPENTINE rows (values already seen): our background against SERPENTINE's "No event"
   background values (17 SolO, about 10 PSP rows), and our coverage against SERPENTINE's "Data gap" comments.
   Pass: median |ln(ours / theirs)| <= 0.5 for each spacecraft and coverage agrees with every "Data gap" row. If it
   fails, the tool may be revised once and validated again; a second failure stops this stage.

## Test (fixed now)
Models (fitted on the C25 stage-2 data, none of the new rows): A = the C25 real fit (C25_RESULT.md); B = the C25 model
refitted with s1_late = 0 (five equivalent units). Score of eruption i under a model: the conditional log predictive
density of its new SolO/PSP rows given its primary rows, log L_i(primary + new) - log L_i(primary) (the selection
correction is over primary rows only, so it cancels). Delta_i = score_A - score_B; D = sum of Delta_i; z = D / (sd of
Delta_i * sqrt(n)).
Statement (one run): "the late widening predicts the new SolO/PSP peaks better than no widening" if z > c; "worse" if
z < -c; else "the new peaks do not distinguish them". c = 1.96 unless the power check calibrates it higher.
Report only: the same comparison for C25T (full fit against its E1, E2, E3 restricted fits), if the C25T rules allowed
a real fit; the per-spacecraft split; the lower limits dropped.

## Power check (before any SolO/PSP value is read; uses our backgrounds and the real geometry)
Simulate the eligible eruptions (primary + new rows) under truth A and under truth B (B fitted first), 400 data sets
each, seeds 26000 and 26001; compute z with the fixed models A and B. Size = P(z > 1.96 | B); power = P(z > 1.96 | A).
If size > 5%, c = the 95th percentile of z under B. Worth reading only if power >= 0.70 at that c. If not, the SOLER
peaks stay unread and the paper states that this sample cannot test the late widening (with the power).

## Limits stated in advance
Not independent of the primary L1/STA data; SOLER's selection rule is unknown (assumed unrelated to SolO/PSP outcomes
for eligible eruptions, as in C25); our backgrounds and coverage are approximations of SERPENTINE's; one energy band.

## Owner decisions (2026-11-30)
1. Primary test: out-of-sample prediction, A against B. 2. Lower limits as detections (dropped: report only).
3. Validation and power bars as written.

## Amendment 1 (2026-11-30 ~12:35, after the validation stop, before any SOLER SolO or PSP value was read)
Version 1 is kept as C25X_RULES_v1.md (sha256 65f66fc9...). Approved by the owner on 2026-11-30: "Amend to Solar
Orbiter only (Recommended)" (asked: amend the rules to run the confirmation with Solar Orbiter rows only, with its own
power check before anything is read, or stop and report).
Reason: the stage stopped at validation (STAGE_STOPPED.md): Solar Orbiter passed twice (median |ln ratio| 0.27, gap rows
caught), but the PSP HET 26.9-38.1 MeV channel has no quiet-time counts, so no PSP detection limit can be built.
Changes, nothing else: (1) the new rows are Solar Orbiter rows only; PSP rows are not used. (2) The Solar Orbiter tool is
the validated one (background: median hourly 25.09-41.18 MeV flux over the four sectors in [t0 - 24 h, t0 - 1 h];
coverage: share of valid hours in [t0, t0 + 72 h], "had data" if >= 80%). (3) The power check, the test, the
statements and the bars are as written above, applied to Solar Orbiter rows only; in the power check each simulated
eligible eruption is drawn until both L1 and STA detect it (the eligibility condition), and Solar Orbiter rows are
censored at their own computed backgrounds.
