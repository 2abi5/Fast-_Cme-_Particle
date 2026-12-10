# Solar Orbiter and Parker Solar Probe for 2018-2023: rules and power check

Written 2026-11-29 after the primary result, the period test (inconclusive) and the
reconciliation checks. After-primary stage, labelled as such in the paper. Approved by the owner on 2026-11-29: "yes" (asked: approve the draft with the four suggested
choices: rule E, alpha free, G3 bars as written, late = 2018 onward). Hashed in C25_RULES.sha256.
No Solar Orbiter or Parker Solar Probe intensity value has been read (see "What has been seen").

## Question
In 2018-2023 the two remaining observers (near-Earth and STEREO-A) sat close together (footpoints a
median 18 deg apart in 2021-2023), so the late width slope rests on comparisons across eruptions and
the period test was inconclusive (late s1 +0.213, se 0.074 but calibrated about 0.10; ratio about
1.6). Adding Solar Orbiter (SolO) and Parker Solar Probe (PSP) widens the per-eruption range of
connection angles from a median 33 deg (L1 + STA) to 99 deg (all four) for the 45 SERPENTINE events.
Question: with SolO and PSP added, does the core width grow with CME speed in 2018-2023?

## Data
- Eruptions and primary rows: exactly the frozen v2 primary inputs (435 eruptions, 1015 rows, same
  limits, same z scaling), as used by REAL_RESULT.md and period.py.
- Added rows: SolO and PSP ~25-40 MeV proton peaks from the SERPENTINE catalog (Dresing et al. 2024,
  A&A 687, A72; Zenodo 15599147, file sep-sc25.csv, sha256 76a1519a71153f8a5a0b2951327dd0acf85a12c4a5b08fc8a9f8be844be2f880),
  matched to v2 eruptions by the inventory merge (all 45 match; parker_multisc_inventory ADDENDUM item 2).
  BepiColombo is not used (only effective energies; no wind; 27 of 45 unknown).
- Instruments (Dresing et al. Table 1): SolO/EPD-HET 25.09-41.18 MeV, PSP/EPI-Hi-HET 26.91-38.05 MeV;
  units (s cm2 sr MeV)^-1, the same as the primary catalog; peak = global maximum, at least 10-min averages.

### Which eruptions get SolO and PSP rows (eligibility, fixed in advance)
SERPENTINE includes an event if at least two spacecraft show a significant 25-40 MeV increase, judged
by eye, with no completeness claim. So for an event seen by only one primary spacecraft, inclusion
depended on what SolO, PSP or BepiColombo saw; adding its SolO/PSP rows would select on the outcome.
Of 82 primary eruptions in the SERPENTINE window (2020-11-29 to 2023-05-16), 52 were seen at both L1
and STA in the primary catalog; 38 of those are in SERPENTINE, 14 are not; 7 SERPENTINE events had one
primary detection.
- Rule E: SolO and PSP rows are added only for eruptions that (i) are in SERPENTINE, (ii) are detected
  at both L1 and STA in the primary catalog, and (iii) SERPENTINE itself records as events at L1 and at
  STA (peak value with a peak time). For these, SERPENTINE's two-spacecraft rule was met without SolO or
  PSP, so their SolO/PSP values did not decide inclusion. Expected about 38 eruptions; the exact count is
  computed from L1/STA fields only, before any SolO/PSP value is read, and reported.
- Assumption stated in the paper: among two-detection eruptions, SERPENTINE's inclusion (38 of 52) does
  not depend on the SolO/PSP intensities. Not testable from the data; stress-tested in scenario M below.

### Row status for SolO and PSP (fixed in advance)
- Detection: a numeric peak with a peak time, and a 25 MeV comment that does not begin "No event".
- Non-detection: a numeric value without a peak time, or a comment beginning "No event". Dresing et al.
  Sec. 4.3: the value is then the background intensity; it is used as that row's detection limit
  (censored: true peak below ln(value / UNIT)).
- Missing (row dropped): no numeric value (blank, "Data gap", "Large data gaps").
- Conflict (peak time present but comment "No event", or the reverse): counted. If more than 3 rows
  conflict, STOP and show the owner before going on.
- ln intensity = ln(peak / UNIT), UNIT = 1e-3 as in v2.
- Geometry: relative longitude, distance r and footpoint shift as the inventory (ADDENDUM items 2, 7, 8):
  measured wind when at least 1 valid hour of the 6 before the anchor, else the same eruption's L1
  measured wind, else 400 km/s.

## Model C25 (code to be written in this folder; nothing in ../v2 or ../../paper_apj changes)
The period joint model of PERIOD_RULES.md (strength a = a0_p + a1_p z, log width s = s0_p + s1_p z,
p = early (eruption year <= 2017) or late (>= 2018); shared footpoint offset, event and within-event
noise, centre and width spread, outlier share, STA and STB levels, frozen bounds, limits, grid), plus:
1. levels sc_SolO and sc_PSP for the new rows (bounds [-3, 3]; instrument and channel differences);
2. a radial term -alpha ln(r / 1 AU) on every row (near-Earth and STEREO rows have r close to 1),
   alpha in [0, 6] (revision 1: was [0, 4]; Lario et al. 2006: peak intensities R^-2.7 to R^-1.9 for 4-13 and 27-37 MeV);
3. the selection correction divides by P(at least one detection among the PRIMARY rows only), because
   the eruption entered the sample through the primary catalog; SolO/PSP rows enter the likelihood but
   not the selection probability;
4. SolO/PSP non-detections censored at their own background value.
A test confirms that C25 without the new rows reproduces period.py's real loss to 1e-8.
Estimator: rough grid then the fine v2 grid, L-BFGS-B, float64; five equivalent units on the real data
(as real_data.STARTS), one start in simulations; eruption-clustered sandwich errors, bound parameters
held fixed. Valid fit: converged and no parameter on a bound outside v2's harmless list.

Estimand: s1_late. Late width ratio fastest/slowest third R_late = exp(2.192 s1_late) (full-sample z gap,
as TAIL_RULES.md). Reported with it: s1_early, D = s1_late - s1_early, alpha, sc_SolO, sc_PSP.

## Stage 1: power check (simulation only; GPU 7 after the tail run)
Geometry: the real v2 geometry plus SolO/PSP rows for the eligible eruptions (positions and r real; the
row pattern of detections drawn by the model). Truth: the real joint period fit (period_real.json, full
vector from period.py), with s1_early = 0, alpha = 1.9, sc_SolO = sc_PSP = 0, unless stated. SolO and PSP
detection limits are set so that their simulated detection shares match the aggregate shares already
seen in SERPENTINE comments over all 45 events (SolO about 26/43, PSP about 26/36); per-spacecraft limits
for L1, STA, STB as frozen v2. Each data set is drawn until at least one PRIMARY spacecraft detects.

| scenario | truth (late ratio) | data sets | seed |
|---|---|---|---|
| N0 null | s1_late = 0 (1.00) | 100 | 23000 |
| P124 | s1_late = 0.098 (1.24) | 40 | 23001 |
| P150 | s1_late = 0.185 (1.50) | 50 | 23002 |
| P172 | s1_late = 0.247 (1.72, the report-only R5 late estimate) | 50 | 23003 |
| M selection stress | null; SolO/PSP rows simulated for all 52 two-detection eruptions (positions from the inventory's hourly COHO tables), kept only for the 73% with the highest simulated SolO/PSP maximum (38 of 52) | 30 | 23004 |
| O calibration stress | null; sc_SolO = +1, sc_PSP = -1, alpha = 2.7 | 30 | 23005 |
Comparison: N0 and P172 are also fitted with the period model WITHOUT SolO/PSP rows, to measure the gain.
Practice: seeds 23900-23905, 6 data sets each; practice may change code, never these rules; code locked
(C25_CODE.sha256) before the counted run. Cost: about 450 fits, about 5.5 h on GPU 7 with 2 workers.

Calibrated test (fixed now): z = s1_late / se. Critical value c = max(1.96, 95th percentile of z in N0).
"Late widening declared" if z > c. Calibrated interval: s1_late +- 1.96 k se, k = max(1, SD of the N0
estimates / median N0 se).

### Stop rules (if any fails: STOP, do not read SolO/PSP values, show the owner)
- G1 validity: at least 95% valid fits in every scenario.
- G2 bias: |median(s1_late estimate - truth)| <= 0.04 in N0, M and O.

### Worth-reading rule
- G3: declared in at least 80% of P172, AND the median calibrated upper 95% bound of R_late in N0 is at
  most 1.5. If G3 fails, the SolO/PSP values are NOT read; the paper states that the 45 SERPENTINE events
  cannot settle 2018-2023 and gives the expected interval from N0 (itself a useful, citable answer).
- Reported either way: size at 1.96 and at c, power per scenario, median interval of R_late, bias per
  scenario, median se with and without SolO/PSP.

## Stage 2: real data (only if G1, G2 and G3 pass; one run)
Model C25 on the real inputs. Exactly one statement applies:
1. Late widening declared: "with Solar Orbiter and Parker Solar Probe, the core width grows with CME speed
   in 2018-2023 (R_late, calibrated 95%)". The headline is then restricted to 2009-2017 and the title changes.
2. Not declared and calibrated upper bound of R_late <= 1.5: "no widening is found in 2018-2023 either;
   at most U".
3. Not declared and upper bound > 1.5: "2018-2023 remains weakly constrained even with SolO and PSP".
Report only (no statement changes): alpha fixed at 1.9; PSP rows flagged "not in nominal orientation"
removed; rows whose comments say the peak may be masked or sits on a previous event's decay removed;
measured wind only; the 7 one-detection SERPENTINE events' SolO/PSP rows added (selected on outcome,
labelled); D with its calibrated interval; the observed-vs-predicted SolO/PSP detection shares by band.

## What has been seen before these rules (exposure record)
- SERPENTINE: column names; number formats with digits masked; science_case texts (event descriptions
  such as "widespread", "narrow-spread", spacecraft counts; not linked to CME speed); aggregate counts
  of 25 MeV comment wordings over all 45 events (SolO 17 "No event"; PSP 10 "No event" variants and at
  least 9 "not in nominal orientation"); the comments of the 11 rows with no value (data gaps or blank).
- The inventory's per-event SolO/PSP flags (numeric value = "yes"), seen with geometry by the earlier
  counts-only study. These flags count background values as detections (see below), so they carry
  little outcome information.
- No SolO or PSP numeric value. L1 and STA values were already used in the v2 real result.

## Side finding to record
The parker_multisc_inventory merge (ADDENDUM item 5) marked a SERPENTINE row "yes" whenever the peak
field held a number. Dresing et al. put the background in that field when there is no event, so about
17 SolO and 10 PSP rows labelled detected are non-detections. That study is closed; its SolO/PSP counts
(report.md table) are wrong and must not be reused.

## Limits stated in advance
45 SERPENTINE events, about 38 eligible; three new nuisance parameters; inclusion among two-detection
eruptions assumed unrelated to SolO/PSP intensities; SolO/PSP channels (25-41 MeV) differ from the
primary ~25 MeV channels, absorbed by sc_SolO and sc_PSP only on average; PSP pointing issues only in a
report-only check.

## Owner decisions (2026-11-29)
1. Eligibility rule E. 2. alpha free in [0, 4] (revision 1: [0, 6]); fixed 1.9 report only. 3. G3 bars as written.
4. Late period = 2018 onward.

## Revision 1 (2026-11-29 ~19:25 MST, after practice, before any counted run or real fit)
Version 1 is kept as C25_RULES_v1.md (sha256 8bda51eb...). Approved by the owner on 2026-11-29: "Widen alpha to 0-6,
launch (Recommended)" (asked: amend the rules before launching, alpha limit 0-6, nothing else changed, or launch the
rules as approved, or hold).
Reason: practice (seeds 23900-23905, 6 data sets each, rows_practice_049ff34fd7b2.jsonl, practice_summary.json; code
before the pre-lock review fixes) showed alpha weakly identified: 95% range of estimates 0.59 to 2.86 at truth 1.9 (N0)
and 1.37 to 3.67 at truth 2.7 (O), with 1 of 6 O fits on alpha = 4.0, which counts as invalid. With at most 1 invalid
fit allowed in O's 30 data sets, G1 would then turn on where a nuisance limit sits rather than on the estimator.
One change, nothing else: alpha's upper limit 4 -> 6. Pass marks, scenarios, seeds, replicates, calibration, statements
and the harmless list are unchanged.
Practice in numbers, for the record only (6 data sets each; not a gate): valid share 1.0 in all but O (5/6);
median bias of s1_late N0 -0.027, M -0.045 (with M limits calibrated before the review fix), O -0.016; declared at
1.96: N0 0/6, P124 3/6, P150 4/6, P172 5/6; median calibrated upper bound of R_late in N0 1.38; median se of s1_late in
N0 0.071 with SolO/PSP rows and 0.085 without.
