# Rules for the first use of real intensities (APPROVED)

Approved by the owner on 2026-11-28: approve in advance; run automatically after the simulation only if conditions (a) to (c) of section 7 hold; R4 and R5 report only.
Counted checks: R1-R3

This is draft 3 (`REAL_DATA_RULES_DRAFT_v3.md`) with the owner's two decisions
written in and the conditions for the automatic run fixed in section 7. Drafts 1
to 3 are kept. **No real intensity had been read when these rules were approved.**
They are locked with the code (`make_lock.py`) before any value is read.

## 1. What a result can claim

- **Exploratory only.** `parker_multisc_inventory/PROTOCOL.md` records that
  Cycle 25 was already opened, so a 2009 to 2023 result cannot confirm anything.
- The reserved confirmation sample (onset on or after 2025-09-11) stays sealed.
  Using it needs the owner's release and a separate frozen analysis.
- Any paper that uses Cycle 23 must disclose the earlier Cycle 23 exposure.

## 2. Source and sample

- Source: Harvard Dataverse datafile 10809341, `SEPlist3.tab` (version 3,
  published 2025-01-08). Its sha256 must equal `476afd99...6b6d`, the file the
  sample was built from. The run stops before reading any value if it differs; a
  fix is then made and locked again, and recorded, before any value is read.
- The file's own description: values are the **peak ~25 MeV proton intensity**,
  generally within the first ~12 h, in (MeV s cm^2 sr)^-1. "..." means not
  detected above about 1e-4, close to the instrument thresholds. "BG" means
  elevated background from an ongoing event. "D" in a location column means the
  location was inferred from the CME direction in DONKI. The base law (Bruno and
  Richardson, evaluated at 25 MeV) matches the catalog's energy.
- Sample: the rows of `rows.npz` with a known CME speed, 442 eruptions and 1,022
  spacecraft cases. Seven eruptions have no detection among their usable cases
  (one usable case each) and are left out, because the selection correction
  conditions on at least one detection among the cases in the data. **Analysis
  sample: 435 eruptions, 1,015 cases, 709 detections.**

## 3. Reading the intensities

- Cell rules (`parse_cell` in `real_data.py`): "..." is a non-detection; a positive
  number is a detection at that peak intensity; "> x" is a detection given as a
  lower limit and used at x; a number that is not positive, and anything else, is
  unknown. Flags-only check of the analysis sample: 707 positive values, 2 lower
  limits (in 2 different eruptions), 313 "...", nothing else. BG and DG cases were
  already outside the sample.
- Integrity: every analysis case must be a detection or a non-detection that
  agrees with the saved flag, or the code stops. Checked 2026-11-28: all agree.
- **Unit.** Each detection enters as ln(I / 1e-3 (MeV s cm^2 sr)^-1). The frozen
  estimator bounds the level parameter a0 to [-6, 6]. In catalog units the
  documented threshold is ln(1e-4) = -9.2, against -1.63 in the synthetic test,
  so a0 would need about -7.6. On synthetic data shifted by that much, a0 stopped
  at -6 and the width slope moved from 0.208 to 0.260 (P1, truth 0.20). In the
  chosen unit the threshold sits at -2.30.
- Values are read only by `real_data.py run`, under the safeguards in section 8.

## 4. Primary analysis

- The frozen estimator (`model.py`, `gate.py`, unchanged and checked against
  `code.sha256` at run time), fitted from five equivalent units: ln intensities
  shifted by -1, -0.5, 0, +0.5 and +1 before fitting. The fit with the lowest
  finite loss is kept. Reason: on one of three synthetic data sets, two of six
  starts stopped at a loss 2.6 worse and moved s1 by 0.004 (0.3 standard errors).
- **Interpretable** means: converged, finite loss, no error, and on no bound
  except the harmless ones. Harmless: the lower bounds of the centre spread and
  the width spread (they mean "none"), and both bounds of the outlier share. An
  outlier share at its upper bound of 0.4 is a ridge between the two noise terms:
  538 of the 6,000 confirmation fits ended there, with the same coverage and
  median slope as the rest, and the confirmation counted them as they came out.
  No other bound was reached in the confirmation.
- A width change with CME speed is declared only if |s1 / se| > 1.96, with the
  eruption-clustered standard error.
- Always report s1 with a 95% interval, and the implied width ratio between the
  fastest and slowest thirds of eruptions.

Outcomes, tested in this order (the code prints the words in the first column):

| Outcome | When | What may be said |
|---|---|---|
| not interpretable | the primary is not interpretable | report why; no width result |
| not declared | the primary is interpretable, \|s1/se\| at most 1.96 | no clear width change; report the interval; this does not show there is none |
| declared, a counted check is not interpretable | a counted check is not interpretable | whether the result holds is not known; report which check and why |
| declared, a counted check disagrees | a counted check is not declared, or has the other sign | the result depends on analysis choices |
| declared and holds, positive | every counted check is declared with the same sign, s1 above 0 | in this sample and under this model, fitted width rises with CME speed |
| declared and holds, negative | the same, s1 below 0 | reported as unexpected; no explanation is claimed without a new test |

## 5. Checks fixed in advance

Every analysis uses the five starts. In each, eruptions left without a detection
are dropped. A counted check "agrees" if it is interpretable and declared with the
primary's sign. **Counted: R1, R2 and R3 (owner's decision).**

| Check | Definition | Sample (eruptions) | Counts toward "holds" |
|---|---|---|---|
| R1 | Each spacecraft's limit set separately for 2009 to 2014 and for 2015 to 2023, as the weakest detection in each | 435 | yes |
| R2 | On each spacecraft with n detections, the k = floor(5% of n) weakest detections, and any detection tied with the k-th weakest, become non-detections; its limit rises to the weakest remaining detection. At least 16 (L1), 12 (STEREO-A) and 6 (STEREO-B) change; the exact numbers are recorded | about 435 | yes |
| R3 | Eruptions whose location carries D or ? are left out | 400 | yes |
| R4 | Each spacecraft left out in turn | without L1 294, without STEREO-A 387, without STEREO-B 414 | no, report only (owner's decision) |
| R5 | 2009 to 2017 and 2018 to 2023 fitted separately | 312 and 123 | no, report only (owner's decision) |
| R6 | The 2 eruptions with a lower-limit value left out. This selects on the outcome (they are the brightest values), so it is only a sensitivity check | 433 | report only |

## 6. Comparisons and model checks

- **Detection only:** the same likelihood with each detection entering only as
  "above its limit". Without values its noise terms are poorly determined, and
  in the simulation it often ends on a bound. It is reported with its status; if
  it is not interpretable, no comparison is drawn from it.
- **Fit check:** observed against predicted detection share (from the fitted
  model, given that the eruption is in the sample), by speed third and by
  distance from the magnetic footpoint (0-45, 45-90, 90-135, 135-180 degrees).
  Shown whatever the result.

## 7. Simulation check, and the conditions for the automatic run

`sim_checks.py` runs the analyses on 100 new synthetic data sets (seed 5000) for
each of four scenarios: C_N8 and C_P2 as N8 and P2 of the final test, and C_N9
and C_P3, the same two with each spacecraft's limit shifting by a random amount
(SD 0.5 in ln) between 2009 to 2014 and later years, which no estimator is told.

**The real run starts automatically only if the simulation finished all 400 data
sets and all three conditions hold, each in every scenario it names** (computed
by `auto_gate.py` with the verdict and bound rules above, counted checks R1 to
R3):

- (a) In C_N8 and in C_N9 (no width change), "declared and holds" (either sign)
  in at most 10% of data sets.
- (b) In C_P2 and in C_P3 (width slope 0.20), "declared and holds, positive" in
  at least 80% of data sets.
- (c) In every scenario, the primary or a counted check is not interpretable in
  at most 5% of data sets.

If any condition fails, or the simulation does not finish, nothing is run and the
owner is shown the results. The results go to `SIM_CHECK_RESULT.md`.

Limits on what the simulation shows, stated in advance:

- The checks are fitted from one start there (the primary from five); R6 is not
  simulated (synthetic data have no lower limits). Five starts can only lower the
  loss.
- The limit shift happens at R1's own split year, and only on L1 and STEREO-A.
  A pass shows robustness to that kind of shift only, not to limits that vary
  with background or activity. `sim_extra.py` (limits rising with CME speed) is
  run afterwards and reported; it is not a condition.
- Every scenario has one width slope for all spacecraft and years, so the
  simulation measures what counting R4 and R5 costs, not what it protects against.
- Shifted and unshifted scenarios use different random draws, so their
  difference carries simulation noise.

## 8. Running once

- `real_data.py run` refuses unless `REAL_DATA_LOCK.sha256` lists and matches
  these rules, the real-data code and tests, the frozen estimator and its inputs.
- Before any value is read it writes an entry to `REAL_DATA_ATTEMPTS.log`, and it
  checks that the GPU has at least 10 GB free.
- Each analysis is saved to `real_partial.jsonl` as it finishes, primary first. A
  failure in a non-primary analysis is recorded and counts as "not interpretable".
- If an attempt is interrupted, only the same lock may resume it, and only the
  missing analyses are fitted. A different lock is refused; using one needs the
  owner's written release and is reported as a change made after the values were
  read.
- `real_result.json` records the lock digest, the catalog hash and retrieval time,
  the R2 counts and the software versions. A finished run cannot be repeated.
  `real_report.py` turns it into `REAL_RESULT.md` with fixed tables.

## 9. Changes since draft 1

Unit 1e-3; five starts; the harmless bounds; the seven eruptions without a usable
detection; R6 added; the R2 tie rule; the outcome table made exclusive; checks
must converge; non-positive cells; the one-shot safeguards of section 8; the
catalog hash and retrieval time recorded (asked for in draft 1, missing from
draft 2); the owner's decisions and the conditions of section 7 (this version).
Draft 1 noted that a slope of 0.10 was detected in every practice data set; the
final test confirmed this (500 of 500). The independent review (four reviewers,
each checked by a skeptic) and the fixes are listed in `REAL_DATA_LOG.md`.

## 10. Not allowed

- Changing the model, the sample or these rules after reading intensities, for
  the primary result. Any later change is labelled "after seeing the data".
- Calling the result confirmation, discovery or "first".

## Owner's decisions (2026-11-28)

1. Rules approved in advance, with the automatic run conditional on section 7.
2. R4 and R5 are reported only; R1, R2 and R3 decide "holds".
3. Nothing about the sealed post-September-2025 sample.
