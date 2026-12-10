# Rules for the first use of real intensities (DRAFT 2, not approved)

Draft 2, written 2026-11-28. It replaces draft 1 (kept as
`REAL_DATA_RULES_DRAFT_v1.md`). **No real intensity has been read.** The catalog
was opened only with every digit removed, or reduced to detection flags. On
approval this file is saved as `REAL_DATA_RULES.md` and locked with the code
before any value is read.

## 1. What a result can claim

- **Exploratory only.** `parker_multisc_inventory/PROTOCOL.md` records that
  Cycle 25 was already opened, so a 2009 to 2023 result cannot confirm anything.
- The reserved confirmation sample (onset on or after 2025-09-11) stays sealed.
  Using it needs the owner's release and a separate frozen analysis.
- Any paper that uses Cycle 23 must disclose the earlier Cycle 23 exposure.

## 2. Source and sample

- Source: Harvard Dataverse datafile 10809341, `SEPlist3.tab` (version 3,
  published 2025-01-08). Its sha256 must equal `476afd99...6b6d`, the file the
  sample was built from (checked again 2026-11-28).
- The file's own description: values are the **peak ~25 MeV proton intensity**,
  generally within the first ~12 h, in (MeV s cm^2 sr)^-1. "..." means not
  detected above about 1e-4, close to the instrument thresholds. "BG" means
  elevated background from an ongoing event. "D" in a location column means the
  location was inferred from the CME direction in DONKI. The base law (Bruno and
  Richardson, evaluated at 25 MeV) therefore matches the catalog's energy.
- Sample: the rows of `rows.npz` with a known CME speed, 442 eruptions and 1,022
  spacecraft cases. Seven eruptions have no detection among their usable cases
  (each has one usable case). They are left out, because the selection correction
  conditions on at least one detection among the cases in the data. **Analysis
  sample: 435 eruptions, 1,015 cases, 709 detections.**

## 3. Reading the intensities

- Cell rules (`parse_cell` in `real_data.py`): "..." is a non-detection; a number
  is a detection at that peak intensity; "> x" is a detection given as a lower
  limit and used at x; anything else is unknown. A digit-masked count of the
  sample shows 707 plain numbers, 2 lower limits and 313 "...". The BG and DG
  cases were already outside the sample.
- Integrity: every analysis case must be a detection or a non-detection that
  agrees with the saved flag, or the code stops. Flags-only check on 2026-11-28:
  all 1,022 agree.
- **Unit.** Each detection enters as ln(I / 1e-3 (MeV s cm^2 sr)^-1). The frozen
  estimator bounds the level parameter a0 to [-6, 6]. In catalog units the
  documented threshold is ln(1e-4) = -9.2, against -1.63 in the synthetic test,
  so a0 would need about -7.6. On synthetic data shifted by that much, a0 stopped
  at -6 and the width slope moved from 0.208 to 0.260 (P1, truth 0.20) and from
  -0.012 to +0.011 (N8). In the chosen unit the threshold sits at -2.30. When no
  bound is reached, a unit change only moves a0.
- Values are read only by `real_data.py run`. It refuses unless
  `REAL_DATA_LOCK.sha256` lists and matches these rules, the real-data code and
  tests, the frozen estimator and its inputs, and it refuses a second run.

## 4. Primary analysis

- The frozen estimator (`model.py`, `gate.py`, unchanged), fitted from five
  equivalent units: ln intensities shifted by -1, -0.5, 0, +0.5 and +1 before
  fitting. The fit with the lowest loss is kept. Reason: on one of three
  synthetic data sets, two of six starts stopped at a loss 2.6 worse than the
  others and moved s1 by 0.004 (0.3 standard errors). Keeping the best of
  several starts gives the same maximum likelihood estimate, found more reliably.
- **Not interpretable** if the kept fit has not converged, or ends on any bound
  other than the lower bounds of the centre spread, the width spread or the
  outlier share (those three mean "none").
- A width change with CME speed is declared only if |s1 / se| > 1.96, with the
  eruption-clustered standard error.
- Always report s1 with a 95% interval, and the implied width ratio between the
  fastest and slowest thirds of eruptions.

| Outcome | What may be said |
|---|---|
| Declared, s1 above 0, and every counted check holds | In this sample and under this model, fitted width rises with CME speed |
| Declared, s1 below 0 | Report it as unexpected; no explanation is claimed without a new test |
| Declared, but a counted check fails | The result depends on analysis choices |
| Not declared | No clear width change. Report the interval. This does not show there is none |
| Not interpretable | Report why; no width result |

## 5. Checks fixed in advance

A declared result **holds** only if, in every counted check, the fit is
interpretable, s1 keeps its sign and its 95% interval excludes zero. Every
analysis uses the five starts. Eruptions left without a detection are dropped in
each analysis.

| Check | Definition | Sample (eruptions) | Counts toward "holds" |
|---|---|---|---|
| R1 | Each spacecraft's limit set separately for 2009 to 2014 and for 2015 to 2023, as the weakest detection in each | 435 | yes |
| R2 | On each spacecraft, the weakest 5% of detections (rounded down) become non-detections and its limit rises to the weakest remaining detection | about 435 | yes |
| R3 | Eruptions whose location carries D or ? are left out | 400 | yes |
| R4 | Each spacecraft is left out in turn | 294, 387, 414 | **owner decides**; suggested: report only |
| R5 | 2009 to 2017 and 2018 to 2023 are fitted separately | 312 and 123 | **owner decides**; suggested: report only |
| R6 | The 2 eruptions with a lower-limit value are left out | 433 | report only |

## 6. Comparisons and model checks

- **Detection only:** the same likelihood with each detection entering only as
  "above its limit". Report both slopes and intervals. This shows what the
  intensities add.
- **Fit check:** observed against predicted detection share (from the fitted
  model, given that the eruption is in the sample), by speed third and by
  distance from the magnetic footpoint (0-45, 45-90, 90-135, 135-180 degrees).
  Shown whatever the result.

## 7. Simulation check of these analyses (before approval)

`sim_checks.py` runs every analysis above on 100 new synthetic data sets (seed
5000) for each of four scenarios: N8 and P2 as in the final test, and **N9 and
P3**, the same two with each spacecraft's limit shifting by a random amount (SD
0.5 in ln) between 2009 to 2014 and later years, which no estimator is told.
Reported, not a gate. Results will be added here; approval should wait for them.

## 8. Not allowed

- Changing the model, the sample or these rules after reading intensities, for
  the primary result. Any later change is labelled "after seeing the data".
- Calling the result confirmation, discovery or "first".

## Decisions needed from the owner

1. Approve, change or reject these rules (after section 7 is filled in).
2. Whether R4 and R5 count toward "holds".
3. Nothing now about the sealed post-September-2025 sample.
