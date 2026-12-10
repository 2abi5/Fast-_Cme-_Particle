# Rules for the first use of real intensities (DRAFT, not frozen)

Draft written 2026-11-27 for the owner to review. **Nothing has been downloaded
or opened.** These rules apply only if the final synthetic test passes. They
become binding when approved and hashed, before any intensity is read.

## 1. What a result can claim

- **Exploratory only.** `parker_multisc_inventory/PROTOCOL.md` records that
  Cycle 25 was already opened, so a result from 2009 to 2023 cannot confirm
  anything.
- The reserved confirmation sample (onset on or after 2025-09-11) stays sealed.
  Using it needs the owner's release and a separate frozen analysis.
- The earlier Cycle 23 exposure in that protocol must be disclosed in any paper
  that uses Cycle 23.

## 2. Sample

- The same eruptions and spacecraft cases the synthetic test was built on: rows
  of `rows.npz` with a known CME speed (about 440 eruptions, 1,022 cases).
- No event is added or removed after an intensity has been read, except by the
  rules below.

## 3. Reading the intensities

- Saved files hold detection flags only. The source table
  (Harvard Dataverse, datafile 10809341) must be downloaded again.
- **Before approval:** confirm from the catalog's documentation the energy band,
  units, and the meaning of every mark attached to a value. The base law is
  evaluated at 25 MeV. The band of the catalog values is **not yet confirmed**;
  record any mismatch.
- Write the parser from the documentation. It prints counts only.
- **Integrity check:** the detection flags it derives must equal the saved flags
  in every row. If any differ, stop.
- A numeric value is a detection (natural log). A recorded non-detection is below
  the limit. "Unknown" cases are left out, as before. How to treat each kind of
  qualified value is fixed before download.
- Save the raw file's hash and retrieval time.

## 4. Primary analysis

- The code that passed the synthetic test, unchanged, run once.
- Primary quantity: the width slope s1 with its eruption-clustered standard error.
- A width change with CME speed is declared only if |s1 / se| > 1.96.
- Always report s1 with a 95% interval, and the implied width ratio between the
  fastest and slowest thirds of eruptions.

| Outcome | What may be said |
|---|---|
| Declared, s1 above 0, and every check in section 5 holds | In this sample and under this model, fitted width rises with CME speed |
| Declared, s1 below 0 | Report it as unexpected; no explanation is claimed without a new test |
| Declared, but a check fails | The result depends on analysis choices |
| Not declared | No clear width change. Report the interval. This does not show there is none |

On sensitivity: in practice runs a slope of 0.10 was detected in every synthetic
data set. That is practice evidence under assumed noise, and it is not one of the
final test's rules.

## 5. Checks fixed in advance

A declared result "holds" only if, in every check, s1 keeps its sign and its 95%
interval excludes zero.

| Check | Why |
|---|---|
| R1. Limits estimated separately for 2009 to 2014 and for later years | Detection limits change with time and background |
| R2. On each spacecraft, treat the weakest 5% of detections as non-detections and raise its limit to match | The limit comes from the weakest detection, so a single odd value could set it |
| R3. Leave out eruptions whose source longitude carries a doubt flag | Longitude errors affect width |
| R4. Leave out each spacecraft in turn | One instrument could drive the result |
| R5. Fit 2009 to 2017 and 2018 to 2023 separately (report; too few cases may make an interval wide) | Different solar cycles |

R1, R2 and R5 need new code. It is written and tested on synthetic data before
approval. R4 and R5 remove much data, so the owner should decide before approval
whether they count for "holds" or are reported only.

## 6. Comparisons and model checks

- **Simpler method:** the same model using only yes or no detections. Report both
  slopes and intervals. This shows what the intensities add.
- **Fit check:** observed against predicted detection share, by speed third and
  by distance from the magnetic footpoint. Show it whatever the result.

## 7. Not allowed

- Changing the model, the sample or these rules after reading intensities, for
  the primary result. Any later change is labelled "after seeing the data".
- Calling the result confirmation, discovery or "first".

## Decisions needed from the owner

1. Approve, change or reject these rules.
2. Whether R4 and R5 count toward "holds".
3. Nothing now about the sealed post-September-2025 sample.
