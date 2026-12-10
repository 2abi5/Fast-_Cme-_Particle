# Steps 1 to 3: fixed before any version-2 run

Written 2026-11-27. The rules below may not change. The version-1 gate (3 of 4)
stays on record as a fail.

## Step 1: width against strength, stress tested

Synthetic intensities on the real geometry and speeds. No real intensity is read.

**Two phases.**
- **Development** (seeds starting 1000): the model and estimator may be changed
  as often as needed. Every version tried is listed in `DEVELOPMENT.md`.
- **Confirmation** (seeds starting 20261128, never used in development): the
  frozen code is hashed, run **once**, 500 data sets per scenario. That run alone
  decides.

**Test for a width change (fixed):** |s1| divided by its standard error above
1.96, with a standard error that treats eruptions as clusters (sandwich form).
No cut-off is tuned from simulations, because real data could not supply one.

| Scenario | Truth | Nuisance not given to the estimator |
|---|---|---|
| N0 | no width change | none |
| N1 | strength grows faster with speed (a1 = 0.5) | none |
| N2 | no width change | window centre differs per eruption, SD 20 deg |
| N3 | no width change | centre SD 30 deg |
| N4 | no width change | width differs per eruption at random (SD 0.25 in ln) |
| N5 | no width change | heavy-tailed noise (Student t, 4 d.f., same variance) |
| N6 | no width change | detection limits differ by spacecraft (SD 0.5 in ln, drawn per data set) |
| N7 | no width change | CME speed measured with error (SD 0.15 in ln) |
| N8 | no width change, a1 = 0.5 | N2 (SD 20), N4, N5, N6, N7 together |
| P1 | width grows, s1 = 0.20 | none |
| P2 | width grows, s1 = 0.20 | everything in N8 |

**Rules, all required, on the confirmation run:**
- A: in **each** of N0 to N8 a width change is declared in at most 10% of data sets.
- B: power in P1 at least 80%.
- C: power in P2 at least 80%.
- D: median s1 in P1 and in P2 within 0.07 of 0.20.

Reported only: power for s1 = 0.10.

**If confirmation fails,** report which rule and why. A further version is a new
numbered round with new unused seeds, and every round stays in the record.

## Step 2: prior work on this exact design

Search for: censored or upper-limit fits of particle intensity against longitude;
corrections for catalogs that include only detected events; neural corrections to
an empirical particle model; and per-eruption width estimated from non-detections.
**Stop** if a published work already estimates per-event or speed-dependent width
**and** strength jointly using non-detections with a learned correction. Otherwise
list the closest works and what remains. "Not found" never means "new".

## Step 3: all fast eruptions (counts only)

- Source: NASA CCMC DONKI CME analyses, most accurate only, speed at least
  600 km/s, 2010-01-01 to 2023-12-31. Request limited to those dates.
- A CME is **linked** to a catalog particle event when its start is from 2 h
  before to 3 h after the catalog solar event hour; the fastest linked CME is used.
- Observers: STEREO-A, STEREO-B, near-Earth. For linked CMEs, detection comes from
  the catalog (yes, no, unknown). For other CMEs a spacecraft is **unknown** if it
  was not operating, or if a catalog event detected at that spacecraft began in
  the 72 h before; otherwise it is **not detected**.
- Needed for each observer case: CME longitude, spacecraft position, measured
  wind in the 6 h before the CME start.
- **Enough** means at least 500 linked-or-unlinked CMEs, at least 100 CMEs with a
  detection, and at least 300 usable not-detected cases. **Rare** means detections
  are at most 20% of usable observer cases (reported, not a stop rule).
- No particle intensity is read.

Known weakness fixed in advance: "not detected" for unlinked CMEs rests on the
catalog's completeness and on a 72 h background rule, not on checking each
spacecraft's data.
