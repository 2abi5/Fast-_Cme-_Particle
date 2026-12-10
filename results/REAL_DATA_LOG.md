# Real-data preparation log (no intensity read)

## 2026-11-28

- **Documentation.** Read the Dataverse file description of datafile 10809341
  (`SEPlist3.tab`, version 3): peak ~25 MeV proton intensity, (MeV s cm^2 sr)^-1;
  "..." not detected above about 1e-4; "BG" elevated background; "D" location
  from the CME direction in DONKI. The energy matches the 25 MeV base law.
- **Formats, digits masked in memory.** Re-downloaded the file (sha256 matches
  the earlier download). Each run of digits was replaced by one "#"
  (`re.sub(r"\d+", "#", cell)`) before anything was counted; no value was printed
  or saved. The script is kept as `real_mask_census.py`. (An earlier version of
  this line said every digit; that was wrong.) Analysis sample: "#.#" 671, "#" 36,
  "> #" 2 (detections), "..." 313 (non-detections). Outside the sample: DG 216,
  BG 70, "..." 18, "#.#(ESP)" 1, "> #.#" 2, numbers 24. Derived flags equal the
  saved flags in all 1,353 cells (451 rows x 3).
- **Seven eruptions** in the known-speed sample have no usable detection (one
  usable case each). They must be left out for the selection correction to hold.
- **Unit problem found.** The frozen bounds on a0 are [-6, 6]; in catalog units
  a0 would need about -7.6. Synthetic test (seed 7000, frozen code): shifting
  ln intensities by -0.67 or -4.00 leaves s1 unchanged (0.2079 / 0.2079 in one
  P1 set), but a -7.58 shift puts a0 on its bound and moves s1 to 0.2600 (P1)
  and from -0.0116 to +0.0111 (N8). Chosen unit: 1e-3 (MeV s cm^2 sr)^-1.
- **Optimizer.** The same synthetic sets fitted from six equivalent units: in one
  of three, two starts stopped at a loss 2.6 worse (s1 0.2079 against 0.2041).
  The rules therefore keep the best of five starts.
- **Code.** `real_data.py` (reader, analyses, checks, verdict; values only after
  the lock), `sim_checks.py`, `test_real.py` (32 tests pass). The frozen files
  are unchanged (code.sha256 checks OK).
- **Flags-only check** (`real_data.py check`): file unchanged; all 1,022 analysis
  cases agree with the saved flags; 709 detections (707 values, 2 lower limits).
  Primary 435 eruptions, 1,015 cases; R3 400; R4 294, 387, 414; R5 312 and 123.
- **Simulation check** started about 14:02 (seed 5000, 4 scenarios x 100 data
  sets, interleaved; log `sim_checks.log`). A first start at about 13:57 was
  stopped after 3 data sets to interleave the scenarios; those 3 were deleted
  (same code otherwise; scores not looked at).

## 2026-11-28, independent review and fixes

Workflow `review-real-data-pipeline`: four reviewers (statistics, data and safety,
simulation check, rules against code), each followed by a skeptic who tried to
refute every finding. 37 findings; 3 refuted. None needs a change to a frozen file.
Main confirmed findings and what was done:

| Finding | Fix |
|---|---|
| An outlier share on its upper bound (0.4) made a fit "not interpretable", although 538 of 6,000 confirmation fits ended there with unchanged coverage and slope (found by three reviewers) | Treated as harmless, like the floors (rules section 4) |
| Values could be read, the run fail, and a rerun look like a first run | Attempt log written before reading; each analysis saved as it finishes; resume only under the same lock; GPU memory checked first (rules section 8) |
| Counted checks were not required to converge | Required; the outcome table is now exclusive and matches the printed words |
| R2's tie rule could change fewer than 5% of detections, possibly none | At least floor(5%) always change; counts recorded |
| The frozen files were not checked against code.sha256 at run time | Checked |
| A NaN loss could be kept as the best start | Only finite losses can win |
| A zero cell would stop the run after the values were read | Non-positive cells are unknown; the flags-only check found none |
| R6 count unverified; R4 sizes unlabelled; draft-1 items dropped silently | Verified (433), labelled, listed in rules section 9 |
| The simulation uses one start for the checks, does not simulate R6, and tests the limit shift only at R1's own split year | Stated in rules section 7 |

Code used by the running simulation is kept as `real_data_as_used_by_sim5000.py`
and `sim_checks_as_used_by_sim5000.py` (fingerprint 1bbdc07de2a2). The fixes do not
change any fit on synthetic data (R2 changes only when values tie, and synthetic
values never do); `sim_summary.py` re-scores the saved rows with the new bound and
verdict rules. Tests: 41 in `test_real.py` (39 fast ones pass; the two slow fitting
tests run on CPU while the GPUs are busy).

Flags-only check with the new code: 707 values, 2 lower limits, 313 non-detections,
no other kind; R6 433 eruptions; R2 changes at least 16, 12 and 6 detections.

Five-start check of the bound hits (CPU, first code version, simulated data set
C_P3 replicate 0, true slope 0.20): R1, R2 and R5 2018-2023 reach the same solution
from all five starts (identical loss and slope), with the outlier share at its
upper bound 0.4; slopes 0.182, 0.190 and 0.098. So the bound is a real ridge, not an
early stop. Under draft 2 this correct result would have been labelled "a counted
check fails"; under draft 3 it is "declared and holds".

Prepared for after approval: `make_lock.py` (locks only if the frozen files match,
the approved rules record the owner's approval and the counted checks, and these
agree with `real_data.COUNTED`) and `real_report.py` (writes REAL_RESULT.md with
the same tables whatever the result; tried on a synthetic example only).
Extra stress scenarios `sim_extra.py` (seed 8000; limits rising with CME speed,
0.5 per SD on every spacecraft and 1.0 per SD on STEREO-A only) are queued to start
when the main simulation ends, on GPUs 0, 3 and 4, leaving GPU 5 for the real run.
A first launcher would have waited forever (its own command line matched its
search); it was replaced by one that waits on the simulation's process ID.

## 2026-11-28 14:38 MST, owner's approval

Asked with the interim simulation (29 of 400 data sets). Answers: "Approve in
advance" (run automatically after the simulation, only if conditions (a) to (c)
hold) and "Report only" for R4 and R5. Written into `REAL_DATA_RULES.md` (draft 3
plus the decisions and the exact conditions, each applied per scenario, which is
the stricter reading). `auto_gate.py` computes the conditions; `after_sim.sh`
(started 14:41 MST, detached) waits for the simulation, then runs `auto_gate.py`,
the tests on GPU 5, `make_lock.py`, `real_data.py run` on GPU 5 and
`real_report.py`, stopping at the first failure. Its log is `after_sim.log`.

15:23 MST: the two slow fitting tests had hit their one-hour limit on CPU (exit 143,
not a failure). GPUs 1, 2, 6 and 7 had become free, so all 41 tests in
`test_real.py` were run on GPU 1: **41 passed**. The extra stress test
(`sim_extra.py 50`, 150 data sets) was started now on GPUs 6 and 7 instead of after
the main simulation; the queued start was cancelled so it cannot run twice.

## 2026-11-28 evening

- Dry run of `real_data.run()` with made-up values (scratchpad, the real catalog
  blocked): interruption and resume under the same lock worked (2 analyses reused,
  9 fitted, 11 saved once each); a repeat was refused; an injected failure was
  recorded and the other checks ran; R2 counts and lower limits were recorded; the
  report was written. The full run took about 38 minutes on one GPU.
- Stress test finished: see `SIM_EXTRA_RESULT.md`. No false positive result in 100
  null data sets; limits rising with speed bias the slope slightly negative.
- 19:45: main simulation at 328 of 400; conditions (a) to (c) pass so far.

## 2026-11-28 21:00 to 21:16 MST: the one real run

Simulation complete; conditions (a) to (c) held (SIM_CHECK_RESULT.md); 41 tests
passed; locked; one attempt, finished in 15 minutes (REAL_DATA_ATTEMPTS.log: one
start, one done). Lock files still match.

**Verdict: not declared.** s1 = +0.042 (95% -0.014 to +0.098); width ratio fastest
to slowest third 1.10 (0.97 to 1.24). R1, R2, R3 agree (none declared). Report-only:
R4 without L1 +0.125 and R5 2018-2023 +0.239 are declared; detection only is on a
bound (not interpretable, so no comparison is drawn). All five starts reached the
same loss; a0 = -0.45 (the unit choice kept it far from its bounds).

Notes written after seeing the result (not pre-specified, so descriptive only):
- Strength rises steeply with speed beyond the base law: a1 = 1.68 (se 0.22).
- Fitted noise is larger than the simulations assumed: event-to-event 2.73
  (assumed 1.15), within-event 1.00 (assumed 0.69). The s1 error (0.029) matches
  the simulated one (about 0.027), but size and power at the real noise level
  have not been simulated.
- Fit check: more detections than predicted 135-180 degrees from the footpoint
  (0.34 vs 0.29), fewer at 45-90 (0.79 vs 0.83): the tails may be heavier than a
  Gaussian.
- The R5 2018-2023 slope is a subset result among many and is not a finding.

## 2026-11-29, simulation at the real fitted noise (after the real run; reported)

`sim_realnoise.py` (seed 9000, 100 data sets per slope, primary, one start), every
nuisance at the real fit. Width slope 0: declared 6%, mean +0.001, coverage 0.94.
0.05: declared 33%. **0.10: declared 91%.** 0.20: declared 100%, coverage 0.89.
So the real interval (-0.014 to +0.098) is informative: a slope of 0.10 or more
would have been found about 9 times in 10.

2026-11-29: the real intensities were read again through the locked reader (lock
unchanged) and saved to `../../ml_venue/real_values.npz` for the ML-venue analyses,
all of which are after the primary result and labelled as such.
