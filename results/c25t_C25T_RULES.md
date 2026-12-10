# Solar Orbiter and Parker Solar Probe, 2018-2023: is the widening in the core or in a far component? (follow-up)

Written 2026-11-30, before any C25T fit to real or simulated data. Owner's instruction (2026-11-30): proceed with the
SolO/PSP far-component analysis; preserve the existing widening result and all registered verdicts; register four
competing explanations before fitting; test with synthetic experiments whether the geometry and sample can
distinguish them; keep the censoring correction, the catalog-selection correction and the Parker spiral geometry;
quantify parameter uncertainty and the confounding between core width, intensity and far-component amplitude; never
read a non-significant core-width effect as proof of a fixed core; describe this as a follow-up analysis.

STATUS OF THIS STAGE: a FOLLOW-UP ANALYSIS OF OBSERVATIONS ALREADY EXAMINED, not independent confirmation. The SolO/PSP
values were read in C25 stage 2 (2026-11-30 02:10) and the result is known (C25_RESULT.md: late width ratio 1.42,
calibrated 1.06-1.90, declared). The tail stage result is known (TAIL_RESULT.md). Nothing here changes those verdicts:
C25 statement 1 and TAIL statement 1 (with its G3 limit) stand as registered. Whatever this stage finds is reported
next to them, never in place of them.

## The four registered explanations (for the 2018-2023 widening found by C25)
s1_late = late-period core width slope (per SD of ln CME speed); t1 = far-component slope (shared by both periods).
- E1 speed-independent core width and far component: s1_late = 0 and t1 = 0.
- E2 speed-dependent core width: s1_late != 0, t1 = 0.
- E3 speed-dependent far component: s1_late = 0, t1 != 0.
- E4 both: s1_late != 0 and t1 != 0.
The early-period core slope s1_early is fitted in every model but is not part of the explanations.

## Model C25T (code in this folder; nothing in ../c25, ../tail, ../v2 changes)
Model C25 (C25_RULES.md revision 1: period-specific strength and width lines, shared noise, centre and width spread,
spacecraft levels for L1, STA, STB, SolO, PSP, the radial term -alpha ln r, censoring at each row's limit, the
selection correction over PRIMARY rows only, Parker spiral footpoints) with the core profile replaced as in
TAIL_RULES.md model T:
    -d^2 / 2w^2  ->  ln( exp(-d^2 / 2w^2) + exp(t0 + t1 z - d^2 / 2W^2) ),
t0, t1, W shared by both periods. 22 parameters. Bounds: C25 revision 1; t0 in [-12, 0]; t1 in [-3, 3]; W in [90, 600]
deg. Harmless bounds: v2's list; t0 low (no far component; then t1 and W carry no information); W low or high; t1 low
or high (TAIL revision 1); alpha low or high (alpha is a nuisance; C25's counted run put it on 0 in 2 of 300 fits).
Data: exactly the C25 stage-2 inputs (435 primary eruptions; rule E: 34 eruptions with 58 SolO/PSP rows; statuses and
backgrounds as C25), read through ../c25/c25_inputs.py.
Estimator: model C25 fitted on the rough grid from C25's START; model C25T on the rough grid from that fit with
(t0, W, t1) = (-6, 100 deg, 0), (-3, 200 deg, 0) and (-10, 590 deg, 0); the lowest rough loss is finished on the fine
grid; eruption-clustered sandwich errors with bound parameters held fixed (when t0 is on its lower bound, t1 and W are
held fixed too). Real data: five equivalent units (real_data.STARTS), lowest loss kept. Simulations: one unit.
Valid fit: converged and no parameter on a non-harmless bound.

## Statistics (fixed now)
z_s = s1_late / se; z_t = t1 / se, the latter only when t0 is above its lower bound and t1 is not on a bound.
Calibrated in E1 (valid fits): c_s = max(1.96, 95th percentile of z_s); c_t = max(1.96, 95th percentile of z_t among
fits where z_t is defined); k_s, k_t = max(1, SD of the estimates / median se) (same fits).
"Core slope declared": valid and z_s > c_s. "Far slope declared": valid, z_t defined and z_t > c_t.
Class of a fit: "both" / "core only" / "far only" / "neither". "Neither" means no evidence of either speed
dependence; it is NEVER read as E1 being true.
Calibrated intervals: s1_late +- 1.96 k_s se (R_late = exp(2.192 s1_late)); t1 +- 1.96 k_t se.

## Synthetic study (real geometry; real primary limits; SolO/PSP limits per scenario)
Base truth: the C25 real fit (C25_RESULT.md, all 19 parameters) with s1_early = 0, and the far component of the tail
real fit: t0 = -9.977, W = 600 deg (both periods).
| scenario | truth | data sets | seed |
|---|---|---|---|
| E1 | s1_late = 0, t1 = 0 | 100 | 24000 |
| E2 | s1_late = 0.159 (C25 real estimate), t1 = 0 | 60 | 24001 |
| E3 | s1_late = 0, t1 = 1.603 (tail real estimate) | 60 | 24002 |
| E4 | s1_late = 0.159, t1 = 1.603 | 60 | 24003 |
SolO and PSP limits are set per scenario so that the simulated detection shares of the eligible rows match the real
ones (SolO 19/32, PSP 19/26; known from C25 stage 2), by bisection on the analytic shares as in C25.
Each data set is drawn until a PRIMARY spacecraft detects. Every E1 and E3 data set is also fitted with model C25
(no far component; C25 estimator), to measure how often a speed-dependent far component makes C25 declare a late
core widening (z > 1.96, C25's counted c).
Practice: seeds 24900-24903, 5 data sets each; practice may change code, never these rules. The code is then locked
(C25T_CODE.sha256) before the counted run.

### Stop rules (if either fails: STOP, no real C25T fit, show the owner)
- S1 validity: at least 95% valid C25T fits in every scenario.
- S2 core-slope bias: |median(s1_late estimate - truth)| <= 0.04 in E1 and in E3.

### Reading rules (they limit how the real result may be stated; they never stop the run)
- D1 core power: "core slope declared" in at least 80% of E2.
- D2 far power: "far slope declared" in at least 80% of E3.
- D3 far not read as core: "core slope declared" in at most 15% of E3.
- D4 core not read as far: "far slope declared" in at most 15% of E2.
Reported: the full table truth x class (E1-E4 x both / core only / far only / neither); median bias and 95% range of
s1_late, t1, t0, W per scenario; the correlation across data sets of the estimates of s1_late, t1, t0, ln W, a0_late,
a1_late (core width vs intensity vs far amplitude) and the median within-fit sandwich correlations of the same pairs;
P(C25 declares late widening) in E1 and E3.

## Real data (one follow-up run; only if S1 and S2 pass)
Model C25T on the C25 stage-2 inputs. Every statement begins "In a follow-up analysis of observations already
examined (not independent confirmation),". Exactly one applies, by the class of the real fit:
1. Core only: "with a far component in the model, the 2018-2023 core still widens with CME speed (R_late, 95%)".
   If D3 failed: "... the core widens or the far component grows; this geometry cannot separate them".
2. Far only: "the 2018-2023 widening is carried by a far component that grows with CME speed; a core-width slope is not
   established (R_late, 95%)". Never "the core is fixed". If D4 failed, add "or the core widens". If D1 failed, the
   core slope may be given only as an estimate with its interval.
3. Both: "both the core width and the far component grow with CME speed (both intervals)", qualified by D3 and D4.
4. Neither: "with both terms in the model, neither slope is established, so the 2018-2023 widening cannot be
   attributed to the core or to the far component (both intervals)", qualified by D1 and D2 (low power means the
   data are uninformative, not that both slopes are zero).
0. Fit not valid: no statement.
Reported only: the real-fit sandwich correlations among s1_late, t1, t0, ln W, a0_late, a1_late, alpha, sc_solo,
sc_psp; the restricted fits E1 (s1_late = 0, t1 = 0), E2 (t1 = 0), E3 (s1_late = 0) with their likelihood-ratio
statistics against the full fit (not calibrated, descriptive); a trade-off profile: s1_late with t1 fixed at -1, 0, 0.8,
1.6, 2.4, and t1 with s1_late fixed at 0, 0.08, 0.159, 0.24; observed against predicted SolO/PSP detection shares by
band under C25T and C25; C25T on the primary rows only (no SolO/PSP rows).

## What has been seen before these rules
All C25 stage-2 outputs (C25_RESULT.md, c25_real_result.json, real_c25.log: real C25 fit, report-only fits, the
detection-share band table, aggregate detected counts SolO 19/32 and PSP 19/26); all tail outputs (TAIL_RESULT.md);
the earlier v2, period and reconciliation results. No C25T fit of any kind.

## Limits stated in advance
One far-component shape (a second Gaussian centred on the footpoint), shared by both periods; SolO/PSP intercalibration
and radial scaling as in C25; inclusion in SERPENTINE assumed unrelated to SolO/PSP intensities (C25 scenario M
stress: bias -0.031); 34 eruptions with SolO/PSP rows; the truths come from results already seen (C25, tail), which is
appropriate for a follow-up and would not be for a confirmation.
