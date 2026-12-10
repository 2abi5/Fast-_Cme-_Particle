# Solar Orbiter and Parker Solar Probe for 2018-2023: result

Rules C25_RULES.md revision 1 (sha256 35d56075..., owner-approved; v1 8bda51eb... kept). Code lock C25_CODE.sha256
22a22cef.... After-primary stage, labelled. Counted power check 2026-11-29 19:27 to 2026-11-30 01:43 (300 data sets,
GPU 7); one real fit 01:43-02:10. Files: power_confirm_summary.json, rows_confirm_22a22cef430b.jsonl,
c25_real_result.json, power_chain.log, real_c25.log.

## Counted power check (seeds 23000-23005): all gates passed
| gate | result | value |
|---|---|---|
| G1 validity (stop) | pass | valid 99-100% in every scenario (N0 99/100, P172 49/50; the 2 invalid fits had alpha on 0) |
| G2 bias (stop) | pass | median bias of s1_late: N0 +0.007, M -0.031, O +0.003 (limit 0.04) |
| G3 worth reading | pass | P172 declared 86% (bar 80%); N0 median calibrated upper bound of R_late 1.40 (bar 1.5) |
Calibration: c = 1.96 (N0 95th percentile of z below 1.96), k = 1.087, k_D = 1.095. Size 4% (N0). Power: ratio 1.24
25%, 1.50 82%, 1.72 86%. SolO/PSP rows shrink the median se of s1_late from 0.081 to 0.072 (N0) and raise P172 power
at 1.96 from 78% to 86%.

## Real data: statement 1 (rules)
34 eligible eruptions (rule E, from L1/STA fields: 45 in SERPENTINE, 38 seen at L1 and STA, 34 recorded as events
at both by SERPENTINE); 58 added rows (SolO 32, PSP 26), detected SolO 19, PSP 19; no conflicting rows.
Five equivalent starts agree (loss 1769.2864); fit valid (outlier share on its harmless lower bound).
- Late width slope s1_late = +0.159, calibrated 95% +0.026 to +0.292, z = 2.55 > c = 1.96: late widening declared.
- Late width ratio fastest/slowest third R_late = 1.42, calibrated 95% 1.06 to 1.90.
- Early (2009-2017) slope s1_early = +0.028 (se 0.031), ratio about 1.06.
- Period difference D = +0.131, calibrated 95% -0.018 to +0.280: not established.
- alpha = 1.43 (se 0.76); sc_solo -0.50 (se 0.43); sc_psp +0.44 (se 0.50).
- Statement 1: "with Solar Orbiter and Parker Solar Probe, the core width grows with CME speed in 2018-2023".
  By the rules the headline is now restricted to 2009-2017 and the title changes.

## Report only (all five agree with the primary, all fits valid, all five starts each)
| check | R_late (95%) | z |
|---|---|---|
| alpha fixed 1.9 | 1.43 (1.06-1.93) | 2.53 |
| PSP rows "not in nominal orientation" removed (14) | 1.45 (1.04-2.02) | 2.35 |
| rows with masked peaks or on a previous decay removed (4) | 1.42 (1.06-1.90) | 2.59 |
| measured wind only (25 removed) | 1.54 (1.13-2.10) | 2.96 |
| one-detection events' rows added (13; selected on outcome) | 1.42 (1.06-1.90) | 2.59 |
SolO/PSP detection shares by band (approximate probe, 1-11 rows per band): observed above predicted within 90 deg
(SolO 0-60: 10/10 vs 0.57-0.73; PSP 30-90: 8/8 vs 0.59-0.66) and for SolO at 150-180 deg (2/4 vs 0.20); below
predicted for PSP beyond 90 deg (0/7 vs 0.17-0.40).

## Reading and limits (stated with the result)
- Before SolO/PSP, the joint period fit gave s1_late +0.213 (se 0.074, calibrated about 0.10): inconclusive. With
  SolO/PSP the estimate is smaller (+0.159) but better determined, and the widening is declared.
- Model C25 has a Gaussian core only. The tail stage (TAIL_RESULT.md, LEDGER C20) found a faint, nearly flat far
  component on 2009-2023 primary data and could not settle whether it grows with speed. A growing far component seen
  by far-placed SolO/PSP could be read by C25 as a wider core; C25 + far component was not tested (would be a new stage,
  rules first). The SolO 150-180 deg band (2/4 detected vs 0.20 predicted) is the kind of signal that would come from it.
- Selection (scenario M) and calibration/radial stress (scenario O) gave small biases in simulation (-0.031, +0.003),
  so they do not explain a widening of this size; the MAR assumption for SERPENTINE inclusion remains untestable.
- The period difference itself is not established, so the data do not show that Cycle 25 events differ from
  2009-2017 events; they show widening in 2018-2023 and none detected in 2009-2017.
