# Is the 2018-2023 widening in the core or in a far component? Result (follow-up)

Rules C25T_RULES.md (sha256 842c86f7...), code lock C25T_CODE.sha256 (8282c406...). FOLLOW-UP of observations already
examined (C25 stage 2); not independent confirmation. The C25 and TAIL verdicts stand as registered; this is reported
next to them. Counted synthetic study 10:15-13:03 (280 data sets, GPUs 4-7); real fit 13:03-13:32 (60 fits).

## Synthetic study (seeds 24000-24003): stop rules passed
| scenario (truth) | valid | core declared | far declared | both / core only / far only / neither | median bias s1_late | C25 (no far term) declares late widening |
|---|---|---|---|---|---|---|
| E1 (neither) | 100% | 4% | 4% | 1 / 3 / 3 / 93% | -0.005 | 28% (median s1_late +0.066) |
| E2 (core grows, s1_late 0.159) | 100% | 60% | 8% | 5 / 55 / 3 / 37% | +0.018 | not fitted |
| E3 (far grows, t1 1.603) | 100% | 2% | 83% | 0 / 2 / 83 / 15% | -0.023 | 35% (median s1_late +0.125) |
| E4 (both) | 100% | 43% | 83% | 35 / 8 / 48 / 8% | -0.006 | not fitted |
c_s = c_t = 1.96; k_s 1.12, k_t 1.27. S1 PASS, S2 PASS. D1 core power FAIL (60% < 80%); D2 far power PASS (83%);
D3 PASS (far read as core 2%); D4 PASS (core read as far 8%).
Confounding across data sets: s1_late with t1 -0.10 to -0.16; s1_late with the late strength slope a1_late -0.18 to
-0.31; far slope t1 with far amplitude t0 -0.56 to -0.68 (far amplitude and slope are the entangled pair).
Pre-registered report item with a direct bearing on C25: the core-only model C25 declares a late widening in 28% of data
sets with a speed-independent far component (E1) and 35% with a growing one (E3), against a nominal 5%: with a far
component of the size fitted in the TAIL stage present, C25's widening test is strongly over-sized.

## Real data: statement 4 (rules)
"In a follow-up analysis of observations already examined (not independent confirmation), with both terms in the model,
neither slope is established, so the 2018-2023 widening cannot be attributed to the core or to the far component:
R_late 0.93 (95% 0.54 to 1.61); t1 2.93 (95% -2.55 to 8.42); the test has low power for at least one slope, so this
means the data are uninformative, not that the slopes are zero."
Full fit: valid, loss 1755.550 (four of five starts at 1755.84, best 1755.55); z_s -0.30; z_t 1.33; t0 -11.05;
W 116 deg; late strength slope 1.80. t1 sits near its upper bound (3).

## Report only (descriptive, not calibrated)
- Restricted fits: E3 (core slope fixed at 0) costs almost nothing: LR 0.15 against the full fit, with t1 on its upper
  bound 3.0. E1 (both slopes 0): LR 10.8 (2 df). So, with the core fixed, letting the far component grow with speed
  improves the fit by LR 10.6 (E1 against E3, 1 df).
- E2 (t1 fixed at 0) found a LOCAL optimum (loss 1762.42, higher than the more restricted E1 at 1760.94; W on its
  lower bound): its LR 13.7 is not valid and is not used.
- Profiles: with t1 fixed at -1 the core appears to widen (R_late 1.56, z 2.1), as in C25; for t1 from 0.8 to 2.4 the
  core ratio is 0.92-0.98. With the core slope fixed at the C25 value (R_late 1.42) the fit is worse by LR 2.9 and t1 is
  still 2.47 (z 3.3); at R_late 1.19 and 1.69, LR 1.2 and 6.1.
- Real-fit sandwich correlations: t1 is almost collinear with t0, ln W, a0_late and a1_late (|r| about 0.98); s1_late
  correlates 0.64 with t1. The far component's growth and the late strength line are strongly confounded in these data.
- Primary rows only (no SolO/PSP): R_late 1.20 (0.57 to 2.53), t1 1.80 (z 2.71).
- Detection shares by band: both C25T and C25 under-predict SolO detections within 60 deg and at 150-180 deg.

## Reading for the paper
The declared 2018-2023 widening of C25 (1.42) is not robust to a far component: the core-only test is over-sized when
one is present (28-35% false declarations in simulation), and with the far component in the model the late core ratio is
0.93 (0.54 to 1.61). Descriptively the likelihood prefers a growing far component to a widening core, but by the
registered test neither is established (core power only 60%), so the period cannot be settled with these data.
