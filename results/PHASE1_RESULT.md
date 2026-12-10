# Phase 1 result

Complete (50 data sets per truth and model): yes

- PASS: F1 under T0, M1 ratio >= 1.25 in >= 80%
- PASS: F2 under T0, M2 declares <= 10% and median ratio in [0.95, 1.05]
- PASS: F3 under T1, M2 declares a positive change >= 80%

| Model | Truth | Median fast/slow width ratio | 5% to 95% | Other |
|---|---|---|---|---|
| M1 flag-trained transformer | T0 | 1.73 | 1.53 to 2.02 | ratio >= 1.25 in 1.00 |
| M1 flag-trained transformer | T1 | 2.55 | 2.12 to 3.33 |  |
| M2 corrected likelihood | T0 | 0.99 | 0.89 to 1.11 | declared 0.08 |
| M2 corrected likelihood | T1 | 1.54 | 1.35 to 1.67 | declared positive 1.00 |

Reported only: M1 median window width slow/fast thirds under T0: 73 / 129 degrees; chance that a T1 data set gives a larger M1 ratio than a T0 one: 0.99.
