# Phase 3 result (synthetic, seed 13000)

Complete (30 per truth): yes

- PASS: P1 under T0 ours in [0.80, 1.25] in >= 80% and median in [0.90, 1.10]
- PASS: P2 under T1 ours within a factor 1.15 of the truth in >= 80%
- PASS: P3 under T2 our width error below the parametric model's in >= 70%

P1: share in range 1.00, median 1.01; P2: share within 1.15 0.93; P3: share better 1.00

| Truth | Model | Median ratio | 5% to 95% | Median width error | Median strength error |
|---|---|---|---|---|---|
| T0 | truth | 1.00 | | | |
| T0 | parametric | 1.01 | 0.95 to 1.05 | 0.014 | 0.174 |
| T0 | full | 1.01 | 0.93 to 1.10 | 0.024 | 0.254 |
| T0 | no_selection | 0.95 | 0.89 to 1.01 | 0.086 | 0.938 |
| T0 | no_random | 1.01 | 0.90 to 1.11 | 0.041 | 0.728 |
| T0 | tobit | 0.94 | 0.84 to 1.00 | 0.095 | 0.951 |
| T0 | detected_only | 0.68 | 0.51 to 0.83 | 0.208 | 1.156 |
| T0 | flags | 0.91 | 0.73 to 1.20 | 0.093 | 1.583 |
| T1 | truth | 1.46 | | | |
| T1 | parametric | 1.45 | 1.32 to 1.58 | 0.019 | 0.224 |
| T1 | full | 1.46 | 1.32 to 1.67 | 0.053 | 0.302 |
| T1 | no_selection | 1.25 | 1.14 to 1.40 | 0.151 | 0.971 |
| T1 | no_random | 1.34 | 1.15 to 1.53 | 0.111 | 0.522 |
| T1 | tobit | 1.13 | 0.99 to 1.31 | 0.170 | 0.816 |
| T1 | detected_only | 0.79 | 0.49 to 0.97 | 0.317 | 0.967 |
| T1 | flags | 1.53 | 0.98 to 2.30 | 0.127 | 1.312 |
| T2 | truth | 1.76 | | | |
| T2 | parametric | 1.26 | 1.13 to 1.41 | 0.230 | 0.364 |
| T2 | full | 1.69 | 1.39 to 2.04 | 0.082 | 0.484 |

Network improvement over its straight-line start on validation (per eruption): median 0.0087, share that moved at all 0.81.
