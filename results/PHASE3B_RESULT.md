# Phase 3b result (real data, after the primary result; exploratory)

- FAIL: Q1 ours minus parametric, lower end of 95% interval above -0.05

| Comparison (mean held-out log likelihood per eruption) | Mean | 95% interval |
|---|---|---|
| ours - parametric | -0.0895 | -0.1546 to -0.0266 |
| ours - linear80 | -0.0354 | -0.0980 to +0.0243 |
| parametric - base | +0.0998 | +0.0507 to +0.1478 |

| Block | Train | Test | Ours | Parametric | Straight line on 80% | Base law | Network steps |
|---|---|---|---|---|---|---|---|
| 2012 | 77 | 69 | -4.748 | -4.560 | -4.687 | -4.788 | 200 |
| 2013 | 146 | 52 | -5.298 | -5.108 | -5.298 | -5.130 | 140 |
| 2014-20 | 198 | 122 | -3.358 | -3.299 | -3.293 | -3.428 | 200 |
| 2021 | 320 | 20 | -3.533 | -3.500 | -3.498 | -3.585 | 180 |
| 2022 | 340 | 37 | -4.027 | -4.018 | -4.027 | -3.993 | 140 |
| 2023 | 377 | 58 | -3.448 | -3.432 | -3.452 | -3.471 | 160 |

Width ratio (fastest to slowest third) our network learns on all real eruptions: 1.05 (the frozen parametric estimate was 1.10).
