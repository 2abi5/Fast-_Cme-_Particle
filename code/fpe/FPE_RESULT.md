# Footpoint-error artefact check and the extent / reach measures: result

Rules: FPE_RULES.md (sha256 b51afda82b07801b...). Code: e55f39112d779668...
Counted synthetic study: X1 validity True, X2 coverage True {'F0': 0.9666666666666667, 'R0': 0.89}; intervals are approximate.
The frozen model-T fit reproduces (loss 1683.154776); no parameter was refitted.

## Part A: does a per-row footpoint error manufacture a far component or a cusp?

| footpoint error sd (deg) | far component declared | t1 declared | median shape exponent p |
|---|---|---|---|
| 0 | 0.12 | 0.00 | 1.94 |
| 10 | 0.05 | 0.00 | 2.00 |
| 20 | 0.05 | 0.00 | 2.08 |
| 30 | 0.07 | 0.00 | 2.14 |

STATEMENT A1: the far component is not reproduced by per-observer footpoint errors of up to 30 deg.
The cusp: footpoint errors of 20 deg alone give a median shape exponent of 2.0785567726341263, against a truth of 2.0 and a real value of 1.28.

## Part B: extent (fraction of the peak) and reach (fixed absolute intensity)

Thresholds and thirds as in the rules; reach threshold ln I = -2.3026.

| q | E_q slowest third (deg) | E_q fastest third (deg) | ratio fastest/slowest (95%) |
|---|---|---|---|
| 0.5 | 42.2 (36.99 to 48.40) | 37.0 (31.75 to 43.21) | 0.876 (0.71 to 1.08) |
| 0.1 | 77.0 (67.42 to 88.23) | 67.5 (57.90 to 78.78) | 0.876 (0.71 to 1.08) |
| 0.01 | 108.9 (95.37 to 124.98) | 95.6 (82.19 to 111.61) | 0.878 (0.71 to 1.08) |
| 0.001 | 133.4 (116.97 to 155.74) | 119.3 (103.64 to 145.37) | 0.894 (0.73 to 1.14) |
| 0.0001 | 154.7 (135.82 to 180.72) | 180.0 (150.73 to 180.00) (censored at 180) | 1.164 (1.00 to 1.31) |

| reach | longitude (deg) | 95% |
|---|---|---|
| slow | 55.1 | 26.82 to 73.83 |
| full | 139.0 | 120.50 to 183.68 |
| level_only | 144.4 | 124.70 to 183.19 |
| core_only_change | 48.3 | 21.99 to 68.70 |
| floor_only | 55.2 | 26.83 to 73.90 |

| contribution to the reach, fastest minus slowest third | degrees | 95% |
|---|---|---|
| full | +83.9 | 60.03 to 149.17 |
| level_only | +89.3 | 64.75 to 135.98 |
| core_only_change | -6.9 | -18.02 to 5.17 |
| floor_only | +0.0 | -0.00 to 0.08 |

The three single-factor changes do not add up to the full change: the reach is a non-linear function of the level, the core width and the far floor.

Core only (far component off): reach difference +72.0 deg; at the frozen v2 primary fit +89.8 deg (64.35 to 145.24).

## Variant TEW: is the far component the same on both sides of the footpoint?

dt = +1.403 +- 0.513, so one side's far amplitude is 16.53 times the other's; LR against model T 18.96 (1 df); asymmetry declared: True.
positive distance d = wrap(shift - L - OFFSET - 20*offset20); the physical side is not asserted (FPE_RULES.md, AUTHOR CHECK)

