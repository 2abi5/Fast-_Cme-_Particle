# Stress test: detection limits that rise with CME speed (reported, not a condition)

Source: `rows_simextra_8000_7068da761826.jsonl` (`sim_extra.py`, seed 8000, 50 data sets per scenario). Primary fitted
from five starts, checks from one. Verdicts with counted checks R1 to R3, as approved.
Limits rise by 0.5 (ln) per standard deviation of ln CME speed on every spacecraft
(X_N10, X_P4), or by 1.0 per SD on STEREO-A only (X_N11). No estimator is told.

| Scenario | Truth | Primary declared | Mean s1 (simulation SE) | Verdicts (R1 to R3 counted) |
|---|---|---|---|---|
| X_N10 | no width change | 4% (all negative) | -0.009 (0.003) | not declared 48, holds negative 2 |
| X_N11 | no width change | 8% (1 positive, 3 negative) | -0.006 (0.003) | not declared 46, check disagrees 2, holds negative 2 |
| X_P4 | width slope 0.20 | 100% | +0.187 (0.004) | holds positive 50 |

- **No false "width rises with speed":** 0 of 100 data sets without a width change.
- Rising limits push the slope slightly **negative** (about a third of a standard
  error), which gave 2 false "holds, negative" in each null scenario (4%). A real
  positive slope is therefore, if anything, slightly underestimated under this
  confounder; a negative result would need caution.
- With the real slope of 0.20 the result held in all 50 data sets.
- Counting R4 as well would have turned the 2 false negative results of X_N11 into
  "check disagrees", but would also have lost 11 of the 50 true results in X_P4
  (10 of them because a leave-one-out fit ended on a bound).
