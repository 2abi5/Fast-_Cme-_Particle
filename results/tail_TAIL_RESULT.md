# Speed-dependent far tail: result (rules TAIL_RULES.md rev. 1, sha256 bb5ffaef...; code TAIL_CODE.sha256 a34c7c78...)

After-primary stage, labelled. Counted synthetic check 2026-11-29 12:32-18:22 (460 fits, GPU 7); one real fit
18:22-18:33. Files: gate_confirm_summary.json, rows_confirm_a34c7c7885e2.jsonl, real_tail_result.json, after_gate.log.

## Counted synthetic check (seeds 22000-22004)
| rule | result | value |
|---|---|---|
| G1 size (stop) | pass | t1 declared positive: S0 0%, S1 3% (limit 8%) |
| G2 validity (stop) | pass | valid fits 99-100% in every scenario |
| G3 power (reading) | FAIL | t1 declared in 31% of P1 (t1 = 0.5; bar 80%) |
| G4 tail not from core (reading) | pass | 4% of S2 |
| G5 core not from tail (reading) | pass | s1 declared in 3% of P1 |
LR threshold (S0 95th percentile) 5.04. "Far component present": S0 3%, S1, P1 and P0 100%.

## Real data (435 eruptions, 1015 rows; five equivalent starts agree, loss 1683.155 vs v2 1697.769)
- Far component present: LR 29.2 (threshold 5.04). Its width W sits on the 600 deg upper bound (harmless by the
  rules): the far component is nearly flat in longitude. t0 = -9.98 (se 1.18): faint.
- Far component growth with CME speed: t1 = 1.60 (se 0.83; 95% -0.02 to 3.22; z 1.94). Not declared.
  Point estimate: relative far size about 34 times larger in the fastest than in the slowest third.
- Core width: s1 = -0.061 (se 0.048); core width ratio fastest/slowest third 0.88 (95% 0.71 to 1.08). Not declared.
- Strength slope a1 = 1.91 (se 0.24).
- Statement by the rules: 1. Because G3 failed, t1 may be stated only as an estimate with its interval, never as
  "no speed dependence". So the clause of statement 1 "fast eruptions reach farther because they are stronger"
  is NOT established. The supported reading: every eruption carries a faint, nearly longitude-independent far
  component; the core does not widen (at most 1.08); whether the far component grows with CME speed is not
  settled, and the estimate leans toward growth (z 1.94, just below 1.96).

## Report only
- Fastest third seen by all three spacecraft: observed 31; model T 28.7 (95% 22 to 35; 28% at or above 31).
  The v2 model gave 16 to 30 (1.4%). Model T reproduces the far-reach signal (LEDGER C19).
- Detection share, fastest third at 150-180 deg: observed 0.68, model T 0.63, v2 0.54.
- R3 (uncertain locations removed, 400 eruptions): LR 28.0; t1 1.58 (se 0.92); core ratio 0.86 (0.71 to 1.05).
- Variant H (strength scatter changing with speed, no far component): te1 0.006 (se 0.049); loss 0.005 below v2,
  14.6 above model T. Does not explain the far reach.
