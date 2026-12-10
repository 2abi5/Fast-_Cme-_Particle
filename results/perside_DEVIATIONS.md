# Deviations (perside stage)

2026-12-04 03:05, after the counted E0 run and before E1 finished: run_perside.py was revised and re-locked
(PERSIDE_CODE.sha256) to IMPLEMENT the locked stop rule of PERSIDE_RULES.md ("at least 95% valid fits in E0 and
E1, else the real per-side intervals are not computed and the stage reports the calibration only"), which the
locked code did not enforce. No rule changed. E0 gave 42 of 60 valid fits (0.70): 17 of the 18 invalid fits carry
the optimizer's non-convergence flag with no bound problem, no declaration and likelihood ratios at most 3.45;
the real-data TEW fit itself had 2 of 5 equivalent units flagged non-converged, so the flag is a property of the
EW estimator that a practice run of this calibration would have shown before locking. The rules had no practice
run for the calibration; that is the lesson recorded here. Under the rule as locked the stop fires and no
per-side number is read; the asymmetry statement (N1/N2), which needs only E0 and the stored real likelihood
ratio, is still written. A future stage may redefine validity for the EW estimator (for example by a loss
tolerance against the best unit, as the five real units agree in dt to 0.03) only under new rules written before
any further fit, with fresh seeds.

2026-12-04 03:55: the counted per-side run exited at its own unit check ("the median limit ... is not ln 0.1 +
shift to 1e-9"): the median estimated limit is ln 0.1 + shift - 1e-9 exactly, because gate.tensors places every
limit a hair (1e-9) below the weakest detection; the fpe stage recorded the same offset as threshold_is_rule_value
False. The check now compares against that construction (tolerance 1e-9 about ln 0.1 + shift - 1e-9); no rule
and no quantity changed; re-locked. The run then takes the stop branch (validity floor not met, see above).
