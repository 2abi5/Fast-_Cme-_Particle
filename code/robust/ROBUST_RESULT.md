# Robustness of the primary width result: CME-speed error (SIMEX) and profile shape (after-primary)

Rules ROBUST_RULES.md (sha256 f51c88d3..., written and hashed before any fit); code ROBUST_CODE.sha256 (297d31fa...).
Run 2026-11-30 11:30-12:00 on GPUs 0-3 (chain.log). After-primary robustness analyses on data already examined;
they test robustness, not replication. Files: stage1_summary.json, ROBUST_RESULT.json, rows_stage1.jsonl, rows_stage2.jsonl.

Baseline: the frozen v2 estimator on the unmodified inputs reproduces the primary fit exactly (loss 1697.76850760,
s1 +0.0418), so every SIMEX refit is the primary analysis on noisier speeds.

## Part A: CME speed measurement error (SIMEX; 128 refits, all converged)
| sigma_e (SD of error in ln V) | reliability | s1 corrected | width ratio, thirds of true speed (approx. 95%) | strength slope a1 corrected |
|---|---|---|---|---|
| 0.1 | 0.96 | +0.047 | 1.11 (0.97 to 1.27) | 1.72 |
| 0.2 | 0.84 | +0.043 | 1.09 (0.97 to 1.23) | 2.17 |
| 0.3 | 0.65 | +0.072 | 1.14 (0.96 to 1.35) | 2.72 |
| 0.4 | 0.38 | +0.065 | 1.09 (0.97 to 1.23) | 3.05 |
(var ln V = 0.256; naive a1 1.68.) Statement (rules): the bound on the width ratio stays below 1.35 for speed errors
up to sigma_e = 0.4; no corrected upper end exceeds 1.5. The strength slope, by contrast, grows when corrected for
error (1.68 to between 1.72 and 3.05). Limits: the SIMEX intervals are approximate (rule), the quadratic extrapolant
uses means of 8 refits per point, and projection errors are partly systematic, which SIMEX does not model.

## Part B: profile shape (generalized Gaussian core, -(|d| / (sqrt(2) w))^p)
Synthetic check (truth p = 1.2): G0 (s1 = 0): 40/40 valid, median bias -0.022, "declared" 10% (above the nominal 5%:
the Wald intervals of model G are somewhat too narrow); G1 (s1 = 0.185): 40/40 valid, bias +0.001, declared 95%;
median p estimate 1.17 and 1.16. Stop rule passed.
Real data (five equivalent units each; all agree):
| profile | width ratio (95%) | p (95%) | loss |
|---|---|---|---|
| p free | 1.01 (0.85 to 1.20) | 1.28 (1.04 to 1.57) | 1687.534 |
| p = 1 (exponential) | 0.95 (0.81 to 1.11) | fixed | 1690.745 |
| p = 2 (Gaussian = v2 primary) | 1.10 (0.97 to 1.24) | fixed | 1697.769 |
| p = 4 (flat-topped) | 1.22 (1.07 to 1.39) | fixed | 1751.863 |
Likelihood ratio, p free against Gaussian: 20.5 (1 df). Statement (rules): the bound does not depend on the Gaussian
shape: with the profile shape free (p = 1.28), the width ratio is 1.01 (0.85 to 1.20).
Descriptive (not pre-set as a claim): the data prefer a cusped profile (p about 1.3, interval excludes 2) over the
Gaussian assumed by the base law and most SEP longitude models; only the poorly fitting flat-topped shape suggests
widening. Given the 10% synthetic size, the p-free interval is likely somewhat too narrow.
