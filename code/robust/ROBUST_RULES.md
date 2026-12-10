# Robustness of the primary width result to CME-speed errors and to the profile shape (after-primary)

Written 2026-11-30, before any fit described here. Owner's instruction (2026-11-30): make the paper as strong as
possible ("at any cost"); interpreted as more and better evidence, never stronger claims than the results allow. Both
parts below are AFTER-PRIMARY robustness analyses of the primary result (REAL_RESULT.md: width slope s1 +0.042,
95% -0.014 to +0.098; width ratio fastest/slowest third 1.10, 0.97 to 1.24), on data already examined, and are labelled
so. They are reported whatever they show; they never replace the primary result.

Data: exactly the v2 primary inputs (435 eruptions, 1015 rows, frozen limits), read through ../c25/c25_inputs.primary().
Base model: the frozen v2 likelihood (censoring, selection correction over all rows, per-eruption strength, centre and
width effects, Parker spiral footpoints, Bruno and Richardson base law). Ratio = exp(2.192 s1) unless stated.

## Part A: CME speed measurement error (SIMEX)
Why: random error in the catalog CME speeds attenuates every slope on speed toward zero, which would make "no clear
widening" partly an artifact. The speed enters twice (the base law Lambda V and z = standardized ln V).
Method (standard SIMEX, Cook and Stefanski 1994): add extra noise to ln V, refit, extrapolate back to no error.
- Error sizes considered (SD of the error in ln V): sigma_e = 0.1, 0.2, 0.3, 0.4 (random plus projection error of
  plane-of-sky speeds; the literature value is not settled, so a range is reported, none is chosen).
- For each sigma_e and lambda = 0.5, 1.0, 1.5, 2.0: B = 8 noisy data sets, ln V* = ln V + sqrt(lambda) sigma_e e,
  e ~ N(0,1) per eruption (seed 25000 + 100 * index of sigma_e + 10 * index of lambda + replicate); the base-law speed is
  exp(ln V*), and z* = (ln V* - m) / sd with the ORIGINAL constants m, sd of the primary z (so s1 keeps its units).
  lambda = 0 is the primary fit itself.
- Each noisy data set: the v2 model (Gaussian profile) fitted from v2 START, rough grid then fine grid, one unit.
- Extrapolant: quadratic in lambda through the five mean slopes (lambda = 0 ... 2), evaluated at lambda = -1:
  s1_SIMEX. The same for a1 (strength slope).
- Width ratio for the thirds of TRUE speed: exp(2.192 s1_SIMEX sqrt(rel)), rel = 1 - sigma_e^2 / var(ln V) (the
  thirds of true ln V are closer together than the thirds of observed ln V by sqrt(rel)).
- Approximate 95% interval: the primary interval endpoints multiplied by the same correction factor
  (s1_SIMEX / s1_naive applied to the interval half-width around s1_SIMEX); stated as approximate.
- Reading (fixed now): for each sigma_e report s1_SIMEX, the true-speed ratio and its approximate interval.
  Statement: "the bound on the width ratio stays below B for speed errors up to sigma_e = X", with B the corrected
  upper end; and if any corrected upper end exceeds 1.5, say so plainly.

## Part B: profile shape (generalized Gaussian core)
Why: the bound might be an artifact of assuming a Gaussian longitude profile.
Model G: the v2 model with the core profile -d^2 / 2w^2 replaced by -(|d| / (sqrt(2) w))^p, p shared by all eruptions,
p in [0.7, 6] (p = 2 is the v2 model exactly; p = 1 is a cusped exponential; large p is flat-topped). The width w keeps
its meaning as a scale: the half width at half maximum is sqrt(2) w (ln 2)^(1/p), so the fastest/slowest width ratio is
exp(2.192 s1) whatever p. p on its bounds is harmless (reported).
Synthetic check first (real geometry; truth = the primary v2 fit with p = 1.2, a clearly non-Gaussian cusp):
| scenario | truth | data sets | seed |
|---|---|---|---|
| G0 | s1 = 0, p = 1.2 | 40 | 25500 |
| G1 | s1 = 0.185 (ratio 1.5), p = 1.2 | 40 | 25501 |
One unit per data set. Stop rule (if it fails: no real model-G fit, report the failure): at least 95% valid fits in
each scenario and |median bias of s1| <= 0.04 in each. Reported: size and power of "s1 declared" (s1/se > 1.96),
median p estimate.
Real data (only if the stop rule passes): model G with p free, five equivalent units (real_data.STARTS), lowest loss
kept. Reported: s1, ratio with 95% interval, p with its interval, likelihood ratio against the Gaussian (v2) fit
(1 df). Report-only: model G with p fixed at 1 and at 4 (five units each).
Reading (fixed now): if the p-free ratio interval's upper end is <= 1.5, "the bound does not depend on the Gaussian
shape: with the profile shape free (p = P), the width ratio is R (interval)"; if above 1.5, say that the bound loosens
to that value when the shape is free.

## Limits stated in advance
SIMEX assumes classical, independent errors in ln V; projection effects are partly systematic (they depend on source
longitude), which SIMEX does not model. Model G changes only the core shape (no far component; the far component is
covered by TAIL_RESULT.md and the C25T follow-up). Both parts reuse data already examined: they test robustness, not
replication.
