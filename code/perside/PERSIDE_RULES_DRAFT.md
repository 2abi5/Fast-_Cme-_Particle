# Per-side extent and reach: rules  [DRAFT, not yet locked]

Written 2026-12-04, after the fpe stage (variant TEW) and before any per-side quantity is computed.
AFTER-PRIMARY STAGE; functionals of a stored fit; no new fit to the real data except the covariance of the
stored TEW solution; every number is report only. Owner's instruction (2026-12-04): fix the dimensions whose
fixes read "stated, not solved"; the readiness record names "the per-side extent" as undone.

## Why

Variant TEW of the fpe stage found the far component asymmetric about the footpoint (dt = +1.40, standard
error 0.51 in the fitted unit; likelihood ratio 19.0 on one degree of freedom). The extent ladder and the
reach decomposition of Section 6.5 were computed from the symmetric model T. If the far component is about
an order of magnitude larger on one side, the longitude out to which a fast eruption stays detectable
differs between the two sides, and the symmetric reach is an average of two different numbers. This stage
computes the extent and the reach on each side.

## Inputs

The stored TEW best fit (fpe/real_fpe_result.json, TEW.best.theta, 16 parameters, shift 0.0) and its
cluster-robust covariance, recomputed by fpe_model.sandwich_cov(theta, data, fine, "TEW") on the primary
inputs rebuilt at the stored unit, with the stored loss reproduced to 1e-6 before anything else runs (as the
fpe stage required for model T). The free-parameter rule of the fpe stage applies: parameters on a bound are
held; with t0 on its lower bound, t1, log_W and dt carry no information and are held.

## Quantities (the fpe definitions, evaluated on each side)

Signed distance d = wrap(shift - L - OFFSET - 20 offset20) as in the TEW likelihood; side + is d > 0, side
- is d < 0; the physical direction is NOT asserted (the convention is the same AUTHOR CHECK as in Sec 6.4).
Mean profile on side s: g_s(d; z) = exp(-d^2 / 2 w(z)^2) + exp(t0 + s dt + t1 z) exp(-d^2 / 2 W^2), d >= 0.
1. EXTENT E_q(s, z): the d in [0, 180] where g_s(d; z) / g_s(0; z) = q, for q in {0.5, 0.1, 0.01, 1e-3,
   1e-4}; slowest and fastest thirds (the fpe cut points z <= -0.406179 and z > 0.510264); the fast/slow
   ratio on each side; censoring at 180 reported, never hidden.
2. REACH A(s, z, V): the d in [0, 180] where ln I_s(d; z, V) = ln 0.1 (the fpe threshold, in the unit the
   fit is stored in, i.e. -1.80), level and speed of the median eruption of the third, per-eruption effects
   at zero, reference spacecraft; the fpe decomposition (full, level only, core only, floor only) on each
   side.
3. BETWEEN-SIDE comparison, per third: A(+) - A(-) in degrees and E_q(+) / E_q(-) at each q.
Intervals: 20,000 draws (seed 26950) from N(theta, cov) over the free parameters, clipped to the bounds;
2.5th and 97.5th percentiles. No new coverage study is run: the intervals carry the fpe stage's label
("approximate") and its widening factors k = 1.09 (reach) and 1.03 (extent ratios), and the paper states
that these were measured for the symmetric model and are borrowed here.

## Reading rules (fixed now)

Report only. The paper may say, with the numbers:
 - whether the core-width conclusion holds on both sides (the extent ratio fast/slow at q >= 1e-3 is a
   function of the core alone and is the same on both sides by construction; this is stated, not claimed);
 - on which side, and by how much, the fastest third's reach is larger, with the interval of A(+) - A(-);
 - whether the far component matters at a shallower depth on the stronger side (the q at which censoring
   first occurs, per side);
 - the per-side reach decomposition in the same words Section 6.5 uses for the symmetric one.
It may NOT say which side is east or west, nor that the asymmetry is established (the TEW variant has no
registered test; its standard error ranges from 0.39 to 1.58 across equivalent units).

## Compute and locking

One GPU for the covariance (minutes); CPU for the rest. Before any quantity is computed, this file is
renamed PERSIDE_RULES.md and hashed; run_perside.py refuses to run on a hash mismatch and writes the code
hash into the output. Output: PERSIDE_RESULT.json, copied to the paper's results/ as
perside_PERSIDE_RESULT.json; Table 7 gains a per-side panel or a companion table.
