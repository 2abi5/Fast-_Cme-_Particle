# Phase 3: the physics-structured transformer on synthetic data (rules fixed before the run)

Written 2026-11-29 after three development rounds on seed 12000 (kept as
phase3_dev_round1/2 and phase3_dev; round 1 learned strength badly, round 2 added
the straight-line backbone, round 3 added the exact warm start). The run uses the
new seed **13000**, 30 data sets per truth. Code fixed by hash:
physnet.py 0633fd53084eddec, phase3.py 9b53c0e64937612c.

**Truths** (every nuisance at the real fit): T0 no width change; T1 width slope
0.20 with speed; T2 width depends on the CME's angular width (0.3 tanh), strength
also on flare size (phase3.py docstring).

**Models.** Ours: straight lines fitted exactly (L-BFGS, float64) on 80% of events
under the full objective, then the transformer's corrections by Adam (float32),
early-stopped on the other 20% from that start. The same procedure with each
ablated objective (no_selection, no_random, tobit, detected_only, flags) on T0 and
T1. The frozen parametric model (all events) as the reference.

**Ratio** = median width of the fastest third of eruptions / median of the slowest
third. **Width error** = centred RMSE of each eruption's log width against the truth.

**Rules:**
- P1 (no false widening): under T0 our ratio lies in [0.80, 1.25] in at least 80%
  of data sets, and its median is in [0.90, 1.10].
- P2 (finds a real change): under T1 our ratio is within a factor of 1.15 of the
  true ratio in at least 80% of data sets.
- P3 (learns what a straight line cannot): under T2 our width error is lower than
  the parametric model's in at least 70% of data sets.

Reported only: the ablations' ratios under T0 and T1; strength errors (in
development the network did not recover strength better than the straight line);
how far the network moved from its start (validation values).
