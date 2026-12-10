# Execution check before the counted run

2026-12-09 21:56 to 22:02. One practice data set (E3, seed 24902, replicate 0; PRACTICE_CHECK.py, a copy of
the scratch script that ran) on GPU 3 through `study_g1.one`, to check that the stage runs on G1 and to
measure the cost. Nothing here is reportable (C25TS_RULES.md, "What may not change").

- G1 has 60,705 nodes after the radius cut.
- The fit is valid: s1_late -0.0045 (true 0), t1 1.6741 (true 1.603), z_s -0.035, z_t 1.231.
- 320 s for the data set, against a median 160 s per data set on the coarse grid in the counted c25t run,
  so the resolved grid costs about twice as much, as the node count implies.
- 280 data sets at 320 s on 6 workers is about 4.2 hours.
