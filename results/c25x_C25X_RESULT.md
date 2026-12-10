# Out-of-sample test on unseen Solar Orbiter peaks (SOLER): result

Rules C25X_RULES.md with amendment 1 (sha256 1a5c65e3...; v1 65f66fc9... kept), owner-approved. Outcome: the test was
NOT run on real data, because the pre-registered power check failed. No SOLER Solar Orbiter or Parker value was read.

## Path
1. Validation of our raw-data tool (backgrounds and coverage) on SERPENTINE rows already examined: Solar Orbiter passed
   twice (median |ln(ours / SERPENTINE)| 0.27); all three "Data gap" rows were caught; Parker failed twice: its HET
   26.9-38.1 MeV channel has zero counts in every quiet hour, so no detection limit exists (STAGE_STOPPED.md).
2. Amendment 1 (owner, before any SOLER value was read): Solar Orbiter rows only.
3. Eligibility (c25x_inputs.py): 98 SOLER events -> 48 not in SERPENTINE -> 33 matched to v2 eruptions -> 21 detected at
   L1 and STA in the primary catalog -> 14 with SOLER events at L1 and STA -> 14 eruptions, 14 Solar Orbiter rows (all with
   data coverage and a background; median 66 deg from the footpoint).
4. Model B (C25 with s1_late = 0, five units): loss 1771.988 against 1769.286 for model A (the C25 fit).
5. Power check (400 + 400 simulated data sets; seeds 26000, 26001; rejection sampling per eruption, conditioned on the
   L1 and STA rows present in the data; for R0423 and R0430, which have no usable STA row, on L1 only; 0 undrawn):
   size 0.75% at 1.96 (so c = 1.96); power 7% (bar 70%). z under B: median -0.55 (5-95%: -2.12 to 1.07); under A:
   median 0.50 (-1.21 to 2.14).

## Statement (rules)
This sample cannot test the 2018-2023 widening: with 14 new eruptions and one Solar Orbiter row each, the prediction
test would detect the C25 widening in 7% of cases. The SOLER peaks stay unread and remain available for a larger,
pre-registered test (for example with 2024-2025 events, CONFIRM_PLAN.md).

Code and logs: raw_products.py, validate.py (validation_v1/v2.json), TOOL_REVISION.md, c25x_inputs.py,
eligible_solo_rows.json, c25x_test.py, model_B.json, power.json, DEVELOPMENT.md. Two sessions worked on this stage on
2026-11-30 (a restarted copy of the same conversation); from ~13:15 it is owned by one session only.
