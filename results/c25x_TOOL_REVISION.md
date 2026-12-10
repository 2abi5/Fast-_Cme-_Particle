# Tool revision 1 (the one revision C25X_RULES.md item 7 allows), written 2026-11-30 ~12:30 before validation v2

Validation v1 (validation_v1.json): SolO PASSED (17 rows, median |ln ratio| 0.27, median ln ratio -0.22); gap rows
PASSED (3/3 flagged missing: coverage 0.04, 0.07, 0.76); PSP FAILED: our background was exactly 0 on all 11 rows,
because the hourly 26.9-38.1 MeV PSP HET A-side flux has no counts in quiet hours, so the 24-hour median is 0.
Revision (PSP only; SolO and coverage unchanged, as validated):
  PSP background = MEAN of the hourly band flux over [t0 - 72 h, t0 - 1 h], averaging the A and B apertures
  (A_H_Flux and B_H_Flux bins 8-9), so that sparse counts give a positive level. If the mean is 0 (no count at all in
  71 hours on either side), the background is undefined and the row is treated as missing.
Decided from the v1 failure mode alone (zeros), before computing any revised value. Validation v2 runs the same
checks on the same rows; a second failure stops this stage (rules).
