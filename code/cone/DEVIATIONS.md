# Deviations (cone stage)

2026-12-04 04:00 (sequence, no number or rule changed): the fourteen real fits (fits.json) were inspected as soon
as they finished, before the 100-set null calibration had run, although CONE_RULES.md places the null calibration
"before the real fits are read". The null calibration's bar (each declaration rate at most 10%) is applied exactly
as registered when the report is written, and no reading rule depends on the order in which the files were opened;
the slip is recorded so that the register is complete. The paired bootstrap was likewise read (Delta and its
interval) before the null finished.
