# C25TS departures from its own rules

## 1. Declaration 5 and the two model-C25 numbers (2026-12-10, after the counted study, before any text change)

C25TS_RULES.md declaration 5 says that every power and share the paper quotes from the synthetic study is
taken from the G1 study, with the coarse-grid value reported beside it where they differ. Taken literally that
covers two numbers which are NOT about the follow-up model C25T but about model C25, the core-only test of
Section 6.3:

- the share of E1 and E3 data sets in which model C25 declares a late widening (the over-sizing claim), and
- the report-only recount of E1 that asks how often model C25 reaches the real z of 2.55.

The real C25 test was run on the FROZEN grid, as its own rules registered. Its size and its null distribution
are therefore properly measured by the same estimator on the same grid, and a G1 null compared against a
frozen-grid real z would mix two quadratures in one statement, which is the very fault this stage exists to
remove.

What was done: the table of the follow-up study (Table 9 of the paper) stays entirely on G1, so one table is
one grid, and the text states both numbers for the over-sizing share, naming the frozen grid as the one the
counted test used. For the report-only recount the FROZEN-grid value stays the primary number quoted beside
the real z (results/c25t_e1_calibration.json) and the G1 recount is reported beside it
(results/c25ts_e1_calibration.json, written 2026-12-10). This is a departure from a literal reading of
declaration 5, made to keep every comparison inside one quadrature, and it is recorded here because the rule
was fixed before the run and this reading was not.

No other number was treated this way: the classification, the statement, the critical values, the widening
factors, the four reading rules, the class shares, the biases and the correlations are all the G1 study's.

## 2. Nothing else

The counted study ran to completion on the first attempt (280 of 280 data sets, no errors), both stop rules
passed, and the re-read used the z values already in C25TG_REAL_RESULT.json with no refit, as declaration 2
required.
