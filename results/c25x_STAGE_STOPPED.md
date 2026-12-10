# C25X stage STOPPED by its rules (2026-11-30 ~12:32)

C25X_RULES.md item 7: "If it fails, the tool may be revised once and validated again; a second failure stops this stage."
- Validation v1: SolO PASS (17 rows, median |ln ratio| 0.27); data-gap rows PASS (3/3); PSP FAIL (our background 0 on
  all 11 rows: no counts in quiet hours).
- Tool revision 1 (TOOL_REVISION.md, PSP only: 72-h mean, A and B apertures): validation v2: PSP FAIL again (undefined on
  all 11 rows). Checked directly on SEP-C25-0004 (2021-05-07): A and B flux and count rate in bins 8-9 are exactly 0 in
  every one of the 39 available hours of the 71-h window. Not a software error: the PSP HET 26.9-38.1 MeV channel has no
  quiet-time counts, so no count-based background exists in this product; SERPENTINE's PSP "background" values must come
  from another convention.
- No SOLER SolO or PSP peak, prefix, peak time or comment has been read (SEALED.md still holds).
Possible continuation needs an owner-approved amendment BEFORE any SOLER value is read (for example SolO rows only, which
passed validation twice), with its own power check; otherwise the paper reports this stage as stopped, with the reason.
