# Deviations (ref stage)

2026-12-09 10:30, before any counted number of this stage: two launch faults fixed, neither touching the rules.
(1) Part A and part C were launched with CUDA_VISIBLE_DEVICES set to a single device while also asking for that
device's global index, so torch saw one device and the index was invalid. (2) Part C called
real_c25.stage2_allowed(), which returns the power-check summary, where c25_inputs.added_values expects the
boolean True; the call now passes True with the same comment the other follow-up stages carry (c25t, conf, esp),
since the added values were read in the counted C25 stage 2 and this stage is a follow-up on the same values.
The code was re-locked (REF_CODE.sha256) before the counted run. No rule and no seed changed.

2026-12-09 10:35, before any counted number: part A's likelihood evaluation is now done in blocks of 60 eruptions
so that the rows-by-nodes tensors of the large grids fit in memory, and part A2's refit is skipped for any grid
whose row-by-node tensor exceeds 2 GB, which excludes G2 (243,157 nodes after the radius cut: a two-stage fit
needs about 20 GB and the GPUs hold 16). G2 is therefore reported through part A1, the likelihood at the stored
theta, and not through a refit; the rules' A2 asked for both G1 and G2, so this is a deviation from them, recorded
here with its reason. The blocks change no value: the per-eruption log likelihood is a sum over that eruption's
own rows. Re-locked before the counted run.

2026-12-09 11:10, mid-chain, after part C finished and part A crashed: three code faults of this stage's own
runner fixed and the code re-locked while parts b03, b06 and d were still to run. (1) Part A2's memory guard
compared the row-by-node tensor against 2.0 GB while grid G2's is 1.97 GB, so the guard missed by one percent and
the refit it was written to skip was attempted and ran out of memory; the threshold is now 1.5 GB, which excludes
G2 and keeps G1. (2) Part A1's model-C25T block read the result file's top-level "primary" key, which carries no
theta, instead of fits["full"]; it now reads the counted full fit, and it skips grid G2, whose unchunked tensors
for 1,073 rows exceed memory. (3) The summary now finds row files by glob rather than by the current code hash and
records each file's name, so the b03 rows written under code hash d0d8ed4dc000 and the b06 and d rows written
after this re-lock are all read and all traceable. Nothing in the design of parts B, C or D changed, no seed
changed, and no number computed before this point was discarded: part A is simply re-run to write the result file
its crash never wrote, and its A1 numbers in chain_ac.log from the crashed run are not used.
