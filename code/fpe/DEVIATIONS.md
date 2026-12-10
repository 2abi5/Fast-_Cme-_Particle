# Deviations

## 2026-12-02: unit mismatch in the reported reach (found and fixed after the counted run)

The counted real-data run of 2026-12-02 computed the reach from the model-T parameters in the SHIFTED
equivalent unit (a0 + 0.5, the unit the winning fit was made in) against the threshold the rules fix,
ln(0.1), which belongs to the UNSHIFTED unit. The reach is invariant to that shift only when both move
together (test_fpe.py check 5 verifies exactly this), so the mismatch reported the reach of a detector half
a natural log unit more sensitive than the sample's. The stored values were 65.8 deg (slowest third) and a
reach censored at 180 deg (fastest); recomputed consistently they are 55.1 deg and 139.0 deg.

Found when a figure drawn from the same stored parameters disagreed with the stored reach.

Fix: real_fpe.py now reports in the unshifted unit (a0 restored, threshold ln(0.1) as the rules state), and
the result file records both the rules' threshold and the threshold in the fitted unit. The code was
rerun in full, so real_fpe_result.json is internally consistent; FPE_CODE.sha256 is updated and the old
hash is recorded here: 7e76cfe7f2c76642473126c3cb902db4c69a049628af5748759cea0dccf61b71.

Not affected: the extent ladder E_q, which is a ratio to the profile's own peak and so is independent of
the threshold and of the unit; the whole synthetic study (parts A and B of FPE_RULES.md), whose simulated
data, truths and thresholds were all in the unshifted unit; and every other stage.
