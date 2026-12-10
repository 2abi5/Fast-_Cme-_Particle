# Real-data result (exploratory)

**Verdict:** not declared: no clear width change; the interval is the result

Width slope s1 = +0.042 (95% interval -0.014 to +0.098), 435 eruptions, 1015 spacecraft cases, 709 detections.

Implied width ratio, fastest third to slowest third of eruptions: 1.10 (95% interval 0.97 to 1.24).

## Every analysis

| Analysis | Counts toward 'holds' | s1 | 95% interval | Declared | Eruptions | Status |
|---|---|---|---|---|---|---|
| primary | primary | +0.042 | -0.014 to +0.098 | no | 435 | ok |
| R1 | yes | +0.042 | -0.014 to +0.098 | no | 435 | ok |
| R2 | yes | +0.013 | -0.045 to +0.070 | no | 409 | ok |
| R3 | yes | +0.037 | -0.019 to +0.093 | no | 400 | ok |
| R4 without L1 | no | +0.125 | +0.012 to +0.237 | yes | 294 | ok |
| R4 without STEREO-A | no | +0.016 | -0.066 to +0.097 | no | 387 | ok |
| R4 without STEREO-B | no | +0.046 | -0.028 to +0.120 | no | 414 | ok |
| R5 2009-2017 | no | +0.019 | -0.039 to +0.076 | no | 312 | ok |
| R5 2018-2023 | no | +0.239 | +0.182 to +0.295 | yes | 123 | ok |
| R6 without lower limits | no | +0.043 | -0.015 to +0.100 | no | 433 | ok |
| detection only | no | +0.123 | +0.026 to +0.220 | yes | 435 | on a bound: log_tau_within (low) |

R2 turned these detections into non-detections: L1 23, STEREO-A 16, STEREO-B 7.

## Fit check (observed against predicted detection share)

| Grouping | Group | Cases | Observed | Predicted |
|---|---|---|---|---|
| speed third | slow | 353 | 0.569 | 0.582 |
| speed third | middle | 338 | 0.689 | 0.692 |
| speed third | fast | 324 | 0.849 | 0.836 |
| degrees from footpoint | 0-45 | 338 | 0.953 | 0.966 |
| degrees from footpoint | 45-90 | 250 | 0.788 | 0.829 |
| degrees from footpoint | 90-135 | 225 | 0.542 | 0.529 |
| degrees from footpoint | 135-180 | 202 | 0.337 | 0.286 |

## Provenance

- Lock: `2fce8c1ddf977ff33cace4b4e6dfceed8c8cf8746c0816d52bb3b7136e7c6ab9`
- Catalog: https://dataverse.harvard.edu/api/access/datafile/10809341, sha256 `476afd99ba678bb5556d991a5f2507dbe2c1295fc2a8f072bbe15f702c1e6b6d`, retrieved 2026-11-29T04:00:56+00:00
- Unit 0.001 (MeV s cm^2 sr)^-1; starts [-1.0, -0.5, 0.0, 0.5, 1.0]; lower limits used at their value: 2
- Python 3.12.2, torch 2.5.1+cu121, numpy 2.2.6, scipy 1.15.3, device cuda:0 (NVIDIA RTX A4000); 15.0 minutes

Exploratory: Cycle 25 was opened before this analysis (inventory protocol). Not a confirmation.
