# Eruption-conditioned Parker-window transformer: first real test

> **Correction (after the literature search).** The learned width is the width of
> the **detection** window. It does **not** show that faster eruptions spread
> particles more widely. See "Correction" at the end.

Run 2026-11-27. `PLAN.md` and the code were hashed before the real run.
Exploratory: includes 2021 to 2023 (Cycle 25, already opened). No particle
intensity was read. 809 held-out spacecraft observations from 368 eruptions,
six forward-in-time blocks, 10 seeds. 71% are detections, so **this task is not a
rare-event task**.

## Pre-set rules: all four failed

| Rule | Log-loss difference (negative is better) | 95% interval | Result |
|---|---:|---|---|
| R1 gate_parker beats free transformer | -0.010 | [-0.032, +0.011] | fail |
| R2 gate_parker beats logistic | -0.013 | [-0.034, +0.008] | fail |
| R3 eruption-dependent width helps | -0.002 | [-0.011, +0.008] | fail |
| R4 Parker beats plain longitude | +0.006 | [-0.005, +0.017] | fail |

No accuracy gain and no benefit from Parker can be claimed.

| Model | Log loss | ROC AUC |
|---|---:|---:|
| Base rate | 0.609 | |
| Logistic | 0.413 | 0.868 |
| Free transformer | 0.410 | 0.869 |
| gate_parker | 0.400 | 0.871 |
| gate_fixed_width | 0.402 | 0.869 |
| gate_parker400 | 0.402 | 0.870 |
| gate_longitude | 0.394 | 0.875 |

## Descriptive findings (not pre-set rules)

**The learned detection window grows with eruption speed.** gate_parker, median by CME speed
third: 73 deg (median 549 km/s), 98 deg (873 km/s), 153 deg (1,339 km/s). Fast
was wider than slow in all six test blocks, for gate_parker and gate_longitude.
The transformer never sees spacecraft location.

**The same pattern is in the raw data** (check added after results). Share of
spacecraft detecting, by distance from the 400 km/s connected point:

| Angle | Slow | Middle | Fast |
|---|---:|---:|---:|
| 0 to 45 deg | 93% | 95% | 96% |
| 45 to 90 | 57% | 80% | 96% |
| 90 to 135 | 30% | 54% | 71% |
| 135 to 180 | 18% | 22% | 65% |

Beyond 90 deg, fast minus slow: +44 points, 95% interval [+33, +55],
resampling eruptions.

**Window centre.** Without Parker, gate_longitude learned a centre of 54 to 58
deg west in five blocks and 40 deg in 2023. With Parker (median footpoint 63 deg
west), the learned correction was -1 to -7 deg.

**Unseen spacecraft** (reported only, no intervals): mixed. Log loss for
gate_parker against free: STEREO-A 0.483 against 0.576, STEREO-B 0.459 against
0.474, near-Earth 0.374 against 0.340.

## Limits

- After-eruption task: CME speed and width are measured after the eruption begins.
- The catalog lists only eruptions detected somewhere. This can distort the
  detection shares and learned windows.
- Wider spread for faster eruptions and a western best-connected longitude are
  already known physics in outline. **No novelty is established.** One search did
  not find a neural network that outputs a per-eruption window.
- The gated model's accuracy is similar to the free transformer, but similarity
  was not tested with a margin set in advance (upper limit of the difference:
  +0.011 log loss).

Files: `PLAN.md`, `model.py`, `run.py`, `check_width.py`, `report.json`,
`width_check.json`, `scores/`. Tests: `python -m pytest test_recovery.py`.

## Correction: wider is not the same as stronger

A detector sees particles only above a threshold. A stronger eruption with the
**same** spread stays above it farther from the connected point.

Test added after the search (`check_threshold_effect.py`): synthetic detections
on the real geometry and speeds; intensity width **fixed at 43 deg**; speed
changes strength only (published form, slope 0.0036 per km/s); threshold set to
match the real detection share; scatter 0.5 to 1.1 dex assumed. The same window
was then fitted to each speed third. 200 runs per scatter value.

| | Slow | Middle | Fast |
|---|---:|---:|---:|
| Real data, fitted detection window | 63 deg | 96 | 168 |
| Fixed 43 deg, scatter 0.8 | 73 | 94 | 149 |
| Real detection beyond 90 deg | 23% | 38% | 70% |
| Fixed 43 deg, scatter 0.8 | 15% | 34% | 64% |

Fast came out wider than slow in 100% of synthetic runs at all three scatter
values, with no real change of width. Most of the learned pattern is therefore
expected without any width change.

The real fast-to-slow ratio (2.7) was larger than in every synthetic run (about
2.0). **This leftover is not evidence of a real width change:** the speed slope,
threshold and scatter are assumptions, only one slope and width were tried, and
the catalog's selection of eruptions is not simulated. Detection data alone cannot
cleanly separate width from strength in this model.

## Prior work (searches and a duplication test; several sources partly read)

- Bruno and Richardson (arXiv 2101.04234): the longitude width depends on proton
  energy; CME speed enters the peak amplitude (parts read as text).
- Kihara et al. (arXiv 2007.08062): reports that faster CMEs appear associated
  with particles over wider longitudes (about 37% read as text).
- Cohen, Mason and Mewaldt (PoS 358, 1066), abstract only: a weak correlation of
  per-event spread with CME speed in three-spacecraft events.
- No neural network that outputs a per-eruption window using Parker geometry was
  found. This does not establish novelty.
- Logistic detection-probability contours from speed and direction appear in
  search summaries (SEPSTER); not read.

**Verdict: the claim "the model learns that faster eruptions spread particles
more widely" is dropped.**
