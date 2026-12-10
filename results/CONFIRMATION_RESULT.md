# Step 1 confirmation: PASS (all four rules)

Seed 20261128, 500 synthetic data sets per scenario, 6,000 fits. Code hashes in
`code.sha256` match after the run. Source: `confirmation.json`,
`confirmation_rows.json`, `confirm.log`. **Synthetic intensities only.** No real
intensity was read.

| Rule (fixed in PLAN.md) | Required | Observed | |
|---|---|---|---|
| A. False width change, each of N0 to N8 | at most .10 | .040 to .068 | pass |
| B. Detect the change, P1 | at least .80 | 1.00 | pass |
| C. Detect the change, P2 | at least .80 | 1.00 | pass |
| D. Median s1 in P1 and P2 (truth .20) | within .07 | .2015 and .1803 | pass |

| Scenario | N0 | N1 | N2 | N3 | N4 | N5 | N6 | N7 | N8 |
|---|---|---|---|---|---|---|---|---|---|
| False width change | .048 | .042 | .054 | .060 | .040 | .046 | .068 | .062 | .058 |

Highest upper 95% limit: .094 (N6). Reported only: P_small (s1 = .10) detected
1.00, median .1017. One fit of 6,000 did not converge (in P2; it declared a
change) and is counted as it came out.

## Interruption

The run ended without a result about 02:56 on 2026-11-28 with 5,119 fits saved.
Cause unknown. It was resumed with the same code, seed and command, as written
down before launch; only the 881 missing fits ran. Scores were not read before
completion.

## What this does and does not show

- It shows that, in these simulated conditions, the frozen method rarely reports
  a width change that is not there and finds one of the simulated size.
- The method was changed over five practice rounds in response to these same
  kinds of simulated problems. The confirmation used new random data, not new
  kinds of problem.
- **Detection limits:** each spacecraft's limit is estimated from its weakest
  detection. That suits the simulation, where each limit is one sharp constant.
  Real limits change with time and background. This has not been tested.
- P2 (all problems together) puts the slope about 10% low (.180 against .200).
- Noise sizes are assumed. The sample is the 442-eruption set, which only holds
  eruptions detected somewhere. The 1,513-eruption set needs a changed and newly
  tested likelihood.
- It says nothing about real eruptions, and no transformer is part of it.
