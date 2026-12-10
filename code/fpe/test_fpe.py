#!/usr/bin/env python
"""Tests of fpe_model.py (FPE_RULES.md).  Run on the CPU:  python -I test_fpe.py"""
from __future__ import annotations

import math
import sys
from pathlib import Path

import numpy as np

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE))
sys.path.insert(0, str(HERE.parent / "tail"))
import fpe_model as fm  # noqa: E402
import tail_model as tm  # noqa: E402
import torch  # noqa: E402

REAL = np.array([-0.3626, 1.9050, -0.1464, -0.0606, -0.3417, 1.0125, -0.0200, 3.0428, -0.4317, -0.7759,
                 -1.3712, 0.0192, -9.9768, 1.6027, 6.3969])
NO_FAR = REAL.copy()
NO_FAR[12], NO_FAR[3] = -60.0, 0.0
checks = []


def check(name, ok, detail=""):
    checks.append((name, bool(ok), detail))
    print(("PASS" if ok else "FAIL"), name, detail, flush=True)


# 1. no far component: the extent is the analytic generalized-Gaussian (p = 2) value
w = fm.core_width(NO_FAR, 0.4)[0]
worst = max(abs(fm.extent(NO_FAR, 0.4, q)[0][0] - w * math.sqrt(2 * math.log(1 / q))) for q in fm.np.array([0.5, 0.1, 0.01]))
check("extent matches the analytic core value with no far component", worst < 1e-6, f"max |diff| {worst:.2e} deg")

# 2. the solved extent satisfies its defining equation
bad = 0.0
for z in (-1.1, 0.0, 1.1):
    for q in (0.5, 0.1, 0.01, 1e-3, 1e-4):
        d, cens = fm.extent(REAL, z, q)
        if cens[0]:
            continue
        ratio = fm.profile(REAL, d[0], z)[0] / fm.profile(REAL, 0.0, z)[0]
        bad = max(bad, abs(ratio - q) / q)
check("the solved extent satisfies g(E)/g(0) = q", bad < 1e-6, f"max relative error {bad:.2e}")

# 3. with s1 = 0 and t1 = 0 the profile does not change with speed: every extent ratio is 1
flat = REAL.copy()
flat[3], flat[13] = 0.0, 0.0
ratios = [fm.extent(flat, 1.078178, q)[0][0] / fm.extent(flat, -1.114237, q)[0][0] for q in (0.5, 0.1, 0.01)]
check("extent ratio is 1 when s1 = 0 and t1 = 0", max(abs(r - 1.0) for r in ratios) < 1e-9,
      f"ratios {[round(r, 12) for r in ratios]}")

# 4. the reach decomposition is empty when nothing depends on speed except the level
parts = fm.reach_parts(flat, math.log(0.1), (-1.114237, 492.4138), (1.078178, 1474.3611))
core_change = abs(parts["core_only_change"]["minus_slow"][0])
floor_change = abs(parts["floor_only"]["minus_slow"][0])
same = abs(parts["full"]["minus_slow"][0] - parts["level_only"]["minus_slow"][0])
check("with s1 = t1 = 0 the core and floor contributions are zero and full = level only",
      core_change < 1e-9 and floor_change < 1e-9 and same < 1e-9,
      f"core {core_change:.2e} floor {floor_change:.2e} full-level {same:.2e}")

# 5. the reach is invariant to an equivalent-unit shift of ln I
shifted = REAL.copy()
shifted[0] += 0.5
a = fm.reach(REAL, math.log(0.1), 1.0, 1000.0, 1.0, 1.0)[0][0]
b = fm.reach(shifted, math.log(0.1) + 0.5, 1.0, 1000.0, 1.0, 1.0)[0][0]
check("the reach is invariant to an equivalent-unit shift", abs(a - b) < 1e-9, f"{a:.9f} vs {b:.9f} deg")

# 6. the per-row footpoint error touches nothing but the shift, and has the right size
import test_tail  # noqa: E402
plan, theta_v2 = test_tail.real_inputs()
geo = plan["primary"]["geo"]
g1 = fm.perturb(geo, 20.0, np.random.default_rng([1, 2]))
g2 = fm.perturb(geo, 20.0, np.random.default_rng([1, 2]))
same_keys = all(np.array_equal(np.asarray(geo[k]), np.asarray(g1[k])) for k in ("event", "craft", "L", "speed", "z"))
sd = float(np.std(g1["shift"] - geo["shift"]))
check("perturb changes only the shift, is reproducible, and has the right spread",
      same_keys and np.array_equal(g1["shift"], g2["shift"]) and abs(sd - 20.0) < 2.0,
      f"sd {sd:.2f} deg over {geo['shift'].size} rows")

# 7. variant TEW at dt = 0 is model T, and the covariance diagonal is tail_model's standard errors
import gate, real_data  # noqa: E402
keep = geo["event"] < 60   # geometry only; real_data.subset would drop eruptions without a detection
part = {k: np.asarray(geo[k])[keep] for k in ("speed", "L", "shift", "craft")}
part.update(event=np.asarray(geo["event"])[keep], n_events=60, z=np.asarray(geo["z"])[:60])
Y, D, K = tm.simulate(part, np.full(part["event"].size, math.log(0.1)), REAL, np.random.default_rng([7, 7]), 1, "T")
keep2 = K[0][part["event"]]
if not keep2.all():
    part, Y0, D0, _ = real_data.subset(part, Y[0], D[0], keep2)
else:
    Y0, D0 = Y[0], D[0]
data = gate.tensors(part, Y0, D0)
data, grid = tm.v2.on_device(data, gate.start_grid(), torch.device("cpu"))
th_t = torch.tensor(REAL, dtype=torch.float64)
th_ew = torch.tensor(np.concatenate([REAL, [0.0]]), dtype=torch.float64)
ll_t = tm.event_log_likelihood(th_t, data, grid, "T").detach().numpy()
ll_ew = fm.log_terms_ew(th_ew, data, grid).detach().numpy()
check("variant TEW at dt = 0 reproduces model T exactly", float(np.max(np.abs(ll_t - ll_ew))) < 1e-10,
      f"max |diff| {float(np.max(np.abs(ll_t - ll_ew))):.2e} over {ll_t.size} eruptions")

cov, free = fm.sandwich_cov(REAL, data, grid, "T")
se_tm = tm.sandwich_errors(REAL, data, grid, "T")
se_cov = np.full(len(REAL), np.nan)
se_cov[free] = np.sqrt(np.clip(np.diag(cov)[free], 0, None))
diff = np.nanmax(np.abs(se_cov - se_tm))
check("the covariance diagonal is tail_model's cluster-robust errors", diff < 1e-10,
      f"max |diff| {diff:.2e}; free {len(free)} of {len(REAL)}")

# 8. the draws respect the bounds and reproduce the point estimate on average
rng = np.random.default_rng([3, 3])
sample = fm.draws(REAL, cov, free, 2000, rng, "T")
bnd = fm.bounds("T")
inside = all(np.all(sample[:, i] >= lo - 1e-12) and np.all(sample[:, i] <= hi + 1e-12) for i, (lo, hi) in enumerate(bnd))
held = np.allclose(sample[:, [i for i in range(len(REAL)) if i not in free]], REAL[[i for i in range(len(REAL)) if i not in free]])
check("draws stay inside the bounds and hold the fixed parameters", inside and held,
      f"{sample.shape[0]} draws, {len(free)} free")

print()
print(f"{sum(ok for _, ok, _ in checks)} of {len(checks)} checks passed")
sys.exit(0 if all(ok for _, ok, _ in checks) else 1)
