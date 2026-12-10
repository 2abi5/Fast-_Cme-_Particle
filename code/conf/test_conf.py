#!/usr/bin/env python
"""Tests of conf_model.py (CONF_RULES.md).  CUDA_VISIBLE_DEVICES= python -I test_conf.py"""
from __future__ import annotations

import math
import sys
from pathlib import Path

import numpy as np

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE))
import conf_model as cm  # noqa: E402
import torch  # noqa: E402

checks = []


def check(name, ok, detail=""):
    checks.append(bool(ok))
    print(("PASS" if ok else "FAIL"), name, detail, flush=True)


# 1. the SIMEX extrapolation reproduces a quadratic and the path construction uses every lambda
lam = (0.5, 1.0, 1.5, 2.0)
f = lambda L: 1.0 + 2.0 * L + 0.5 * L * L
check("extrapolate reproduces a quadratic at lambda = -1",
      abs(cm.extrapolate([0.0] + list(lam), [f(L) for L in [0.0] + list(lam)]) - f(-1.0)) < 1e-10)
by = {L: [f(L) + 0.0, f(L) + 1.0] for L in lam}
paths = cm.simex_paths(lam, by, f(0.0))
check("simex_paths returns one extrapolation per refit index", paths.shape == (2,), f"{paths}")

# 2. the projection correction: formula, clipping and the untouched eruptions
import c25_inputs as ci  # noqa: E402
geo, y, det = ci.primary()
lam_e = cm.earth_longitude(geo)
corrected, missing = cm.deprojected_speed(geo, 30.0)
first = np.array([np.flatnonzero(geo["event"] == e)[0] for e in range(geo["n_events"])])
want = []
for e in range(geo["n_events"]):
    v = geo["speed"][first[e]]
    if np.isfinite(lam_e[e]):
        ang = math.radians(min(max(abs(lam_e[e]), 30.0), 150.0))
        want.append(v / math.sin(ang))
    else:
        want.append(v)
check("deprojected speeds match V / sin(max(|lambda|, lambda_min))",
      np.allclose(corrected[first], want), f"{missing} eruptions without a near-Earth row")
check("the correction never lowers a speed", np.all(corrected >= np.asarray(geo["speed"], float) - 1e-9))
g30, gap30, _ = cm.projected_geo(geo, 30.0, True)
g30z, _, _ = cm.projected_geo(geo, 30.0, False)
check("z is standardized and only `both` changes the base-law speed",
      abs(float(np.mean(g30["z"]))) < 1e-10 and abs(float(np.std(g30["z"])) - 1.0) < 1e-10
      and np.allclose(g30z["speed"], geo["speed"]) and not np.allclose(g30["speed"], geo["speed"]),
      f"gap {gap30:.3f}")

# 3. variant I1 at beta = 0 is model C25
added = ci.added_geometry(geo)
vals = ci.added_values(added, True)
data = cm.c25.build(geo, y, det, added, vals["y"], vals["detected"], vals["limit"], 1.0)
grid = cm.c25.gate.start_grid()
d, g = cm.c25.on_device(data, grid, torch.device("cpu"))
th = np.array(cm.c25.START, float)
ll_c25 = cm.c25.event_log_likelihood(torch.tensor(th, dtype=torch.float64), d, g).detach().numpy()
ll_i = cm.log_terms_i(torch.tensor(np.concatenate([th, [0.0]]), dtype=torch.float64), d, g).detach().numpy()
check("variant I1 at beta = 0 reproduces model C25", float(np.max(np.abs(ll_c25 - ll_i))) < 1e-12,
      f"max |diff| {float(np.max(np.abs(ll_c25 - ll_i))):.2e} over {ll_c25.size} eruptions")

# 4. beta moves only the added observers' rows
th_b = np.concatenate([th, [0.5]])
ll_b = cm.log_terms_i(torch.tensor(th_b, dtype=torch.float64), d, g).detach().numpy()
added_events = set(int(e) for e in added["event"])
moved = {int(i) for i in np.flatnonzero(np.abs(ll_b - ll_i) > 1e-9)}
check("beta changes only eruptions with an added row", moved <= added_events,
      f"{len(moved)} eruptions moved, all within the {len(added_events)} with added rows")

# 5. dropping an observer removes exactly its rows
sub, sy, sd_, sl = cm.drop_craft(geo, y, det, added, vals["y"], vals["detected"], vals["limit"], ci.CRAFT["PSP"])
check("drop_craft removes exactly the PSP rows",
      sub["event"].size == int((added["craft"] != ci.CRAFT["PSP"]).sum()) and not np.any(sub["craft"] == ci.CRAFT["PSP"]),
      f"{added['event'].size} added rows -> {sub['event'].size}")

# 6. the bounds list has one more entry than C25, and beta's bound is the rules' one
check("variant I1 has one extra bounded parameter",
      len(cm.bounds_i()) == len(cm.c25.BOUNDS) + 1 and cm.bounds_i()[-1] == cm.BETA_BOUND)

print()
print(f"{sum(checks)} of {len(checks)} checks passed")
sys.exit(0 if all(checks) else 1)
