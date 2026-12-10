"""Scenario values for the synthetic check, from already-reported detection flags only (no tail fit to intensities).
P1: a0, t0, t1 such that, at W = 120 deg and s1 = 0, the model gives the observed overall detection share and the
observed 150-180 deg detection shares of the fastest and slowest thirds.  S1 (constant far component): the same t0
with t1 = 0, a0 re-solved for the overall share.  Writes scenarios.json."""
import json, math, sys
from pathlib import Path
import numpy as np, torch
from scipy.optimize import least_squares, brentq
HERE = Path(__file__).resolve().parent; sys.path.insert(0, str(HERE))
import tail_model as tm, test_tail
import gate, real_data, model
plan, theta = test_tail.real_inputs(); inputs = plan["primary"]; part, det = inputs["geo"], inputs["detected"]
data, _ = real_data.estimator_inputs(inputs); data = {k: (v.cpu() if torch.is_tensor(v) else v) for k, v in data.items()}
grid = gate.integration_grid()
distance = np.abs((part["shift"] - part["L"] - model.OFFSET + 180) % 360 - 180)
third = np.digitize(part["z"], np.quantile(part["z"], [1/3, 2/3]))[part["event"]]
far = distance > 150
target = np.array([det.mean(), det[far & (third == 2)].mean(), det[far & (third == 0)].mean()])
W = math.log(120.0)
fixed = theta.copy(); fixed[3] = 0.0
def stats(a0, t0, t1):
    th = np.concatenate([fixed, [t0, t1, W]]); th[0] = a0
    p = tm.detection_shares(th, data, grid, "T")
    return np.array([p.mean(), p[far & (third == 2)].mean(), p[far & (third == 0)].mean()])
print("target overall / fast far / slow far", target.round(4), " fixed-width v2:", stats(fixed[0], -60, 0).round(4))
sol = least_squares(lambda x: stats(*x) - target, x0=[fixed[0] - 0.5, -4.0, 1.0], bounds=([-6, -12, -3], [6, 0, 3]), diff_step=1e-3)
a0_p, t0_p, t1_p = sol.x; print("P1:", sol.x.round(4), "stats", stats(*sol.x).round(4))
a0_s = brentq(lambda a: stats(a, t0_p, 0.0)[0] - target[0], -6, 6, xtol=1e-6); print("S1: a0", round(a0_s, 4), "stats", stats(a0_s, t0_p, 0.0).round(4))
out = {"note": "from calibrate_scenarios.py; detection flags only", "W_deg": 120.0, "target": target.tolist(),
       "P1": {"a0": a0_p, "t0": t0_p, "t1": t1_p, "stats": stats(*sol.x).tolist()},
       "S1": {"a0": a0_s, "t0": t0_p, "t1": 0.0, "stats": stats(a0_s, t0_p, 0.0).tolist()}}
(HERE / "scenarios.json").write_text(json.dumps(out, indent=2))
# P1 for the power rule: t1 = 0.5 (a priori), same t0 and W, a0 re-solved for the overall share.
a0_big = brentq(lambda a: stats(a, t0_p, 0.5)[0] - target[0], -6, 6, xtol=1e-6)
print("P1 (t1 0.5): a0", round(a0_big, 4), "stats", stats(a0_big, t0_p, 0.5).round(4))
out["P1_big"] = {"a0": a0_big, "t0": t0_p, "t1": 0.5, "stats": stats(a0_big, t0_p, 0.5).tolist()}
out["P0_calibrated"] = out.pop("P1")
(HERE / "scenarios.json").write_text(json.dumps(out, indent=2))
