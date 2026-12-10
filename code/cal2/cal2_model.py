"""Generator for the cal2 stage: a generalized-Gaussian (cusped) core plus the model-T far component, with the
model-T noise and the v2 selection (every eruption redrawn until one spacecraft detects it).  Rules: CAL2_RULES.md."""
from __future__ import annotations

import math
import sys
from pathlib import Path

import numpy as np

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE.parent / "tail"))
sys.path.insert(0, str(HERE.parent / "robust"))
sys.path.insert(0, str(HERE.parent / "c25"))
import tail_model as tm  # noqa: E402  (frozen; puts ../v2 on the path)
import robust_model as rm  # noqa: E402  (frozen)

v2 = tm.v2
EPS = rm.EPS  # deg^2, as in model G: keeps |d|^p finite at d = 0


def simulate_gt(part, limit, theta15, log_p, rng, redraws=5000):
    """One data set.  theta15 = (a0, a1, s0, s1, offset20, log_tau_event, log_tau_within, log_centre_sd, sc1, sc2,
    log_width_sd, outlier_share, t0, t1, log_W) in the unit of `limit`; log_p the core exponent (ln 2 = Gaussian).
    Consumes the random stream in the same order as tail_model.simulate(variant 'T', reps 1) and
    robust_model.simulate_g, so that with p = 2 it reproduces the former and with t0 = -inf the latter.
    Returns y, detected, kept (per eruption)."""
    a0, a1, s0, s1, offset20, log_te, log_tw, log_c, sc1, sc2, log_ws, share, t0, t1, log_W = [float(x) for x in theta15]
    p = math.exp(float(log_p))
    event, n_ev, z = part["event"], int(part["n_events"]), np.asarray(part["z"], float)
    base = v2.SLOPE * np.asarray(part["speed"], float) + (a0 + a1 * z)[event] + np.array([0.0, sc1, sc2])[part["craft"]]
    raw = np.asarray(part["shift"], float) - np.asarray(part["L"], float) - v2.OFFSET - 20.0 * offset20
    tau_e, tau_w, c_sd, w_sd = math.exp(log_te), math.exp(log_tw), math.exp(log_c), math.exp(log_ws)
    W2 = 2.0 * math.exp(log_W) ** 2
    typical = v2.WIDTH * np.exp(s0 + s1 * z)
    far_level = (t0 + t1 * z) if np.isfinite(t0) else np.full(n_ev, -np.inf)
    Y, D = np.zeros(event.size), np.zeros(event.size, bool)
    pending = np.ones(n_ev, bool)
    for _ in range(redraws):
        if not pending.any():
            break
        rows = np.flatnonzero(pending[event])
        e = event[rows]
        u, c, w = rng.standard_normal((3, n_ev))
        width = (typical * np.exp(w_sd * w))[e]
        d = (raw[rows] - c_sd * c[e] + 180.0) % 360.0 - 180.0
        core = -((d ** 2 + EPS) / (2.0 * width ** 2)) ** (p / 2.0)
        far = far_level[e] - d ** 2 / W2
        profile = np.logaddexp(core, far)
        mean = base[rows] + tau_e * u[e] + profile
        spread = np.where(rng.random(rows.size) < share, v2.OUTLIER_WIDTH * tau_w, tau_w)
        draw = mean + spread * rng.standard_normal(rows.size)
        detected = draw > limit[rows]
        hit = np.zeros(n_ev, bool)
        np.logical_or.at(hit, e, detected)
        take = hit[e]
        Y[rows[take]], D[rows[take]] = draw[take], detected[take]
        pending &= ~hit
    return Y, D, ~pending
