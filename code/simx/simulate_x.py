"""One generator for the cal2 and perside stages: a generalized-Gaussian core raised to the power p/2 (model G's
form; p = 2 is the Gaussian) plus a far component exp(t0 + dt*sign(d) + t1 z) exp(-d^2 / 2W^2) (model T's form
with the fpe stage's side term; dt = 0 is symmetric), the model-T noise (tau_event, tau_within, outlier share),
the per-eruption centre and width spreads, and the v2 selection (each eruption redrawn until one row detects).
Consumes the random stream in the order of tail_model.simulate and robust_model.simulate_g, so that:
  p = 2, dt = 0          reproduces tail_model.simulate(variant 'T', reps 1): flags exact, |delta y| <= 1e-6 (EPS);
  t0 = -inf              reproduces robust_model.simulate_g at any p: flags exact, |delta y| <= 1e-12;
  p = 2, t0 = -inf       reproduces tail_model.simulate(variant 'V2').
Parameter vector theta: the 12 v2 parameters, then t0, t1, log_W; the exponent log_p and the side term dt are
separate arguments, so a 15-parameter model-T theta and a 13-parameter model-G theta both map onto it exactly."""
from __future__ import annotations

import math
import sys
from pathlib import Path

import numpy as np

HERE = Path(__file__).resolve().parent
for d in ("tail", "robust", "c25"):
    sys.path.insert(0, str(HERE.parent / d))
import tail_model as tm  # noqa: E402  (frozen; puts ../v2 on the path)
import robust_model as rm  # noqa: E402  (frozen)

v2 = tm.v2
EPS = rm.EPS  # deg^2; the model-G core regularisation, kept so that t0 = -inf reproduces simulate_g exactly


def theta_from_T(theta15):
    """A 15-parameter model-T vector -> (theta15, log_p = ln 2, dt = 0)."""
    th = np.asarray(theta15, float)
    assert th.size == 15
    return th, math.log(2.0), 0.0


def theta_from_G(theta13):
    """A 13-parameter model-G vector (12 v2 + log_p) -> (theta15 with the far component off, log_p, dt = 0)."""
    th = np.asarray(theta13, float)
    assert th.size == 13
    return np.concatenate([th[:12], [-np.inf, 0.0, math.log(600.0)]]), float(th[12]), 0.0


def theta_from_EW(theta16):
    """A 16-parameter variant-EW vector (15 model-T + dt) -> (theta15, log_p = ln 2, dt)."""
    th = np.asarray(theta16, float)
    assert th.size == 16
    return th[:15].copy(), math.log(2.0), float(th[15])


def simulate(part, limit, theta15, log_p, dt, rng, redraws=5000):
    """One data set on the geometry `part` with per-row detection limits `limit` (both in the unit of theta).
    Returns y (ln intensity, 0 where not detected), detected (bool per row), kept (bool per eruption)."""
    a0, a1, s0, s1, offset20, log_te, log_tw, log_c, sc1, sc2, log_ws, share, t0, t1, log_W = [float(x) for x in theta15]
    p = math.exp(float(log_p))
    dt = float(dt)
    event, n_ev, z = np.asarray(part["event"]), int(part["n_events"]), np.asarray(part["z"], float)
    base = v2.SLOPE * np.asarray(part["speed"], float) + (a0 + a1 * z)[event] + np.array([0.0, sc1, sc2])[np.asarray(part["craft"])]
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
        side = np.where(d > 0, 1.0, -1.0)
        far = far_level[e] + dt * side - d ** 2 / W2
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
