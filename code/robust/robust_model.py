"""Robustness analyses of the primary width result (rules: ROBUST_RULES.md, hashed).

Part A (SIMEX): noisy copies of ln CME speed, each fitted with the FROZEN v2 estimator (real_data.fit_one).
Part B (model G): the v2 likelihood with the Gaussian core -d^2/2w^2 replaced by -(|d| / (sqrt(2) w))^p, p shared.
Nothing in ../v2, ../c25 or ../tail is modified.
"""
from __future__ import annotations

import math
import sys
from pathlib import Path

import numpy as np
import torch
from scipy.optimize import minimize

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE.parent / "c25"))
import c25_inputs as ci  # noqa: E402  (puts ../v2 on the path)
import gate  # noqa: E402  (frozen)
import model as v2  # noqa: E402  (frozen)
import real_data  # noqa: E402  (frozen)

NAMES = tuple(v2.NAMES) + ("log_p",)
BOUNDS = list(v2.BOUNDS) + [(math.log(0.7), math.log(6.0))]
START = np.concatenate([v2.START, [math.log(2.0)]])
HARMLESS = set(real_data.HARMLESS) | {("log_p", "low"), ("log_p", "high")}
I = {n: k for k, n in enumerate(NAMES)}
EPS = 1e-6  # deg^2, keeps the gradient of |d|^p finite at d = 0 for p < 1
Z_GAP = 2.192


# ---------------------------------------------------------------- inputs

def primary():
    """The v2 primary inputs, per-eruption ln V, and the constants of z (z = (ln V - m) / sd)."""
    geo, y, det = ci.primary()
    first = np.array([np.flatnonzero(geo["event"] == e)[0] for e in range(geo["n_events"])])
    lnv = np.log(geo["speed"][first])
    slope, intercept = np.polyfit(lnv, geo["z"], 1)
    sd, m = 1.0 / slope, -intercept / slope
    if np.max(np.abs((lnv - m) / sd - geo["z"])) > 1e-9:
        raise SystemExit("z is not a linear function of ln V")
    return geo, y, det, lnv, m, sd


def noisy_geo(geo, lnv, m, sd, noise):
    """ln V* = ln V + noise per eruption; base-law speed exp(ln V*); z* with the ORIGINAL constants (rules, Part A)."""
    g = dict(geo)
    lnv2 = lnv + noise
    g["z"] = (lnv2 - m) / sd
    g["speed"] = np.exp(lnv2)[geo["event"]]
    return g


def frozen_fit(geo, y, det, shift=0.0):
    """The frozen v2 estimator from one unit (real_data.fit_one); real_data.DEVICE must be set by the caller."""
    return real_data.fit_one({"geo": geo, "y": y, "detected": det, "groups": None, "detection_only": False}, shift)


# ---------------------------------------------------------------- model G

def log_terms(theta, data, grid):
    """v2.event_log_likelihood with the generalized core; also every row's log P(below limit) per node."""
    a0, a1, s0, s1, offset20, log_te, log_tw, log_c, sc1, sc2, log_ws, share, log_p = theta
    u, c, w, log_w = grid
    event, z = data["event"], data["z"]
    width = (v2.WIDTH * torch.exp(s0 + s1 * z))[event].unsqueeze(1) * torch.exp(torch.exp(log_ws) * w).unsqueeze(0)
    raw = data["shift"] - data["L"] - v2.OFFSET - 20.0 * offset20
    distance = torch.remainder(raw.unsqueeze(1) - torch.exp(log_c) * c.unsqueeze(0) + 180.0, 360.0) - 180.0
    craft = torch.stack([sc1 * 0.0, sc1, sc2])[data["craft"]]
    level = v2.SLOPE * data["speed"] + (a0 + a1 * z)[event] + craft
    profile = -torch.pow((distance ** 2 + EPS) / (2.0 * width ** 2), torch.exp(log_p) / 2.0)
    mean = level.unsqueeze(1) + torch.exp(log_te) * u.unsqueeze(0) + profile
    seen, censored = v2.noise_terms(data["y"].unsqueeze(1) - mean, data["limit"].unsqueeze(1) - mean, torch.exp(log_tw), share)
    per_obs = torch.where(data["detected"].unsqueeze(1), seen, censored)
    events, nodes = int(data["n_events"]), u.numel()
    index = event.unsqueeze(1).expand(-1, nodes)
    joint = torch.zeros(events, nodes, dtype=torch.float64, device=u.device).scatter_add(0, index, per_obs)
    none = torch.zeros(events, nodes, dtype=torch.float64, device=u.device).scatter_add(0, index, censored)
    log_like = torch.logsumexp(joint + log_w, dim=1)
    log_none = torch.logsumexp(none + log_w, dim=1).clamp(max=-1e-12)
    return log_like - torch.log(-torch.expm1(log_none)), censored, none


def event_log_likelihood(theta, data, grid):
    return log_terms(theta, data, grid)[0]


def detection_shares(theta, data, grid):
    """P(row detected | eruption in sample) (v2 selection: at least one detection among all rows)."""
    with torch.no_grad():
        _, below, none = log_terms(torch.as_tensor(theta, dtype=torch.float64, device=grid[0].device), data, grid)
        weights = grid[3].exp()
        p_sel = ((-torch.expm1(none)) * weights).sum(1)
        return (((-torch.expm1(below)) * weights).sum(1) / p_sel[data["event"]]).cpu().numpy()


def _minimize(theta, bounds, data, grid):
    def value(v):
        t = torch.tensor(v, dtype=torch.float64, device=grid[0].device, requires_grad=True)
        out = -event_log_likelihood(t, data, grid).sum()
        out.backward()
        return float(out), t.grad.cpu().numpy()
    theta = np.clip(np.asarray(theta, float), [b[0] for b in bounds], [b[1] for b in bounds])
    r = minimize(value, theta, jac=True, method="L-BFGS-B", bounds=bounds, options={"maxiter": 800, "ftol": 1e-11, "gtol": 1e-6})
    return r.x, float(r.fun), bool(r.success)


def sandwich(theta, data, grid, fixed=(), step=1e-4):
    free = [i for i, (v, (lo, hi)) in enumerate(zip(theta, BOUNDS)) if lo + 1e-6 < v < hi - 1e-6 and NAMES[i] not in fixed]
    full = torch.tensor(theta, dtype=torch.float64, device=grid[0].device)

    def per_event(point):
        with torch.no_grad():
            return event_log_likelihood(point, data, grid).cpu().numpy()

    def gradient(point):
        p = point.clone().requires_grad_(True)
        event_log_likelihood(p, data, grid).sum().backward()
        return p.grad.cpu().numpy()[free]

    scores, hessian = [], []
    for i in free:
        e = torch.zeros_like(full)
        e[i] = step
        scores.append((per_event(full + e) - per_event(full - e)) / (2 * step))
        hessian.append((gradient(full + e) - gradient(full - e)) / (2 * step))
    scores = np.stack(scores, axis=1)
    h = -(np.stack(hessian) + np.stack(hessian).T) / 2.0
    inverse = np.linalg.pinv(h)
    n = scores.shape[0]
    cov = np.full((len(theta), len(theta)), np.nan)
    cov[np.ix_(free, free)] = inverse @ (scores.T @ scores) @ inverse * n / (n - len(free))
    return cov


def estimate_g(data, device, fixed=None):
    """Model G: rough grid from START (p start 2), then the fine grid; sandwich errors on the fine grid."""
    bnd = list(BOUNDS)
    start = START.copy()
    for name, value in (fixed or {}).items():
        bnd[I[name]] = (value, value)
        start[I[name]] = value
    rough = v2.on_device(data, gate.start_grid(), device)
    fine = v2.on_device(data, gate.integration_grid(), device)
    theta, _, _ = _minimize(start, bnd, *rough)
    theta, loss, ok = _minimize(theta, bnd, *fine)
    cov = sandwich(theta, *fine, fixed=tuple(fixed or ()))
    se = np.sqrt(np.clip(np.diag(cov), 0, None))
    problem, harmless = [], []
    for name, value, (lo, hi) in zip(NAMES, theta, BOUNDS):
        if name in (fixed or {}):
            continue
        side = "low" if value <= lo + 1e-6 else "high" if value >= hi - 1e-6 else None
        if side:
            (harmless if (name, side) in HARMLESS else problem).append(f"{name} ({side})")
    return {"theta": [float(x) for x in theta], "se": [float(x) for x in se], "loss": loss, "converged": ok,
            "valid": bool(ok and not problem), "problem_bounds": problem, "harmless_bounds": harmless,
            "s1": float(theta[I["s1"]]), "se_s1": float(se[I["s1"]]), "p": float(math.exp(theta[I["log_p"]])),
            "se_log_p": float(se[I["log_p"]])}


def simulate_g(geo, limit, theta, rng, redraws=5000):
    """One data set from the generative form of model G; each eruption redrawn until some row detects (v2 selection).
    Returns y, detected, kept."""
    a0, a1, s0, s1, offset20, log_te, log_tw, log_c, sc1, sc2, log_ws, share, log_p = np.asarray(theta, float)
    event, n_ev, z = geo["event"], geo["n_events"], geo["z"]
    base = v2.SLOPE * geo["speed"] + (a0 + a1 * z)[event] + np.array([0.0, sc1, sc2])[geo["craft"]]
    raw = geo["shift"] - geo["L"] - v2.OFFSET - 20.0 * offset20
    tau_e, tau_w, c_sd, w_sd, p = math.exp(log_te), math.exp(log_tw), math.exp(log_c), math.exp(log_ws), math.exp(log_p)
    typical = v2.WIDTH * np.exp(s0 + s1 * z)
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
        mean = base[rows] + tau_e * u[e] - ((d ** 2 + EPS) / (2.0 * width ** 2)) ** (p / 2.0)
        spread = np.where(rng.random(rows.size) < share, v2.OUTLIER_WIDTH * tau_w, tau_w)
        draw = mean + spread * rng.standard_normal(rows.size)
        detected = draw > limit[rows]
        hit = np.zeros(n_ev, bool)
        np.logical_or.at(hit, e, detected)
        take = hit[e]
        Y[rows[take]], D[rows[take]] = draw[take], detected[take]
        pending &= ~hit
    return Y, D, ~pending
