#!/usr/bin/env python
"""Footpoint-error artefact check (part A) and the pre-specified extent / reach measures (part B).

Rules: FPE_RULES.md (hashed).  Nothing in ../v2, ../tail, ../c25 or ../robust is modified: the model-T
likelihood, its estimator and its simulator come from ../tail/tail_model.py, and model G from ../robust.

Part A  per-row footpoint error: data are generated with shift + e, e ~ N(0, sigma^2) drawn once per row
        (eruption x spacecraft) and fitted with the nominal shift, as the real analysis does.
Part B  extent  E_q(z): the longitude where the mean longitude profile falls to q times its own peak.
        reach   A(z):   the longitude where the mean ln intensity falls to a fixed absolute threshold,
                        with the level, the core width and the far floor each allowed to follow speed
                        or to be held at the slowest third (the reach decomposition).
Variant TEW: model T with far amplitude t0 + dt where the distance is positive and t0 - dt where it is
        negative (one extra parameter; the sign convention of the distance is stated in FPE_RULES.md).
"""
from __future__ import annotations

import math
import sys
from pathlib import Path

import numpy as np
import torch
from scipy.optimize import minimize

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE.parent / "tail"))
import tail_model as tm  # noqa: E402  (frozen)

v2 = tm.v2
NAMES_EW = tuple(tm.NAMES["T"]) + ("dt",)
DT_BOUND = (-4.0, 4.0)
HARMLESS_EW = set(tm.HARMLESS) | {("dt", "low"), ("dt", "high")}
I_EW = {n: k for k, n in enumerate(NAMES_EW)}


# ------------------------------------------------------------------ part A: per-row footpoint error

def perturb(geo, sigma, rng):
    """A copy of geo whose per-row footpoint shift carries an independent N(0, sigma^2) error (deg)."""
    out = dict(geo)
    out["shift"] = np.asarray(geo["shift"], float) + (sigma * rng.standard_normal(np.asarray(geo["shift"]).size)
                                                      if sigma else 0.0)
    return out


# ------------------------------------------------------------------ variant TEW

def bounds_ew():
    return tm.bounds("T") + [DT_BOUND]


def log_terms_ew(theta, data, grid):
    """tail_model.log_terms for variant T, with the far amplitude split by the sign of the distance."""
    a0, a1, s0, s1, offset20, log_te, log_tw, log_c, sc1, sc2, log_ws, share = theta[:12]
    t0, t1, log_W, dt = theta[12], theta[13], theta[14], theta[15]
    u, c, w, log_w = grid
    event, z = data["event"], data["z"]
    width = (v2.WIDTH * torch.exp(s0 + s1 * z))[event].unsqueeze(1) * torch.exp(torch.exp(log_ws) * w).unsqueeze(0)
    raw = data["shift"] - data["L"] - v2.OFFSET - 20.0 * offset20
    distance = torch.remainder(raw.unsqueeze(1) - torch.exp(log_c) * c.unsqueeze(0) + 180.0, 360.0) - 180.0
    craft = torch.stack([sc1 * 0.0, sc1, sc2])[data["craft"]]
    level = v2.SLOPE * data["speed"] + (a0 + a1 * z)[event] + craft
    scatter = torch.exp(log_te) * u.unsqueeze(0)
    side = torch.where(distance > 0, 1.0, -1.0)
    far = (t0 + t1 * z)[event].unsqueeze(1) + dt * side - distance ** 2 / (2.0 * torch.exp(log_W) ** 2)
    profile = torch.logaddexp(-distance ** 2 / (2.0 * width ** 2), far)
    mean = level.unsqueeze(1) + scatter + profile
    seen, censored = v2.noise_terms(data["y"].unsqueeze(1) - mean, data["limit"].unsqueeze(1) - mean,
                                   torch.exp(log_tw), share)
    per_obs = torch.where(data["detected"].unsqueeze(1), seen, censored)
    events, nodes = int(data["n_events"]), u.numel()
    idx = event.unsqueeze(1).expand(-1, nodes)
    joint = torch.zeros(events, nodes, dtype=torch.float64, device=u.device).scatter_add(0, idx, per_obs)
    none = torch.zeros(events, nodes, dtype=torch.float64, device=u.device).scatter_add(0, idx, censored)
    log_like = torch.logsumexp(joint + log_w, dim=1)
    log_none = torch.logsumexp(none + log_w, dim=1).clamp(max=-1e-12)
    return log_like - torch.log(-torch.expm1(log_none))


def event_log_likelihood(theta, data, grid, variant):
    """Per-eruption selection-corrected log likelihood for variant 'V2', 'T', 'H' (tail_model) or 'EW'."""
    if variant == "EW":
        return log_terms_ew(theta, data, grid)
    return tm.event_log_likelihood(theta, data, grid, variant)


def bounds(variant):
    return bounds_ew() if variant == "EW" else tm.bounds(variant)


def names(variant):
    return NAMES_EW if variant == "EW" else tm.NAMES[variant]


def fit(data, grid, variant, start, scale=None, robust=False):
    """As tail_model.fit, for variant 'EW' as well."""
    if variant != "EW":
        return tm.fit(data, grid, variant, start, scale=scale, robust=robust)
    device = grid[0].device
    bnd = bounds_ew()
    origin = np.clip(np.asarray(start, float).copy(), [b[0] for b in bnd], [b[1] for b in bnd])
    scale = np.ones_like(origin) if scale is None else np.asarray(scale, float)

    def objective(steps):
        theta = torch.tensor(origin + scale * steps, dtype=torch.float64, device=device, requires_grad=True)
        loss = -log_terms_ew(theta, data, grid).sum()
        loss.backward()
        return float(loss), theta.grad.cpu().numpy() * scale

    scaled = [((lo - o) / s, (hi - o) / s) for (lo, hi), o, s in zip(bnd, origin, scale)]
    result = minimize(objective, np.zeros_like(origin), jac=True, method="L-BFGS-B", bounds=scaled,
                      options={"maxiter": 800, "ftol": 1e-11, "gtol": 1e-6})
    theta = np.clip(origin + scale * result.x, [b[0] for b in bnd], [b[1] for b in bnd])
    return {"theta": theta, "loss": float(result.fun), "converged": bool(result.success), "evaluations": int(result.nfev)}


def free_indices(theta, variant):
    """Parameters strictly inside their bounds; with t0 on its lower bound, t1, log_W (and dt) carry no information."""
    bnd = bounds(variant)
    free = [i for i, (v, (lo, hi)) in enumerate(zip(theta, bnd)) if lo + 1e-6 < v < hi - 1e-6]
    if variant in ("T", "EW") and not (bnd[12][0] + 1e-6 < theta[12]):
        drop = {13, 14} | ({15} if variant == "EW" else set())
        free = [i for i in free if i not in drop]
    return free


def sandwich_cov(theta, data, grid, variant, step=1e-4):
    """Cluster-robust covariance (eruptions as clusters) on the free parameters; NaN elsewhere.
    The diagonal is tail_model.sandwich_errors squared, by construction (same scores and Hessian)."""
    free = free_indices(theta, variant)
    full = torch.tensor(theta, dtype=torch.float64, device=grid[0].device)

    def per_event(point):
        with torch.no_grad():
            return event_log_likelihood(point, data, grid, variant).cpu().numpy()

    def gradient(point):
        p = point.clone().requires_grad_(True)
        event_log_likelihood(p, data, grid, variant).sum().backward()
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
    return cov, free


def estimate_ew(data, rough, fine, start_T):
    """Variant TEW from the model-T fit of the same data: rough grid, then the fine grid with curvature scaling."""
    start = np.concatenate([np.asarray(start_T, float), [0.0]])
    rough_fit = fit(data, rough, "EW", start)
    scale = curvature_scale(rough_fit["theta"], data, rough, "EW")
    out = fit(data, fine, "EW", rough_fit["theta"], scale=scale)
    cov, free = sandwich_cov(out["theta"], data, fine, "EW")
    se = np.full(len(out["theta"]), np.nan)
    se[free] = np.sqrt(np.clip(np.diag(cov)[free], 0, None))
    problem, harmless = [], []
    bnd = bounds_ew()
    t0_low = out["theta"][12] <= bnd[12][0] + 1e-6
    for i, (name, (lo, hi)) in enumerate(zip(NAMES_EW, bnd)):
        if t0_low and name in ("t1", "log_W", "dt"):
            continue
        for sideways, hit in (("low", out["theta"][i] <= lo + 1e-6), ("high", out["theta"][i] >= hi - 1e-6)):
            if hit:
                (harmless if (name, sideways) in HARMLESS_EW else problem).append((name, sideways))
    out.update(se=se, cov=cov, free=free, problem_bounds=problem, harmless_bounds=harmless)
    return out


def curvature_scale(values, data, grid, variant, step=1e-4):
    device = grid[0].device

    def gradient(point):
        theta = torch.tensor(point, dtype=torch.float64, device=device, requires_grad=True)
        (-event_log_likelihood(theta, data, grid, variant).sum()).backward()
        return theta.grad.cpu().numpy()

    curve = np.array([(gradient(values + step * e)[i] - gradient(values - step * e)[i]) / (2 * step)
                      for i, e in enumerate(np.eye(len(values)))])
    return np.clip(1.0 / np.sqrt(np.clip(curve, 1e-2, None)), 1e-3, 1.0)


# ------------------------------------------------------------------ part B: extent and reach

DMAX = 180.0  # longitudinal separation cannot exceed 180 deg


def _rows(theta):
    return np.atleast_2d(np.asarray(theta, float))


def core_width(theta, z):
    th = _rows(theta)
    return v2.WIDTH * np.exp(th[:, 2] + th[:, 3] * z)


def floor_amplitude(theta, z, core_only=False):
    th = _rows(theta)
    if core_only:
        return np.zeros(len(th))
    return np.exp(th[:, 12] + th[:, 13] * z)


def profile(theta, d, z_core, z_floor=None, core_only=False):
    """The mean longitude profile (core 1 at d = 0 plus the far floor), per row of theta."""
    th = _rows(theta)
    d = np.broadcast_to(np.asarray(d, float), (len(th),))
    w = core_width(th, z_core)
    out = np.exp(-d ** 2 / (2.0 * w ** 2))
    if not core_only:
        W = np.exp(th[:, 14])
        out = out + floor_amplitude(th, z_core if z_floor is None else z_floor) * np.exp(-d ** 2 / (2.0 * W ** 2))
    return out


def _solve(f, target, n, iterations=80):
    """Bisection for the largest d in [0, DMAX] with f(d) >= target, f decreasing; flags for both ends."""
    low, high = np.zeros(n), np.full(n, DMAX)
    at_zero, at_max = f(low), f(high)
    for _ in range(iterations):
        mid = (low + high) / 2.0
        above = f(mid) > target
        low = np.where(above, mid, low)
        high = np.where(above, high, mid)
    d = (low + high) / 2.0
    below_at_peak = at_zero <= target
    above_at_max = at_max > target
    return np.where(below_at_peak, 0.0, np.where(above_at_max, DMAX, d)), below_at_peak, above_at_max


def extent(theta, z, q, core_only=False):
    """E_q: the longitude where the profile falls to q times its peak.  Returns (deg, censored_at_180)."""
    th = _rows(theta)
    peak = profile(th, 0.0, z, core_only=core_only)
    d, _, censored = _solve(lambda dd: profile(th, dd, z, core_only=core_only) / peak, np.asarray(q, float), len(th))
    return d, censored


def reach(theta, threshold, z_level, speed, z_core, z_floor, core_only=False):
    """A: the longitude where the mean ln intensity falls to `threshold`, with the level at (z_level, speed),
    the core width at z_core and the far floor at z_floor.  Returns (deg, peak_below_threshold, censored_at_180)."""
    th = _rows(theta)
    level = v2.SLOPE * float(speed) + th[:, 0] + th[:, 1] * float(z_level)
    target = np.exp(float(threshold) - level)
    return _solve(lambda dd: profile(th, dd, z_core, z_floor, core_only=core_only), target, len(th))


def reach_parts(theta, threshold, slow, fast, core_only=False):
    """The reach decomposition.  slow/fast are (z, speed) pairs for the slowest and fastest third."""
    zs, vs = slow
    zf, vf = fast
    out = {}
    for name, (zl, sp, zc, zfl) in {"slow": (zs, vs, zs, zs), "full": (zf, vf, zf, zf),
                                    "level_only": (zf, vf, zs, zs), "core_only_change": (zs, vs, zf, zs),
                                    "floor_only": (zs, vs, zs, zf)}.items():
        d, below, censored = reach(theta, threshold, zl, sp, zc, zfl, core_only=core_only)
        out[name] = {"deg": d, "peak_below": below, "censored": censored}
    for name in ("full", "level_only", "core_only_change", "floor_only"):
        out[name]["minus_slow"] = out[name]["deg"] - out["slow"]["deg"]
    return out


def draws(theta, cov, free, n, rng, variant="T"):
    """n parameter draws from N(theta, cov) over the free parameters, clipped to the model's bounds."""
    th = np.tile(np.asarray(theta, float), (n, 1))
    if free:
        sub = np.asarray(cov)[np.ix_(free, free)]
        sub = (sub + sub.T) / 2.0
        th[:, free] += rng.multivariate_normal(np.zeros(len(free)), sub, size=n, method="eigh")
    bnd = bounds(variant)
    return np.clip(th, [b[0] for b in bnd], [b[1] for b in bnd])


def interval(values, low=2.5, high=97.5):
    v = np.asarray(values, float)
    v = v[np.isfinite(v)]
    if v.size == 0:
        return None
    return [float(np.percentile(v, low)), float(np.percentile(v, high))]
