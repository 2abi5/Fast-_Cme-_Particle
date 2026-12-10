"""Version 2: adds a per-eruption centre shift, spacecraft offsets and cluster-robust errors."""

from __future__ import annotations

import math
import sys
from pathlib import Path

import numpy as np
import torch
from scipy.optimize import minimize

sys.path.insert(0, str(Path(__file__).resolve().parents[1]))
import importlib.util  # noqa: E402

_spec = importlib.util.spec_from_file_location("br_base", Path(__file__).resolve().parents[1] / "model.py")
base = importlib.util.module_from_spec(_spec)
_spec.loader.exec_module(base)
OFFSET, WIDTH, SLOPE, footpoint_shift = base.OFFSET, base.WIDTH, base.SLOPE, base.footpoint_shift

NAMES = ("a0", "a1", "s0", "s1", "offset20", "log_tau_event", "log_tau_within", "log_centre_sd", "sc1", "sc2", "log_width_sd")
START = np.array([0.0, 0.0, 0.0, 0.0, 0.0, math.log(1.0), math.log(0.8), math.log(10.0), 0.0, 0.0, math.log(0.15)])
BOUNDS = [(-6, 6), (-3, 3), (-1.2, 1.2), (-1, 1), (-3, 3), (math.log(0.1), math.log(4)),
          (math.log(0.15), math.log(3)), (math.log(1.0), math.log(60.0)), (-3, 3), (-3, 3),
          (math.log(0.02), math.log(0.8))]


def quadrature(n_event: int, n_centre: int, n_width: int):
    """Tensor-product Gauss-Hermite nodes for three standard normal effects."""
    axes = [np.polynomial.hermite_e.hermegauss(n) for n in (n_event, n_centre, n_width)]
    grids = np.meshgrid(*[a[0] for a in axes], indexing="ij")
    weights = np.meshgrid(*[a[1] / a[1].sum() for a in axes], indexing="ij")
    weight = weights[0] * weights[1] * weights[2]
    return tuple(torch.tensor(g.ravel(), dtype=torch.float64) for g in grids) + (
        torch.tensor(np.log(weight.ravel()), dtype=torch.float64),)


def event_log_likelihood(theta, data, grid, *, free_width_slope=True):
    """Selection-corrected log likelihood of every eruption (vector)."""
    a0, a1, s0, s1, offset20, log_te, log_tw, log_c, sc1, sc2, log_ws = theta
    if not free_width_slope:
        s1 = s1 * 0.0
    u, c, w, log_w = grid
    event, z = data["event"], data["z"]
    width = (WIDTH * torch.exp(s0 + s1 * z))[event].unsqueeze(1) * torch.exp(torch.exp(log_ws) * w).unsqueeze(0)
    raw = data["shift"] - data["L"] - OFFSET - 20.0 * offset20
    distance = torch.remainder(raw.unsqueeze(1) - torch.exp(log_c) * c.unsqueeze(0) + 180.0, 360.0) - 180.0
    craft = torch.stack([sc1 * 0.0, sc1, sc2])[data["craft"]]
    level = SLOPE * data["speed"] + (a0 + a1 * z)[event] + craft
    mean = level.unsqueeze(1) + torch.exp(log_te) * u.unsqueeze(0) - distance ** 2 / (2.0 * width ** 2)
    tau = torch.exp(log_tw)
    limit_score = (data["limit"] - mean) / tau
    censored = torch.special.log_ndtr(limit_score)
    value = data["y"].unsqueeze(1)
    seen = -0.5 * ((value - mean) / tau) ** 2 - log_tw - 0.5 * math.log(2 * math.pi)
    per_obs = torch.where(data["detected"].unsqueeze(1), seen, censored)
    events, nodes = int(data["n_events"]), u.numel()
    index = event.unsqueeze(1).expand(-1, nodes)
    joint = torch.zeros(events, nodes, dtype=torch.float64).scatter_add(0, index, per_obs)
    none = torch.zeros(events, nodes, dtype=torch.float64).scatter_add(0, index, censored)
    log_like = torch.logsumexp(joint + log_w, dim=1)
    log_none = torch.logsumexp(none + log_w, dim=1).clamp(max=-1e-12)
    return log_like - torch.log(-torch.expm1(log_none))


def fit(data, grid, *, free_width_slope=True, robust=True):
    def objective(values):
        theta = torch.tensor(values, dtype=torch.float64, requires_grad=True)
        loss = -event_log_likelihood(theta, data, grid, free_width_slope=free_width_slope).sum()
        loss.backward()
        return float(loss), theta.grad.numpy().copy()

    bounds = list(BOUNDS)
    if not free_width_slope:
        bounds[3] = (0.0, 0.0)
    result = minimize(objective, START.copy(), jac=True, method="L-BFGS-B", bounds=bounds,
                      options={"maxiter": 600, "ftol": 1e-11, "gtol": 1e-6})
    out = {"theta": result.x, "loss": float(result.fun), "converged": bool(result.success)}
    if robust:
        out["se"] = sandwich_errors(result.x, data, grid)
    return out


def sandwich_errors(values, data, grid, step=1e-4):
    """Cluster-robust standard errors, eruptions as clusters.  Parameters on a bound are held fixed."""
    free = [i for i, (v, (lo, hi)) in enumerate(zip(values, BOUNDS)) if lo + 1e-6 < v < hi - 1e-6]
    full = torch.tensor(values, dtype=torch.float64)

    def per_event(point):
        with torch.no_grad():
            return event_log_likelihood(point, data, grid).numpy()

    def gradient(point):
        theta = point.clone().requires_grad_(True)
        event_log_likelihood(theta, data, grid).sum().backward()
        return theta.grad.numpy()[free]

    scores, hessian = [], []
    for i in free:
        shift = torch.zeros_like(full)
        shift[i] = step
        scores.append((per_event(full + shift) - per_event(full - shift)) / (2 * step))
        hessian.append((gradient(full + shift) - gradient(full - shift)) / (2 * step))
    scores = np.stack(scores, axis=1)
    hessian = -(np.stack(hessian) + np.stack(hessian).T) / 2.0
    inverse = np.linalg.pinv(hessian)
    events = scores.shape[0]
    covariance = inverse @ (scores.T @ scores) @ inverse * events / (events - len(free))
    errors = np.full(len(values), np.nan)
    errors[free] = np.sqrt(np.clip(np.diag(covariance), 0, None))
    return errors
