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

NAMES = ("a0", "a1", "s0", "s1", "offset20", "log_tau_event", "log_tau_within", "log_centre_sd", "sc1", "sc2", "log_width_sd",
         "outlier_share")
START = np.array([0.0, 0.0, 0.0, 0.0, 0.0, math.log(1.0), math.log(0.8), math.log(10.0), 0.0, 0.0, math.log(0.15), 0.05])
BOUNDS = [(-6, 6), (-3, 3), (-1.2, 1.2), (-1, 1), (-3, 3), (math.log(0.1), math.log(4)),
          (math.log(0.15), math.log(3)), (math.log(1.0), math.log(60.0)), (-3, 3), (-3, 3),
          (math.log(0.02), math.log(0.8)), (0.001, 0.4)]
OUTLIER_WIDTH = 3.0  # an outlier's spread, as a multiple of the ordinary one


def noise_terms(residual, limit_residual, tau, share):
    """Within-spacecraft noise: share 1 - e is normal(0, tau), share e is normal(0, 3 tau).

    Returns the log density at `residual` and the log probability of falling below `limit_residual`."""
    wide = OUTLIER_WIDTH * tau
    usual, rare = torch.log1p(-share), torch.log(share)
    constant = 0.5 * math.log(2 * math.pi)
    density = torch.logaddexp(usual - 0.5 * (residual / tau) ** 2 - torch.log(tau) - constant,
                              rare - 0.5 * (residual / wide) ** 2 - torch.log(wide) - constant)
    below = torch.logaddexp(usual + torch.special.log_ndtr(limit_residual / tau),
                            rare + torch.special.log_ndtr(limit_residual / wide))
    return density, below


def quadrature(n_event: int, n_centre: int, n_width: int):
    """Tensor-product Gauss-Hermite nodes for three standard normal effects."""
    axes = [np.polynomial.hermite_e.hermegauss(n) for n in (n_event, n_centre, n_width)]
    grids = np.meshgrid(*[a[0] for a in axes], indexing="ij")
    weights = np.meshgrid(*[a[1] / a[1].sum() for a in axes], indexing="ij")
    weight = weights[0] * weights[1] * weights[2]
    return tuple(torch.tensor(g.ravel(), dtype=torch.float64) for g in grids) + (
        torch.tensor(np.log(weight.ravel()), dtype=torch.float64),)


def even_grid(n_event: int, n_centre: int, n_width: int, *, span: float = 4.5, radius: float | None = 4.5):
    """Equally spaced nodes weighted by the normal density; nodes beyond `radius` (where almost no mass lies) are cut."""
    axes = [np.linspace(-span, span, n) for n in (n_event, n_centre, n_width)]
    nodes = np.stack([g.ravel() for g in np.meshgrid(*axes, indexing="ij")])
    square = (nodes ** 2).sum(axis=0)
    if radius is not None:
        nodes, square = nodes[:, square <= radius ** 2 + 1e-9], square[square <= radius ** 2 + 1e-9]
    weight = np.exp(-0.5 * square)
    return tuple(torch.tensor(n, dtype=torch.float64) for n in nodes) + (
        torch.tensor(np.log(weight / weight.sum()), dtype=torch.float64),)


def on_device(data, grid, device):
    """Move one data set and its integration nodes to `device`."""
    return ({k: (v.to(device) if torch.is_tensor(v) else v) for k, v in data.items()},
            tuple(g.to(device) for g in grid))


def event_log_likelihood(theta, data, grid, *, free_width_slope=True):
    """Selection-corrected log likelihood of every eruption (vector)."""
    a0, a1, s0, s1, offset20, log_te, log_tw, log_c, sc1, sc2, log_ws, share = theta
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
    seen, censored = noise_terms(data["y"].unsqueeze(1) - mean, data["limit"].unsqueeze(1) - mean, torch.exp(log_tw), share)
    per_obs = torch.where(data["detected"].unsqueeze(1), seen, censored)
    events, nodes = int(data["n_events"]), u.numel()
    index = event.unsqueeze(1).expand(-1, nodes)
    joint = torch.zeros(events, nodes, dtype=torch.float64, device=u.device).scatter_add(0, index, per_obs)
    none = torch.zeros(events, nodes, dtype=torch.float64, device=u.device).scatter_add(0, index, censored)
    log_like = torch.logsumexp(joint + log_w, dim=1)
    log_none = torch.logsumexp(none + log_w, dim=1).clamp(max=-1e-12)
    return log_like - torch.log(-torch.expm1(log_none))


def fit(data, grid, *, free_width_slope=True, robust=True, start=None, scale=None):
    """Maximum likelihood.  `start` and `scale` (rough standard errors) only affect how fast the optimum is found."""
    device = grid[0].device
    origin = START.copy() if start is None else np.asarray(start, float).copy()
    scale = np.ones_like(origin) if scale is None else np.asarray(scale, float)

    def objective(steps):
        theta = torch.tensor(origin + scale * steps, dtype=torch.float64, device=device, requires_grad=True)
        loss = -event_log_likelihood(theta, data, grid, free_width_slope=free_width_slope).sum()
        loss.backward()
        return float(loss), theta.grad.cpu().numpy() * scale

    bounds = list(BOUNDS)
    if not free_width_slope:
        bounds[3] = (0.0, 0.0)
    scaled = [((lo - o) / s, (hi - o) / s) for (lo, hi), o, s in zip(bounds, origin, scale)]
    result = minimize(objective, np.zeros_like(origin), jac=True, method="L-BFGS-B", bounds=scaled,
                      options={"maxiter": 600, "ftol": 1e-11, "gtol": 1e-6})
    theta = np.clip(origin + scale * result.x, [b[0] for b in bounds], [b[1] for b in bounds])
    out = {"theta": theta, "loss": float(result.fun), "converged": bool(result.success), "evaluations": int(result.nfev)}
    if robust:
        out["se"] = sandwich_errors(theta, data, grid)
    return out


def curvature_scale(values, data, grid, step=1e-4):
    """1 / sqrt(curvature) for each parameter: a cheap guess of its scale near `values`."""
    device = grid[0].device

    def gradient(point):
        theta = torch.tensor(point, dtype=torch.float64, device=device, requires_grad=True)
        (-event_log_likelihood(theta, data, grid).sum()).backward()
        return theta.grad.cpu().numpy()

    curve = np.array([(gradient(values + step * e)[i] - gradient(values - step * e)[i]) / (2 * step)
                      for i, e in enumerate(np.eye(len(values)))])
    return np.clip(1.0 / np.sqrt(np.clip(curve, 1e-2, None)), 1e-3, 1.0)


def fit_two_stage(data, rough_grid, fine_grid):
    """Find the optimum on a cheap grid, then finish on the fine grid.  Estimates and errors come from the fine grid."""
    rough = fit(data, rough_grid, robust=False)
    result = fit(data, fine_grid, start=rough["theta"], scale=curvature_scale(rough["theta"], data, rough_grid))
    result["rough_theta"] = rough["theta"]
    return result


def sandwich_errors(values, data, grid, step=1e-4):
    """Cluster-robust standard errors, eruptions as clusters.  Parameters on a bound are held fixed."""
    free = [i for i, (v, (lo, hi)) in enumerate(zip(values, BOUNDS)) if lo + 1e-6 < v < hi - 1e-6]
    full = torch.tensor(values, dtype=torch.float64, device=grid[0].device)

    def per_event(point):
        with torch.no_grad():
            return event_log_likelihood(point, data, grid).cpu().numpy()

    def gradient(point):
        theta = point.clone().requires_grad_(True)
        event_log_likelihood(theta, data, grid).sum().backward()
        return theta.grad.cpu().numpy()[free]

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
