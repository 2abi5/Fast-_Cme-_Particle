"""Model T: the frozen v2 likelihood plus a broad far component whose size changes with CME speed.

    ln I = level + tau_event u + ln( exp(-d^2 / 2w^2) + exp(t0 + t1 z - d^2 / 2W^2) )

t0: ln of the far component's peak relative to the core at mean speed; t1: its change per SD of
ln CME speed; W: its width (deg).  Variant H (report only): v2 with strength scatter
tau_event exp(te1 z).  Variant V2: the frozen v2 model itself (used for the first rough stage).
Nothing in ../v2 is modified; noise_terms, WIDTH, SLOPE, OFFSET and the grids come from there.
"""
from __future__ import annotations

import math
import sys
from pathlib import Path

import numpy as np
import torch
from scipy.optimize import minimize

V2_DIR = Path(__file__).resolve().parents[1] / "v2"
sys.path.insert(0, str(V2_DIR))
import model as v2  # noqa: E402  (frozen)

NAMES = {"V2": tuple(v2.NAMES), "T": tuple(v2.NAMES) + ("t0", "t1", "log_W"), "H": tuple(v2.NAMES) + ("te1",)}
EXTRA_BOUNDS = {"V2": [], "T": [(-12.0, 0.0), (-3.0, 3.0), (math.log(90.0), math.log(600.0))], "H": [(-1.5, 1.5)]}  # rules rev. 1: W >= 90
TAIL_STARTS = ((-6.0, math.log(100.0)), (-3.0, math.log(200.0)))
HARMLESS = {("log_centre_sd", "low"), ("log_width_sd", "low"), ("outlier_share", "low"), ("outlier_share", "high"),
            ("t0", "low"), ("log_W", "low"), ("log_W", "high"), ("t1", "low"), ("t1", "high")}  # rules rev. 1: t1 bounds harmless


def bounds(variant):
    return list(v2.BOUNDS) + EXTRA_BOUNDS[variant]


def index(variant, name):
    return NAMES[variant].index(name)


def log_terms(theta, data, grid, variant):
    """Per-eruption selection-corrected log likelihood, and every row's log P(below limit) at every node."""
    a0, a1, s0, s1, offset20, log_te, log_tw, log_c, sc1, sc2, log_ws, share = theta[:12]
    u, c, w, log_w = grid
    event, z = data["event"], data["z"]
    width = (v2.WIDTH * torch.exp(s0 + s1 * z))[event].unsqueeze(1) * torch.exp(torch.exp(log_ws) * w).unsqueeze(0)
    raw = data["shift"] - data["L"] - v2.OFFSET - 20.0 * offset20
    distance = torch.remainder(raw.unsqueeze(1) - torch.exp(log_c) * c.unsqueeze(0) + 180.0, 360.0) - 180.0
    craft = torch.stack([sc1 * 0.0, sc1, sc2])[data["craft"]]
    level = v2.SLOPE * data["speed"] + (a0 + a1 * z)[event] + craft
    if variant == "H":
        scatter = torch.exp(log_te + theta[12] * z)[event].unsqueeze(1) * u.unsqueeze(0)
    else:
        scatter = torch.exp(log_te) * u.unsqueeze(0)
    profile = -distance ** 2 / (2.0 * width ** 2)
    if variant == "T":
        t0, t1, log_W = theta[12], theta[13], theta[14]
        far = (t0 + t1 * z)[event].unsqueeze(1) - distance ** 2 / (2.0 * torch.exp(log_W) ** 2)
        profile = torch.logaddexp(profile, far)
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
    return log_like - torch.log(-torch.expm1(log_none)), censored, none


def event_log_likelihood(theta, data, grid, variant):
    return log_terms(theta, data, grid, variant)[0]


def detection_shares(theta, data, grid, variant):
    """P(detected | the eruption is in the sample) for every row."""
    with torch.no_grad():
        _, below, none = log_terms(torch.as_tensor(theta, dtype=torch.float64, device=grid[0].device), data, grid, variant)
    log_w = grid[3]
    seen = -torch.expm1(torch.logsumexp(below + log_w, dim=1))
    any_seen = -torch.expm1(torch.logsumexp(none + log_w, dim=1))
    return (seen / any_seen[data["event"]]).cpu().numpy()


def fit(data, grid, variant, start, scale=None, robust=True):
    device = grid[0].device
    origin = np.asarray(start, float).copy()
    scale = np.ones_like(origin) if scale is None else np.asarray(scale, float)
    bnd = bounds(variant)
    origin = np.clip(origin, [b[0] for b in bnd], [b[1] for b in bnd])

    def objective(steps):
        theta = torch.tensor(origin + scale * steps, dtype=torch.float64, device=device, requires_grad=True)
        loss = -event_log_likelihood(theta, data, grid, variant).sum()
        loss.backward()
        return float(loss), theta.grad.cpu().numpy() * scale

    scaled = [((lo - o) / s, (hi - o) / s) for (lo, hi), o, s in zip(bnd, origin, scale)]
    result = minimize(objective, np.zeros_like(origin), jac=True, method="L-BFGS-B", bounds=scaled,
                      options={"maxiter": 800, "ftol": 1e-11, "gtol": 1e-6})
    theta = np.clip(origin + scale * result.x, [b[0] for b in bnd], [b[1] for b in bnd])
    out = {"theta": theta, "loss": float(result.fun), "converged": bool(result.success), "evaluations": int(result.nfev)}
    if robust:
        out["se"] = sandwich_errors(theta, data, grid, variant)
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


def sandwich_errors(values, data, grid, variant, step=1e-4):
    """Cluster-robust errors (eruptions as clusters), as v2.sandwich_errors; parameters on a bound held fixed.
    When t0 is on its lower bound, t1 and log_W have no information and are held fixed too."""
    bnd = bounds(variant)
    free = [i for i, (v, (lo, hi)) in enumerate(zip(values, bnd)) if lo + 1e-6 < v < hi - 1e-6]
    if variant == "T" and not (bnd[12][0] + 1e-6 < values[12]):
        free = [i for i in free if i not in (13, 14)]
    full = torch.tensor(values, dtype=torch.float64, device=grid[0].device)

    def per_event(point):
        with torch.no_grad():
            return event_log_likelihood(point, data, grid, variant).cpu().numpy()

    def gradient(point):
        theta = point.clone().requires_grad_(True)
        event_log_likelihood(theta, data, grid, variant).sum().backward()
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


def at_bounds(theta, variant):
    """(problem, harmless) lists of (name, side) for parameters on a bound."""
    problem, harmless = [], []
    t0_low = variant == "T" and theta[12] <= bounds(variant)[12][0] + 1e-6
    for i, (name, (lo, hi)) in enumerate(zip(NAMES[variant], bounds(variant))):
        if t0_low and name in ("t1", "log_W"):
            continue
        for side, hit in (("low", theta[i] <= lo + 1e-6), ("high", theta[i] >= hi - 1e-6)):
            if hit:
                (harmless if (name, side) in HARMLESS else problem).append((name, side))
    return problem, harmless


def estimate(data, rough, fine, variant="T", with_v2_fine=False):
    """The fixed estimator: v2 on the rough grid; then the variant from each extra start on the rough grid;
    the lowest loss is finished on the fine grid, where estimates and errors are computed."""
    base = fit(data, rough, "V2", v2.START, robust=False)
    if variant == "T":
        starts = [np.concatenate([base["theta"], [t0, 0.0, lw]]) for t0, lw in TAIL_STARTS]
    elif variant == "H":
        starts = [np.concatenate([base["theta"], [0.0]])]
    else:
        starts = [base["theta"]]
    tries = [fit(data, rough, variant, s, robust=False) for s in starts]
    best = min(tries, key=lambda t: t["loss"] if math.isfinite(t["loss"]) else math.inf)
    result = fit(data, fine, variant, best["theta"], scale=curvature_scale(best["theta"], data, rough, variant))
    problem, harmless = at_bounds(result["theta"], variant)
    result.update(problem_bounds=problem, harmless_bounds=harmless, rough_losses=[t["loss"] for t in tries])
    if with_v2_fine:  # the v2 model finished on the fine grid, for the likelihood-ratio statistic
        v2_fine = fit(data, fine, "V2", base["theta"], scale=curvature_scale(base["theta"], data, rough, "V2"), robust=False)
        result.update(v2_fine_loss=v2_fine["loss"], v2_fine_converged=v2_fine["converged"], v2_fine_theta=v2_fine["theta"])
    return result


def simulate(part, limit, theta, rng, reps, variant="T", redraws=5000):
    """reps data sets from the generative form of log_terms (variant T, H or V2), each eruption redrawn until
    at least one spacecraft detects it.  Returns y, detected (reps x rows), kept (reps x events)."""
    a0, a1, s0, s1, offset20, log_te, log_tw, log_c, sc1, sc2, log_ws, share = theta[:12]
    event, n_events, z = part["event"], part["n_events"], part["z"]
    base_level = v2.SLOPE * part["speed"] + (a0 + a1 * z)[event] + np.array([0.0, sc1, sc2])[part["craft"]]
    raw = part["shift"] - part["L"] - v2.OFFSET - 20.0 * offset20
    tau_w, centre_sd, width_sd = math.exp(log_tw), math.exp(log_c), math.exp(log_ws)
    tau_e = np.exp(log_te + (theta[12] * z if variant == "H" else 0.0 * z))
    typical_width = v2.WIDTH * np.exp(s0 + s1 * z)
    Y = np.zeros((reps, event.size))
    D = np.zeros((reps, event.size), bool)
    K = np.zeros((reps, n_events), bool)
    for r in range(reps):
        pending = np.ones(n_events, bool)
        for _ in range(redraws):
            if not pending.any():
                break
            rows = np.flatnonzero(pending[event])
            ev = event[rows]
            u, c, w = rng.standard_normal((3, n_events))
            width = (typical_width * np.exp(width_sd * w))[ev]
            distance = (raw[rows] - centre_sd * c[ev] + 180.0) % 360.0 - 180.0
            profile = -distance ** 2 / (2.0 * width ** 2)
            if variant == "T":
                far = (theta[12] + theta[13] * z)[ev] - distance ** 2 / (2.0 * math.exp(theta[14]) ** 2)
                profile = np.logaddexp(profile, far)
            mean = base_level[rows] + (tau_e * u)[ev] + profile
            spread = np.where(rng.random(rows.size) < share, v2.OUTLIER_WIDTH * tau_w, tau_w)
            draw = mean + spread * rng.standard_normal(rows.size)
            detected = draw > limit[rows]
            hit = np.zeros(n_events, bool)
            np.logical_or.at(hit, ev, detected)
            take = hit[ev]
            Y[r, rows[take]], D[r, rows[take]] = draw[take], detected[take]
            pending &= ~hit
        K[r] = ~pending
    return Y, D, K
