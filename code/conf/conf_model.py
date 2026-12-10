#!/usr/bin/env python
"""Pieces for CONF_RULES.md: the C25 intercalibration variant (part I), the projection correction of the
catalog speeds (part P) and the SIMEX extrapolation with a path variance (part S).

Nothing in ../v2, ../c25, ../tail, ../robust or ../fpe is modified; their code is imported frozen.
"""
from __future__ import annotations

import math
import sys
from pathlib import Path

import numpy as np
import torch

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE.parent / "c25"))
sys.path.insert(0, str(HERE.parent / "robust"))
import c25_model as c25  # noqa: E402  (frozen)
import c25_inputs as ci  # noqa: E402  (frozen; also puts ../v2 on the path)

v2 = c25.v2
ADDED_CRAFT = (ci.CRAFT["SolO"], ci.CRAFT["PSP"])
NAMES_I = tuple(c25.NAMES) + ("beta",)
BETA_BOUND = (-1.5, 1.5)
I_I = {n: k for k, n in enumerate(NAMES_I)}
HARMLESS_I = set(c25.HARMLESS) | {("beta", "low"), ("beta", "high")}


# ------------------------------------------------------------------ part I: speed-dependent intercalibration

def bounds_i():
    return list(c25.BOUNDS) + [BETA_BOUND]


def log_terms_i(theta, data, grid):
    """c25_model.log_terms with the added observers' level given a shared speed term sc_craft + beta z."""
    t = theta
    u, c, w, log_w = grid
    event, z, late = data["event"], data["z"], data["late"]
    a = torch.where(late, t[c25.I["a0l"]] + t[c25.I["a1l"]] * z, t[c25.I["a0e"]] + t[c25.I["a1e"]] * z)
    s = torch.where(late, t[c25.I["s0l"]] + t[c25.I["s1l"]] * z, t[c25.I["s0e"]] + t[c25.I["s1e"]] * z)
    width = (v2.WIDTH * torch.exp(s))[event].unsqueeze(1) * torch.exp(torch.exp(t[c25.I["log_width_sd"]]) * w).unsqueeze(0)
    raw = data["shift"] - data["L"] - v2.OFFSET - 20.0 * t[c25.I["offset20"]]
    distance = torch.remainder(raw.unsqueeze(1) - torch.exp(t[c25.I["log_centre_sd"]]) * c.unsqueeze(0) + 180.0, 360.0) - 180.0
    zero = t[c25.I["sc1"]] * 0.0
    level_of = torch.stack([zero, t[c25.I["sc1"]], t[c25.I["sc2"]], t[c25.I["sc_solo"]], t[c25.I["sc_psp"]]])
    added = (data["craft"] == ADDED_CRAFT[0]) | (data["craft"] == ADDED_CRAFT[1])
    speed_term = torch.where(added, t[I_I["beta"]] * z[event], torch.zeros_like(raw))
    level = (v2.SLOPE * data["speed"] + a[event] + level_of[data["craft"]] + speed_term
             - t[c25.I["alpha"]] * torch.log(data["r"]))
    mean = level.unsqueeze(1) + torch.exp(t[c25.I["log_tau_event"]]) * u.unsqueeze(0) - distance ** 2 / (2.0 * width ** 2)
    seen, censored = v2.noise_terms(data["y"].unsqueeze(1) - mean, data["limit"].unsqueeze(1) - mean,
                                    torch.exp(t[c25.I["log_tau_within"]]), t[c25.I["outlier_share"]])
    per_obs = torch.where(data["detected"].unsqueeze(1), seen, censored)
    events, nodes = int(data["n_events"]), u.numel()
    idx = event.unsqueeze(1).expand(-1, nodes)
    joint = torch.zeros(events, nodes, dtype=torch.float64, device=u.device).scatter_add(0, idx, per_obs)
    primary_censored = torch.where(data["primary"].unsqueeze(1), censored, torch.zeros_like(censored))
    none = torch.zeros(events, nodes, dtype=torch.float64, device=u.device).scatter_add(0, idx, primary_censored)
    log_like = torch.logsumexp(joint + log_w, dim=1)
    log_none = torch.logsumexp(none + log_w, dim=1).clamp(max=-1e-12)
    return log_like - torch.log(-torch.expm1(log_none))


def fit_i(rough, fine, start):
    from scipy.optimize import minimize
    bnd = bounds_i()
    theta = np.clip(np.asarray(start, float).copy(), [b[0] for b in bnd], [b[1] for b in bnd])
    loss, ok = math.inf, False
    for data, grid in (rough, fine):
        def value(v, data=data, grid=grid):
            t = torch.tensor(v, dtype=torch.float64, device=grid[0].device, requires_grad=True)
            out = -log_terms_i(t, data, grid).sum()
            out.backward()
            return float(out), t.grad.cpu().numpy()
        r = minimize(value, theta, jac=True, method="L-BFGS-B", bounds=bnd, options={"maxiter": 600, "ftol": 1e-11, "gtol": 1e-6})
        theta, loss, ok = r.x, float(r.fun), bool(r.success)
    return theta, loss, ok


def sandwich_i(theta, data, grid, step=1e-4):
    bnd = bounds_i()
    free = [i for i, (v, (lo, hi)) in enumerate(zip(theta, bnd)) if lo + 1e-6 < v < hi - 1e-6]
    full = torch.tensor(theta, dtype=torch.float64, device=grid[0].device)

    def per_event(point):
        with torch.no_grad():
            return log_terms_i(point, data, grid).cpu().numpy()

    def gradient(point):
        p = point.clone().requires_grad_(True)
        log_terms_i(p, data, grid).sum().backward()
        return p.grad.cpu().numpy()[free]

    scores, hess = [], []
    for i in free:
        e = torch.zeros_like(full)
        e[i] = step
        scores.append((per_event(full + e) - per_event(full - e)) / (2 * step))
        hess.append((gradient(full + e) - gradient(full - e)) / (2 * step))
    scores = np.stack(scores, axis=1)
    h = -(np.stack(hess) + np.stack(hess).T) / 2.0
    inv = np.linalg.pinv(h)
    n = scores.shape[0]
    cov = np.full((len(theta), len(theta)), np.nan)
    cov[np.ix_(free, free)] = inv @ (scores.T @ scores) @ inv * n / (n - len(free))
    return cov


def estimate_i(data, rough_grid, fine_grid, device, start_c25):
    """Variant I1 from the counted C25 fit with beta = 0."""
    rough = c25.on_device(data, rough_grid, device)
    fine = c25.on_device(data, fine_grid, device)
    theta, loss, ok = fit_i(rough, fine, np.concatenate([np.asarray(start_c25, float), [0.0]]))
    cov = sandwich_i(theta, *fine)
    se = np.sqrt(np.clip(np.diag(cov), 0, None))
    problem, harmless = [], []
    for name, value, (lo, hi) in zip(NAMES_I, theta, bounds_i()):
        side = "low" if value <= lo + 1e-6 else "high" if value >= hi - 1e-6 else None
        if side:
            (harmless if (name, side) in HARMLESS_I else problem).append(f"{name} ({side})")
    i = c25.I["s1l"]
    return {"theta": [float(x) for x in theta], "se": [float(x) for x in se], "loss": loss, "converged": ok,
            "problem_bounds": problem, "harmless_bounds": harmless, "valid": bool(ok and not problem),
            "s1_late": float(theta[i]), "se_s1_late": float(se[i]),
            "s1_early": float(theta[c25.I["s1e"]]), "se_s1_early": float(se[c25.I["s1e"]]),
            "beta": float(theta[I_I["beta"]]), "se_beta": float(se[I_I["beta"]]),
            "sc_solo": float(theta[c25.I["sc_solo"]]), "sc_psp": float(theta[c25.I["sc_psp"]]),
            "alpha": float(theta[c25.I["alpha"]])}


def drop_craft(geo, y, det, added, added_y, added_det, added_limit, craft):
    """Added rows of one observer removed (parts I2 and I3)."""
    keep = added["craft"] != craft
    sub = {k: (v[keep] if isinstance(v, np.ndarray) and v.size == keep.size else v) for k, v in added.items()}
    return sub, added_y[keep], added_det[keep], added_limit[keep]


# ------------------------------------------------------------------ part P: projection correction

def earth_longitude(geo):
    """Source longitude relative to Earth per eruption, from the near-Earth row; NaN where there is none."""
    out = np.full(geo["n_events"], np.nan)
    l1 = geo["craft"] == ci.CRAFT["L1"]
    out[geo["event"][l1]] = geo["L"][l1]
    return out


def deprojected_speed(geo, lambda_min_deg):
    """V_corr = V_cat / sin(max(|lambda_E|, lambda_min)) per ROW; eruptions with no near-Earth row keep V_cat."""
    lam = earth_longitude(geo)
    ang = np.radians(np.clip(np.abs(lam), lambda_min_deg, 180.0 - lambda_min_deg))
    factor = np.where(np.isfinite(lam), 1.0 / np.sin(ang), 1.0)
    return np.asarray(geo["speed"], float) * factor[geo["event"]], int(np.sum(~np.isfinite(lam)))


def projected_geo(geo, lambda_min_deg, both):
    """A copy of geo with corrected speeds: z always recomputed; the base-law speed term only if `both`."""
    import model as frozen_v2  # ../v2/model.py, for WIDTH/SLOPE constants only
    corrected, missing = deprojected_speed(geo, lambda_min_deg)
    first = np.array([np.flatnonzero(geo["event"] == e)[0] for e in range(geo["n_events"])])
    lnv = np.log(corrected[first])
    z = (lnv - lnv.mean()) / lnv.std(ddof=0)
    g = dict(geo)
    g["z"] = z
    g["speed"] = corrected if both else np.asarray(geo["speed"], float)
    gap = float(z[z > np.quantile(z, 2 / 3)].mean() - z[z <= np.quantile(z, 1 / 3)].mean())
    return g, gap, missing


# ------------------------------------------------------------------ part S: SIMEX extrapolation

def extrapolate(lambdas, values, at=-1.0):
    """Quadratic through (lambdas, values), evaluated at `at` (the SIMEX convention of ../robust)."""
    return float(np.polyval(np.polyfit(np.asarray(lambdas, float), np.asarray(values, float), 2), at))


def simex_paths(lam_grid, by_lambda_b, base_value):
    """One extrapolation per refit index b: values are (lambda -> list over b).  Returns the array over b."""
    n = min(len(v) for v in by_lambda_b.values())
    out = []
    for b in range(n):
        vals = [base_value] + [by_lambda_b[L][b] for L in lam_grid]
        out.append(extrapolate([0.0] + list(lam_grid), vals))
    return np.array(out)
