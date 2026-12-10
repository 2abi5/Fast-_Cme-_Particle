"""Model C25T (rules: C25T_RULES.md, hashed): model C25 with the far component of TAIL model T.

    ln I = SLOPE V + a_p(z) + level[craft] - alpha ln r + tau_event u
           + ln( exp(-d^2 / 2 w^2) + exp(t0 + t1 z - d^2 / 2 W^2) ),   w = WIDTH exp(s_p(z) + width effect)

p = early / late period (strength and core width lines), t0, t1, W shared by both periods.  Censoring at each row's
limit; the selection correction divides by P(at least one detection among PRIMARY rows); Parker spiral footpoints.
The locked C25 code (../c25) is imported and never modified.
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
import c25_model as c25  # noqa: E402  (locked)

gate, v2 = c25.gate, c25.v2
build, on_device, subset_added, drop_eruptions = c25.build, c25.on_device, c25.subset_added, c25.drop_eruptions
NAMES = c25.NAMES + ("t0", "t1", "log_W")
BOUNDS = list(c25.BOUNDS) + [(-12.0, 0.0), (-3.0, 3.0), (math.log(90.0), math.log(600.0))]
HARMLESS = set(c25.HARMLESS) | {("t0", "low"), ("log_W", "low"), ("log_W", "high"), ("t1", "low"), ("t1", "high"),
                                ("alpha", "low"), ("alpha", "high")}
FAR_STARTS = ((-6.0, math.log(100.0)), (-3.0, math.log(200.0)), (-10.0, math.log(590.0)))  # (t0, ln W), t1 = 0
I = {n: k for k, n in enumerate(NAMES)}
Z_GAP = c25.Z_GAP
KEY = ("s1l", "t1", "t0", "log_W", "a0l", "a1l")  # core width slope, far slope and amplitude, intensity (late)
REAL_KEY = KEY + ("alpha", "sc_solo", "sc_psp")


def log_terms(theta, data, grid):
    """As c25_model.log_terms, with the far component added to the profile."""
    t = theta
    u, c, w, log_w = grid
    event, z, late = data["event"], data["z"], data["late"]
    a = torch.where(late, t[I["a0l"]] + t[I["a1l"]] * z, t[I["a0e"]] + t[I["a1e"]] * z)
    s = torch.where(late, t[I["s0l"]] + t[I["s1l"]] * z, t[I["s0e"]] + t[I["s1e"]] * z)
    width = (v2.WIDTH * torch.exp(s))[event].unsqueeze(1) * torch.exp(torch.exp(t[I["log_width_sd"]]) * w).unsqueeze(0)
    raw = data["shift"] - data["L"] - v2.OFFSET - 20.0 * t[I["offset20"]]
    distance = torch.remainder(raw.unsqueeze(1) - torch.exp(t[I["log_centre_sd"]]) * c.unsqueeze(0) + 180.0, 360.0) - 180.0
    level_of = torch.stack([t[I["sc1"]] * 0.0, t[I["sc1"]], t[I["sc2"]], t[I["sc_solo"]], t[I["sc_psp"]]])
    level = v2.SLOPE * data["speed"] + a[event] + level_of[data["craft"]] - t[I["alpha"]] * torch.log(data["r"])
    profile = -distance ** 2 / (2.0 * width ** 2)
    far = (t[I["t0"]] + t[I["t1"]] * z)[event].unsqueeze(1) - distance ** 2 / (2.0 * torch.exp(t[I["log_W"]]) ** 2)
    profile = torch.logaddexp(profile, far)
    mean = level.unsqueeze(1) + torch.exp(t[I["log_tau_event"]]) * u.unsqueeze(0) + profile
    seen, censored = v2.noise_terms(data["y"].unsqueeze(1) - mean, data["limit"].unsqueeze(1) - mean,
                                    torch.exp(t[I["log_tau_within"]]), t[I["outlier_share"]])
    per_obs = torch.where(data["detected"].unsqueeze(1), seen, censored)
    events, nodes = int(data["n_events"]), u.numel()
    idx = event.unsqueeze(1).expand(-1, nodes)
    joint = torch.zeros(events, nodes, dtype=torch.float64, device=u.device).scatter_add(0, idx, per_obs)
    primary_censored = torch.where(data["primary"].unsqueeze(1), censored, torch.zeros_like(censored))
    none = torch.zeros(events, nodes, dtype=torch.float64, device=u.device).scatter_add(0, idx, primary_censored)
    log_like = torch.logsumexp(joint + log_w, dim=1)
    log_none = torch.logsumexp(none + log_w, dim=1).clamp(max=-1e-12)
    return log_like - torch.log(-torch.expm1(log_none)), censored, none


def event_log_likelihood(theta, data, grid):
    return log_terms(theta, data, grid)[0]


def detection_shares(theta, data, grid):
    """P(row detected | the eruption is in the sample) for every row (as c25_model.detection_shares)."""
    with torch.no_grad():
        th = torch.as_tensor(theta, dtype=torch.float64, device=grid[0].device)
        _, below, none = log_terms(th, data, grid)
        weights = grid[3].exp()
        selected = -torch.expm1(none)
        p_sel = (selected * weights).sum(1)
        det = -torch.expm1(below)
        both = torch.where(data["primary"].unsqueeze(1), det, det * selected[data["event"]])
        return ((both * weights).sum(1) / p_sel[data["event"]]).cpu().numpy()


def _minimize(loglik, theta, bounds, data, grid):
    def value(v):
        t = torch.tensor(v, dtype=torch.float64, device=grid[0].device, requires_grad=True)
        out = -loglik(t, data, grid).sum()
        out.backward()
        return float(out), t.grad.cpu().numpy()
    theta = np.clip(np.asarray(theta, float), [b[0] for b in bounds], [b[1] for b in bounds])
    result = minimize(value, theta, jac=True, method="L-BFGS-B", bounds=bounds,
                      options={"maxiter": 600, "ftol": 1e-11, "gtol": 1e-6})
    return result.x, float(result.fun), bool(result.success)


def _fixed_bounds(fixed):
    bnd = list(BOUNDS)
    for name, value in (fixed or {}).items():
        bnd[I[name]] = (value, value)
    return bnd


def fit(rough, fine, fixed=None):
    """The rules' estimator: C25 on the rough grid from C25's START; C25T on the rough grid from that fit with each
    FAR_STARTS (t1 = 0); the lowest rough loss finished on the fine grid."""
    base, _, _ = _minimize(c25.event_log_likelihood, c25.START, list(c25.BOUNDS), *rough)
    bnd = _fixed_bounds(fixed)
    tries = []
    for t0, log_w in FAR_STARTS:
        start = np.concatenate([base, [t0, 0.0, log_w]])
        for name, value in (fixed or {}).items():
            start[I[name]] = value
        tries.append(_minimize(event_log_likelihood, start, bnd, *rough))
    best = min(tries, key=lambda t: t[1] if math.isfinite(t[1]) else math.inf)
    theta, loss, ok = _minimize(event_log_likelihood, best[0], bnd, *fine)
    return theta, loss, ok, [t[1] for t in tries]


def _t0_low(theta):
    return theta[I["t0"]] <= BOUNDS[I["t0"]][0] + 1e-6


def sandwich(theta, data, grid, fixed=(), step=1e-4):
    """Eruption-clustered covariance; bound or fixed parameters held fixed; t1 and W also when t0 is on its lower bound."""
    free = [i for i, (v, (lo, hi)) in enumerate(zip(theta, BOUNDS)) if lo + 1e-6 < v < hi - 1e-6 and NAMES[i] not in fixed]
    if _t0_low(theta):
        free = [i for i in free if NAMES[i] not in ("t1", "log_W")]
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


def at_bounds(theta, fixed=()):
    problem, harmless = [], []
    t0_low = _t0_low(theta)
    for name, value, (lo, hi) in zip(NAMES, theta, BOUNDS):
        if name in fixed or (t0_low and name in ("t1", "log_W")):
            continue
        side = "low" if value <= lo + 1e-6 else "high" if value >= hi - 1e-6 else None
        if side:
            (harmless if (name, side) in HARMLESS else problem).append(f"{name} ({side})")
    return problem, harmless


def correlations(cov, names):
    idx = [I[n] for n in names]
    sub = cov[np.ix_(idx, idx)]
    d = np.sqrt(np.clip(np.diag(sub), 0, None))
    with np.errstate(invalid="ignore", divide="ignore"):
        r = sub / np.outer(d, d)
    return [[(float(x) if np.isfinite(x) else None) for x in row] for row in r]


def summarize(theta, loss, ok, cov, fixed=(), rough_losses=None):
    se = np.sqrt(np.clip(np.diag(cov), 0, None))
    problem, harmless = at_bounds(theta, fixed)
    valid = bool(ok and not problem)
    s1, se_s = float(theta[I["s1l"]]), float(se[I["s1l"]])
    t1, se_t = float(theta[I["t1"]]), float(se[I["t1"]])
    t1_free = (not _t0_low(theta)) and BOUNDS[I["t1"]][0] + 1e-6 < t1 < BOUNDS[I["t1"]][1] - 1e-6 and "t1" not in fixed
    z_s = s1 / se_s if np.isfinite(se_s) and se_s > 0 and "s1l" not in fixed else None
    z_t = t1 / se_t if t1_free and np.isfinite(se_t) and se_t > 0 else None
    return {"theta": [float(x) for x in theta], "se": [float(x) for x in se], "loss": loss, "converged": ok,
            "rough_losses": rough_losses, "problem_bounds": problem, "harmless_bounds": harmless, "valid": valid,
            "s1_late": s1, "se_s1_late": se_s, "z_s": z_s, "s1_early": float(theta[I["s1e"]]), "se_s1_early": float(se[I["s1e"]]),
            "t0": float(theta[I["t0"]]), "t0_low": bool(_t0_low(theta)), "t1": t1, "se_t1": se_t, "z_t": z_t,
            "W_deg": float(math.exp(theta[I["log_W"]])), "a0_late": float(theta[I["a0l"]]), "a1_late": float(theta[I["a1l"]]),
            "alpha": float(theta[I["alpha"]]), "sc_solo": float(theta[I["sc_solo"]]), "sc_psp": float(theta[I["sc_psp"]]),
            "corr_key": correlations(cov, KEY), "corr_real_key": correlations(cov, REAL_KEY)}


def estimate(data, rough_grid, fine_grid, device, fixed=None):
    rough = on_device(data, rough_grid, device)
    fine = on_device(data, fine_grid, device)
    theta, loss, ok, rough_losses = fit(rough, fine, fixed)
    names = tuple(fixed or ())
    cov = sandwich(theta, *fine, fixed=names)
    return summarize(theta, loss, ok, cov, names, rough_losses)


def simulate(geo, primary_limit, added, added_limit, theta, rng, redraws=5000):
    """One data set from the generative form of log_terms (as c25_model.simulate, plus the far component).
    Returns y, detected (primary), added y, added detected, added keep mask, kept eruptions mask."""
    t = np.asarray(theta, float)
    n_ev, z, late = geo["n_events"], geo["z"], np.asarray(geo["late"], bool)
    a = np.where(late, t[I["a0l"]] + t[I["a1l"]] * z, t[I["a0e"]] + t[I["a1e"]] * z)
    s = np.where(late, t[I["s0l"]] + t[I["s1l"]] * z, t[I["s0e"]] + t[I["s1e"]] * z)
    level_of = np.array([0.0, t[I["sc1"]], t[I["sc2"]], t[I["sc_solo"]], t[I["sc_psp"]]])
    ev = np.concatenate([geo["event"], added["event"]])
    craft = np.concatenate([geo["craft"], added["craft"]])
    speed = np.concatenate([geo["speed"], added["speed"]])
    raw = np.concatenate([geo["shift"] - geo["L"], added["shift"] - added["L"]]) - v2.OFFSET - 20.0 * t[I["offset20"]]
    r = np.concatenate([geo["r"], added["r"]])
    limit = np.concatenate([primary_limit, added_limit])
    prim = np.concatenate([np.ones(geo["event"].size, bool), np.zeros(added["event"].size, bool)])
    base = v2.SLOPE * speed + a[ev] + level_of[craft] - t[I["alpha"]] * np.log(r)
    far_level = t[I["t0"]] + t[I["t1"]] * z
    two_w2 = 2.0 * math.exp(t[I["log_W"]]) ** 2
    tau_e, tau_w = math.exp(t[I["log_tau_event"]]), math.exp(t[I["log_tau_within"]])
    centre_sd, width_sd, share = math.exp(t[I["log_centre_sd"]]), math.exp(t[I["log_width_sd"]]), t[I["outlier_share"]]
    typical = v2.WIDTH * np.exp(s)
    Y, D = np.zeros(ev.size), np.zeros(ev.size, bool)
    pending = np.ones(n_ev, bool)
    for _ in range(redraws):
        if not pending.any():
            break
        rows = np.flatnonzero(pending[ev])
        e = ev[rows]
        u, c, w = rng.standard_normal((3, n_ev))
        width = (typical * np.exp(width_sd * w))[e]
        distance = (raw[rows] - centre_sd * c[e] + 180.0) % 360.0 - 180.0
        profile = np.logaddexp(-distance ** 2 / (2.0 * width ** 2), far_level[e] - distance ** 2 / two_w2)
        mean = base[rows] + tau_e * u[e] + profile
        spread = np.where(rng.random(rows.size) < share, v2.OUTLIER_WIDTH * tau_w, tau_w)
        draw = mean + spread * rng.standard_normal(rows.size)
        detected = draw > limit[rows]
        hit = np.zeros(n_ev, bool)
        np.logical_or.at(hit, e, detected & prim[rows])
        take = hit[e]
        Y[rows[take]], D[rows[take]] = draw[take], detected[take]
        pending &= ~hit
    kept = ~pending
    n = geo["event"].size
    keep_added = kept[added["event"]]
    return Y[:n], D[:n], np.where(D[n:], Y[n:], 0.0), D[n:], keep_added, kept
