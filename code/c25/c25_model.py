"""Model C25 (rules: C25_RULES.md): the period joint model of PERIOD_RULES.md plus SolO/PSP rows.

    ln I = SLOPE V + a_p(z) + level[craft] - alpha ln r + tau_event u - d^2 / 2 w^2,  w = WIDTH exp(s_p(z) + width effect)

a_p = a0_p + a1_p z and s_p = s0_p + s1_p z with p = early (year <= 2017) or late; level = 0, sc1, sc2, sc_solo,
sc_psp for L1, STA, STB, SolO, PSP.  Censoring at each row's limit; the selection correction divides by
P(at least one detection among the PRIMARY rows).  Nothing in ../v2 is modified.
"""
from __future__ import annotations

import math
import sys
from pathlib import Path

import numpy as np
import torch
from scipy.optimize import minimize

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE.parent / "v2"))
import gate  # noqa: E402  (frozen)
import model as v2  # noqa: E402  (frozen)

SHARED = ("offset20", "log_tau_event", "log_tau_within", "log_centre_sd", "sc1", "sc2", "log_width_sd", "outlier_share")
LINES = ("a0e", "a1e", "s0e", "s1e", "a0l", "a1l", "s0l", "s1l")
NEW = ("sc_solo", "sc_psp", "alpha")
NAMES = LINES + SHARED + NEW
_B, _S = dict(zip(v2.NAMES, v2.BOUNDS)), dict(zip(v2.NAMES, v2.START))
BOUNDS = [_B[k] for k in ("a0", "a1", "s0", "s1")] * 2 + [_B[k] for k in SHARED] + [(-3.0, 3.0), (-3.0, 3.0), (0.0, 6.0)]  # rules rev. 1: alpha <= 6 (was 4)
START = np.array([_S[k] for k in ("a0", "a1", "s0", "s1")] * 2 + [_S[k] for k in SHARED] + [0.0, 0.0, 2.0])
HARMLESS = {("log_centre_sd", "low"), ("log_width_sd", "low"), ("outlier_share", "low"), ("outlier_share", "high")}
Z_GAP = 2.192  # full-sample z gap between the fastest and slowest thirds (as TAIL_RULES.md)
I = {n: k for k, n in enumerate(NAMES)}


def build(geo, y, detected, added=None, added_y=None, added_detected=None, added_limit=None, shift=0.0):
    """Estimator inputs (CPU tensors).  Primary rows as gate.tensors (limits from the primary detections only);
    added rows appended with their own limits (used only where not detected).  `shift` = equivalent unit."""
    base = gate.tensors(geo, y + shift, detected)
    n = geo["event"].size
    rows = {k: base[k] for k in ("speed", "L", "shift", "event", "craft", "y", "detected", "limit")}
    rows["r"] = torch.tensor(geo["r"], dtype=torch.float64)
    rows["primary"] = torch.ones(n, dtype=torch.bool)
    if added is not None and added["event"].size:
        m = added["event"].size
        extra = {"speed": torch.tensor(added["speed"], dtype=torch.float64), "L": torch.tensor(added["L"], dtype=torch.float64),
                 "shift": torch.tensor(added["shift"], dtype=torch.float64), "event": torch.tensor(added["event"], dtype=torch.long),
                 "craft": torch.tensor(added["craft"], dtype=torch.long),
                 "y": torch.tensor(np.where(added_detected, added_y + shift, 0.0), dtype=torch.float64),
                 "detected": torch.tensor(np.asarray(added_detected, bool)),
                 "limit": torch.tensor(np.where(added_detected, -50.0, np.nan_to_num(added_limit, nan=-50.0) + shift), dtype=torch.float64),
                 "r": torch.tensor(added["r"], dtype=torch.float64), "primary": torch.zeros(m, dtype=torch.bool)}
        rows = {k: torch.cat([rows[k], extra[k]]) for k in rows}
    rows["z"] = base["z"]
    rows["n_events"] = base["n_events"]
    rows["late"] = torch.tensor(np.asarray(geo["late"], bool))
    return rows


def on_device(data, grid, device):
    return v2.on_device(data, grid, device)


def log_terms(theta, data, grid):
    """Per-eruption selection-corrected log likelihood; also every row's log P(below its limit) per node."""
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
    mean = level.unsqueeze(1) + torch.exp(t[I["log_tau_event"]]) * u.unsqueeze(0) - distance ** 2 / (2.0 * width ** 2)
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
    """P(row detected | the eruption is in the sample) for every row (primary and added)."""
    with torch.no_grad():
        th = torch.as_tensor(theta, dtype=torch.float64, device=grid[0].device)
        _, below, none = log_terms(th, data, grid)
        log_w = grid[3]
        selected = -torch.expm1(none)  # per eruption and node: P(at least one primary detection)
        p_sel = (selected * log_w.exp()).sum(1)
        det = -torch.expm1(below)
        prim = data["primary"]
        both = torch.where(prim.unsqueeze(1), det, det * selected[data["event"]])
        return ((both * log_w.exp()).sum(1) / p_sel[data["event"]]).cpu().numpy()


def fit(rough, fine, start=None, fixed=None):
    """L-BFGS-B on the rough grid, then on the fine grid (as period.fit).  `fixed` = {name: value} held fixed."""
    bnd = list(BOUNDS)
    theta = START.copy() if start is None else np.asarray(start, float).copy()
    for name, value in (fixed or {}).items():
        theta[I[name]] = value
        bnd[I[name]] = (value, value)
    theta = np.clip(theta, [b[0] for b in bnd], [b[1] for b in bnd])
    loss, ok = math.inf, False
    for data, grid in (rough, fine):
        def value(v, data=data, grid=grid):
            t = torch.tensor(v, dtype=torch.float64, device=grid[0].device, requires_grad=True)
            out = -event_log_likelihood(t, data, grid).sum()
            out.backward()
            return float(out), t.grad.cpu().numpy()
        result = minimize(value, theta, jac=True, method="L-BFGS-B", bounds=bnd,
                          options={"maxiter": 600, "ftol": 1e-11, "gtol": 1e-6})
        theta, loss, ok = result.x, float(result.fun), bool(result.success)
    return theta, loss, ok


def sandwich(theta, data, grid, fixed=(), step=1e-4):
    """Eruption-clustered covariance; parameters on a bound (or fixed) held fixed (as period.sandwich)."""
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


def at_bounds(theta, fixed=()):
    problem, harmless = [], []
    for name, value, (lo, hi) in zip(NAMES, theta, BOUNDS):
        if name in fixed:
            continue
        side = "low" if value <= lo + 1e-6 else "high" if value >= hi - 1e-6 else None
        if side:
            (harmless if (name, side) in HARMLESS else problem).append(f"{name} ({side})")
    return problem, harmless


def summarize(theta, loss, ok, cov, fixed=()):
    se = np.sqrt(np.clip(np.diag(cov), 0, None))
    i, j = I["s1l"], I["s1e"]
    d = theta[i] - theta[j]
    var_d = cov[i, i] + cov[j, j] - 2 * cov[i, j]
    problem, harmless = at_bounds(theta, fixed)
    return {"theta": [float(x) for x in theta], "se": [float(x) for x in se], "loss": loss, "converged": ok,
            "problem_bounds": problem, "harmless_bounds": harmless, "valid": bool(ok and not problem),
            "s1_late": float(theta[i]), "se_s1_late": float(se[i]), "s1_early": float(theta[j]), "se_s1_early": float(se[j]),
            "D": float(d), "se_D": float(math.sqrt(var_d)) if np.isfinite(var_d) and var_d > 0 else float("nan"),
            "alpha": float(theta[I["alpha"]]), "sc_solo": float(theta[I["sc_solo"]]), "sc_psp": float(theta[I["sc_psp"]])}


def estimate(data, rough_grid, fine_grid, device, start=None, fixed=None):
    rough = on_device(data, rough_grid, device)
    fine = on_device(data, fine_grid, device)
    theta, loss, ok = fit(rough, fine, start, fixed)
    names = tuple(fixed or ())
    cov = sandwich(theta, *fine, fixed=names)
    return summarize(theta, loss, ok, cov, names)


def simulate(geo, primary_limit, added, added_limit, theta, rng, keep_top=None, redraws=5000, return_latent=False):
    """One data set from the generative form of log_terms.  Each eruption is redrawn until a PRIMARY spacecraft
    detects it; added rows are drawn with it but do not decide acceptance.  added_limit: per added row (true
    background).  keep_top: (eruption indices, k) for scenario M: added rows are kept only for the k of those
    eruptions with the highest latent added maximum.  Returns y, detected (primary), added y, added detected,
    added keep mask, kept eruptions mask."""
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
    tau_e, tau_w = math.exp(t[I["log_tau_event"]]), math.exp(t[I["log_tau_within"]])
    centre_sd, width_sd, share = math.exp(t[I["log_centre_sd"]]), math.exp(t[I["log_width_sd"]]), t[I["outlier_share"]]
    typical = v2.WIDTH * np.exp(s)
    Y, D, latent = np.zeros(ev.size), np.zeros(ev.size, bool), np.zeros(ev.size)
    pending = np.ones(n_ev, bool)
    for _ in range(redraws):
        if not pending.any():
            break
        rows = np.flatnonzero(pending[ev])
        e = ev[rows]
        u, c, w = rng.standard_normal((3, n_ev))
        width = (typical * np.exp(width_sd * w))[e]
        distance = (raw[rows] - centre_sd * c[e] + 180.0) % 360.0 - 180.0
        mean = base[rows] + tau_e * u[e] - distance ** 2 / (2.0 * width ** 2)
        spread = np.where(rng.random(rows.size) < share, v2.OUTLIER_WIDTH * tau_w, tau_w)
        draw = mean + spread * rng.standard_normal(rows.size)
        detected = draw > limit[rows]
        hit = np.zeros(n_ev, bool)
        np.logical_or.at(hit, e, detected & prim[rows])
        take = hit[e]
        Y[rows[take]], D[rows[take]], latent[rows[take]] = draw[take], detected[take], draw[take]
        pending &= ~hit
    kept = ~pending
    n = geo["event"].size
    keep_added = np.ones(added["event"].size, bool) & kept[added["event"]]
    if keep_top is not None:
        among, k = keep_top
        best = np.full(n_ev, -np.inf)
        np.maximum.at(best, added["event"], latent[n:])
        chosen = np.asarray(among)[np.argsort(-best[np.asarray(among)], kind="stable")[:k]]
        keep_added &= np.isin(added["event"], chosen)
    if return_latent:  # the added rows' drawn values whatever their limit (for calibrating limits on kept rows)
        return Y[:n], D[:n], np.where(D[n:], Y[n:], 0.0), D[n:], keep_added, kept, latent[n:]
    return Y[:n], D[:n], np.where(D[n:], Y[n:], 0.0), D[n:], keep_added, kept


def subset_added(added, mask):
    return {k: (v[mask] if isinstance(v, np.ndarray) and v.shape[:1] == mask.shape else v) for k, v in added.items()}


def drop_eruptions(geo, y, det, added, add_y, add_det, add_lim, kept):
    """Remove eruptions the catalog would never contain (as gate.simulate), renumbering both row sets."""
    if kept.all():
        return geo, y, det, added, add_y, add_det, add_lim
    new = -np.ones(kept.size, int)
    new[kept] = np.arange(kept.sum())
    rows = kept[geo["event"]]
    g = {k: (v[rows] if isinstance(v, np.ndarray) and v.shape[:1] == rows.shape else v) for k, v in geo.items()}
    g["event"] = new[geo["event"][rows]]
    g["n_events"] = int(kept.sum())
    for k in ("z", "late", "name", "year"):
        if k in geo:
            g[k] = np.asarray(geo[k])[kept]
    arow = kept[added["event"]]
    a = subset_added(added, arow)
    a["event"] = new[added["event"][arow]]
    return g, y[rows], det[rows], a, add_y[arow], add_det[arow], add_lim[arow]
