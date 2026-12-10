#!/usr/bin/env python
"""C25X_RULES.md (amendment 1: Solar Orbiter rows only).
    python -I c25x_test.py fitB      model B: C25 refitted with s1_late = 0 (five units; GPUs 0-3) -> model_B.json
    python -I c25x_test.py power     power check (400 + 400 simulated data sets) -> power.json
    python -I c25x_test.py real      stage 2, once, only if power.json says worth reading -> c25x_result.json
"""
from __future__ import annotations

import json
import math
import os
import sys
import time
from multiprocessing import get_context
from pathlib import Path

import numpy as np
import torch

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE))
sys.path.insert(0, str(HERE.parent / "c25"))
import c25_inputs as ci  # noqa: E402
import c25_model as cm  # noqa: E402

UNIT = ci.UNIT
SEEDS = {"B": 26001, "A": 26000}
N_SETS = 400


def _dev():
    return torch.device(os.environ.get("C25X_DEVICE", "cuda:0" if torch.cuda.is_available() else "cpu"))


# ---------------------------------------------------------------- model B

def _fit_job(job):
    shift, gpu = job
    import c25_inputs as ci2
    import c25_model as cm2
    geo, y, det = ci2.primary()
    added = ci2.added_geometry(geo)
    vals = ci2.added_values(added, True)  # read in C25 stage 2; model B is fitted on the same C25 data
    data = cm2.build(geo, y, det, added, vals["y"], vals["detected"], vals["limit"], shift)
    r = cm2.estimate(data, cm2.gate.start_grid(), cm2.gate.integration_grid(), torch.device(f"cuda:{gpu}"), fixed={"s1l": 0.0})
    for k in ("a0e", "a0l"):
        r["theta"][cm2.I[k]] -= shift
    r["shift"] = shift
    return r


def fit_b():
    starts = ci.real_data.STARTS
    gpus = [0, 1, 2, 3, 0]
    with get_context("spawn").Pool(len(starts)) as pool:
        tries = pool.map(_fit_job, list(zip(starts, gpus)))
    best = min(tries, key=lambda r: r["loss"] if math.isfinite(r["loss"]) else math.inf)
    out = {"theta": best["theta"], "loss": best["loss"], "valid": best["valid"], "problem_bounds": best["problem_bounds"],
           "starts": [(r["shift"], r["loss"], r["valid"]) for r in tries]}
    (HERE / "model_B.json").write_text(json.dumps(out, indent=2))
    print(json.dumps({k: v for k, v in out.items() if k != "theta"}, indent=1))


def thetas():
    a = np.array(json.loads((HERE.parent / "c25" / "c25_real_result.json").read_text())["primary"]["theta"])
    b = np.array(json.loads((HERE / "model_B.json").read_text())["theta"])
    return a, b


# ---------------------------------------------------------------- the eligible eruptions

def design():
    geo, y, det = ci.primary()
    limits = cm.build(geo, y, det)["limit"].numpy()
    rows = json.loads((HERE / "eligible_solo_rows.json").read_text())["rows"]
    index = {n: i for i, n in enumerate(geo["name"])}
    ev = np.array([index[r["name"]] for r in rows])
    # sub-geometry: the eligible eruptions' primary rows, renumbered 0..n-1
    keep = np.isin(geo["event"], ev)
    order = {e: k for k, e in enumerate(ev)}
    sub = {k: (v[keep] if isinstance(v, np.ndarray) and v.shape[:1] == keep.shape else v) for k, v in geo.items()}
    sub["event"] = np.array([order[e] for e in geo["event"][keep]])
    sub["n_events"] = len(ev)
    for k in ("z", "late", "name", "year"):
        sub[k] = np.asarray(geo[k])[ev]
    new = {"event": np.arange(len(ev)), "craft": np.full(len(ev), 3), "L": np.array([r["L"] for r in rows]),
           "r": np.array([r["r"] for r in rows]), "shift": np.array([r["shift"] for r in rows]),
           "speed": np.array([geo["speed"][np.flatnonzero(geo["event"] == e)[0]] for e in ev]),
           "name": np.array([r["name"] for r in rows]), "wind": np.array([r["wind"] for r in rows]),
           "measured_wind": np.array([r["measured_wind"] for r in rows])}
    bg = np.log(np.array([r["background"] for r in rows]) / UNIT)
    return sub, y[keep], det[keep], limits[keep], new, bg, rows


def deltas(sub, y, det, plim, new, ny, ndet, nlim, ta, tb, device):
    """Per-eruption conditional log predictive density of the SolO rows given the primary rows, A minus B."""
    fine = cm.gate.integration_grid()
    with_new = cm.build(sub, y, det, new, ny, ndet, np.where(ndet, np.nan, nlim))
    plain = cm.build(sub, y, det)
    for d in (with_new, plain):  # the primary rows keep the frozen real limits (not re-estimated on 14 eruptions)
        d["limit"][: len(plim)] = torch.tensor(plim)
    a = with_new, plain
    out = []
    for th in (ta, tb):
        t = torch.tensor(th, dtype=torch.float64, device=device)
        dn, g = cm.on_device(with_new, fine, device)
        dp, _ = cm.on_device(plain, fine, device)
        with torch.no_grad():
            out.append((cm.event_log_likelihood(t, dn, g) - cm.event_log_likelihood(t, dp, g)).cpu().numpy())
    return out[0] - out[1]


def zstat(d):
    sd = d.std(ddof=1)
    return float(d.sum() / (sd * math.sqrt(d.size))) if sd > 0 else float("nan")


BATCHES = (20000, 200000, 2000000)  # escalated for eruptions whose eligibility (L1 and STA both detected) is rare


def simulate_set(sub, plim, new, nlim, theta, rng, batches=BATCHES):
    """All eligible eruptions, each drawn until both L1 (craft 0) and STA (craft 1) detect (eligibility).
    Same generative form as c25_model.simulate (model C25), vectorized per eruption: `batch` candidate draws, the first
    accepted one is kept; an eruption with no accepted draw is counted as undrawn."""
    t = np.asarray(theta, float)
    I = cm.I
    n = sub["n_events"]
    late = np.asarray(sub["late"], bool)
    z = sub["z"]
    a = np.where(late, t[I["a0l"]] + t[I["a1l"]] * z, t[I["a0e"]] + t[I["a1e"]] * z)
    s = np.where(late, t[I["s0l"]] + t[I["s1l"]] * z, t[I["s0e"]] + t[I["s1e"]] * z)
    level_of = np.array([0.0, t[I["sc1"]], t[I["sc2"]], t[I["sc_solo"]], t[I["sc_psp"]]])
    tau_e, tau_w = math.exp(t[I["log_tau_event"]]), math.exp(t[I["log_tau_within"]])
    c_sd, w_sd, share = math.exp(t[I["log_centre_sd"]]), math.exp(t[I["log_width_sd"]]), t[I["outlier_share"]]
    y = np.zeros(sub["event"].size)
    det = np.zeros(sub["event"].size, bool)
    ny, nd = np.zeros(n), np.zeros(n, bool)
    pending = np.ones(n, bool)
    for e in range(n):
        rows = np.flatnonzero(sub["event"] == e)
        craft = np.concatenate([sub["craft"][rows], [3]])
        speed = np.concatenate([sub["speed"][rows], [new["speed"][e]]])
        raw = np.concatenate([sub["shift"][rows] - sub["L"][rows], [new["shift"][e] - new["L"][e]]]) - cm.v2.OFFSET - 20.0 * t[I["offset20"]]
        r = np.concatenate([sub["r"][rows], [new["r"][e]]])
        lim = np.concatenate([plim[rows], [nlim[e]]])
        base = cm.v2.SLOPE * speed + a[e] + level_of[craft] - t[I["alpha"]] * np.log(r)
        prim = craft[:-1]
        for batch in batches:
            u, c, w = rng.standard_normal((3, batch))
            width = cm.v2.WIDTH * math.exp(s[e]) * np.exp(w_sd * w)
            d = (raw[None, :] - c_sd * c[:, None] + 180.0) % 360.0 - 180.0
            mean = base[None, :] + tau_e * u[:, None] - d ** 2 / (2.0 * width[:, None] ** 2)
            spread = np.where(rng.random(mean.shape) < share, cm.v2.OUTLIER_WIDTH * tau_w, tau_w)
            draw = mean + spread * rng.standard_normal(mean.shape)
            hit = draw > lim[None, :]
            # eligibility: every L1 (0) and STA (1) row that is in the analysis data detects; for an eruption whose STA
            # row is not in the v2 data (R0423, R0430) only its L1 row can be conditioned on (DEVELOPMENT.md)
            ok = np.ones(batch, bool)
            for cr in (0, 1):
                if (prim == cr).any():
                    ok &= hit[:, :-1][:, prim == cr].any(1)
            if ok.any():
                k = int(np.argmax(ok))
                y[rows], det[rows] = np.where(hit[k, :-1], draw[k, :-1], 0.0), hit[k, :-1]
                ny[e], nd[e] = (draw[k, -1] if hit[k, -1] else 0.0), hit[k, -1]
                pending[e] = False
                break
    return y, det, ny, nd, pending


def power():
    ta, tb = thetas()
    sub, y_real, det_real, plim, new, bg, rows = design()
    dev = _dev()
    res = {}
    for truth, th in (("B", tb), ("A", ta)):
        rng = np.random.default_rng(SEEDS[truth])
        zs, undrawn = [], 0
        for k in range(N_SETS):
            y, det, ny, nd, pending = simulate_set(sub, plim, new, bg, th, rng)
            undrawn += int(pending.sum())
            d = deltas(sub, y, det, plim, new, ny, nd, bg, ta, tb, dev)
            zs.append(zstat(d[~pending]))  # an eruption never drawn eligible is left out of that data set (counted)
            if (k + 1) % 25 == 0:
                print(truth, k + 1, flush=True)
        zs = np.array(zs)
        res[truth] = {"z_q": [float(x) for x in np.nanquantile(zs, [0.05, 0.5, 0.95])], "share_z_gt_1.96": float(np.nanmean(zs > 1.96)),
                      "undrawn_eruption_draws": undrawn, "z": [float(x) for x in zs]}
    size = res["B"]["share_z_gt_1.96"]
    c = 1.96 if size <= 0.05 else float(np.nanquantile(res["B"]["z"], 0.95))
    pw = float(np.nanmean(np.array(res["A"]["z"]) > c))
    out = {"eruptions": int(sub["n_events"]), "solo_rows": int(new["event"].size), "size_at_1.96": size, "c": c,
           "power_at_c": pw, "worth_reading": bool(pw >= 0.70),
           "B": {k: v for k, v in res["B"].items() if k != "z"}, "A": {k: v for k, v in res["A"].items() if k != "z"}}
    (HERE / "power.json").write_text(json.dumps(out | {"z_B": res["B"]["z"], "z_A": res["A"]["z"]}, indent=2))
    print(json.dumps(out, indent=1))


if __name__ == "__main__":
    mode = sys.argv[1]
    if mode == "fitB":
        fit_b()
    elif mode == "power":
        power()
    elif mode == "real":
        p = json.loads((HERE / "power.json").read_text())
        if not p["worth_reading"]:
            raise SystemExit(f"power {p['power_at_c']:.2f} < 0.70 (rules): the SOLER SolO values are NOT read")
        raise SystemExit("stage 2 not implemented until the power check passes")
