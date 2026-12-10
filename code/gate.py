#!/usr/bin/env python
"""Synthetic gate: can a width change be told apart from a strength change?"""

from __future__ import annotations

import json
import sys
from multiprocessing import get_context
from pathlib import Path

import numpy as np
import torch
from scipy.optimize import minimize

ROOT = Path(__file__).resolve().parent
sys.path.insert(0, str(ROOT))
from model import SLOPE, WIDTH, connection_distance, footpoint_shift, negative_log_likelihood  # noqa: E402

TAU_EVENT, TAU_WITHIN = 1.15, 0.69
SCENARIOS = {"H0": {}, "H1": {"s1": 0.20}, "H2": {"a1": 0.50}, "H3": {"centre_sd": 20.0}}
REPLICATES = 200
SEED = 20261127


def geometry():
    z = np.load(ROOT.parent / "rows.npz")
    known = z["eruption"][:, 3] == 0
    speed = 600.0 * np.exp(0.5 * z["eruption"][known, 2].astype(float))
    names, event = np.unique(z["event"][known], return_inverse=True)
    per_event = np.zeros(names.size)
    per_event[event] = np.log(speed)
    standard = (per_event - per_event.mean()) / per_event.std()
    return {"event": event, "n_events": names.size, "speed": speed, "z": standard,
            "L": z["lon"][known].astype(float), "shift": footpoint_shift(z["r"][known].astype(float),
                                                                        z["wind"][known].astype(float))}


def tensors(geo, y, detected, limit):
    out = {k: torch.tensor(geo[k], dtype=torch.float64) for k in ("speed", "L", "shift")}
    out["event"] = torch.tensor(geo["event"], dtype=torch.long)
    out["n_events"] = geo["n_events"]
    out["y"] = torch.tensor(np.where(detected, y, 0.0), dtype=torch.float64)
    out["detected"] = torch.tensor(detected)
    out["limit"] = torch.tensor(limit, dtype=torch.float64)
    return out


def simulate(geo, rng, limit, *, a1=0.0, s1=0.0, centre_sd=0.0):
    """Draw each eruption until at least one spacecraft detects it, as the catalog requires."""
    events = geo["n_events"]
    y = np.zeros(geo["event"].size)
    pending = np.ones(events, bool)
    for _ in range(3000):
        if not pending.any():
            break
        shared = rng.normal(0, TAU_EVENT, events)
        centre = rng.normal(0, centre_sd, events) if centre_sd else np.zeros(events)
        width = WIDTH * np.exp(s1 * geo["z"])
        data = {"shift": torch.tensor(geo["shift"]), "L": torch.tensor(geo["L"])}
        distance = connection_distance(data, 0.0).numpy() - centre[geo["event"]]
        distance = (distance + 180) % 360 - 180
        mean = (SLOPE * geo["speed"] + (a1 * geo["z"] + shared)[geo["event"]]
                - distance ** 2 / (2 * width[geo["event"]] ** 2))
        draw = mean + rng.normal(0, TAU_WITHIN, mean.size)
        hit = np.zeros(events, bool)
        np.logical_or.at(hit, geo["event"], draw > limit)
        accept = pending & hit
        y = np.where(accept[geo["event"]], draw, y)
        pending &= ~hit
    # An eruption that essentially cannot be detected would never enter the catalog: drop it.
    keep = ~pending[geo["event"]]
    names, renumbered = np.unique(geo["event"][keep], return_inverse=True)
    kept = {k: geo[k][keep] for k in ("speed", "L", "shift")}
    kept.update(event=renumbered, n_events=names.size, z=geo["z"][names], dropped=int(pending.sum()))
    return kept, y[keep], y[keep] > limit


def calibrate_limit(geo, share=0.71):
    low, high = -15.0, 10.0
    for _ in range(30):
        middle = (low + high) / 2
        rng = np.random.default_rng(1)
        got = np.mean([simulate(geo, rng, middle)[2].mean() for _ in range(5)])
        low, high = (middle, high) if got > share else (low, middle)
    return (low + high) / 2


def fit(geo, data, *, use_values, free_width_slope):
    z = torch.tensor(geo["z"], dtype=torch.float64)

    def value_and_gradient(theta):
        t = torch.tensor(theta, dtype=torch.float64, requires_grad=True)
        a0, a1, s0, offset, log_te, log_tw = t[:6]
        s1 = t[6] if free_width_slope else torch.zeros((), dtype=torch.float64)
        loss = negative_log_likelihood(data, a0 + a1 * z, s0 + s1 * z, 20.0 * offset, torch.exp(log_te),
                                       torch.exp(log_tw), use_values=use_values)
        loss.backward()
        return float(loss), t.grad.numpy().copy()

    size = 7 if free_width_slope else 6
    start = np.array([0.0, 0.0, 0.0, 0.0, np.log(1.0), np.log(0.8), 0.0])[:size]
    bounds = [(-6, 6), (-3, 3), (-1.2, 1.2), (-3, 3), (np.log(0.1), np.log(4)), (np.log(0.15), np.log(3)),
              (-1, 1)][:size]
    result = minimize(value_and_gradient, start, jac=True, method="L-BFGS-B", bounds=bounds,
                      options={"maxiter": 500})
    return result


def one(job):
    name, replicate, limit = job
    torch.set_num_threads(1)
    geo = geometry()
    rng = np.random.default_rng([SEED, list(SCENARIOS).index(name), replicate])
    geo, y, detected = simulate(geo, rng, limit, **SCENARIOS[name])
    data = tensors(geo, y, detected, limit)
    row = {"scenario": name, "replicate": replicate, "detection_share": float(detected.mean()),
           "dropped_eruptions": geo["dropped"]}
    for label, use_values in (("intensity", True), ("detection_only", False)):
        full = fit(geo, data, use_values=use_values, free_width_slope=True)
        null = fit(geo, data, use_values=use_values, free_width_slope=False)
        row[label] = {"ratio": float(2 * (null.fun - full.fun)), "s1": float(full.x[6]), "a1": float(full.x[1]),
                      "offset": float(20 * full.x[3]), "s0": float(full.x[2]),
                      "converged": bool(full.success and null.success)}
    return row


def main():
    geo = geometry()
    limit = calibrate_limit(geo)
    print("observations", geo["event"].size, "eruptions", geo["n_events"], "limit %.2f" % limit, flush=True)
    jobs = [(name, r, limit) for name in SCENARIOS for r in range(REPLICATES)]
    with get_context("spawn").Pool(48) as pool:
        rows = pool.map(one, jobs, chunksize=1)
    (ROOT / "rows.json").write_text(json.dumps(rows))
    report = {"observations": int(geo["event"].size), "eruptions": int(geo["n_events"]), "limit": limit,
              "median_dropped_eruptions": {n: float(np.median([r["dropped_eruptions"] for r in rows if r["scenario"] == n])) for n in SCENARIOS}}
    for label in ("intensity", "detection_only"):
        null = np.array([r[label]["ratio"] for r in rows if r["scenario"] == "H0"])
        cut = float(np.quantile(null, 0.95))
        entry = {"cut_off": cut, "share_over_naive_3.84_under_H0": float(np.mean(null > 3.84))}
        for name in SCENARIOS:
            subset = [r[label] for r in rows if r["scenario"] == name]
            s1 = np.array([x["s1"] for x in subset])
            entry[name] = {"rate_width_change_declared": float(np.mean([x["ratio"] > cut for x in subset])),
                           "median_s1": float(np.median(s1)), "s1_5_to_95": [float(np.quantile(s1, q)) for q in (0.05, 0.95)],
                           "median_a1": float(np.median([x["a1"] for x in subset])),
                           "converged_share": float(np.mean([x["converged"] for x in subset]))}
        report[label] = entry
    best = report["intensity"]
    report["rules"] = {"G1 power in H1 >= 0.80": best["H1"]["rate_width_change_declared"] >= 0.80,
                       "G2 false rate in H2 <= 0.10": best["H2"]["rate_width_change_declared"] <= 0.10,
                       "G3 false rate in H3 <= 0.15": best["H3"]["rate_width_change_declared"] <= 0.15,
                       "G4 median s1 in H1 within 0.07 of 0.20": abs(best["H1"]["median_s1"] - 0.20) <= 0.07}
    report["all_pass"] = all(report["rules"].values())
    (ROOT / "report.json").write_text(json.dumps(report, indent=2))
    print(json.dumps(report, indent=1))


if __name__ == "__main__":
    main()
