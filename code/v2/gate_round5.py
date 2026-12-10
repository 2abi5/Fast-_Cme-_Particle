#!/usr/bin/env python
"""Version-2 stress gate.  `dev` for practice seeds, `confirm` once for the decision."""

from __future__ import annotations

import hashlib
import json
import os
import sys
import time
from multiprocessing import get_context
from pathlib import Path

import numpy as np
import torch

ROOT = Path(__file__).resolve().parent
sys.path.insert(0, str(ROOT))
from model import OFFSET, SLOPE, WIDTH, even_grid, fit_two_stage, footpoint_shift, on_device  # noqa: E402

TAU_EVENT, TAU_WITHIN = 1.15, 0.69
NODES = (23, 61, 45)
START_NODES = (15, 41, 17)
ALL = {"centre_sd": 20.0, "width_sd": 0.25, "heavy": True, "craft_limit_sd": 0.5, "speed_error": 0.15}
SCENARIOS = {
    "N0": {}, "N1": {"a1": 0.5}, "N2": {"centre_sd": 20.0}, "N3": {"centre_sd": 30.0}, "N4": {"width_sd": 0.25},
    "N5": {"heavy": True}, "N6": {"craft_limit_sd": 0.5}, "N7": {"speed_error": 0.15}, "N8": {"a1": 0.5, **ALL},
    "P1": {"s1": 0.20}, "P2": {"s1": 0.20, **ALL}, "P_small": {"s1": 0.10},
}
NULLS = tuple(f"N{i}" for i in range(9))
CRAFT = {"L1": 0, "STA": 1, "STB": 2}
DEVICE = torch.device("cpu")


def integration_grid():
    """The nodes that give every reported estimate and error (see test_grid_does_not_move_the_width_slope)."""
    return even_grid(*NODES)


def start_grid():
    """A cheaper grid, used only to find where the fine fit starts."""
    return even_grid(*START_NODES)


def geometry():
    z = np.load(ROOT.parents[1] / "rows.npz")
    known = z["eruption"][:, 3] == 0
    speed = 600.0 * np.exp(0.5 * z["eruption"][known, 2].astype(float))
    names, event = np.unique(z["event"][known], return_inverse=True)
    per_event = np.zeros(names.size)
    per_event[event] = np.log(speed)
    return {"event": event, "n_events": names.size, "speed": speed,
            "z": (per_event - per_event.mean()) / per_event.std(),
            "L": z["lon"][known].astype(float),
            "craft": np.array([CRAFT[o] for o in z["observer"][known]]),
            "shift": footpoint_shift(z["r"][known].astype(float), z["wind"][known].astype(float))}


def simulate(geo, rng, limit, *, a1=0.0, s1=0.0, centre_sd=0.0, width_sd=0.0, heavy=False, craft_limit_sd=0.0,
             speed_error=0.0, redraws=3000):
    """Draw each eruption until some spacecraft detects it; drop those that essentially never would be."""
    events, event = geo["n_events"], geo["event"]
    limits = limit + (rng.normal(0, craft_limit_sd, 3)[geo["craft"]] if craft_limit_sd else 0.0)
    y = np.zeros(event.size)
    seen = np.zeros(event.size, bool)
    pending = np.ones(events, bool)
    for _ in range(redraws):
        if not pending.any():
            break
        rows = np.flatnonzero(pending[event])
        shared = rng.normal(0, TAU_EVENT, events)
        centre = rng.normal(0, centre_sd, events) if centre_sd else np.zeros(events)
        wobble = rng.normal(0, width_sd, events) if width_sd else np.zeros(events)
        width = WIDTH * np.exp(s1 * geo["z"] + wobble)
        distance = (geo["shift"][rows] - geo["L"][rows] - OFFSET - centre[event[rows]] + 180) % 360 - 180
        if heavy:
            noise = rng.standard_t(4, rows.size) / np.sqrt(2.0) * TAU_WITHIN
        else:
            noise = rng.normal(0, TAU_WITHIN, rows.size)
        draw = (SLOPE * geo["speed"][rows] + (a1 * geo["z"] + shared)[event[rows]]
                - distance ** 2 / (2 * width[event[rows]] ** 2) + noise)
        detected = draw > (limits[rows] if np.ndim(limits) else limits)
        hit = np.zeros(events, bool)
        np.logical_or.at(hit, event[rows], detected)
        take = hit[event[rows]]
        y[rows[take]], seen[rows[take]] = draw[take], detected[take]
        pending &= ~hit
    keep = ~pending[event]
    names, renumbered = np.unique(event[keep], return_inverse=True)
    out = {k: geo[k][keep] for k in ("speed", "L", "shift", "craft")}
    measured_speed = out["speed"]
    z = geo["z"][names]
    if speed_error:  # the estimator sees a noisy speed; the truth used the exact one
        factor = np.exp(rng.normal(0, speed_error, names.size))
        measured_speed = out["speed"] * factor[renumbered]
        spread = np.std(np.log(geo["speed"]))
        z = z + np.log(factor) / spread
    out.update(event=renumbered, n_events=names.size, z=z, speed=measured_speed, dropped=int(pending.sum()))
    return out, y[keep], seen[keep]


def estimated_limits(y, detected, craft):
    """Each spacecraft's detection limit, taken as its own weakest detection (all spacecraft if it has none)."""
    per_craft = np.full(len(CRAFT), y[detected].min())
    for index in range(len(CRAFT)):
        mine = y[detected & (craft == index)]
        if mine.size:
            per_craft[index] = mine.min()
    return per_craft[craft]


def tensors(geo, y, detected):
    """What the estimator sees.  The true detection limits are not part of it."""
    out = {k: torch.tensor(geo[k], dtype=torch.float64) for k in ("speed", "L", "shift", "z")}
    out["event"] = torch.tensor(geo["event"], dtype=torch.long)
    out["craft"] = torch.tensor(geo["craft"], dtype=torch.long)
    out["n_events"] = geo["n_events"]
    out["y"] = torch.tensor(np.where(detected, y, 0.0), dtype=torch.float64)
    out["detected"] = torch.tensor(detected)
    # a hair below the weakest detection, so that detection counts as above the limit
    out["limit"] = torch.tensor(estimated_limits(y, detected, geo["craft"]) - 1e-9, dtype=torch.float64)
    return out


def calibrate_limit(geo, share=0.71):
    low, high = -15.0, 10.0
    for _ in range(26):
        middle = (low + high) / 2
        got = np.mean([simulate(geo, np.random.default_rng(i), middle, redraws=400)[2].mean() for i in range(3)])
        low, high = (middle, high) if got > share else (low, middle)
    return (low + high) / 2


def one(job):
    name, replicate, limit, seed = job
    torch.set_num_threads(1)
    started = time.time()
    geo = geometry()
    rng = np.random.default_rng([seed, list(SCENARIOS).index(name), replicate])
    sample, y, detected = simulate(geo, rng, limit, **SCENARIOS[name])
    data = tensors(sample, y, detected)
    data, fine = on_device(data, integration_grid(), DEVICE)
    result = fit_two_stage(data, tuple(g.to(DEVICE) for g in start_grid()), fine)
    s1, se = float(result["theta"][3]), float(result["se"][3])
    return {"scenario": name, "replicate": replicate, "s1": s1, "se": se,
            "declared": bool(np.isfinite(se) and se > 0 and abs(s1 / se) > 1.96),
            "a1": float(result["theta"][1]), "centre_sd": float(np.exp(result["theta"][7])),
            "width_sd": float(np.exp(result["theta"][10])), "converged": result["converged"], "dropped": sample["dropped"],
            "detection_share": float(detected.mean()), "theta": result["theta"].tolist(),
            "rough_s1": float(result["rough_theta"][3]), "evaluations": result["evaluations"],
            "seconds": time.time() - started}


CODE_AND_DATA = (ROOT / "model.py", ROOT / "gate.py", ROOT.parent / "model.py", ROOT.parents[1] / "rows.npz")


def store_path(phase, seed, files=CODE_AND_DATA):
    """Where finished fits are saved.  The name carries a fingerprint of the code and input data."""
    digest = hashlib.sha256(b"".join(hashlib.sha256(Path(f).read_bytes()).digest() for f in files)).hexdigest()[:12]
    return ROOT / f"rows_{phase}_{seed}_{digest}.jsonl"


def pick_device(queue):
    """Give each worker process one GPU (or the CPU if there is none)."""
    global DEVICE
    gpu = queue.get()
    DEVICE = torch.device("cpu" if gpu is None else f"cuda:{gpu}")


def run(phase, replicates, seed, scenarios=tuple(SCENARIOS)):
    geo = geometry()
    limit = calibrate_limit(geo)
    jobs = [(n, r, limit, seed) for n in scenarios for r in range(replicates)]
    # Every finished fit is saved at once.  A data set depends only on (seed, scenario, replicate),
    # so an interrupted run resumes with the missing ones and cannot be re-rolled.
    store = store_path(phase, seed)
    done = {}
    if store.exists():
        for line in store.read_text().splitlines():
            row = json.loads(line)
            done[row["scenario"], row["replicate"]] = row
    todo = [j for j in jobs if (j[0], j[1]) not in done]
    print(f"{len(jobs) - len(todo)} fits already saved, {len(todo)} to run", flush=True)
    gpus = [int(g) for g in os.environ.get("GATE_GPUS", "").split(",") if g]
    slots = [g for g in gpus for _ in range(int(os.environ.get("GATE_PER_GPU", "1")))] or [None] * 8
    context = get_context("spawn")
    queue = context.Queue()
    for slot in slots:
        queue.put(slot)
    began = time.time()
    with context.Pool(len(slots), initializer=pick_device, initargs=(queue,)) as pool, store.open("a") as handle:
        for count, row in enumerate(pool.imap_unordered(one, todo, chunksize=1), 1):
            done[row["scenario"], row["replicate"]] = row
            handle.write(json.dumps(row) + "\n")
            handle.flush()
            if count % 20 == 0 or count == len(todo):
                print(f"  {count}/{len(todo)} fits, {(time.time() - began) / count:.1f} s each overall", flush=True)
    rows = [done[n, r] for n, r, _, _ in jobs]
    summary = {}
    for name in scenarios:
        subset = [r for r in rows if r["scenario"] == name]
        s1 = np.array([r["s1"] for r in subset])
        summary[name] = {"declared": float(np.mean([r["declared"] for r in subset])),
                         "median_s1": float(np.median(s1)), "sd_s1": float(s1.std()),
                         "median_se": float(np.nanmedian([r["se"] for r in subset])),
                         "median_a1": float(np.median([r["a1"] for r in subset])),
                         "converged": float(np.mean([r["converged"] for r in subset])),
                         "detection_share": float(np.mean([r["detection_share"] for r in subset]))}
    return rows, summary, limit


def main():
    phase = sys.argv[1]
    replicates = int(sys.argv[2])
    if phase == "dev":
        seed = int(sys.argv[3])
        rows, summary, limit = run(phase, replicates, seed, tuple(sys.argv[4].split(",")) if len(sys.argv) > 4 else tuple(SCENARIOS))
    else:
        expected = (ROOT / "code.sha256").read_text().split()
        for digest, name in zip(expected[::2], expected[1::2]):
            if hashlib.sha256((ROOT / name).read_bytes()).hexdigest() != digest:
                raise SystemExit(f"{name} changed after it was frozen")
        if (ROOT / "confirmation.json").exists():
            raise SystemExit("the confirmation run has already been done")
        seed = 20261128
        rows, summary, limit = run(phase, replicates, seed)
    for name, v in summary.items():
        print(f"{name:8s} declared {v['declared']:.3f} | median s1 {v['median_s1']:+.3f} sd {v['sd_s1']:.3f} "
              f"se {v['median_se']:.3f} | a1 {v['median_a1']:+.3f} | conv {v['converged']:.2f} det {v['detection_share']:.2f}")
    if phase == "confirm":
        rules = {"A false width change <= 0.10 in every null": all(summary[n]["declared"] <= 0.10 for n in NULLS),
                 "B power P1 >= 0.80": summary["P1"]["declared"] >= 0.80,
                 "C power P2 >= 0.80": summary["P2"]["declared"] >= 0.80,
                 "D median s1 within 0.07 of 0.20 (P1, P2)": all(abs(summary[n]["median_s1"] - 0.2) <= 0.07 for n in ("P1", "P2"))}
        report = {"seed": seed, "replicates": replicates, "limit": limit, "summary": summary, "rules": rules,
                  "all_pass": all(rules.values())}
        (ROOT / "confirmation.json").write_text(json.dumps(report, indent=2))
        (ROOT / "confirmation_rows.json").write_text(json.dumps(rows))
        print(json.dumps({"rules": rules, "all_pass": report["all_pass"]}, indent=1))


if __name__ == "__main__":
    main()
