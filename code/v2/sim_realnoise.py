#!/usr/bin/env python
"""Simulate from the model fitted to the real data (written after the real run; reported, not a gate).

    python -I sim_realnoise.py 100

Every nuisance value is the real primary fit (real_result.json): event and within-event noise,
centre and width spread, extra strength slope a1, width scale s0, offset, spacecraft levels.
Only the width slope is set: 0, 0.05, 0.10, 0.20.  The detection limit is set so that the
detection share matches the real one (709 of 1,015).  Primary fit only, one start.  Seed 9000.
"""

from __future__ import annotations

import hashlib
import json
import math
import os
import sys
import time
from multiprocessing import get_context
from pathlib import Path

import numpy as np
import torch

ROOT = Path(__file__).resolve().parent
sys.path.insert(0, str(ROOT))
import gate  # noqa: E402
import model  # noqa: E402
import real_data  # noqa: E402
import sim_checks  # noqa: E402

SEED = 9000
SLOPES = {"R_s000": 0.0, "R_s005": 0.05, "R_s010": 0.10, "R_s020": 0.20}
FIT = dict(zip(model.NAMES, json.loads((ROOT / "real_result.json").read_text())["results"]["primary"]["theta"]))
REAL_SHARE = 709 / 1015


def configure():
    """Point gate.simulate at the fitted nuisance values (the estimator in model.py is untouched)."""
    gate.TAU_EVENT = math.exp(FIT["log_tau_event"])
    gate.TAU_WITHIN = math.exp(FIT["log_tau_within"])
    gate.WIDTH = model.WIDTH * math.exp(FIT["s0"])
    gate.OFFSET = model.OFFSET + 20.0 * FIT["offset20"]


def limits(geo, base):
    """A lower spacecraft level is the same as a higher limit for that spacecraft."""
    level = np.array([0.0, FIT["sc1"], FIT["sc2"]])
    return base - level[geo["craft"]]


def draw(geo, rng, base, s1, redraws=3000):
    truth = {"a1": FIT["a1"], "s1": s1, "centre_sd": math.exp(FIT["log_centre_sd"]),
             "width_sd": math.exp(FIT["log_width_sd"]), "redraws": redraws}
    return gate.simulate(geo, rng, limits(geo, base), **truth)


def calibrate(geo):
    low, high = -15.0, 10.0
    for _ in range(26):
        middle = (low + high) / 2
        share = np.mean([draw(geo, np.random.default_rng([SEED, 99, i]), middle, 0.0, redraws=400)[2].mean() for i in range(3)])
        low, high = (middle, high) if share > REAL_SHARE else (low, middle)
    return (low + high) / 2


def one(job):
    name, replicate, base = job
    torch.set_num_threads(1)
    configure()
    geo, rows = gate.geometry(), real_data.analysis_rows()
    sample, y, detected = draw(geo, np.random.default_rng([SEED, list(SLOPES).index(name), replicate]), base, SLOPES[name])
    keep = sim_checks.kept_rows(geo, sample)
    inputs = real_data.analyses(sample, y, detected, rows["year"][keep], real_data.location_doubt(rows["event"])[keep])["primary"]
    r = real_data.fit_best(inputs, (0.0,))
    return {"scenario": name, "replicate": replicate, "truth": SLOPES[name], "share": float(detected.mean()),
            **{k: r[k] for k in ("s1", "se", "declared", "converged", "at_bound", "eruptions")}}


def pick_device(queue):
    gpu = queue.get()
    real_data.DEVICE = torch.device("cpu" if gpu is None else f"cuda:{gpu}")


def main():
    configure()
    replicates = int(sys.argv[1])
    base = calibrate(gate.geometry())
    files = (ROOT / "sim_realnoise.py", ROOT / "real_data.py", ROOT / "model.py", ROOT / "gate.py", ROOT / "real_result.json")
    digest = hashlib.sha256(b"".join(hashlib.sha256(f.read_bytes()).digest() for f in files)).hexdigest()[:12]
    store = ROOT / f"rows_realnoise_{SEED}_{digest}.jsonl"
    done = {(r["scenario"], r["replicate"]) for r in map(json.loads, store.read_text().splitlines())} if store.exists() else set()
    jobs = [(n, i, base) for i in range(replicates) for n in SLOPES if (n, i) not in done]
    print(f"limit {base:.3f}; {len(done)} saved, {len(jobs)} to run", flush=True)
    slots = [int(g) for g in os.environ.get("GATE_GPUS", "").split(",") if g] or [None] * 4
    context = get_context("spawn")
    queue = context.Queue()
    for slot in slots:
        queue.put(slot)
    with context.Pool(len(slots), initializer=pick_device, initargs=(queue,)) as pool, store.open("a") as handle:
        for count, row in enumerate(pool.imap_unordered(one, jobs, chunksize=1), 1):
            handle.write(json.dumps(row) + "\n")
            handle.flush()
            if count % 20 == 0 or count == len(jobs):
                print(f"  {count}/{len(jobs)}", flush=True)
    rows = [json.loads(line) for line in store.read_text().splitlines()]
    for name, s1 in SLOPES.items():
        part = [r for r in rows if r["scenario"] == name]
        v = np.array([r["s1"] for r in part])
        cover = np.mean([r["s1"] - 1.96 * r["se"] <= s1 <= r["s1"] + 1.96 * r["se"] for r in part])
        print(f"{name} truth {s1:.2f}: declared {np.mean([r['declared'] for r in part]):.2f} | mean s1 {v.mean():+.3f} "
              f"sd {v.std():.3f} | median se {np.median([r['se'] for r in part]):.3f} | 95% coverage {cover:.2f} | "
              f"detection share {np.mean([r['share'] for r in part]):.3f} | on a bound {sum(bool(r['at_bound']) for r in part)}")


if __name__ == "__main__":
    main()
