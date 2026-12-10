#!/usr/bin/env python
"""Extra synthetic scenarios: detection limits that rise with CME speed (reported, not a gate).

    python -I sim_extra.py 50      50 data sets per scenario, resumable

Busy periods bring both fast eruptions and raised backgrounds, so a real detection
limit may rise with speed.  No estimator is told.
  X_N10  N8 (no width change), every spacecraft's limit +0.5 (ln) per SD of ln speed
  X_P4   P2 (width slope 0.20), the same limits
  X_N11  N8, only STEREO-A's limit rises, +1.0 per SD: what leaving out a spacecraft (R4) can catch
These are stress levels: a 0.3 per SD rise barely changed detection shares in a first look, because
most cases sit far above or far below the limit.
Seed 8000 (unused elsewhere).  Fits as in sim_checks.py: primary from five starts, checks from one.
"""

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
import gate  # noqa: E402
import model  # noqa: E402,F401
import real_data  # noqa: E402
import sim_checks  # noqa: E402

SEED = 8000
SCENARIOS = {"X_N10": ({**gate.SCENARIOS["N8"]}, 0.5, None), "X_P4": ({**gate.SCENARIOS["P2"]}, 0.5, None),
             "X_N11": ({**gate.SCENARIOS["N8"]}, 1.0, 1)}
LABELS = ("primary", "R1", "R2", "R3", "R4 without L1", "R4 without STEREO-A", "R4 without STEREO-B")
FILES = (ROOT / "sim_extra.py", ROOT / "real_data.py", ROOT / "sim_checks.py", ROOT / "model.py", ROOT / "gate.py",
         ROOT.parent / "model.py", ROOT.parents[1] / "rows.npz", real_data.INVENTORY / "data/richardson_2009_2023.csv")


def limits(geo, slope, craft):
    """Per-row detection limits that rise with the eruption's true standardized ln speed."""
    rise = slope * geo["z"][geo["event"]]
    if craft is not None:
        rise = np.where(geo["craft"] == craft, rise, 0.0)
    return sim_checks.LIMIT + rise


def draw(name, replicate, geo):
    truth, slope, craft = SCENARIOS[name]
    rng = np.random.default_rng([SEED, list(SCENARIOS).index(name), replicate])
    sample, y, detected = gate.simulate(geo, rng, limits(geo, slope, craft), **truth)
    return sample, y, detected, sim_checks.kept_rows(geo, sample)


def one(job):
    name, replicate = job
    torch.set_num_threads(1)
    started = time.time()
    geo, rows = gate.geometry(), real_data.analysis_rows()
    sample, y, detected, keep = draw(name, replicate, geo)
    plan = real_data.analyses(sample, y, detected, rows["year"][keep], real_data.location_doubt(rows["event"])[keep])
    out = {"scenario": name, "replicate": replicate}
    for label in LABELS:
        result = real_data.fit_best(plan[label], real_data.STARTS if label == "primary" else (0.0,))
        out[label] = {k: result[k] for k in ("s1", "se", "declared", "converged", "at_bound", "harmless_bounds",
                                             "eruptions", "loss", "error")}
        if label == "primary":
            out[label]["starts"] = result["starts"]
            out[label]["fit_check"] = real_data.fit_check(np.array(result["theta"]), plan[label])
    out["seconds"] = time.time() - started
    return out


def pick_device(queue):
    gpu = queue.get()
    real_data.DEVICE = torch.device("cpu" if gpu is None else f"cuda:{gpu}")


def store_path():
    digest = hashlib.sha256(b"".join(hashlib.sha256(Path(f).read_bytes()).digest() for f in FILES)).hexdigest()[:12]
    return ROOT / f"rows_simextra_{SEED}_{digest}.jsonl"


def main():
    replicates = int(sys.argv[1])
    jobs = [(n, r) for r in range(replicates) for n in SCENARIOS]
    store, done = store_path(), {}
    if store.exists():
        for line in store.read_text().splitlines():
            row = json.loads(line)
            done[row["scenario"], row["replicate"]] = row
    todo = [j for j in jobs if j not in done]
    print(f"{len(jobs) - len(todo)} data sets already saved, {len(todo)} to run", flush=True)
    gpus = [int(g) for g in os.environ.get("GATE_GPUS", "").split(",") if g]
    slots = gpus or [None] * 4
    context = get_context("spawn")
    queue = context.Queue()
    for slot in slots:
        queue.put(slot)
    began = time.time()
    with context.Pool(len(slots), initializer=pick_device, initargs=(queue,)) as pool, store.open("a") as handle:
        for count, row in enumerate(pool.imap_unordered(one, todo, chunksize=1), 1):
            handle.write(json.dumps(row) + "\n")
            handle.flush()
            if count % 10 == 0 or count == len(todo):
                print(f"  {count}/{len(todo)} data sets, {(time.time() - began) / count:.1f} s each overall", flush=True)


if __name__ == "__main__":
    main()
