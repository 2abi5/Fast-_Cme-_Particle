#!/usr/bin/env python
"""How the real-data analyses behave on synthetic data (new seed; reported, not a gate).

    python -I sim_checks.py 100      100 data sets per scenario, resumable

Every data set is drawn by the frozen gate.simulate().  For C_N9 and C_P3 the
detection limits also shift between 2009-2014 and later years, by a separate
random amount per spacecraft (SD 0.5 in ln), which no estimator is told.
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
import model  # noqa: E402
import real_data  # noqa: E402

SEED = 5000
SCENARIOS = {"C_N8": dict(gate.SCENARIOS["N8"]), "C_P2": dict(gate.SCENARIOS["P2"]),
             "C_N9": {**gate.SCENARIOS["N8"], "period_limit_sd": 0.5},
             "C_P3": {**gate.SCENARIOS["P2"], "period_limit_sd": 0.5}}
LIMIT = json.loads((ROOT / "confirmation.json").read_text())["limit"]
FILES = (ROOT / "real_data.py", ROOT / "sim_checks.py", ROOT / "model.py", ROOT / "gate.py", ROOT.parent / "model.py",
         ROOT.parents[1] / "rows.npz", real_data.INVENTORY / "data/richardson_2009_2023.csv")


def kept_rows(geo, sample):
    """Which geometry rows gate.simulate() kept (it drops eruptions that were never detected)."""
    keep, j = np.zeros(geo["event"].size, bool), 0
    for e in range(geo["n_events"]):
        rows = np.flatnonzero(geo["event"] == e)
        stop = j + rows.size
        if stop <= sample["L"].size and all(np.array_equal(sample[k][j:stop], geo[k][rows]) for k in ("L", "shift", "craft")):
            keep[rows] = True
            j = stop
    if j != sample["L"].size or not all(np.array_equal(sample[k], geo[k][keep]) for k in ("L", "shift", "craft")):
        raise RuntimeError("could not match the simulated rows to the geometry")
    return keep


def draw(name, replicate, geo, late):
    """One synthetic data set with its kept-row mask."""
    truth = dict(SCENARIOS[name])
    spread = truth.pop("period_limit_sd", 0.0)
    index = list(SCENARIOS).index(name)
    limit = LIMIT
    if spread:  # per-row limits: gate.simulate() accepts an array
        shifts = np.random.default_rng([SEED, index, replicate, 1]).normal(0.0, spread, 3)
        limit = LIMIT + np.where(late, shifts[geo["craft"]], 0.0)
    sample, y, detected = gate.simulate(geo, np.random.default_rng([SEED, index, replicate]), limit, **truth)
    return sample, y, detected, kept_rows(geo, sample)


def one(job):
    name, replicate = job
    torch.set_num_threads(1)
    started = time.time()
    geo, rows = gate.geometry(), real_data.analysis_rows()
    late = rows["year"] >= real_data.LATE
    sample, y, detected, keep = draw(name, replicate, geo, late)
    plan = real_data.analyses(sample, y, detected, rows["year"][keep], real_data.location_doubt(rows["event"])[keep])
    out = {"scenario": name, "replicate": replicate}
    for label, inputs in plan.items():
        result = real_data.fit_best(inputs, real_data.STARTS if label == "primary" else (0.0,))
        out[label] = {k: result[k] for k in ("s1", "se", "declared", "converged", "at_bound", "eruptions", "loss")}
        if label == "primary":
            out[label]["starts"] = result["starts"]
            out[label]["fit_check"] = real_data.fit_check(np.array(result["theta"]), inputs)
    out["seconds"] = time.time() - started
    return out


def pick_device(queue):
    gpu = queue.get()
    real_data.DEVICE = torch.device("cpu" if gpu is None else f"cuda:{gpu}")


def store_path():
    digest = hashlib.sha256(b"".join(hashlib.sha256(Path(f).read_bytes()).digest() for f in FILES)).hexdigest()[:12]
    return ROOT / f"rows_simchecks_{SEED}_{digest}.jsonl"


def main():
    replicates = int(sys.argv[1])
    jobs = [(n, r) for r in range(replicates) for n in SCENARIOS]  # interleaved: partial results cover every scenario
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
            done[row["scenario"], row["replicate"]] = row
            handle.write(json.dumps(row) + "\n")
            handle.flush()
            if count % 10 == 0 or count == len(todo):
                print(f"  {count}/{len(todo)} data sets, {(time.time() - began) / count:.1f} s each overall", flush=True)
    rows = [done[j] for j in jobs]
    summary = {}
    for name in SCENARIOS:
        subset = [r for r in rows if r["scenario"] == name]
        summary[name] = {label: {"declared": float(np.mean([r[label]["declared"] for r in subset])),
                                 "median_s1": float(np.median([r[label]["s1"] for r in subset])),
                                 "not_converged": int(sum(not r[label]["converged"] for r in subset)),
                                 "at_bound": int(sum(bool(r[label]["at_bound"]) for r in subset))}
                         for label in subset[0] if isinstance(subset[0][label], dict)}
    (ROOT / "sim_checks.json").write_text(json.dumps(summary, indent=2))
    for name, block in summary.items():
        print(name)
        for label, v in block.items():
            print(f"  {label:22s} declared {v['declared']:.3f} | median s1 {v['median_s1']:+.3f} | "
                  f"not converged {v['not_converged']} | on a bound {v['at_bound']}")


if __name__ == "__main__":
    main()
