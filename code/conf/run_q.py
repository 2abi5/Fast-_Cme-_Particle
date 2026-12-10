#!/usr/bin/env python
"""Part Q of CONF_RULES.md (revision 3): does the projection correction manufacture a width-speed slope when
there is none?  Separate from run_conf.py so that the counted run of the other parts keeps its code lock.

    CONF_GPUS=2,3,4,5,6,7 CONF_PER_GPU=2 python -I run_q.py confirm | summary
"""
from __future__ import annotations

import hashlib
import json
import math
import os
import sys
import time
import traceback
from multiprocessing import get_context
from pathlib import Path

import numpy as np

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE))
sys.path.insert(0, str(HERE.parent / "robust"))
sys.path.insert(0, str(HERE.parent / "c25"))
ROOT = HERE.parents[1]
CODE = [HERE / f for f in ("conf_model.py", "run_q.py")] + [
    HERE.parent / "robust" / "robust_model.py", HERE.parent / "v2" / "model.py", HERE.parent / "v2" / "gate.py",
    HERE.parent / "v2" / "real_data.py", HERE.parent / "model.py", ROOT / "rows.npz"]
REPS, SEED = 100, 26700
LAMBDA_MIN = 30.0          # the P-z variant of part P
Z_GAP = 2.192


def code_hash():
    h = hashlib.sha256()
    for f in CODE:
        h.update(f.read_bytes())
    return h.hexdigest()


def check_rules():
    if hashlib.sha256((HERE / "CONF_RULES.md").read_bytes()).hexdigest() != (HERE / "CONF_RULES.sha256").read_text().split()[0]:
        raise SystemExit("CONF_RULES.md changed")


_S = {}


def _pick(queue):
    import torch
    gpu = queue.get()
    _S["device"] = torch.device(f"cuda:{gpu}") if gpu is not None else torch.device("cpu")


def _setup():
    if "geo" in _S:
        return _S
    import robust_model as rm
    import conf_model as cm
    rm.real_data.DEVICE = _S["device"]
    geo, y, det, lnv, m, sd = rm.primary()
    data = rm.gate.tensors(geo, y, det)
    th12 = np.array(json.loads((ROOT / "paper_apj" / "results" / "real_result.json").read_text())
                    ["results"]["primary"]["theta"])
    _S.update(rm=rm, cm=cm, geo=geo, limit=data["limit"].numpy(), th12=th12)
    return _S


def one(rep):
    start = time.time()
    try:
        S = _setup()
        rm, cm = S["rm"], S["cm"]
        truth = np.concatenate([S["th12"], [math.log(2.0)]])   # p = 2 is the frozen Gaussian model
        truth[rm.I["s1"]] = 0.0                                 # fixed width
        y, d, kept = rm.simulate_g(S["geo"], S["limit"], truth, np.random.default_rng([SEED, rep]))
        geo, yy, dd = S["geo"], y, d
        if not kept.all():
            geo, yy, dd, _ = rm.real_data.subset(S["geo"], y, d, kept[S["geo"]["event"]])
        g, gap, missing = cm.projected_geo(geo, LAMBDA_MIN, False)   # P-z: z corrected, base law at V_cat
        r = rm.frozen_fit(g, yy, dd)
        s1, se = float(r["theta"][3]), float(r["se"][3])
        plain = rm.frozen_fit(geo, yy, dd)                           # the same data without the correction
        s1p, sep = float(plain["theta"][3]), float(plain["se"][3])
        row = {"rep": rep, "gap": gap, "dropped": int((~kept).sum()), "eruptions_without_L1": missing,
               "s1": s1, "se_s1": se, "z": (s1 / se if se > 0 else float("nan")), "ratio": math.exp(s1 * gap),
               "converged": r["converged"], "at_bound": r["at_bound"],
               "s1_uncorrected": s1p, "se_s1_uncorrected": sep,
               "z_uncorrected": (s1p / sep if sep > 0 else float("nan")),
               "valid": bool(r["converged"] and not r["at_bound"]), "seconds": time.time() - start, "error": None}
    except Exception as e:
        row = {"rep": rep, "error": repr(e), "trace": traceback.format_exc()[-1200:], "seconds": time.time() - start}
    return row


def store():
    return HERE / f"rows_q_{code_hash()[:12]}.jsonl"


def run():
    check_rules()
    path = store()
    done = {json.loads(l)["rep"] for l in path.read_text().splitlines() if not json.loads(l).get("error")} if path.exists() else set()
    jobs = [r for r in range(REPS) if r not in done]
    gpus = [int(g) for g in os.environ.get("CONF_GPUS", "2,3,4,5,6,7").split(",") if g]
    per = int(os.environ.get("CONF_PER_GPU", "2"))
    ctx = get_context("spawn")
    queue = ctx.Queue()
    for g in gpus * per:
        queue.put(g)
    print(f"part Q: {len(jobs)} data sets, {len(done)} done, store {path.name}, GPUs {gpus} x {per}", flush=True)
    with ctx.Pool(len(gpus) * per, initializer=_pick, initargs=(queue,)) as pool, path.open("a") as out:
        for k, row in enumerate(pool.imap_unordered(one, jobs), 1):
            out.write(json.dumps(row) + "\n")
            out.flush()
            if k % 10 == 0 or row.get("error"):
                print(time.strftime("%H:%M:%S"), k, "/", len(jobs),
                      "error " + row["error"] if row.get("error") else f"{row['seconds']:.0f}s", flush=True)
    print("finished part Q", flush=True)


def summary():
    path = store()
    rows = [json.loads(l) for l in path.read_text().splitlines()]
    latest = {}
    for r in rows:
        if not r.get("error") or r["rep"] not in latest:
            latest[r["rep"]] = r
    ok = [r for r in latest.values() if not r.get("error")]
    valid = [r for r in ok if r["valid"]]

    def q(v):
        v = [x for x in v if x is not None and np.isfinite(x)]
        return [float(x) for x in np.quantile(v, (0.025, 0.5, 0.975))] if v else None

    rate = float(np.mean([abs(r["z"]) > 1.96 for r in valid])) if valid else None
    out = {"code": code_hash(), "store": path.name, "data_sets": len(latest), "errors": len(latest) - len(ok),
           "valid_share": len(valid) / len(latest) if latest else None,
           "declared_share_corrected": rate,
           "declared_share_uncorrected": float(np.mean([abs(r["z_uncorrected"]) > 1.96 for r in valid])) if valid else None,
           "s1_q": q([r["s1"] for r in valid]), "ratio_q": q([r["ratio"] for r in valid]),
           "s1_uncorrected_q": q([r["s1_uncorrected"] for r in valid]),
           "median_bias_s1": float(np.median([r["s1"] for r in valid])) if valid else None,
           "median_seconds": float(np.median([r["seconds"] for r in ok])) if ok else None,
           "complete": len(ok) >= REPS}
    if rate is not None:
        out["reading"] = ("the correction can manufacture a slope of this size (declaration rate above 0.15): "
                          "part P is a diagnostic only" if rate > 0.15 else
                          "the correction does not manufacture a slope (declaration rate at most 0.15): the "
                          "published bound is conservative with respect to projection errors")
    return out


if __name__ == "__main__":
    if sys.argv[1] == "summary":
        res = summary()
        print(json.dumps(res, indent=1))
        if res["complete"]:
            (HERE / "q_confirm_summary.json").write_text(json.dumps(res, indent=2))
    else:
        run()
