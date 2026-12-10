"""Model C25T refitted on the resolved grid G1.  Rules: C25TG_RULES.md.
  python run_c25tg.py lock | run | summary      GPUs: C25TG_GPUS (default 1,2,3,4,5,6,7), one worker each."""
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
for d in ("v2", "c25", "c25t"):
    sys.path.insert(0, str(HERE.parent / d))
ROOT = HERE.parents[1]
RES = ROOT / "paper_apj" / "results"
NODES, RADIUS = (45, 61, 45), 4.5
STORED = RES / "c25t_c25t_real_result.json"
CODE = [HERE / "run_c25tg.py", HERE / "post_c25tg.py", HERE / "C25TG_RULES.md", HERE.parent / "c25t" / "c25t_model.py",
        HERE.parent / "c25t" / "real_c25t.py", HERE.parent / "c25" / "c25_inputs.py",
        HERE.parent / "v2" / "model.py", HERE.parent / "v2" / "gate.py", HERE.parent / "v2" / "real_data.py",
        HERE.parent / "model.py", ROOT / "rows.npz"]


def sha(p):
    return hashlib.sha256(Path(p).read_bytes()).hexdigest()


def code_hash():
    h = hashlib.sha256()
    for p in CODE:
        h.update(p.name.encode()); h.update(p.read_bytes())
    return h.hexdigest()


def check(code=True):
    if sha(HERE / "C25TG_RULES.md") != (HERE / "C25TG_RULES.sha256").read_text().split()[0]:
        raise SystemExit("C25TG_RULES.md does not match its hash: STOP")
    if code and (HERE / "C25TG_CODE.sha256").read_text().split()[0] != code_hash():
        raise SystemExit("code differs from C25TG_CODE.sha256: STOP")


_S = {}


def _pick(queue):
    import torch
    _S["gpu"] = queue.get()
    _S["device"] = torch.device(f"cuda:{_S['gpu']}") if torch.cuda.is_available() else torch.device("cpu")


def _setup():
    if "inputs" in _S:
        return _S
    import c25_inputs as ci
    import c25t_model as m
    import model as v2
    ci.real_data.DEVICE = _S["device"]
    geo, y, det = ci.primary()
    added = ci.added_geometry(geo)
    vals = ci.added_values(added, True)  # read in the counted C25 stage 2; this stage refits the same values
    _S.update(ci=ci, m=m, v2=v2, inputs=(geo, y, det, added, {k: vals[k] for k in ("y", "detected", "limit")}),
              fine=tuple(x.to(_S["device"]) for x in v2.even_grid(*NODES, radius=RADIUS)))
    return _S


def one(job):
    name, shift = job
    t0 = time.time()
    try:
        import real_c25t as rc
        S = _setup()
        m, (geo, y, det, added, vals) = S["m"], S["inputs"]
        fixed = rc.VARIANTS[name]
        data = m.build(geo, y, det, added, vals["y"], vals["detected"], vals["limit"], shift)
        dd, ff = (m.on_device(data, S["fine"], S["device"]) if hasattr(m, "on_device") else (data, S["fine"]))
        rough = tuple(g.to(S["device"]) for g in m.gate.start_grid())
        r = m.estimate(dd, rough, ff, S["device"], fixed=fixed)
        th = np.array(r["theta"], float)
        for k in ("a0e", "a0l"):
            th[m.I[k]] -= shift
        row = {"job": [name, shift], "variant": name, "shift": shift, "loss": float(r["loss"]),
               "valid": bool(r.get("valid", False)), "theta": [float(x) for x in th],
               "se": [float(x) for x in np.asarray(r["se"], float)],
               "problem_bounds": r.get("problem_bounds"), "harmless_bounds": r.get("harmless_bounds"),
               "s1_late": float(th[m.I["s1l"]]), "se_s1_late": float(np.asarray(r["se"], float)[m.I["s1l"]]),
               "t1": float(th[m.I["t1"]]), "se_t1": float(np.asarray(r["se"], float)[m.I["t1"]]),
               "error": None, "seconds": time.time() - t0}
    except Exception as e:
        row = {"job": [name, shift], "variant": name, "shift": shift, "error": repr(e),
               "trace": traceback.format_exc()[-1200:], "seconds": time.time() - t0}
    return row


def store():
    return HERE / f"rows_{code_hash()[:12]}.jsonl"


def run():
    check()
    import real_c25t as rc
    import c25_inputs as ci
    starts = ci.real_data.STARTS
    path = store()
    done = set()
    if path.exists():
        for line in path.read_text().splitlines():
            r = json.loads(line)
            if not r.get("error"):
                done.add((r["variant"], r["shift"]))
    jobs = [(n, s) for n in rc.VARIANTS for s in starts if (n, s) not in done]
    gpus = [int(g) for g in os.environ.get("C25TG_GPUS", "1,2,3,4,5,6,7").split(",") if g]
    ctx = get_context("spawn"); q = ctx.Queue()
    for g in gpus:
        q.put(g)
    print(f"{path.name}: {len(jobs)} fits ({len(rc.VARIANTS)} variants x {len(starts)} units), GPUs {gpus}", flush=True)
    with ctx.Pool(len(gpus), initializer=_pick, initargs=(q,)) as pool, path.open("a") as out:
        for k, r in enumerate(pool.imap_unordered(one, jobs), 1):
            out.write(json.dumps(r) + "\n"); out.flush()
            print(time.strftime("%H:%M:%S"), k, "/", len(jobs), r["variant"], f"shift {r['shift']:+.1f}",
                  ("ERROR " + r["error"][:100]) if r.get("error") else f"loss {r['loss']:.4f} valid {r['valid']} ({r['seconds']:.0f}s)", flush=True)
    print("finished", flush=True)


def summary():
    check()
    import real_c25t as rc
    rows = [json.loads(l) for l in store().read_text().splitlines()]
    stored = json.loads(STORED.read_text())
    by = {}
    for r in rows:
        if not r.get("error"):
            by.setdefault(r["variant"], []).append(r)
    out = {"grid": {"nodes": list(NODES), "radius": RADIUS}, "code": code_hash(),
           "rules_sha256": (HERE / "C25TG_RULES.sha256").read_text().split()[0],
           "inputs": {"c25t_real_result.json": sha(STORED)}, "fits": {}, "frozen_grid": {}}
    for name, rs in by.items():
        ok = [r for r in rs if math.isfinite(r["loss"])]
        best = min(ok, key=lambda r: r["loss"])
        out["fits"][name] = {k: best[k] for k in ("variant", "shift", "loss", "valid", "s1_late", "se_s1_late",
                                                  "t1", "se_t1", "problem_bounds", "harmless_bounds", "theta", "se")}
        out["fits"][name]["starts"] = sorted((r["shift"], r["loss"], r["valid"]) for r in rs)
        s = stored["fits"].get(name, {})
        out["frozen_grid"][name] = {"loss": s.get("loss"), "s1_late": s.get("s1_late"), "t1": s.get("t1")}
    if "full" in out["fits"]:
        full = out["fits"]["full"]
        out["likelihood_ratio_vs_full"] = {k: 2.0 * (v["loss"] - full["loss"]) for k, v in out["fits"].items() if k != "full"}
        z_s = full["s1_late"] / full["se_s1_late"] if full["se_s1_late"] > 0 else float("nan")
        z_t = full["t1"] / full["se_t1"] if full["se_t1"] > 0 else float("nan")
        st = stored["study"]
        out["classification"] = {"z_s": z_s, "z_t": z_t,
                                 "class": rc.classify({"valid": full["valid"], "z_s": z_s, "z_t": z_t}, st)}
        k_s = st.get("k_s", 1.0)
        lo, hi = (full["s1_late"] + k * 1.96 * k_s * full["se_s1_late"] for k in (-1, 1))
        out["classification"]["core_ratio_late"] = math.exp(full["s1_late"] * 2.192)
        out["classification"]["core_ratio_late_95"] = [math.exp(lo * 2.192), math.exp(hi * 2.192)]
        out["classification"]["frozen_grid_core_ratio"] = (math.exp(stored["fits"]["full"]["s1_late"] * 2.192)
                                                           if "s1_late" in stored["fits"].get("full", {}) else None)
        out["classification"]["stored_class"] = stored.get("primary", {}).get("class")
        out["classification"]["class_changed"] = (out["classification"]["class"] != out["classification"]["stored_class"])
    (HERE / "C25TG_RESULT.json").write_text(json.dumps(out, indent=2))
    print(json.dumps({"classification": out.get("classification"),
                      "losses": {k: round(v["loss"], 4) for k, v in out["fits"].items()},
                      "frozen_losses": {k: (round(v["loss"], 4) if v.get("loss") else None) for k, v in out["frozen_grid"].items()},
                      "LR_vs_full": {k: round(v, 3) for k, v in out.get("likelihood_ratio_vs_full", {}).items()}}, indent=1))


if __name__ == "__main__":
    cmd = sys.argv[1]
    if cmd == "lock":
        check(code=False); (HERE / "C25TG_CODE.sha256").write_text(code_hash() + "  c25tg code\n"); print("locked", code_hash())
    elif cmd == "run":
        run()
    else:
        summary()
