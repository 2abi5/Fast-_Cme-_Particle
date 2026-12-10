#!/usr/bin/env python
"""Synthetic check for model T.  Rules: TAIL_RULES.md (hashed).
    CUDA_VISIBLE_DEVICES=7 python -I gate_tail.py dev        # practice seeds 22900-22904, 8 replicates each
    CUDA_VISIBLE_DEVICES=7 python -I gate_tail.py confirm    # the counted run (needs TAIL_CODE.sha256)
    python -I gate_tail.py summary dev|confirm
Rows go to rows_<phase>_<codehash>.jsonl and the run resumes from them."""
import hashlib, json, math, os, sys, time, traceback
from multiprocessing import get_context
from pathlib import Path
import numpy as np

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE))
WORKERS = int(os.environ.get("TAIL_WORKERS", "2"))
CODE = [HERE / "tail_model.py", HERE / "gate_tail.py", HERE / "scenarios.json", HERE / "test_tail.py", HERE / "real_tail.py",
        HERE.parent / "v2" / "model.py", HERE.parent / "v2" / "gate.py", HERE.parent / "v2" / "real_data.py",
        HERE.parent / "model.py", HERE.parents[1] / "rows.npz", HERE.parents[1] / "ml_venue" / "real_values.npz"]
SCENARIOS = ("S0", "S1", "P1", "S2", "P0")
COUNTED = {"S0": (22000, 100), "S1": (22001, 100), "P1": (22002, 100), "S2": (22003, 100), "P0": (22004, 60)}
DEV = {k: (22900 + i, 8) for i, k in enumerate(SCENARIOS)}
DEV2 = {k: (22910 + i, 6) for i, k in enumerate(SCENARIOS)}  # practice 2, after rules revision 1


def code_hash():
    h = hashlib.sha256()
    for f in CODE:
        h.update(f.read_bytes())
    return h.hexdigest()


def check_rules():
    if hashlib.sha256((HERE / "TAIL_RULES.md").read_bytes()).hexdigest() != (HERE / "TAIL_RULES.sha256").read_text().split()[0]:
        raise SystemExit("rules changed")


def truth(name, theta):
    """15-parameter model-T truth for a scenario; S0 and S2 have no far component (t0 = -60)."""
    sc = json.loads((HERE / "scenarios.json").read_text())
    th = np.concatenate([theta, [-60.0, 0.0, math.log(120.0)]])
    th[3] = 0.0
    if name == "S2":
        th[3] = math.log(1.5) / 2.192
    pick = {"S1": sc["S1"], "P1": sc["P1_big"], "P0": sc["P0_calibrated"]}.get(name)
    if pick:
        th[0], th[12], th[13], th[14] = pick["a0"], pick["t0"], pick["t1"], math.log(sc["W_deg"])
    return th


_STATE = {}


def _setup():
    import torch, tail_model as tm, test_tail, gate, real_data
    plan, theta = test_tail.real_inputs()
    inputs = plan["primary"]
    data, _ = real_data.estimator_inputs(inputs)
    _STATE.update(torch=torch, tm=tm, gate=gate, part=inputs["geo"], limit=data["limit"].cpu().numpy(), theta=theta,
                  device=torch.device("cuda:0" if torch.cuda.is_available() else "cpu"))


def one(job):
    """One replicate.  Out-of-memory errors (another job on the GPU) are retried; they say nothing about the estimator."""
    for attempt in range(6):
        row = _one(job)
        if not row.get("error") or "out of memory" not in row["error"]:
            return row | {"attempts": attempt + 1}
        _STATE["torch"].cuda.empty_cache()
        time.sleep(120)
    return row | {"attempts": 6}


def _one(job):
    name, seed, rep = job
    if not _STATE:
        _setup()
    S = _STATE
    torch, tm, gate = S["torch"], S["tm"], S["gate"]
    start = time.time()
    th = truth(name, S["theta"])
    try:
        Y, D, K = tm.simulate(S["part"], S["limit"], th, np.random.default_rng([seed, rep]), 1, "T")
        keep = K[0][S["part"]["event"]]
        part, y, det = S["part"], Y[0], D[0]
        if not keep.all():  # eruptions the catalog would never contain are left out, as in gate.simulate
            import real_data
            part, y, det, _ = real_data.subset(part, y, det, keep)
        data = gate.tensors(part, y, det)
        data, fine = tm.v2.on_device(data, gate.integration_grid(), S["device"])
        rough = tuple(g.to(S["device"]) for g in gate.start_grid())
        r = tm.estimate(data, rough, fine, "T", with_v2_fine=True)
        row = {"scenario": name, "seed": seed, "replicate": rep, "theta": r["theta"].tolist(), "se": r["se"].tolist(),
               "loss": r["loss"], "converged": r["converged"], "problem_bounds": r["problem_bounds"],
               "harmless_bounds": r["harmless_bounds"], "rough_losses": r["rough_losses"],
               "v2_fine_loss": r["v2_fine_loss"], "v2_fine_converged": r["v2_fine_converged"],
               "detection_share": float(det.mean()), "dropped": int((~K[0]).sum()), "seconds": time.time() - start, "error": None}
    except Exception as e:  # recorded, counted as not valid
        row = {"scenario": name, "seed": seed, "replicate": rep, "error": repr(e), "trace": traceback.format_exc()[-800:],
               "seconds": time.time() - start}
    return row


def store(phase):
    return HERE / f"rows_{phase}_{code_hash()[:12]}.jsonl"


def run(phase):
    check_rules()
    plan = {"dev": DEV, "dev2": DEV2}.get(phase, COUNTED)
    if phase == "confirm":
        lock = (HERE / "TAIL_CODE.sha256").read_text().split()[0]
        if lock != code_hash():
            raise SystemExit("code differs from TAIL_CODE.sha256")
    path = store(phase)
    done = set()
    if path.exists():
        for line in path.read_text().splitlines():
            r = json.loads(line)
            if not r.get("error"):  # a replicate that crashed is run again on resume
                done.add((r["scenario"], r["replicate"]))
    jobs = [(n, plan[n][0], i) for i in range(max(v[1] for v in plan.values())) for n in SCENARIOS
            if i < plan[n][1] and (n, i) not in done]
    print(f"{phase}: {len(jobs)} jobs to run, {len(done)} done, store {path.name}", flush=True)
    with get_context("spawn").Pool(WORKERS) as pool, path.open("a") as out:
        for k, row in enumerate(pool.imap_unordered(one, jobs), 1):
            out.write(json.dumps(row) + "\n")
            out.flush()
            if k % 10 == 0 or row.get("error"):
                print(time.strftime("%H:%M:%S"), k, "/", len(jobs), row["scenario"], row["replicate"],
                      "error " + row["error"] if row.get("error") else f"{row['seconds']:.0f}s", flush=True)
    print("finished", phase, flush=True)


def summary(phase, path=None):
    import tail_model as tm
    names = tm.NAMES["T"]
    i = {n: names.index(n) for n in ("s1", "t0", "t1", "log_W")}
    rows = [json.loads(l) for l in Path(path or store(phase)).read_text().splitlines()]
    latest = {}  # one row per replicate: the row without an error if there is one, else the last attempt
    for r in rows:
        key = (r["scenario"], r["replicate"])
        if key not in latest or latest[key].get("error"):
            latest[key] = r
    by = {}
    for r in latest.values():
        by.setdefault(r["scenario"], []).append(r)
    s0 = [r for r in by.get("S0", []) if not r.get("error")]
    lr0 = [2 * (r["v2_fine_loss"] - r["loss"]) for r in s0]
    threshold = float(np.quantile(lr0, 0.95)) if lr0 else float("nan")
    out = {"phase": phase, "lr_threshold_S0_95": threshold, "scenarios": {}}
    for name in SCENARIOS:
        rs = by.get(name, [])
        ok = [r for r in rs if not r.get("error")]
        valid = [r for r in ok if r["converged"] and not r["problem_bounds"]]
        def has_tail(r):
            return r["theta"][i["t0"]] > tm.bounds("T")[12][0] + 1e-6
        def t1_pos(r):
            return has_tail(r) and r["se"][i["t1"]] > 0 and r["theta"][i["t1"]] / r["se"][i["t1"]] > 1.96
        def s1_pos(r):
            return r["se"][i["s1"]] > 0 and r["theta"][i["s1"]] / r["se"][i["s1"]] > 1.96
        def present(r):
            return has_tail(r) and 2 * (r["v2_fine_loss"] - r["loss"]) > threshold
        n = len(rs)
        q = lambda key: [float(x) for x in np.quantile([r["theta"][i[key]] for r in valid], [0.025, 0.5, 0.975])] if valid else None
        out["scenarios"][name] = {
            "replicates": n, "errors": n - len(ok), "valid_share": len(valid) / n if n else None,
            "t1_declared_positive": sum(t1_pos(r) for r in valid) / n if n else None,
            "s1_declared_positive": sum(s1_pos(r) for r in valid) / n if n else None,
            "far_component_present": sum(present(r) for r in valid) / n if n else None,
            "t0_at_lower_bound": sum(not has_tail(r) for r in valid) / n if n else None,
            "t1_q": q("t1"), "s1_q": q("s1"), "t0_q": q("t0"), "W_deg_q": [math.exp(x) for x in q("log_W")] if valid else None,
            "problem_bounds_seen": sorted({str(b) for r in ok for b in r["problem_bounds"]}),
            "median_seconds": float(np.median([r["seconds"] for r in rs])) if rs else None}
    sc = out["scenarios"]
    def get(name, key):
        return sc.get(name, {}).get(key)
    if all(get(n, "replicates") for n in SCENARIOS[:4]):
        out["G1_size"] = bool(get("S0", "t1_declared_positive") <= 0.08 and get("S1", "t1_declared_positive") <= 0.08)
        out["G2_validity"] = bool(all(get(n, "valid_share") >= 0.95 for n in SCENARIOS))
        out["G3_power"] = bool(get("P1", "t1_declared_positive") >= 0.80)
        out["G4_tail_not_from_core"] = bool(get("S2", "t1_declared_positive") <= 0.15)
        out["G5_core_not_from_tail"] = bool(get("P1", "s1_declared_positive") <= 0.10)
        out["stop"] = not (out["G1_size"] and out["G2_validity"])
    return out


if __name__ == "__main__":
    mode = sys.argv[1]
    if mode == "summary":
        res = summary(sys.argv[2])
        print(json.dumps(res, indent=1))
        if sys.argv[2] == "confirm":
            (HERE / "gate_confirm_summary.json").write_text(json.dumps(res, indent=2))
    else:
        run(mode)
