#!/usr/bin/env python
"""The counted synthetic study of C25T_RULES.md re-run on the resolved grid G1.  Rules: C25TS_RULES.md.

A copy of ../c25t/study.py whose only substantive change is the integration grid of every fit: G1_NODES
(45, 61, 45), the grid stage c25tg used for the real fit, in place of gate.integration_grid() (23, 61, 45).
The design, truths, detection limits (../c25t/calib.json, reused byte-identical), seeds, counts, estimator,
start grid, summary rule, stop rules and reading rules are those of the counted stage.  DIFF.txt holds the
full diff against that file.  `calibrate` is refused here: the calibration is reused, not re-run.

    python -I study_g1.py practice                           seeds 24900-24903, 5 data sets each (not reportable)
    python -I study_g1.py confirm                            the counted run (needs C25TS_CODE.sha256)
    python -I study_g1.py summary practice|confirm [rows]    (confirm writes study_g1_confirm_summary.json)
GPUs: C25TS_GPUS (default 1,2,3,4,6,7) x C25TS_PER_GPU workers (default 1).  Rows go to
rows_g1_<phase>_<codehash>.jsonl and a rerun resumes from them (errored data sets run again)."""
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
C25T = HERE.parent / "c25t"
sys.path.insert(0, str(C25T))
ROOT = HERE.parents[1]
C25 = HERE.parent / "c25"
INV = ROOT.parent / "parker_multisc_inventory"
CODE = [HERE / f for f in ("study_g1.py", "C25TS_RULES.md", "DIFF.txt")] + [
    C25T / f for f in ("c25t_model.py", "study.py", "real_c25t.py", "test_c25t.py", "calib.json")] + [
    C25 / f for f in ("c25_model.py", "c25_inputs.py", "c25_real_result.json", "data/sep-sc25.csv")] + [
    HERE.parent / "tail" / "real_tail_result.json", HERE.parent / "tail" / "tail_model.py",
    HERE.parent / "v2" / "model.py", HERE.parent / "v2" / "gate.py", HERE.parent / "v2" / "real_data.py", HERE.parent / "model.py",
    ROOT / "rows.npz", ROOT / "ml_venue" / "real_values.npz", INV / "observations.csv", INV / "data" / "serpentine_observers.csv"]
G1_NODES = (45, 61, 45)  # the one change of this stage (C25TS_RULES.md, "The one change")
SCENARIOS = ("E1", "E2", "E3", "E4")
S1L, T1 = 0.159, 1.603  # C25 real s1_late estimate; tail real t1 estimate (rounded as in the rules)
TRUTH = {"E1": (0.0, 0.0), "E2": (S1L, 0.0), "E3": (0.0, T1), "E4": (S1L, T1)}
FAR_T0, FAR_W = -9.977, 600.0
COUNTED = {"E1": (24000, 100), "E2": (24001, 60), "E3": (24002, 60), "E4": (24003, 60)}
PRACTICE = {k: (24900 + i, 5) for i, k in enumerate(SCENARIOS)}
ALSO_C25 = ("E1", "E3")
TARGET = {3: 19 / 32, 4: 19 / 26}  # real eligible-row detection shares (C25 stage 2)


def code_hash():
    h = hashlib.sha256()
    for f in CODE:
        h.update(f.read_bytes())
    return h.hexdigest()


def check_rules():
    for folder, name in ((HERE, "C25TS_RULES"), (C25T, "C25T_RULES")):
        if hashlib.sha256((folder / f"{name}.md").read_bytes()).hexdigest() != (folder / f"{name}.sha256").read_text().split()[0]:
            raise SystemExit(f"{name}.md changed")


def truth(name):
    import c25t_model as m
    th = np.array(json.loads((C25 / "c25_real_result.json").read_text())["primary"]["theta"])
    th[m.c25.I["s1e"]] = 0.0
    th[m.c25.I["s1l"]] = TRUTH[name][0]
    return np.concatenate([th, [FAR_T0, TRUTH[name][1], math.log(FAR_W)]])


def design():
    import c25_inputs as ci
    import c25t_model as m
    geo, y, det = ci.primary()
    data = m.build(geo, y, det)
    return {"geo": geo, "y": y, "det": det, "limit": data["limit"].numpy(), "added": ci.added_geometry(geo)}


def calibrate():  # refused by this stage (see __main__); kept so the file stays a copy of study.py
    """Constant SolO and PSP limits per scenario: analytic P(detected | in sample) averaged over the eligible rows of
    each spacecraft equals the real share (bisection, rough grid, CPU)."""
    import c25t_model as m
    d = design()
    grid = m.gate.start_grid()
    n, added = d["geo"]["event"].size, d["added"]
    out = {}
    for name in SCENARIOS:
        th = truth(name)
        limits = {}
        for craft, target in TARGET.items():
            mine = added["craft"] == craft
            low, high = -20.0, 20.0
            for _ in range(30):
                mid = (low + high) / 2
                data = m.build(d["geo"], d["y"], d["det"], added, np.zeros(added["event"].size),
                               np.zeros(added["event"].size, bool), np.full(added["event"].size, mid))
                share = m.detection_shares(th, data, grid)[n:][mine].mean()
                low, high = (mid, high) if share > target else (low, mid)
            limits[{3: "SolO", 4: "PSP"}[craft]] = (low + high) / 2
        out[name] = limits
        print(name, {k: round(v, 3) for k, v in limits.items()}, flush=True)
    (HERE / "calib.json").write_text(json.dumps({"note": "SolO/PSP limits (ln I / UNIT) per scenario; targets: real "
                                                 "eligible-row shares SolO 19/32, PSP 19/26", "limits": out}, indent=2))


def fine_grid():
    """G1: the resolved integration grid of this stage, built once per worker."""
    import c25t_model as m
    if "fine" not in _STATE:
        _STATE["fine"] = m.gate.even_grid(*G1_NODES)
    return _STATE["fine"]


_STATE = {}


def _pick(queue):
    import torch
    gpu = queue.get()
    _STATE["device"] = torch.device(f"cuda:{gpu}") if gpu is not None else torch.device("cpu")


def one(job):
    name, seed, rep = job
    start = time.time()
    try:
        import c25t_model as m
        if "geo" not in _STATE:
            _STATE.update(design())
            _STATE["calib"] = json.loads((C25T / "calib.json").read_text())["limits"]
        S, dev = _STATE, _STATE["device"]
        added = S["added"]
        lim = np.where(added["craft"] == 3, S["calib"][name]["SolO"], S["calib"][name]["PSP"])
        th = truth(name)
        y, det, ay, adet, akeep, kept = m.simulate(S["geo"], S["limit"], added, lim, th, np.random.default_rng([seed, rep]))
        a = m.subset_added(added, akeep)
        geo, y, det, a, ay, adet, alim = m.drop_eruptions(S["geo"], y, det, a, ay[akeep], adet[akeep], lim[akeep], kept)
        data = m.build(geo, y, det, a, ay, adet, np.where(adet, np.nan, alim))
        row = {"scenario": name, "seed": seed, "replicate": rep, "truth_s1_late": TRUTH[name][0], "truth_t1": TRUTH[name][1],
               "c25t": m.estimate(data, m.gate.start_grid(), fine_grid(), dev),
               "added_rows": int(a["event"].size), "added_detected": float(adet.mean()) if adet.size else None,
               "dropped": int((~kept).sum())}
        if name in ALSO_C25:
            r = m.c25.estimate(data, m.gate.start_grid(), fine_grid(), dev)
            row["c25"] = {k: r[k] for k in ("s1_late", "se_s1_late", "valid", "converged", "problem_bounds", "alpha")}
        row.update(seconds=time.time() - start, error=None)
    except Exception as e:  # recorded; rerun on resume
        row = {"scenario": name, "seed": seed, "replicate": rep, "error": repr(e), "trace": traceback.format_exc()[-1500:],
               "seconds": time.time() - start}
    return row


def store(phase):
    return HERE / f"rows_g1_{phase}_{code_hash()[:12]}.jsonl"


def run(phase):
    check_rules()
    plan = PRACTICE if phase == "practice" else COUNTED
    if phase == "confirm" and (HERE / "C25TS_CODE.sha256").read_text().split()[0] != code_hash():
        raise SystemExit("code differs from C25TS_CODE.sha256")
    path = store(phase)
    done = set()
    if path.exists():
        for line in path.read_text().splitlines():
            r = json.loads(line)
            if not r.get("error"):
                done.add((r["scenario"], r["replicate"]))
    jobs = [(n, plan[n][0], i) for i in range(max(v[1] for v in plan.values())) for n in SCENARIOS
            if i < plan[n][1] and (n, i) not in done]
    gpus = [int(g) for g in os.environ.get("C25TS_GPUS", "1,2,3,4,6,7").split(",") if g]
    per = int(os.environ.get("C25TS_PER_GPU", "1"))
    ctx = get_context("spawn")
    queue = ctx.Queue()
    for g in gpus * per:
        queue.put(g)
    print(f"{phase}: {len(jobs)} data sets to run, {len(done)} done, store {path.name}, GPUs {gpus} x {per}", flush=True)
    with ctx.Pool(len(gpus) * per, initializer=_pick, initargs=(queue,)) as pool, path.open("a") as out:
        for k, row in enumerate(pool.imap_unordered(one, jobs), 1):
            out.write(json.dumps(row) + "\n")
            out.flush()
            if k % 10 == 0 or row.get("error"):
                print(time.strftime("%H:%M:%S"), k, "/", len(jobs), row["scenario"], row["replicate"],
                      "error " + row["error"] if row.get("error") else f"{row['seconds']:.0f}s", flush=True)
    print("finished", phase, flush=True)


def _q(values, qs=(0.025, 0.5, 0.975)):
    v = [x for x in values if x is not None and np.isfinite(x)]
    return [float(x) for x in np.quantile(v, qs)] if v else None


def summary(phase, path=None):
    if phase == "confirm" and path is not None and Path(path).resolve() != store("confirm").resolve():
        raise SystemExit("the counted summary is computed from store('confirm') only")
    plan = PRACTICE if phase == "practice" else COUNTED
    path = Path(path or store(phase))
    latest = {}
    for line in path.read_text().splitlines():
        r = json.loads(line)
        key = (r["scenario"], r["replicate"])
        if key not in latest or latest[key].get("error"):
            latest[key] = r
    by = {n: [r for r in latest.values() if r["scenario"] == n] for n in SCENARIOS}
    complete = all(sum(not r.get("error") for r in by[n]) == plan[n][1] for n in SCENARIOS)

    def fits(n):
        return [r["c25t"] for r in by[n] if not r.get("error")]

    e1 = [f for f in fits("E1") if f["valid"]]
    zs = [f["z_s"] for f in e1 if f["z_s"] is not None]
    zt = [f["z_t"] for f in e1 if f["z_t"] is not None]
    c_s = float(max(1.96, np.quantile(zs, 0.95))) if zs else float("nan")
    c_t = float(max(1.96, np.quantile(zt, 0.95))) if zt else float("nan")
    s_est = [f["s1_late"] for f in e1 if f["z_s"] is not None]
    t_est = [f["t1"] for f in e1 if f["z_t"] is not None]
    k_s = float(max(1.0, np.std(s_est) / np.median([f["se_s1_late"] for f in e1 if f["z_s"] is not None]))) if s_est else float("nan")
    k_t = float(max(1.0, np.std(t_est) / np.median([f["se_t1"] for f in e1 if f["z_t"] is not None]))) if t_est else float("nan")

    def cls(f):
        if not f["valid"]:
            return "invalid"
        cs = f["z_s"] is not None and f["z_s"] > c_s
        ct = f["z_t"] is not None and f["z_t"] > c_t
        return "both" if cs and ct else "core only" if cs else "far only" if ct else "neither"

    import c25t_model as m
    out = {"phase": phase, "code": code_hash(), "store": path.name, "complete": bool(complete),
           "grid": {"nodes": list(G1_NODES), "coarse_nodes": list(m.gate.NODES), "stage": "c25ts"},
           "c_s": c_s, "c_t": c_t, "k_s": k_s, "k_t": k_t, "scenarios": {}}
    for n in SCENARIOS:
        fs, total = fits(n), len(by[n])
        valid = [f for f in fs if f["valid"]]
        classes = [cls(f) for f in fs] + ["error"] * (total - len(fs))
        table = {c: classes.count(c) / total if total else None for c in ("both", "core only", "far only", "neither", "invalid", "error")}
        core = sum(c in ("both", "core only") for c in classes) / total if total else None
        far = sum(c in ("both", "far only") for c in classes) / total if total else None
        free = [f for f in valid if not f["t0_low"]]
        est = {k: np.array([f["theta"][m.I[k]] for f in free]) for k in m.KEY}
        across = None
        if len(free) >= 5:
            mat = np.corrcoef(np.vstack([est[k] for k in m.KEY]))
            across = [[(float(x) if np.isfinite(x) else None) for x in row] for row in mat]
        within = None
        mats = [np.array(f["corr_key"], dtype=float) for f in free if f.get("corr_key")]
        if mats:
            within = [[(float(x) if np.isfinite(x) else None) for x in row] for row in np.nanmedian(np.stack(mats), axis=0)]
        entry = {"data_sets": total, "errors": total - len(fs), "valid_share": len(valid) / total if total else None,
                 "class_shares": table, "core_declared": core, "far_declared": far,
                 "t0_at_lower_bound": sum(f["t0_low"] for f in valid) / total if total else None,
                 "median_bias_s1_late": float(np.median([f["s1_late"] - TRUTH[n][0] for f in valid])) if valid else None,
                 "median_bias_t1": float(np.median([f["t1"] - TRUTH[n][1] for f in free])) if free else None,
                 "s1_late_q": _q([f["s1_late"] for f in valid]), "t1_q": _q([f["t1"] for f in free]),
                 "t0_q": _q([f["t0"] for f in valid]), "W_q": _q([f["W_deg"] for f in free]),
                 "median_se_s1_late": float(np.median([f["se_s1_late"] for f in valid])) if valid else None,
                 "median_se_t1": float(np.median([f["se_t1"] for f in free if f["z_t"] is not None])) if free else None,
                 "corr_names": list(m.KEY), "corr_across_data_sets": across, "corr_within_fit_median": within,
                 "problem_bounds_seen": sorted({b for f in fs for b in f["problem_bounds"]}),
                 "median_seconds": float(np.median([r["seconds"] for r in by[n]])) if by[n] else None}
        if n in ALSO_C25:
            c = [r["c25"] for r in by[n] if not r.get("error") and "c25" in r]
            entry["c25_declares_late_widening"] = (sum(f["valid"] and f["se_s1_late"] > 0 and f["s1_late"] / f["se_s1_late"] > 1.96
                                                       for f in c) / total) if total else None
            entry["c25_median_s1_late"] = float(np.median([f["s1_late"] for f in c])) if c else None
        out["scenarios"][n] = entry
    sc = out["scenarios"]
    if all(sc[n]["data_sets"] for n in SCENARIOS):
        out["S1_validity"] = bool(all(sc[n]["valid_share"] >= 0.95 for n in SCENARIOS))
        out["S2_bias"] = bool(all(sc[n]["median_bias_s1_late"] is not None and abs(sc[n]["median_bias_s1_late"]) <= 0.04
                                  for n in ("E1", "E3")))
        out["D1_core_power"] = bool(sc["E2"]["core_declared"] >= 0.80)
        out["D2_far_power"] = bool(sc["E3"]["far_declared"] >= 0.80)
        out["D3_far_not_read_as_core"] = bool(sc["E3"]["core_declared"] <= 0.15)
        out["D4_core_not_read_as_far"] = bool(sc["E2"]["far_declared"] <= 0.15)
    if complete:
        out["stop"] = not (out["S1_validity"] and out["S2_bias"])
    else:
        out["stop"] = True
        out["incomplete"] = {n: f"{sum(not r.get('error') for r in by[n])}/{plan[n][1]}" for n in SCENARIOS}
    return out


if __name__ == "__main__":
    mode = sys.argv[1]
    if mode == "calibrate":
        raise SystemExit("C25TS_RULES.md: the detection limits of ../c25t/calib.json are reused, not re-calibrated")
    elif mode == "summary":
        res = summary(sys.argv[2], sys.argv[3] if len(sys.argv) > 3 else None)
        print(json.dumps(res, indent=1))
        if sys.argv[2] == "confirm" and res["complete"]:
            (HERE / "study_g1_confirm_summary.json").write_text(json.dumps(res, indent=2))
    else:
        run(mode)
