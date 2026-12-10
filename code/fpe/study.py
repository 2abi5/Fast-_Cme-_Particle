#!/usr/bin/env python
"""Synthetic study of FPE_RULES.md: does a per-row footpoint error manufacture a far component or a cusp,
and do the extent / reach intervals cover the truth?  (simulation only)

    python -I study.py practice                 seeds 26900-26906, 4 replicates each
    python -I study.py confirm                  the counted run (needs FPE_CODE.sha256)
    python -I study.py summary practice|confirm  (confirm writes study_confirm_summary.json when complete)
GPUs: FPE_GPUS (default 2,3,4,5,6,7) x FPE_PER_GPU workers (default 1).  Rows go to
rows_<phase>_<codehash>.jsonl and a rerun resumes from them (errored data sets run again)."""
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
TAIL = HERE.parent / "tail"
ROBUST = HERE.parent / "robust"
ROOT = HERE.parents[1]
CODE = [HERE / f for f in ("fpe_model.py", "study.py", "real_fpe.py", "test_fpe.py")] + [
    TAIL / f for f in ("tail_model.py", "gate_tail.py", "scenarios.json", "real_tail_result.json")] + [
    ROBUST / "robust_model.py",
    HERE.parent / "v2" / "model.py", HERE.parent / "v2" / "gate.py", HERE.parent / "v2" / "real_data.py",
    HERE.parent / "model.py", ROOT / "rows.npz", ROOT / "ml_venue" / "real_values.npz"]

LR_THRESHOLD = 5.038514132376918  # tail/gate_confirm_summary.json, counted S0 95th percentile
QS = (0.5, 0.1, 0.01, 1e-3, 1e-4)
THRESHOLD = math.log(0.1)
SLOW = (-1.114237, 492.4138)   # (z mean, mean CME speed) of the slowest third
FAST = (1.078178, 1474.3611)   # fastest third
DRAWS, DRAW_SEED = 20000, 26100
REACH_PARTS = ("full", "level_only", "core_only_change", "floor_only")
# scenario -> (far-component truth, footpoint-error sd, seed, counted replicates, model G too)
SCEN = {"F0": ("none", 0.0, 26000, 60, True), "F10": ("none", 10.0, 26001, 60, True),
        "F20": ("none", 20.0, 26002, 100, True), "F30": ("none", 30.0, 26003, 60, True),
        "R0": ("real", 0.0, 26004, 100, False), "R20": ("real", 20.0, 26005, 60, False),
        "H0": ("const", 0.0, 26006, 60, False)}
PRACTICE_SEED = {n: 26900 + i for i, n in enumerate(SCEN)}
PRACTICE_REPS = 4


def code_hash():
    h = hashlib.sha256()
    for f in CODE:
        h.update(f.read_bytes())
    return h.hexdigest()


def check_rules():
    if hashlib.sha256((HERE / "FPE_RULES.md").read_bytes()).hexdigest() != (HERE / "FPE_RULES.sha256").read_text().split()[0]:
        raise SystemExit("FPE_RULES.md changed")


def truth(kind, theta_v2):
    """The 15-parameter model-T truth of a scenario."""
    if kind == "real":
        return np.array(json.loads((TAIL / "real_tail_result.json").read_text())["primary"]["theta"], float)
    sys.path.insert(0, str(TAIL))
    import gate_tail  # noqa: E402  (frozen; only its truth table is used)
    return gate_tail.truth({"none": "S0", "const": "S1"}[kind], theta_v2)


def quantities(theta, cov=None, free=None, rng=None, variant="T"):
    """Extent ladder, reach and the reach decomposition at one theta, with intervals when cov is given."""
    import fpe_model as fm
    point = np.atleast_2d(np.asarray(theta, float))
    sample = fm.draws(theta, cov, free, DRAWS, rng, variant) if cov is not None else None

    def both(fn):
        return fn(point), (fn(sample) if sample is not None else None)

    out = {"extent": {}, "reach": {}, "reach_diff": {}}
    for q in QS:
        key = f"{q:g}"
        entry = {}
        for name, z in (("slow", SLOW[0]), ("fast", FAST[0])):
            p, s = both(lambda th, z=z, q=q: fm.extent(th, z, q)[0])
            c = fm.extent(point, z, q)[1][0]
            entry[name] = {"deg": float(p[0]), "ci": fm.interval(s) if s is not None else None, "censored": bool(c)}
        ratio_p = entry["fast"]["deg"] / entry["slow"]["deg"] if entry["slow"]["deg"] > 0 else None
        if sample is not None:
            rs = fm.extent(sample, SLOW[0], q)[0]
            rf = fm.extent(sample, FAST[0], q)[0]
            entry["ratio_ci"] = fm.interval(np.where(rs > 0, rf / np.where(rs > 0, rs, 1.0), np.nan))
            entry["diff_ci"] = fm.interval(rf - rs)
        entry["ratio"] = ratio_p
        entry["diff"] = entry["fast"]["deg"] - entry["slow"]["deg"]
        out["extent"][key] = entry
    parts_p = fm.reach_parts(point, THRESHOLD, SLOW, FAST)
    parts_s = fm.reach_parts(sample, THRESHOLD, SLOW, FAST) if sample is not None else None
    for name, p in parts_p.items():
        out["reach"][name] = {"deg": float(p["deg"][0]), "censored": bool(p["censored"][0]),
                              "peak_below": bool(p["peak_below"][0]),
                              "ci": fm.interval(parts_s[name]["deg"]) if parts_s else None}
    for name in REACH_PARTS:
        out["reach_diff"][name] = {"deg": float(parts_p[name]["minus_slow"][0]),
                                   "ci": fm.interval(parts_s[name]["minus_slow"]) if parts_s else None}
    return out


_S = {}


def _pick(queue):
    import torch
    gpu = queue.get()
    _S["device"] = torch.device(f"cuda:{gpu}") if gpu is not None else torch.device("cpu")


def _setup():
    if "part" in _S:
        return _S
    sys.path.insert(0, str(TAIL))
    sys.path.insert(0, str(ROBUST))
    import torch
    import fpe_model as fm
    import tail_model as tm
    import test_tail, gate, real_data
    plan, theta_v2 = test_tail.real_inputs()
    inputs = plan["primary"]
    data, _ = real_data.estimator_inputs(inputs)
    _S.update(torch=torch, fm=fm, tm=tm, gate=gate, real_data=real_data, part=inputs["geo"], theta_v2=theta_v2,
              limit=data["limit"].cpu().numpy())
    return _S


def one(job):
    name, seed, rep = job
    start = time.time()
    try:
        S = _setup()
        fm, tm, gate, rd, device = S["fm"], S["tm"], S["gate"], S["real_data"], S["device"]
        kind, sigma, _, _, want_g = SCEN[name]
        th_true = truth(kind, S["theta_v2"])
        rng = np.random.default_rng([seed, rep])
        geo_true = fm.perturb(S["part"], sigma, rng)
        Y, D, K = tm.simulate(geo_true, S["limit"], th_true, rng, 1, "T")
        keep = K[0][S["part"]["event"]]
        part, y, det = S["part"], Y[0], D[0]           # fitted with the NOMINAL shift
        if not keep.all():
            part, y, det, _ = rd.subset(part, y, det, keep)
        data = gate.tensors(part, y, det)
        data, fine = tm.v2.on_device(data, gate.integration_grid(), device)
        rough = tuple(g.to(device) for g in gate.start_grid())
        r = tm.estimate(data, rough, fine, "T", with_v2_fine=True)
        theta, se = r["theta"], r["se"]
        valid = bool(r["converged"] and not r["problem_bounds"])
        tail_free = bool(theta[12] > tm.bounds("T")[12][0] + 1e-6)
        lr = 2.0 * (r["v2_fine_loss"] - r["loss"])
        cov, free = fm.sandwich_cov(theta, data, fine, "T")
        q = quantities(theta, cov, free, np.random.default_rng([DRAW_SEED, seed, rep]))
        row = {"scenario": name, "seed": seed, "replicate": rep, "sigma": sigma, "kind": kind,
               "theta": theta.tolist(), "se": se.tolist(), "loss": r["loss"], "v2_fine_loss": r["v2_fine_loss"],
               "converged": bool(r["converged"]), "problem_bounds": r["problem_bounds"],
               "harmless_bounds": r["harmless_bounds"], "valid": valid, "LR": lr, "t0_free": tail_free,
               "far_component_present": bool(valid and tail_free and lr > LR_THRESHOLD),
               "t1_declared_positive": bool(valid and tail_free and se[13] > 0 and theta[13] / se[13] > 1.96),
               "s1_declared_positive": bool(valid and se[3] > 0 and theta[3] / se[3] > 1.96),
               "detection_share": float(det.mean()), "dropped": int((~K[0]).sum())} | q
        if want_g:
            import robust_model as rm
            g = rm.estimate_g(gate.tensors(part, y, det), device)
            row["model_g"] = {k: g[k] for k in ("p", "se_log_p", "s1", "se_s1", "valid", "converged", "loss")}
        row.update(seconds=time.time() - start, error=None)
    except Exception as e:
        row = {"scenario": name, "seed": seed, "replicate": rep, "error": repr(e),
               "trace": traceback.format_exc()[-1200:], "seconds": time.time() - start}
    return row


def store(phase):
    return HERE / f"rows_{phase}_{code_hash()[:12]}.jsonl"


def plan_for(phase):
    if phase == "confirm":
        return {n: (v[2], v[3]) for n, v in SCEN.items()}
    return {n: (PRACTICE_SEED[n], PRACTICE_REPS) for n in SCEN}


def run(phase):
    check_rules()
    if phase == "confirm" and (HERE / "FPE_CODE.sha256").read_text().split()[0] != code_hash():
        raise SystemExit("code differs from FPE_CODE.sha256")
    plan = plan_for(phase)
    path = store(phase)
    done = set()
    if path.exists():
        for line in path.read_text().splitlines():
            r = json.loads(line)
            if not r.get("error"):
                done.add((r["scenario"], r["replicate"]))
    jobs = [(n, plan[n][0], i) for i in range(max(v[1] for v in plan.values())) for n in SCEN
            if i < plan[n][1] and (n, i) not in done]
    gpus = [int(g) for g in os.environ.get("FPE_GPUS", "2,3,4,5,6,7").split(",") if g]
    per = int(os.environ.get("FPE_PER_GPU", "1"))
    ctx = get_context("spawn")
    queue = ctx.Queue()
    for g in gpus * per:
        queue.put(g)
    print(f"{phase}: {len(jobs)} data sets, {len(done)} done, store {path.name}, GPUs {gpus} x {per}", flush=True)
    with ctx.Pool(len(gpus) * per, initializer=_pick, initargs=(queue,)) as pool, path.open("a") as out:
        for k, row in enumerate(pool.imap_unordered(one, jobs), 1):
            out.write(json.dumps(row) + "\n")
            out.flush()
            if k % 5 == 0 or row.get("error"):
                print(time.strftime("%H:%M:%S"), k, "/", len(jobs), row["scenario"], row["replicate"],
                      "error " + row["error"] if row.get("error") else f"{row['seconds']:.0f}s", flush=True)
    print("finished", phase, flush=True)


def _q(values, qs=(0.025, 0.5, 0.975)):
    v = [x for x in values if x is not None and np.isfinite(x)]
    return [float(x) for x in np.quantile(v, qs)] if v else None


def _covered(rows, getter, truth_value):
    """Share of data sets whose interval covers the truth (data sets without an interval count as not covering)."""
    hits = []
    for r in rows:
        ci = getter(r)
        hits.append(bool(ci and ci[0] <= truth_value <= ci[1]))
    return float(np.mean(hits)) if hits else None


def _k_factor(entries, key, key_ci="ci", log=False):
    """max(1, SD of the point estimates / (median half-width / 1.96)); on the log scale for a ratio."""
    import math as _m
    pts, half = [], []
    for e in entries:
        v, ci = e.get(key), e.get(key_ci)
        if v is None or not ci or not all(np.isfinite(x) for x in ci) or (log and (v <= 0 or ci[0] <= 0)):
            continue
        pts.append(_m.log(v) if log else v)
        half.append(((_m.log(ci[1]) - _m.log(ci[0])) if log else (ci[1] - ci[0])) / 2.0)
    if len(pts) < 5 or not np.median(half) > 0:
        return None
    return float(max(1.0, np.std(pts, ddof=1) / (np.median(half) / 1.96)))


def summary(phase, path=None):
    if phase == "confirm" and path is not None and Path(path).resolve() != store("confirm").resolve():
        raise SystemExit("the counted summary is computed from store('confirm') only")
    plan = plan_for(phase)
    path = Path(path or store(phase))
    latest = {}
    for line in path.read_text().splitlines():
        r = json.loads(line)
        key = (r["scenario"], r["replicate"])
        if key not in latest or latest[key].get("error"):
            latest[key] = r
    S = {}
    sys.path.insert(0, str(TAIL))
    import test_tail
    _, theta_v2 = test_tail.real_inputs()
    out = {"phase": phase, "code": code_hash(), "store": path.name, "lr_threshold": LR_THRESHOLD,
           "threshold_ln_I": THRESHOLD, "draws": DRAWS, "scenarios": {}}
    complete = True
    for name, (kind, sigma, seed, reps, want_g) in SCEN.items():
        rows = [r for r in latest.values() if r["scenario"] == name]
        ok = [r for r in rows if not r.get("error")]
        total = plan[name][1]
        complete &= len(ok) >= total
        th_true = truth(kind, theta_v2)
        tq = quantities(th_true)
        valid = [r for r in ok if r["valid"]]
        free = [r for r in valid if r["t0_free"]]
        entry = {"kind": kind, "sigma": sigma, "data_sets": len(rows), "finished": len(ok), "planned": total,
                 "errors": len(rows) - len(ok),
                 "valid_share": len(valid) / total if total else None,
                 "far_component_declared": sum(r["far_component_present"] for r in ok) / total if total else None,
                 "t1_declared_positive": sum(r["t1_declared_positive"] for r in ok) / total if total else None,
                 "s1_declared_positive": sum(r["s1_declared_positive"] for r in ok) / total if total else None,
                 "t0_q": _q([r["theta"][12] for r in valid]), "t1_q": _q([r["theta"][13] for r in free]),
                 "W_deg_q": _q([math.exp(r["theta"][14]) for r in free]),
                 "s1_q": _q([r["theta"][3] for r in valid]),
                 "core_ratio_q": _q([math.exp(r["theta"][3] * 2.192415) for r in valid]),
                 "LR_q": _q([r["LR"] for r in ok]),
                 "detection_share_q": _q([r["detection_share"] for r in ok]),
                 "median_seconds": float(np.median([r["seconds"] for r in rows])) if rows else None,
                 "problem_bounds_seen": sorted({tuple(b) for r in ok for b in r["problem_bounds"]}.__iter__(), key=str),
                 "truth": {"extent_ratio": {k: v["ratio"] for k, v in tq["extent"].items()},
                           "reach_diff": {k: v["deg"] for k, v in tq["reach_diff"].items()},
                           "reach_slow": tq["reach"]["slow"]["deg"]}}
        for part in REACH_PARTS:
            entry[f"reach_diff_{part}_q"] = _q([r["reach_diff"][part]["deg"] for r in valid])
            entry[f"reach_diff_{part}_coverage"] = _covered(valid, lambda r, p=part: r["reach_diff"][p]["ci"],
                                                            tq["reach_diff"][part]["deg"])
        entry["k_reach_diff_full"] = _k_factor([r["reach_diff"]["full"] for r in valid], "deg")
        entry["k_extent_ratio_0.01"] = _k_factor([r["extent"]["0.01"] for r in valid], "ratio", key_ci="ratio_ci",
                                                 log=True)
        for q in QS:
            k = f"{q:g}"
            entry[f"extent_ratio_{k}_q"] = _q([r["extent"][k]["ratio"] for r in valid])
            entry[f"extent_ratio_{k}_coverage"] = _covered(valid, lambda r, k=k: r["extent"][k].get("ratio_ci"),
                                                           tq["extent"][k]["ratio"])
            entry[f"extent_censored_fast_{k}"] = (sum(r["extent"][k]["fast"]["censored"] for r in valid) / len(valid)
                                                  if valid else None)
        if want_g:
            gs = [r["model_g"] for r in ok if r.get("model_g")]
            good = [g for g in gs if g["valid"]]
            entry["model_g"] = {"fits": len(gs), "valid_share": len(good) / len(gs) if gs else None,
                                "p_q": _q([g["p"] for g in good]), "s1_q": _q([g["s1"] for g in good])}
        out["scenarios"][name] = entry
    sc = out["scenarios"]
    if all(sc[n]["finished"] for n in SCEN):
        out["X1_validity"] = bool(all(sc[n]["valid_share"] is not None and sc[n]["valid_share"] >= 0.95 for n in SCEN))
        cov = {n: sc[n]["reach_diff_full_coverage"] for n in ("F0", "R0")}
        out["X2_coverage"] = bool(all(c is not None and c >= 0.85 for c in cov.values()))  # rev. 1: reading only
        out["X2_coverage_values"] = cov
        out["k_factors"] = {"reach_diff_full": max([sc[n]["k_reach_diff_full"] for n in ("F0", "R0")
                                                    if sc[n]["k_reach_diff_full"] is not None], default=None),
                            "extent_ratio_0.01": max([sc[n]["k_extent_ratio_0.01"] for n in ("F0", "R0")
                                                      if sc[n]["k_extent_ratio_0.01"] is not None], default=None)}
        out["X3_artefact_rate"] = {n: sc[n]["far_component_declared"] for n in ("F0", "F10", "F20", "F30")}
        out["X3_far_component_may_be_called_detected"] = bool(sc["F20"]["far_component_declared"] is not None
                                                              and sc["F20"]["far_component_declared"] <= 0.15)
        out["X3_robust_to_30_deg"] = bool(sc["F30"]["far_component_declared"] is not None
                                          and sc["F30"]["far_component_declared"] <= 0.15)
        out["X4_t1_artefact_rate"] = {n: sc[n]["t1_declared_positive"] for n in ("F10", "F20", "F30")}
        out["X5_p_median"] = {n: (sc[n]["model_g"]["p_q"][1] if sc[n].get("model_g") and sc[n]["model_g"]["p_q"] else None)
                              for n in ("F0", "F10", "F20", "F30")}
        out["X5_footpoint_errors_make_the_cusp"] = bool(out["X5_p_median"].get("F20") is not None
                                                        and out["X5_p_median"]["F20"] <= 1.5)
        worst = min([c for c in cov.values() if c is not None], default=None)
        out["X6_worst_coverage"] = worst
        out["X6_interval_label"] = ("calibrated" if worst is not None and worst >= 0.92 else
                                    "approximate" if worst is not None and worst >= 0.85 else "not calibrated")
        out["X7_R20_minus_R0"] = {k: (None if sc["R20"].get(k) is None or sc["R0"].get(k) is None else
                                      sc["R20"][k][1] - sc["R0"][k][1])
                                  for k in ("t0_q", "t1_q", "W_deg_q", "s1_q", "reach_diff_full_q")}
    out["complete"] = bool(complete)
    out["stop"] = not (complete and out.get("X1_validity"))  # rules rev. 1: X1 is the only stop rule
    if not complete:
        out["incomplete"] = {n: f"{sc[n]['finished']}/{sc[n]['planned']}" for n in SCEN
                             if sc[n]["finished"] < sc[n]["planned"]}
    return out


if __name__ == "__main__":
    mode = sys.argv[1]
    if mode == "summary":
        res = summary(sys.argv[2], sys.argv[3] if len(sys.argv) > 3 else None)
        print(json.dumps(res, indent=1))
        if sys.argv[2] == "confirm" and res["complete"]:
            (HERE / "study_confirm_summary.json").write_text(json.dumps(res, indent=2))
    else:
        run(mode)
