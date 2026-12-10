"""perside calibration: E0 (symmetric model-T truth), E1 (the stored TEW truth), E20 (model-T truth with per-row
footpoint errors of 20 degrees), each estimated by the real_fpe.py chain (model T, then variant EW) at shift 0.0.
Rules: PERSIDE_RULES.md.  Usage: python calib_perside.py run E0|E1|E20   |   python calib_perside.py summary
GPUs: CALIB_GPUS (default 5,6,7), one worker each."""
from __future__ import annotations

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
import run_perside as rp  # noqa: E402  (puts fpe, tail, robust, c25, simx on the path)
fm, study, tm, test_tail, real_data = rp.fm, rp.study, rp.tm, rp.test_tail, rp.real_data
import simulate_x as sx  # noqa: E402
import gate  # noqa: E402

SCENARIOS = {"E0": {"reps": 60, "seed": 27400, "truth": "T", "sigma": 0.0}, "E1": {"reps": 60, "seed": 27401, "truth": "EW", "sigma": 0.0},
             "E20": {"reps": 30, "seed": 27402, "truth": "T", "sigma": 20.0}}
REP_DRAWS = 4000     # draws per replicate for the coverage intervals (the real run uses study.DRAWS)
_S = {}


def _pick(queue):
    import torch
    gpu = queue.get()
    _S["device"] = torch.device(f"cuda:{gpu}") if gpu is not None else torch.device("cpu")


def _setup():
    if "part" in _S:
        return _S
    import torch
    plan, _ = test_tail.real_inputs()
    inputs = plan["primary"]
    data, _ = real_data.estimator_inputs(inputs)
    stored = json.loads(rp.STORED.read_text())
    tail = json.loads((HERE.parents[1] / "paper_apj" / "results" / "tail_real_tail_result.json").read_text())["primary"]
    thT = np.asarray(tail["theta"], float)
    thEW = np.asarray(stored["TEW"]["best"]["theta"], float)
    _S.update(torch=torch, part=inputs["geo"], limit=data["limit"].cpu().numpy(), thT=thT, thEW=thEW,
              rough=tuple(g.to(_S["device"]) for g in gate.start_grid()))
    return _S


def _targets(theta16):
    """The truth values of the covered quantities (fastest third)."""
    bs = rp.between_sides(theta16, None, study.THRESHOLD)
    return {"reach_diff_fast": bs["reach_plus_minus_minus"]["fast"]["value"],
            "extent_ratio_1e-3_fast": bs["extent_ratio_plus_over_minus"]["fast"]["0.001"]["value"], "dt": float(theta16[15])}


def one(job):
    scen, rep = job
    start = time.time()
    try:
        S = _setup()
        torch, part, limit = S["torch"], S["part"], S["limit"]
        spec = SCENARIOS[scen]
        rng = np.random.default_rng([spec["seed"], rep])
        if spec["truth"] == "T":
            th15, lp, dt = sx.theta_from_T(S["thT"])
            truth16 = np.concatenate([S["thT"], [0.0]])
        else:
            th15, lp, dt = sx.theta_from_EW(S["thEW"])
            truth16 = S["thEW"].copy()
        geo_true = fm.perturb(part, spec["sigma"], rng) if spec["sigma"] else part
        y, det, kept = sx.simulate(geo_true, limit, th15, lp, dt, rng)
        g, yy, dd = part, y, det
        if not kept.all():
            g, yy, dd, _ = real_data.subset(part, y, det, kept[part["event"]])
        data = gate.tensors(g, yy, dd)
        data, fine = tm.v2.on_device(data, gate.integration_grid(), S["device"])
        base = tm.estimate(data, S["rough"], fine, "T", with_v2_fine=False)
        r = fm.estimate_ew(data, S["rough"], fine, base["theta"])
        theta = np.asarray(r["theta"], float)
        se = np.asarray(r["se"], float)
        row = {"job": [scen, rep], "scenario": scen, "rep": rep, "dropped": int((~kept).sum()), "theta": theta.tolist(), "se": se.tolist(),
               "loss": r["loss"], "T_loss": base["loss"], "LR": 2.0 * (base["loss"] - r["loss"]), "converged": r["converged"],
               "problem_bounds": r["problem_bounds"], "harmless_bounds": r["harmless_bounds"],
               "dt": float(theta[15]), "dt_se": float(se[15]), "dt_declared": bool(np.isfinite(se[15]) and se[15] > 0 and abs(theta[15] / se[15]) > 1.96),
               "logW_on_lower_bound": bool(theta[14] <= math.log(90.0) + 1e-6), "error": None}
        if scen == "E1":
            cov, free = fm.sandwich_cov(theta, data, fine, "EW")
            sample = fm.draws(theta, cov, free, REP_DRAWS, np.random.default_rng([spec["seed"] + 500, rep]), "EW")
            bs_p = rp.between_sides(theta, sample, study.THRESHOLD)
            tgt = _targets(truth16)
            est = {"reach_diff_fast": bs_p["reach_plus_minus_minus"]["fast"], "extent_ratio_1e-3_fast": bs_p["extent_ratio_plus_over_minus"]["fast"]["0.001"]}
            row["coverage"] = {k: {"point": est[k]["value"], "ci": est[k].get("ci"), "truth": tgt[k],
                                   "covers": (bool(est[k]["ci"][0] <= tgt[k] <= est[k]["ci"][1]) if est[k].get("ci") and tgt[k] is not None else None)}
                               for k in ("reach_diff_fast", "extent_ratio_1e-3_fast")}
            dci = [float(theta[15] - 1.96 * se[15]), float(theta[15] + 1.96 * se[15])]
            row["coverage"]["dt"] = {"point": float(theta[15]), "ci": dci, "truth": tgt["dt"], "covers": bool(dci[0] <= tgt["dt"] <= dci[1])}
        row["seconds"] = time.time() - start
    except Exception as e:
        row = {"job": [scen, rep], "scenario": scen, "rep": rep, "error": repr(e), "trace": traceback.format_exc()[-1500:], "seconds": time.time() - start}
    return row


def store(scen):
    return HERE / f"calib_{scen}.jsonl"


def run(scen):
    rp.check_rules(code=True)
    path = store(scen)
    done = set()
    if path.exists():
        for line in path.read_text().splitlines():
            r = json.loads(line)
            if not r.get("error"):
                done.add(r["rep"])
    jobs = [(scen, rep) for rep in range(SCENARIOS[scen]["reps"]) if rep not in done]
    gpus = [int(g) for g in os.environ.get("CALIB_GPUS", "5,6,7").split(",") if g]
    ctx = get_context("spawn")
    queue = ctx.Queue()
    for g in gpus:
        queue.put(g)
    print(f"{scen}: {len(jobs)} jobs, {len(done)} done, GPUs {gpus} x 1", flush=True)
    with ctx.Pool(len(gpus), initializer=_pick, initargs=(queue,)) as pool, path.open("a") as out:
        for k, row in enumerate(pool.imap_unordered(one, jobs), 1):
            out.write(json.dumps(row) + "\n")
            out.flush()
            print(time.strftime("%H:%M:%S"), k, "/", len(jobs), scen, row["rep"], "error " + row["error"][:120] if row.get("error") else f"{row['seconds']:.0f}s", flush=True)
    print("finished", scen, flush=True)


def summary():
    rp.check_rules(code=True)
    out = {"code": rp.code_hash(), "rules_sha256": (HERE / "PERSIDE_RULES.sha256").read_text().split()[0], "inputs": rp.inputs_block()}
    for scen, spec in SCENARIOS.items():
        path = store(scen)
        if not path.exists():
            continue
        rows = {}
        errors = 0
        for line in path.read_text().splitlines():
            r = json.loads(line)
            if r.get("error"):
                errors += 1
            else:
                rows[r["rep"]] = r
        R = [rows[k] for k in sorted(rows)]
        valid = [r for r in R if r["converged"] and np.isfinite(r["dt_se"]) and r["dt_se"] > 0 and not r["problem_bounds"]]
        e = {"attempted": len(R), "errors": errors, "complete": len(R) == spec["reps"] and errors == 0, "valid": len(valid),
             "valid_share": len(valid) / len(R) if R else None,
             "share_dt_declared": float(np.mean([r["dt_declared"] for r in valid])) if valid else None,
             "LR_95th": float(np.quantile([r["LR"] for r in valid], 0.95)) if valid else None,
             "LR_median": float(np.median([r["LR"] for r in valid])) if valid else None,
             "dt_quantiles": [float(x) for x in np.quantile([r["dt"] for r in valid], (0.025, 0.5, 0.975))] if valid else None,
             "share_logW_on_lower_bound": float(np.mean([r["logW_on_lower_bound"] for r in valid])) if valid else None,
             "theta_medians": [float(np.median([r["theta"][i] for r in valid])) for i in range(16)] if valid else None}
        if scen == "E1" and valid:
            for key in ("reach_diff_fast", "extent_ratio_1e-3_fast", "dt"):
                cv = [r["coverage"][key]["covers"] for r in valid if r.get("coverage") and r["coverage"][key]["covers"] is not None]
                e[f"coverage_{key}"] = float(np.mean(cv)) if cv else None
            pts = np.array([r["coverage"]["reach_diff_fast"]["point"] for r in valid if r["coverage"]["reach_diff_fast"]["point"] is not None], float)
            hw = np.array([(r["coverage"]["reach_diff_fast"]["ci"][1] - r["coverage"]["reach_diff_fast"]["ci"][0]) / 2 for r in valid if r["coverage"]["reach_diff_fast"].get("ci")], float)
            e["k_reach_diff_fast"] = float(max(1.0, np.std(pts, ddof=1) / (np.median(hw) / 1.96))) if pts.size > 1 and hw.size else None
            lp = np.array([math.log(r["coverage"]["extent_ratio_1e-3_fast"]["point"]) for r in valid if r["coverage"]["extent_ratio_1e-3_fast"]["point"]], float)
            lhw = np.array([(math.log(r["coverage"]["extent_ratio_1e-3_fast"]["ci"][1]) - math.log(r["coverage"]["extent_ratio_1e-3_fast"]["ci"][0])) / 2
                            for r in valid if r["coverage"]["extent_ratio_1e-3_fast"].get("ci") and r["coverage"]["extent_ratio_1e-3_fast"]["ci"][0] > 0], float)
            e["k_extent_ratio_1e-3_fast"] = float(max(1.0, np.std(lp, ddof=1) / (np.median(lhw) / 1.96))) if lp.size > 1 and lhw.size else None
            c = e.get("coverage_reach_diff_fast")
            e["label"] = None if c is None else "calibrated" if c >= 0.92 else f"approximate (coverage {c:.2f})" if c >= 0.85 else f"not calibrated (coverage {c:.2f})"
        out[scen] = e
    out["stop_rule_validity_passed"] = all(out.get(s, {}).get("valid_share", 0) >= 0.95 for s in ("E0", "E1") if s in out)
    (HERE / "CALIB_RESULT.json").write_text(json.dumps(out, indent=2))
    print(json.dumps({k: v for k, v in out.items() if k not in ("inputs",)}, indent=1)[:5000])


if __name__ == "__main__":
    if sys.argv[1] == "run":
        run(sys.argv[2])
    else:
        summary()
