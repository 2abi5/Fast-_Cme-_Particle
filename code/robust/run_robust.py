#!/usr/bin/env python
"""ROBUST_RULES.md runner.  python -I run_robust.py stage1 | summary | stage2 | report
GPUs: ROBUST_GPUS (default 0,1,2,3) x ROBUST_PER_GPU (default 2).  Rows: rows_<stage>.jsonl (resumable)."""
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
SIGMAS = (0.1, 0.2, 0.3, 0.4)
LAMBDAS = (0.5, 1.0, 1.5, 2.0)
B = 8
G_SCEN = {"G0": (0.0, 25500, 40), "G1": (0.185, 25501, 40)}
P_TRUTH = 1.2
FROZEN_PRIMARY_LOSS = 1697.7685076031967
PRIMARY_S1, PRIMARY_LO, PRIMARY_HI = 0.0421, -0.014, 0.098  # REAL_RESULT.md (rounded as reported)
G_REAL = {"p free": None, "p fixed 1": {"log_p": 0.0}, "p fixed 4": {"log_p": math.log(4.0)},
          "p fixed 2 (Gaussian)": {"log_p": math.log(2.0)}}
CODE = [HERE / "robust_model.py", HERE / "run_robust.py", HERE / "test_robust.py"]


def code_hash():
    h = hashlib.sha256()
    for f in CODE:
        h.update(f.read_bytes())
    return h.hexdigest()


def check():
    if hashlib.sha256((HERE / "ROBUST_RULES.md").read_bytes()).hexdigest() != (HERE / "ROBUST_RULES.sha256").read_text().split()[0]:
        raise SystemExit("ROBUST_RULES.md changed")
    if (HERE / "ROBUST_CODE.sha256").read_text().split()[0] != code_hash():
        raise SystemExit("code differs from ROBUST_CODE.sha256")


_S = {}


def _pick(queue):
    import torch
    gpu = queue.get()
    _S["device"] = torch.device(f"cuda:{gpu}")


def _setup():
    import robust_model as rm
    if "geo" not in _S:
        rm.real_data.DEVICE = _S["device"]
        geo, y, det, lnv, m, sd = rm.primary()
        data = rm.gate.tensors(geo, y, det)
        th12 = np.array(json.loads((HERE.parents[1] / "paper_apj" / "results" / "real_result.json").read_text())["results"]["primary"]["theta"])
        _S.update(rm=rm, geo=geo, y=y, det=det, lnv=lnv, m=m, sd=sd, limit=data["limit"].numpy(), th12=th12)
    return _S


def one(job):
    t = time.time()
    try:
        S = _setup()
        rm = S["rm"]
        kind = job[0]
        if kind == "baseline":
            r = rm.frozen_fit(S["geo"], S["y"], S["det"])
            row = {"loss": r["loss"], "s1": float(r["theta"][3]), "a1": float(r["theta"][1]), "converged": r["converged"]}
        elif kind == "simex":
            _, i_s, i_l, b = job
            seed = 25000 + 100 * i_s + 10 * i_l + b
            noise = math.sqrt(LAMBDAS[i_l]) * SIGMAS[i_s] * np.random.default_rng(seed).standard_normal(S["lnv"].size)
            g = rm.noisy_geo(S["geo"], S["lnv"], S["m"], S["sd"], noise)
            r = rm.frozen_fit(g, S["y"], S["det"])
            row = {"sigma": SIGMAS[i_s], "lam": LAMBDAS[i_l], "b": b, "seed": seed, "loss": r["loss"],
                   "s1": float(r["theta"][3]), "a1": float(r["theta"][1]), "converged": r["converged"], "at_bound": r["at_bound"]}
        elif kind == "shape_sim":
            _, name, rep = job
            s1, seed, _n = G_SCEN[name]
            truth = np.concatenate([S["th12"], [math.log(P_TRUTH)]])
            truth[rm.I["s1"]] = s1
            y, d, kept = rm.simulate_g(S["geo"], S["limit"], truth, np.random.default_rng([seed, rep]))
            geo, y, d = S["geo"], y, d
            if not kept.all():
                geo, y, d, _ = rm.real_data.subset(S["geo"], y, d, kept[S["geo"]["event"]])
            r = rm.estimate_g(rm.gate.tensors(geo, y, d), S["device"])
            row = {"scenario": name, "rep": rep, "truth_s1": s1} | {k: r[k] for k in ("s1", "se_s1", "p", "valid", "converged", "problem_bounds", "loss")}
        elif kind == "shape_real":
            _, name, shift = job
            data = rm.gate.tensors(S["geo"], S["y"] + shift, S["det"])
            r = rm.estimate_g(data, S["device"], fixed=G_REAL[name])
            r["theta"][0] -= shift
            row = {"variant": name, "shift": shift} | r
        row.update(job=list(job), seconds=time.time() - t, error=None)
    except Exception as e:
        row = {"job": list(job), "error": repr(e), "trace": traceback.format_exc()[-1500:], "seconds": time.time() - t}
    return row


def run(stage, jobs):
    path = HERE / f"rows_{stage}.jsonl"
    done = set()
    if path.exists():
        done = {json.dumps(json.loads(l)["job"]) for l in path.read_text().splitlines() if not json.loads(l).get("error")}
    todo = [j for j in jobs if json.dumps(list(j)) not in done]
    gpus = [int(g) for g in os.environ.get("ROBUST_GPUS", "0,1,2,3").split(",") if g]
    per = int(os.environ.get("ROBUST_PER_GPU", "2"))
    ctx = get_context("spawn")
    q = ctx.Queue()
    for g in gpus * per:
        q.put(g)
    print(f"{stage}: {len(todo)} jobs, {len(done)} done, GPUs {gpus} x {per}", flush=True)
    with ctx.Pool(len(gpus) * per, initializer=_pick, initargs=(q,)) as pool, path.open("a") as out:
        for k, row in enumerate(pool.imap_unordered(one, todo), 1):
            out.write(json.dumps(row) + "\n")
            out.flush()
            if k % 20 == 0 or row.get("error"):
                print(time.strftime("%H:%M:%S"), k, "/", len(todo), row["job"], "error " + row["error"] if row.get("error") else f"{row['seconds']:.0f}s", flush=True)
    print("finished", stage, flush=True)


def stage1_jobs():
    jobs = [("baseline",)]
    jobs += [("simex", i, j, b) for i in range(len(SIGMAS)) for j in range(len(LAMBDAS)) for b in range(B)]
    jobs += [("shape_sim", n, r) for n, (_, _, cnt) in G_SCEN.items() for r in range(cnt)]
    return jobs


def stage2_jobs():
    sys.path.insert(0, str(HERE.parent / "v2"))
    import real_data
    return [("shape_real", n, s) for n in G_REAL for s in real_data.STARTS]


def rows(stage):
    latest = {}
    for l in (HERE / f"rows_{stage}.jsonl").read_text().splitlines():
        r = json.loads(l)
        k = json.dumps(r["job"])
        if k not in latest or latest[k].get("error"):
            latest[k] = r
    return list(latest.values())


def summary():
    rs = rows("stage1")
    expected = len(stage1_jobs())
    ok = [r for r in rs if not r.get("error")]
    out = {"complete": len(ok) == expected, "rows": len(ok), "expected": expected}
    base = [r for r in ok if r["job"][0] == "baseline"]
    out["baseline"] = base[0] if base else None
    if base:
        out["baseline_matches_frozen_primary"] = abs(base[0]["loss"] - FROZEN_PRIMARY_LOSS) < 1e-3
    import robust_model as rm
    _, _, _, lnv, _, _ = rm.primary()
    var = float(lnv.var())
    s1_0, a1_0 = (base[0]["s1"], base[0]["a1"]) if base else (PRIMARY_S1, float("nan"))
    simex = {}
    for sig in SIGMAS:
        lam = [0.0] + list(LAMBDAS)
        sm = [s1_0] + [float(np.mean([r["s1"] for r in ok if r["job"][0] == "simex" and r["sigma"] == sig and r["lam"] == L])) for L in LAMBDAS]
        am = [a1_0] + [float(np.mean([r["a1"] for r in ok if r["job"][0] == "simex" and r["sigma"] == sig and r["lam"] == L])) for L in LAMBDAS]
        s_x = float(np.polyval(np.polyfit(lam, sm, 2), -1.0))
        a_x = float(np.polyval(np.polyfit(lam, am, 2), -1.0))
        rel = 1.0 - sig ** 2 / var
        f = s_x / s1_0
        half_lo, half_hi = s1_0 - PRIMARY_LO, PRIMARY_HI - s1_0
        lo, hi = s_x - abs(f) * half_lo, s_x + abs(f) * half_hi
        g = 2.192 * math.sqrt(rel)
        simex[str(sig)] = {"mean_s1_by_lambda": dict(zip(map(str, lam), sm)), "mean_a1_by_lambda": dict(zip(map(str, lam), am)),
                           "s1_simex": s_x, "a1_simex": a_x, "reliability": rel, "correction_factor": f, "inverse_reliability": 1 / rel,
                           "ratio_true_thirds": math.exp(g * s_x), "ratio_true_thirds_95_approx": [math.exp(g * lo), math.exp(g * hi)],
                           "fits": sum(1 for r in ok if r["job"][0] == "simex" and r["sigma"] == sig),
                           "not_converged": sum(1 for r in ok if r["job"][0] == "simex" and r["sigma"] == sig and not r["converged"])}
    out["var_lnV"] = var
    out["simex"] = simex
    shape = {}
    for n, (s1, _, cnt) in G_SCEN.items():
        fs = [r for r in ok if r["job"][0] == "shape_sim" and r["scenario"] == n]
        valid = [r for r in fs if r["valid"]]
        shape[n] = {"data_sets": len(fs), "valid_share": len(valid) / cnt,
                    "declared": sum(r["se_s1"] > 0 and r["s1"] / r["se_s1"] > 1.96 for r in valid) / cnt,
                    "median_bias_s1": float(np.median([r["s1"] - s1 for r in valid])) if valid else None,
                    "median_p": float(np.median([r["p"] for r in valid])) if valid else None,
                    "problem_bounds_seen": sorted({b for r in fs for b in r["problem_bounds"]})}
    out["shape_synthetic"] = shape
    out["shape_stop_rule_passed"] = bool(out["complete"] and all(shape[n]["valid_share"] >= 0.95 and shape[n]["median_bias_s1"] is not None
                                                                  and abs(shape[n]["median_bias_s1"]) <= 0.04 for n in G_SCEN))
    return out


def report():
    s = json.loads((HERE / "stage1_summary.json").read_text())
    rs = [r for r in rows("stage2") if not r.get("error")]
    best = {}
    for n in G_REAL:
        cand = [r for r in rs if r["variant"] == n]
        if cand:
            b = min(cand, key=lambda r: r["loss"] if math.isfinite(r["loss"]) else math.inf)
            lo, hi = b["s1"] - 1.96 * b["se_s1"], b["s1"] + 1.96 * b["se_s1"]
            best[n] = {"s1": b["s1"], "se_s1": b["se_s1"], "ratio": math.exp(2.192 * b["s1"]),
                       "ratio_95": [math.exp(2.192 * lo), math.exp(2.192 * hi)], "p": b["p"],
                       "p_95": [math.exp(math.log(b["p"]) - 1.96 * b["se_log_p"]), math.exp(math.log(b["p"]) + 1.96 * b["se_log_p"])],
                       "loss": b["loss"], "valid": b["valid"], "problem_bounds": b["problem_bounds"],
                       "harmless_bounds": b["harmless_bounds"], "starts": sorted((r["shift"], r["loss"], r["valid"]) for r in cand)}
    out = {"stage1": s, "shape_real": best}
    if "p free" in best and "p fixed 2 (Gaussian)" in best:
        out["LR_p_free_vs_gaussian"] = 2 * (best["p fixed 2 (Gaussian)"]["loss"] - best["p free"]["loss"])
        r = best["p free"]
        out["shape_statement"] = (f"the bound does not depend on the Gaussian shape: with the profile shape free (p = {r['p']:.2f}), "
                                  f"the width ratio is {r['ratio']:.2f} ({r['ratio_95'][0]:.2f} to {r['ratio_95'][1]:.2f})"
                                  if r["ratio_95"][1] <= 1.5 and r["valid"] else
                                  f"with the profile shape free (p = {r['p']:.2f}) the bound loosens: ratio {r['ratio']:.2f} "
                                  f"({r['ratio_95'][0]:.2f} to {r['ratio_95'][1]:.2f}); valid {r['valid']}")
    sim = s["simex"]
    worst = max(sim, key=lambda k: sim[k]["ratio_true_thirds_95_approx"][1])
    out["simex_statement"] = "; ".join(f"sigma_e {k}: ratio {v['ratio_true_thirds']:.2f} (approx. {v['ratio_true_thirds_95_approx'][0]:.2f} "
                                        f"to {v['ratio_true_thirds_95_approx'][1]:.2f})" for k, v in sim.items())
    out["simex_any_upper_above_1.5"] = any(v["ratio_true_thirds_95_approx"][1] > 1.5 for v in sim.values())
    out["simex_worst"] = worst
    (HERE / "ROBUST_RESULT.json").write_text(json.dumps(out, indent=2))
    print(json.dumps({k: v for k, v in out.items() if k != "stage1"}, indent=1))


if __name__ == "__main__":
    mode = sys.argv[1]
    if mode == "stage1":
        check()
        run("stage1", stage1_jobs())
    elif mode == "summary":
        res = summary()
        (HERE / "stage1_summary.json").write_text(json.dumps(res, indent=2))
        print(json.dumps(res, indent=1))
    elif mode == "stage2":
        check()
        s = json.loads((HERE / "stage1_summary.json").read_text())
        if not s["shape_stop_rule_passed"]:
            raise SystemExit("shape synthetic stop rule failed: no real model-G fit (rules)")
        run("stage2", stage2_jobs())
    elif mode == "report":
        report()
