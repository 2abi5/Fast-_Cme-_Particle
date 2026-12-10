#!/usr/bin/env python
"""CONF_RULES.md runner.  python -I run_conf.py practice | confirm | summary [store]
GPUs: CONF_GPUS (default 2,3,4,5,6,7) x CONF_PER_GPU (default 2).  Rows: rows_<phase>_<codehash>.jsonl (resumable).
Parts: S (SIMEX, 50 refits), G (shape size on 200 null sets), P (projection), I (intercalibration), C (counts)."""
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
sys.path.insert(0, str(HERE.parent / "robust"))   # frozen model G and the SIMEX helpers
sys.path.insert(0, str(HERE.parent / "c25"))      # frozen model C25 and its inputs
ROOT = HERE.parents[1]
CODE = [HERE / f for f in ("conf_model.py", "run_conf.py", "test_conf.py")] + [
    HERE.parent / "robust" / "robust_model.py", HERE.parent / "c25" / "c25_model.py",
    HERE.parent / "c25" / "c25_inputs.py", HERE.parent / "v2" / "model.py", HERE.parent / "v2" / "gate.py",
    HERE.parent / "v2" / "real_data.py", HERE.parent / "model.py", ROOT / "rows.npz"]

SIGMAS = (0.1, 0.2, 0.3, 0.4)
LAMBDAS = (0.5, 1.0, 1.5, 2.0)
B_COUNTED, B_PRACTICE = 50, 4
G_COUNTED, G_PRACTICE = 200, 4
G_TRUTH_P, G_TRUTH_S1 = 1.2, 0.0
SEED_S, SEED_G = 26500, 26600
SEED_S_PRACTICE, SEED_G_PRACTICE = 26590, 26690
PRIMARY_S1, PRIMARY_A1 = 0.0417511327, 1.6807500542   # the frozen primary fit (lambda = 0)
LAMBDA_MINS = (15.0, 30.0)
C25_C, C25_K = 1.96, 1.087                             # the registered C25 calibration (rules rev. 1)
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
    _S.update(rm=rm, cm=cm, geo=geo, y=y, det=det, lnv=lnv, m=m, sd=sd,
              limit=data["limit"].numpy(), th12=th12)
    return _S


def _c25_inputs():
    """The C25 primary inputs and the counted C25 fit (for parts I1 to I3)."""
    if "c25_plan" in _S:
        return _S["c25_plan"]
    import conf_model as cm
    ci, c25 = cm.ci, cm.c25
    geo, y, det = ci.primary()
    added = ci.added_geometry(geo)
    vals = ci.added_values(added, True)  # read in the counted C25 stage already; this stage is a follow-up on them
    fit = json.loads((ROOT / "paper_apj" / "results" / "c25_c25_real_result.json").read_text())["primary"]
    shift = float(fit["shift"])
    theta = np.array(fit["theta"], float)
    for name in ("a0e", "a0l"):  # the stored theta is in the unshifted unit (real_c25.fit_at)
        theta[c25.I[name]] += shift
    _S["c25_plan"] = {"geo": geo, "y": y, "det": det, "added": added, "added_y": vals["y"],
                      "added_det": vals["detected"], "added_limit": vals["limit"], "theta": theta, "shift": shift}
    return _S["c25_plan"]


def one(job):
    kind = job[0]
    start = time.time()
    try:
        S = _setup()
        rm, cm = S["rm"], S["cm"]
        if kind == "simex":
            _, i_s, i_l, b, seed = job
            noise = math.sqrt(LAMBDAS[i_l]) * SIGMAS[i_s] * np.random.default_rng(seed).standard_normal(S["lnv"].size)
            g = rm.noisy_geo(S["geo"], S["lnv"], S["m"], S["sd"], noise)
            r = rm.frozen_fit(g, S["y"], S["det"])
            row = {"sigma": SIGMAS[i_s], "lam": LAMBDAS[i_l], "b": b, "seed": seed, "loss": r["loss"],
                   "s1": float(r["theta"][3]), "a1": float(r["theta"][1]), "converged": r["converged"],
                   "at_bound": r["at_bound"]}
        elif kind == "shape":
            _, rep, seed = job
            truth = np.concatenate([S["th12"], [math.log(G_TRUTH_P)]])
            truth[rm.I["s1"]] = G_TRUTH_S1
            y, d, kept = rm.simulate_g(S["geo"], S["limit"], truth, np.random.default_rng([seed, rep]))
            geo, yy, dd = S["geo"], y, d
            if not kept.all():
                geo, yy, dd, _ = rm.real_data.subset(S["geo"], y, d, kept[S["geo"]["event"]])
            r = rm.estimate_g(rm.gate.tensors(geo, yy, dd), S["device"])
            row = {"rep": rep, "seed": seed} | {k: r[k] for k in ("s1", "se_s1", "p", "valid", "converged",
                                                                  "problem_bounds", "loss")}
        elif kind == "proj":
            _, lambda_min, both = job
            g, gap, missing = cm.projected_geo(S["geo"], lambda_min, both)
            tries = [rm.frozen_fit(g, S["y"], S["det"], shift) for shift in rm.real_data.STARTS]
            for t, shift in zip(tries, rm.real_data.STARTS):
                t["shift"] = shift
            r = min(tries, key=lambda t: t["loss"] if math.isfinite(t["loss"]) else math.inf)
            s1, se = float(r["theta"][3]), float(r["se"][3])
            row = {"lambda_min": lambda_min, "both": both, "gap": gap, "eruptions_without_L1": missing,
                   "s1": s1, "se_s1": se, "a1": float(r["theta"][1]), "loss": r["loss"], "shift": r["shift"],
                   "converged": r["converged"], "at_bound": r["at_bound"],
                   "losses": [t["loss"] for t in tries],
                   "ratio": math.exp(s1 * gap), "theta": [float(x) for x in r["theta"]]}
        elif kind in ("inter", "drop"):
            plan = _c25_inputs()
            c25 = cm.c25
            added, ay, ad, al = plan["added"], plan["added_y"], plan["added_det"], plan["added_limit"]
            if kind == "drop":
                added, ay, ad, al = cm.drop_craft(plan["geo"], plan["y"], plan["det"], added, ay, ad, al, job[1])
            data = c25.build(plan["geo"], plan["y"], plan["det"], added, ay, ad, al, plan["shift"])
            if kind == "inter":
                r = cm.estimate_i(data, c25.gate.start_grid(), c25.gate.integration_grid(), S["device"], plan["theta"])
            else:
                r = c25.estimate(data, c25.gate.start_grid(), c25.gate.integration_grid(), S["device"], start=plan["theta"])
                r["beta"], r["se_beta"] = None, None
            for name in ("a0e", "a0l"):  # back to the unshifted unit, as real_c25.fit_at
                r["theta"][c25.I[name]] -= plan["shift"]
            z = r["s1_late"] / r["se_s1_late"] if r["se_s1_late"] > 0 else float("nan")
            row = {"variant": ("I1 beta" if kind == "inter" else f"drop craft {job[1]}"), "added_rows": int(ad.size),
                   "z": z, "declared_at_registered_c": bool(np.isfinite(z) and z > C25_C),
                   "ratio_late": math.exp(r["s1_late"] * Z_GAP),
                   "ratio_late_95": [math.exp((r["s1_late"] + k * 1.96 * C25_K * r["se_s1_late"]) * Z_GAP) for k in (-1, 1)],
                   "shift": plan["shift"],
                   **{k: r[k] for k in ("s1_late", "se_s1_late", "s1_early", "se_s1_early", "beta", "se_beta",
                                        "loss", "valid", "converged", "problem_bounds")}}
        elif kind == "counts":
            row = excluded_cells()
        else:
            raise SystemExit(f"unknown job {job}")
        row.update(job=[str(x) for x in job], kind=kind, seconds=time.time() - start, error=None)
    except Exception as e:
        row = {"job": [str(x) for x in job], "kind": kind, "error": repr(e),
               "trace": traceback.format_exc()[-1500:], "seconds": time.time() - start}
    return row


def excluded_cells():
    """Part C (rules rev. 2): the inventory's cells for the analysis eruptions by detection status, speed third
    and distance band. `detected == "unknown"` are the cells with no usable detection status."""
    import csv
    import conf_model as cm
    S = _setup()
    geo = S["geo"]
    inv = ROOT.parent / "parker_multisc_inventory" / "observations.csv"
    rows = list(csv.DictReader(inv.open()))
    z = geo["z"]
    cuts = np.quantile(z, [1 / 3, 2 / 3])
    third_of = {name: ("slowest", "middle", "fastest")[int(np.digitize(z[i], cuts))]
                for i, name in enumerate(geo["name"])}
    bands = (0, 30, 60, 90, 120, 150, 180)
    band_names = [f"{bands[k]}-{bands[k + 1]}" for k in range(len(bands) - 1)]
    out = {"note": "primary-catalog cells of the 435 analysis eruptions, from the inventory",
           "by_status": {}, "no_geometry": {}, "catalog_census": {"data_gaps": 216, "background": 70,
                                                                  "note": "flags-only census of all 1353 catalog cells"}}
    for status in ("unknown", "no", "yes"):
        out["by_status"][status] = {"total": 0, "by_third": {k: 0 for k in ("slowest", "middle", "fastest")},
                                    "by_band": {b: 0 for b in band_names}}
        out["no_geometry"][status] = 0
    for r in rows:
        if r["catalog"] != "primary" or r["event"] not in third_of:
            continue
        status = r["detected"] if r["detected"] in out["by_status"] else "unknown"
        entry = out["by_status"][status]
        entry["total"] += 1
        entry["by_third"][third_of[r["event"]]] += 1
        try:
            d = abs((float(r["shift_deg"]) - float(r["rel_lon_deg"]) - cm.v2.OFFSET + 180.0) % 360.0 - 180.0)
            entry["by_band"][band_names[int(np.digitize(d, bands[1:-1]))]] += 1
        except (TypeError, ValueError):
            out["no_geometry"][status] += 1
    return out


def jobs_for(phase):
    b_n = B_COUNTED if phase == "confirm" else B_PRACTICE
    g_n = G_COUNTED if phase == "confirm" else G_PRACTICE
    s_seed = SEED_S if phase == "confirm" else SEED_S_PRACTICE
    g_seed = SEED_G if phase == "confirm" else SEED_G_PRACTICE
    jobs = [("simex", i, j, b, s_seed + 100 * i + 10 * j + b)
            for i in range(len(SIGMAS)) for j in range(len(LAMBDAS)) for b in range(b_n)]
    jobs += [("shape", r, g_seed) for r in range(g_n)]
    jobs += [("proj", lm, both) for lm in LAMBDA_MINS for both in (True, False)]
    jobs += [("inter",), ("drop", 4), ("drop", 3), ("counts",)]
    return jobs


def store(phase):
    return HERE / f"rows_{phase}_{code_hash()[:12]}.jsonl"


def run(phase):
    check_rules()
    if phase == "confirm" and (HERE / "CONF_CODE.sha256").read_text().split()[0] != code_hash():
        raise SystemExit("code differs from CONF_CODE.sha256")
    jobs = jobs_for(phase)
    path = store(phase)
    done = set()
    if path.exists():
        for line in path.read_text().splitlines():
            r = json.loads(line)
            if not r.get("error"):
                done.add(tuple(r["job"]))
    jobs = [j for j in jobs if tuple(str(x) for x in j) not in done]
    gpus = [int(g) for g in os.environ.get("CONF_GPUS", "2,3,4,5,6,7").split(",") if g]
    per = int(os.environ.get("CONF_PER_GPU", "2"))
    ctx = get_context("spawn")
    queue = ctx.Queue()
    for g in gpus * per:
        queue.put(g)
    print(f"{phase}: {len(jobs)} jobs, {len(done)} done, store {path.name}, GPUs {gpus} x {per}", flush=True)
    with ctx.Pool(len(gpus) * per, initializer=_pick, initargs=(queue,)) as pool, path.open("a") as out:
        for k, row in enumerate(pool.imap_unordered(one, jobs), 1):
            out.write(json.dumps(row) + "\n")
            out.flush()
            if k % 20 == 0 or row.get("error") or row["kind"] in ("proj", "inter", "drop", "counts"):
                print(time.strftime("%H:%M:%S"), k, "/", len(jobs), row["kind"],
                      "error " + row["error"] if row.get("error") else f"{row['seconds']:.0f}s", flush=True)
    print("finished", phase, flush=True)


def _q(v, qs=(0.025, 0.5, 0.975)):
    v = [x for x in v if x is not None and np.isfinite(x)]
    return [float(x) for x in np.quantile(v, qs)] if v else None


def summary(phase, path=None):
    import conf_model as cm
    path = Path(path or store(phase))
    rows = [json.loads(l) for l in path.read_text().splitlines()]
    latest = {}
    for r in rows:
        if not r.get("error") or tuple(r["job"]) not in latest:
            latest[tuple(r["job"])] = r
    ok = [r for r in latest.values() if not r.get("error")]
    out = {"phase": phase, "code": code_hash(), "store": path.name, "jobs": len(latest),
           "errors": sum(1 for r in latest.values() if r.get("error"))}

    # ---- part S
    se_primary = float(json.loads((ROOT / "paper_apj" / "results" / "real_result.json").read_text())
                       ["results"]["primary"]["se"])
    simex = {}
    for sig in SIGMAS:
        by_lam = {L: [r["s1"] for r in ok if r["kind"] == "simex" and r["sigma"] == sig and r["lam"] == L] for L in LAMBDAS}
        if min(len(v) for v in by_lam.values()) == 0:
            continue
        means = [PRIMARY_S1] + [float(np.mean(by_lam[L])) for L in LAMBDAS]
        s1_x = cm.extrapolate([0.0] + list(LAMBDAS), means)
        paths = cm.simex_paths(LAMBDAS, by_lam, PRIMARY_S1)
        corr = s1_x / PRIMARY_S1 if PRIMARY_S1 else float("nan")
        sd_path = float(np.std(paths, ddof=1))
        b_n = int(min(len(v) for v in by_lam.values()))
        mc_error = sd_path / math.sqrt(b_n)
        se_total = math.sqrt((corr * se_primary) ** 2 + mc_error ** 2)
        se_conservative = math.sqrt((corr * se_primary) ** 2 + sd_path ** 2)
        simex[str(sig)] = {"refits_per_point": int(min(len(v) for v in by_lam.values())),
                           "mean_s1_by_lambda": dict(zip(map(str, [0.0] + list(LAMBDAS)), means)),
                           "s1_simex": s1_x, "correction_factor": corr, "paths_median": float(np.median(paths)),
                           "paths_sd": sd_path, "paths_95": _q(paths, (0.025, 0.975)),
                           "monte_carlo_error": mc_error, "se_conservative": se_conservative,
                           "ratio_95_conservative": [math.exp((s1_x + k * 1.96 * se_conservative) * Z_GAP) for k in (-1, 1)],
                           "se_primary": se_primary, "se_total": se_total,
                           "ratio": math.exp(s1_x * Z_GAP),
                           "ratio_95_with_extrapolation_variance": [math.exp((s1_x + k * 1.96 * se_total) * Z_GAP)
                                                                    for k in (-1, 1)],
                           "mc_error_over_quarter_of_scaled_se": bool(mc_error > 0.25 * corr * se_primary)}
    out["S_simex"] = simex

    # ---- part G
    g = [r for r in ok if r["kind"] == "shape"]
    valid = [r for r in g if r["valid"]]
    if valid:
        s1 = np.array([r["s1"] for r in valid])
        se = np.array([r["se_s1"] for r in valid])
        cover = np.mean([(math.exp((a - 1.96 * b) * Z_GAP) <= 1.0 <= math.exp((a + 1.96 * b) * Z_GAP))
                         for a, b in zip(s1, se)])
        k_g = float(max(1.0, np.std(s1, ddof=1) / np.median(se)))
        out["G_shape"] = {"data_sets": len(g), "valid_share": len(valid) / len(g),
                          "declared_share": float(np.mean(np.abs(s1 / se) > 1.96)),
                          "median_bias_s1": float(np.median(s1) - G_TRUTH_S1), "sd_s1": float(np.std(s1, ddof=1)),
                          "median_se": float(np.median(se)), "ratio_interval_coverage": float(cover),
                          "k_G": k_g, "widen_required": bool(cover < 0.90), "p_q": _q([r["p"] for r in valid])}

    # ---- parts P, I, C
    out["P_projection"] = [{k: r[k] for k in ("lambda_min", "both", "gap", "s1", "se_s1", "ratio", "a1", "loss",
                                              "converged", "at_bound", "eruptions_without_L1")}
                           for r in sorted((r for r in ok if r["kind"] == "proj"),
                                           key=lambda r: (r["lambda_min"], not r["both"]))]
    for p in out["P_projection"]:
        z = p["s1"] / p["se_s1"] if p["se_s1"] and np.isfinite(p["se_s1"]) and p["se_s1"] > 0 else float("nan")
        p["z"] = z
        p["declared"] = bool(np.isfinite(z) and abs(z) > 1.96)
    out["P_any_declared"] = bool(any(p["declared"] for p in out["P_projection"]))
    out["I_variants"] = [{k: r.get(k) for k in ("variant", "added_rows", "s1_late", "se_s1_late", "z",
                                                "declared_at_registered_c", "ratio_late", "ratio_late_95",
                                                "beta", "se_beta", "loss", "valid", "problem_bounds")}
                         for r in ok if r["kind"] in ("inter", "drop")]
    i1 = next((v for v in out["I_variants"] if v["variant"] == "I1 beta"), None)
    out["I1_survives_registered_c"] = (None if not i1 else bool(i1["declared_at_registered_c"]))
    out["C_counts"] = next((r for r in ok if r["kind"] == "counts"), None)
    out["complete"] = bool(len(latest) >= len(jobs_for(phase)) and out["errors"] == 0)
    return out


if __name__ == "__main__":
    mode = sys.argv[1]
    if mode == "summary":
        res = summary(sys.argv[2], sys.argv[3] if len(sys.argv) > 3 else None)
        print(json.dumps(res, indent=1))
        if sys.argv[2] == "confirm" and res["complete"]:
            (HERE / "conf_confirm_summary.json").write_text(json.dumps(res, indent=2))
    else:
        run(mode)
