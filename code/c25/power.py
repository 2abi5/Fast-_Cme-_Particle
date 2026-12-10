#!/usr/bin/env python
"""Stage 1 of C25_RULES.md: the power check (simulation only; no SolO/PSP value is read).

    python -I power.py calibrate                       SolO/PSP limits per scenario -> calib.json (CPU)
    CUDA_VISIBLE_DEVICES=7 python -I power.py practice  seeds 23900-23905, 6 data sets each
    CUDA_VISIBLE_DEVICES=7 python -I power.py confirm   the counted run (needs C25_CODE.sha256)
    python -I power.py summary practice|confirm        (confirm also writes power_confirm_summary.json)
Rows go to rows_<phase>_<codehash>.jsonl; a rerun resumes from them (crashed data sets run again)."""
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
WORKERS = int(os.environ.get("C25_WORKERS", "2"))
ROOT = HERE.parents[1]
CODE = [HERE / f for f in ("c25_inputs.py", "c25_model.py", "power.py", "real_c25.py", "test_c25.py", "calib.json",
                           "period_truth.json", "data/sep-sc25.csv")] + [
    HERE.parent / "v2" / "model.py", HERE.parent / "v2" / "gate.py", HERE.parent / "v2" / "real_data.py", HERE.parent / "model.py",
    ROOT / "rows.npz", ROOT / "ml_venue" / "real_values.npz", ROOT.parent / "parker_multisc_inventory" / "observations.csv",
    ROOT.parent / "parker_multisc_inventory" / "data" / "serpentine_observers.csv"] + [
    ROOT.parent / "parker_multisc_inventory" / "data" / f"space_{x}.csv" for x in ("sta", "solo", "psp")]  # scenario M geometry
SCENARIOS = ("N0", "P124", "P150", "P172", "M", "O")
LATE_SLOPE = {"N0": 0.0, "P124": math.log(1.24) / 2.192, "P150": math.log(1.50) / 2.192, "P172": math.log(1.72) / 2.192,
              "M": 0.0, "O": 0.0}
COUNTED = {"N0": (23000, 100), "P124": (23001, 40), "P150": (23002, 50), "P172": (23003, 50), "M": (23004, 30), "O": (23005, 30)}
PRACTICE = {k: (23900 + i, 6) for i, k in enumerate(SCENARIOS)}
COMPARE = ("N0", "P172")  # also fitted without SolO/PSP rows
TARGET = {"SolO": 26 / 43, "PSP": 26 / 36}  # aggregate SERPENTINE shares (rules, stage 1)
NO_NEW = {"sc_solo": 0.0, "sc_psp": 0.0, "alpha": 0.0}  # C25 without added rows = the period model (test_c25 check 1)


def code_hash():
    h = hashlib.sha256()
    for f in CODE:
        h.update(f.read_bytes())
    return h.hexdigest()


def check_rules():
    if hashlib.sha256((HERE / "C25_RULES.md").read_bytes()).hexdigest() != (HERE / "C25_RULES.sha256").read_text().split()[0]:
        raise SystemExit("C25_RULES.md changed")


def truth(name):
    import c25_model as cm
    p = json.loads((HERE / "period_truth.json").read_text())
    th = dict(zip(p["names"], p["theta"]))
    th.update(s1e=0.0, s1l=LATE_SLOPE[name], sc_solo=0.0, sc_psp=0.0, alpha=1.9)
    if name == "O":
        th.update(sc_solo=1.0, sc_psp=-1.0, alpha=2.7)
    return np.array([th[n] for n in cm.NAMES])


def design():
    """Real geometry: the v2 primary inputs, the eligible SolO/PSP rows, and scenario M's rows."""
    import c25_inputs as ci
    import c25_model as cm
    geo, y, det = ci.primary()
    data = cm.build(geo, y, det)
    added = ci.added_geometry(geo)
    window = ci.two_detection_window()
    m_added = ci.coho_geometry(geo, window)
    among = np.unique(m_added["event"])
    k = int(round(among.size * 38 / 52))
    return {"geo": geo, "y": y, "det": det, "limit": data["limit"].numpy()[: geo["event"].size], "added": added,
            "m_added": m_added, "m_keep": (among, k)}


M_CALIB_SEED, M_CALIB_REPS = 23950, 400


def calibrate_m(d, th):
    """Scenario M: the shares are those of the KEPT rows (the 38 of 52 eruptions with the highest latent SolO/PSP
    maximum), so the limits are set on kept rows by simulation.  Acceptance and the keep rule do not depend on the
    SolO/PSP limits, so each limit is the (1 - target) quantile of the pooled kept latent values of that spacecraft."""
    import c25_model as cm
    added = d["m_added"]
    rng = np.random.default_rng(M_CALIB_SEED)
    pooled = {3: [], 4: []}
    dummy = np.full(added["event"].size, 0.0)
    for _ in range(M_CALIB_REPS):
        *_, keep, kept, latent = cm.simulate(d["geo"], d["limit"], added, dummy, th, rng, keep_top=d["m_keep"], return_latent=True)
        for craft in pooled:
            pooled[craft].append(latent[keep & (added["craft"] == craft)])
    return {craft: float(np.quantile(np.concatenate(pooled[{"SolO": 3, "PSP": 4}[craft]]), 1.0 - target))
            for craft, target in TARGET.items()}


def calibrate():
    """Constant SolO and PSP limits per scenario so that P(detected | in sample) averaged over their rows matches
    TARGET (bisection on the analytic shares, rough grid, CPU; scenario M on its kept rows by simulation).
    Uses no SolO/PSP value."""
    import c25_model as cm
    d = design()
    grid = tuple(g for g in cm.gate.start_grid())
    n = d["geo"]["event"].size
    out = {}
    for name in SCENARIOS:
        added = d["m_added"] if name == "M" else d["added"]
        th = truth(name)
        if name == "M":
            out[name] = calibrate_m(d, th)
            print(name, {k: round(v, 3) for k, v in out[name].items()}, "(kept rows, simulation)", flush=True)
            continue
        limits = {}
        for craft, target in TARGET.items():
            mine = added["craft"] == {"SolO": 3, "PSP": 4}[craft]
            low, high = -20.0, 20.0
            for _ in range(30):
                middle = (low + high) / 2
                lim = np.full(added["event"].size, middle)
                # primary limits come from the real primary detections (gate.tensors); added rows all censored at `lim`
                data = cm.build(d["geo"], d["y"], d["det"], added, np.zeros(added["event"].size),
                                np.zeros(added["event"].size, bool), lim)
                share = cm.detection_shares(th, data, grid)[n:][mine].mean()
                low, high = (middle, high) if share > target else (low, middle)
            limits[craft] = (low + high) / 2
        out[name] = limits
        print(name, {k: round(v, 3) for k, v in limits.items()}, flush=True)
    (HERE / "calib.json").write_text(json.dumps({"note": "SolO/PSP limits (ln I / UNIT) per scenario; targets "
                                                 "SolO 26/43, PSP 26/36 from aggregate SERPENTINE comments; M on kept rows "
                                                 f"(simulation, seed {M_CALIB_SEED}, {M_CALIB_REPS} data sets)", "limits": out}, indent=2))


_STATE = {}


def _setup():
    import torch
    import c25_model as cm
    d = design()
    d["calib"] = json.loads((HERE / "calib.json").read_text())["limits"]
    d.update(torch=torch, cm=cm, device=torch.device("cuda:0" if torch.cuda.is_available() else "cpu"))
    _STATE.update(d)


def one(job):
    if not _STATE:
        _setup()
    S = _STATE
    cm, gate = S["cm"], S["cm"].gate
    name, seed, rep = job
    start = time.time()
    try:
        added = S["m_added"] if name == "M" else S["added"]
        lim = np.where(added["craft"] == 3, S["calib"][name]["SolO"], S["calib"][name]["PSP"])
        th = truth(name)
        rng = np.random.default_rng([seed, rep])
        y, det, ay, adet, akeep, kept = cm.simulate(S["geo"], S["limit"], added, lim, th, rng,
                                                    keep_top=S["m_keep"] if name == "M" else None)
        a = cm.subset_added(added, akeep)
        geo, y, det, a, ay, adet, alim = cm.drop_eruptions(S["geo"], y, det, a, ay[akeep], adet[akeep], lim[akeep], kept)
        data = cm.build(geo, y, det, a, ay, adet, np.where(adet, np.nan, alim))
        row = {"scenario": name, "seed": seed, "replicate": rep, "truth_s1_late": float(th[cm.I["s1l"]]),
               "c25": cm.estimate(data, gate.start_grid(), gate.integration_grid(), S["device"]),
               "added_rows": int(a["event"].size), "added_detected": float(adet.mean()) if adet.size else None,
               "dropped": int((~kept).sum())}
        if name in COMPARE:
            plain = cm.build(geo, y, det)
            row["period"] = cm.estimate(plain, gate.start_grid(), gate.integration_grid(), S["device"], fixed=NO_NEW)
        row.update(seconds=time.time() - start, error=None)
    except Exception as e:  # recorded, counted as not valid; rerun on resume
        row = {"scenario": name, "seed": seed, "replicate": rep, "error": repr(e), "trace": traceback.format_exc()[-1500:],
               "seconds": time.time() - start}
    return row


def store(phase):
    return HERE / f"rows_{phase}_{code_hash()[:12]}.jsonl"


def run(phase):
    check_rules()
    plan = PRACTICE if phase == "practice" else COUNTED
    if phase == "confirm" and (HERE / "C25_CODE.sha256").read_text().split()[0] != code_hash():
        raise SystemExit("code differs from C25_CODE.sha256")
    path = store(phase)
    done = set()
    if path.exists():
        for line in path.read_text().splitlines():
            r = json.loads(line)
            if not r.get("error"):
                done.add((r["scenario"], r["replicate"]))
    jobs = [(n, plan[n][0], i) for i in range(max(v[1] for v in plan.values())) for n in SCENARIOS
            if i < plan[n][1] and (n, i) not in done]
    print(f"{phase}: {len(jobs)} data sets to run, {len(done)} done, store {path.name}", flush=True)
    with get_context("spawn").Pool(WORKERS) as pool, path.open("a") as out:
        for k, row in enumerate(pool.imap_unordered(one, jobs), 1):
            out.write(json.dumps(row) + "\n")
            out.flush()
            if k % 10 == 0 or row.get("error"):
                print(time.strftime("%H:%M:%S"), k, "/", len(jobs), row["scenario"], row["replicate"],
                      "error " + row["error"] if row.get("error") else f"{row['seconds']:.0f}s", flush=True)
    print("finished", phase, flush=True)


def summary(phase, path=None):
    """Gates are computed only when every planned data set of the phase has an error-free row (complete);
    otherwise stop = True and read_values = False.  The counted summary always reads store('confirm')."""
    if phase == "confirm" and path is not None and Path(path).resolve() != store("confirm").resolve():
        raise SystemExit("the counted summary is computed from store('confirm') only")
    plan = COUNTED if phase == "confirm" else PRACTICE
    path = Path(path or store(phase))
    rows = [json.loads(l) for l in path.read_text().splitlines()]
    latest = {}
    for r in rows:
        key = (r["scenario"], r["replicate"])
        if key not in latest or latest[key].get("error"):
            latest[key] = r
    by = {}
    for r in latest.values():
        by.setdefault(r["scenario"], []).append(r)

    def fits(name, kind="c25"):
        return [r[kind] for r in by.get(name, []) if not r.get("error") and kind in r]

    def zval(f):
        return f["s1_late"] / f["se_s1_late"] if f["se_s1_late"] > 0 else float("nan")

    n0 = [f for f in fits("N0") if f["valid"]]
    z0 = np.array([zval(f) for f in n0])
    c = float(max(1.96, np.nanquantile(z0, 0.95))) if n0 else float("nan")
    k = float(max(1.0, np.std([f["s1_late"] for f in n0]) / np.median([f["se_s1_late"] for f in n0]))) if n0 else float("nan")
    ok_d = [f for f in n0 if np.isfinite(f["se_D"])]
    k_d = float(max(1.0, np.std([f["D"] for f in ok_d]) / np.median([f["se_D"] for f in ok_d]))) if ok_d else float("nan")
    import c25_inputs as ci
    complete = all(sum(not r.get("error") for r in by.get(n, [])) == plan[n][1] for n in SCENARIOS)
    out = {"phase": phase, "code": code_hash(), "store": path.name, "complete": bool(complete),
           "eligibility_counts": ci.eligible()[1], "critical_value_c": c, "interval_factor_k": k,
           "interval_factor_k_D": k_d, "scenarios": {}}
    for name in SCENARIOS:
        rs = by.get(name, [])
        n = len(rs)
        valid = [f for f in fits(name) if f["valid"]]
        truth_s1 = LATE_SLOPE[name]
        upper = [math.exp(Z_GAP * (f["s1_late"] + 1.96 * k * f["se_s1_late"])) for f in valid]
        lower = [math.exp(Z_GAP * (f["s1_late"] - 1.96 * k * f["se_s1_late"])) for f in valid]
        entry = {"data_sets": n, "errors": sum(bool(r.get("error")) for r in rs), "valid_share": len(valid) / n if n else None,
                 "declared_at_1.96": sum(zval(f) > 1.96 for f in valid) / n if n else None,
                 "declared_at_c": sum(zval(f) > c for f in valid) / n if n else None,
                 "median_bias_s1_late": float(np.median([f["s1_late"] - truth_s1 for f in valid])) if valid else None,
                 "s1_late_q": [float(x) for x in np.quantile([f["s1_late"] for f in valid], [0.025, 0.5, 0.975])] if valid else None,
                 "median_se_s1_late": float(np.median([f["se_s1_late"] for f in valid])) if valid else None,
                 "median_upper_R_late": float(np.median(upper)) if upper else None,
                 "median_lower_R_late": float(np.median(lower)) if lower else None,
                 "alpha_q": [float(x) for x in np.quantile([f["alpha"] for f in valid], [0.025, 0.5, 0.975])] if valid else None,
                 "problem_bounds_seen": sorted({b for f in fits(name) for b in f["problem_bounds"]}),
                 "median_added_rows": float(np.median([r["added_rows"] for r in rs if not r.get("error")])) if n else None,
                 "median_seconds": float(np.median([r["seconds"] for r in rs])) if rs else None}
        if name in COMPARE:
            pv = [f for f in fits(name, "period") if f["valid"]]
            entry["without_added"] = {"valid_share": len(pv) / n if n else None,
                                      "median_se_s1_late": float(np.median([f["se_s1_late"] for f in pv])) if pv else None,
                                      "declared_at_1.96": sum(zval(f) > 1.96 for f in pv) / n if n else None}
        out["scenarios"][name] = entry
    sc = out["scenarios"]
    if all(sc[n]["data_sets"] for n in SCENARIOS):
        out["G1_validity"] = bool(all(sc[n]["valid_share"] >= 0.95 for n in SCENARIOS))
        out["G2_bias"] = bool(all(sc[n]["median_bias_s1_late"] is not None and abs(sc[n]["median_bias_s1_late"]) <= 0.04
                                  for n in ("N0", "M", "O")))
        out["G3_worth_reading"] = bool(sc["P172"]["declared_at_c"] >= 0.80 and sc["N0"]["median_upper_R_late"] <= 1.5)
    if complete:
        out["stop"] = not (out["G1_validity"] and out["G2_bias"])
        out["read_values"] = bool(not out["stop"] and out["G3_worth_reading"])
    else:  # gates shown for information only; nothing may be decided on an incomplete store
        out["stop"], out["read_values"] = True, False
        out["incomplete"] = {n: f"{sum(not r.get('error') for r in by.get(n, []))}/{plan[n][1]}" for n in SCENARIOS}
    return out


Z_GAP = 2.192

if __name__ == "__main__":
    mode = sys.argv[1]
    if mode == "calibrate":
        calibrate()
    elif mode == "summary":
        res = summary(sys.argv[2], sys.argv[3] if len(sys.argv) > 3 else None)
        print(json.dumps(res, indent=1))
        if sys.argv[2] == "confirm" and res["complete"]:
            (HERE / "power_confirm_summary.json").write_text(json.dumps(res, indent=2))
        elif sys.argv[2] == "confirm":
            print("counted run incomplete: power_confirm_summary.json not written", res["incomplete"])
    else:
        run(mode)
