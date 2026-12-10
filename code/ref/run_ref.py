"""Referee checks.  Rules: REF_RULES.md (locked before any computation).
  python run_ref.py lock
  python run_ref.py a                 quadrature on the real fits (one worker, GPU 0 or REF_GPU)
  python run_ref.py run b03|b06|d     synthetic parts (GPU pool)
  python run_ref.py c                 added-observer censoring raised (C25 and C25T, one worker)
  python run_ref.py summary"""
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
for d in ("v2", "robust", "tail", "c25", "c25t", "conf", "simx", "fpe"):
    sys.path.insert(0, str(HERE.parent / d))
sys.path.insert(0, str(HERE))
ROOT = HERE.parents[1]
RES = ROOT / "paper_apj" / "results"
GRIDS = {"G0": ((23, 61, 45), 4.5), "G1": ((45, 61, 45), 4.5), "G2": ((45, 121, 89), 4.5), "G3": ((23, 61, 45), 5.5)}
PARTS = {"b03": {"reps": 100, "seed": 27500, "sigma": 0.3}, "b06": {"reps": 100, "seed": 27510, "sigma": 0.6},
         "d": {"reps": 200, "seed": 27520}}
PRACTICE_SEED = 27590
Z_GAP = 2.1924
SIZE_BAR, SIZE_HIGH, BIAS_BAR, VALID_FLOOR = 0.08, 0.15, 0.0096, 0.95
LIMIT_BAR = 0.10          # part B: the estimator's registered size bar
C25_C = 1.96              # the C25 stage's registered declaration constant
RAISES = {"x2": math.log(2.0), "x3": math.log(3.0)}
CODE = [HERE / "run_ref.py", HERE / "REF_RULES.md", HERE.parent / "simx" / "simulate_x.py",
        HERE.parent / "robust" / "robust_model.py", HERE.parent / "tail" / "tail_model.py",
        HERE.parent / "c25" / "c25_model.py", HERE.parent / "c25" / "c25_inputs.py", HERE.parent / "c25" / "real_c25.py",
        HERE.parent / "c25t" / "c25t_model.py", HERE.parent / "v2" / "model.py", HERE.parent / "v2" / "gate.py",
        HERE.parent / "v2" / "real_data.py", HERE.parent / "model.py", ROOT / "rows.npz"]
INPUTS = {"real_result.json": RES / "real_result.json", "tail_real_tail_result.json": RES / "tail_real_tail_result.json",
          "c25_real_result.json": RES / "c25_c25_real_result.json", "c25t_real_result.json": RES / "c25t_c25t_real_result.json",
          "rows.npz": ROOT / "rows.npz"}


def sha(p):
    return hashlib.sha256(Path(p).read_bytes()).hexdigest()


def code_hash():
    h = hashlib.sha256()
    for p in CODE:
        h.update(p.name.encode()); h.update(p.read_bytes())
    return h.hexdigest()


def check(code=True):
    if sha(HERE / "REF_RULES.md") != (HERE / "REF_RULES.sha256").read_text().split()[0]:
        raise SystemExit("REF_RULES.md does not match REF_RULES.sha256: STOP")
    if code and (HERE / "REF_CODE.sha256").read_text().split()[0] != code_hash():
        raise SystemExit("code differs from REF_CODE.sha256: STOP")


def inputs_block():
    return {k: sha(v) for k, v in INPUTS.items() if Path(v).exists()}


# ------------------------------------------------------------------ part A: quadrature

def part_a():
    check()
    import torch
    import robust_model as rm
    import tail_model as tm
    import model as v2
    import gate
    dev = torch.device(f"cuda:{os.environ.get('REF_GPU','0')}" if torch.cuda.is_available() else "cpu")
    rm.real_data.DEVICE = dev
    geo, y, det, lnv, m, sd = rm.primary()
    th12 = np.array(json.loads(INPUTS["real_result.json"].read_text())["results"]["primary"]["theta"], float)
    tailj = json.loads(INPUTS["tail_real_tail_result.json"].read_text())["primary"]
    th15, tshift = np.array(tailj["theta"], float), float(tailj.get("shift", 0.0))
    out = {"grids": {}, "A1": {}, "A2": {}, "A3": {}}
    built = {}
    for name, (nodes, radius) in GRIDS.items():
        g = v2.even_grid(*nodes, radius=radius)
        built[name] = tuple(x.to(dev) for x in g)
        out["grids"][name] = {"nodes_requested": list(nodes), "radius": radius, "nodes_kept": int(g[0].numel())}
        print(name, out["grids"][name], flush=True)

    def _chunk(data, lo, hi):
        """Eruptions [lo, hi) of `data`, with the event index remapped; per-row keys sliced, per-event keys cut."""
        ev = data["event"]
        m = (ev >= lo) & (ev < hi)
        out = {}
        for k, v in data.items():
            if k == "n_events":
                out[k] = int(hi - lo)
            elif k == "event":
                out[k] = (v[m] - lo)
            elif k == "z":
                out[k] = v[lo:hi]
            elif torch.is_tensor(v) and v.numel() == ev.numel():
                out[k] = v[m]
            else:
                out[k] = v
        return out

    def ll(fn, theta, data, grid, block=60):
        """Per-eruption log likelihood, evaluated in blocks of eruptions so that rows x nodes fits in memory."""
        th = torch.tensor(theta, dtype=torch.float64, device=dev)
        n = int(data["n_events"])
        parts = []
        with torch.no_grad():
            for lo in range(0, n, block):
                parts.append(fn(th, _chunk(data, lo, min(lo + block, n)), grid).cpu().numpy())
                torch.cuda.empty_cache() if dev.type == "cuda" else None
        return np.concatenate(parts)

    # primary (12 parameters, unshifted unit) and model T (15, at its own unit)
    data0, _ = v2.on_device(gate.tensors(geo, y, det), built["G0"], dev)
    base = {"primary": ll(v2.event_log_likelihood, th12, data0, built["G0"])}
    thT = th15.copy(); thT[0] += tshift
    dataT, _ = v2.on_device(rm.real_data.estimator_inputs({"geo": geo, "y": y, "detected": det, "groups": None,
                                                           "detection_only": False}, tshift)[0], built["G0"], dev)
    baseT = ll(lambda t, d, g: tm.event_log_likelihood(t, d, g, "T"), thT, dataT, built["G0"])
    for name in GRIDS:
        e = {}
        v = ll(v2.event_log_likelihood, th12, data0, built[name])
        e["primary"] = {"loss": float(-v.sum()), "max_rel_event": float(np.max(np.abs(np.expm1(v - base["primary"]))))}
        v = ll(lambda t, d, g: tm.event_log_likelihood(t, d, g, "T"), thT, dataT, built[name])
        e["modelT"] = {"loss": float(-v.sum()), "max_rel_event": float(np.max(np.abs(np.expm1(v - baseT))))}
        out["A1"][name] = e
        print("A1", name, json.dumps(e), flush=True)
    # A1 for model C25T (added rows), stored theta
    try:
        import c25_inputs as ci
        import c25t_model as cm25t
        import real_c25
        geoc, yc, detc = ci.primary()
        added = ci.added_geometry(geoc)
        vals = ci.added_values(added, True)  # read in the counted C25 stage 2; this stage is a follow-up on the same values
        cj = json.loads(INPUTS["c25t_real_result.json"].read_text())
        blk = cj["fits"]["full"]          # the counted full C25T fit
        thc, cshift = np.array(blk["theta"], float), float(blk.get("shift", 0.0))
        thc_fit = thc.copy()
        for k in ("a0e", "a0l"):
            thc_fit[cm25t.I[k]] += cshift
        dc = cm25t.build(geoc, yc, detc, added, vals["y"], vals["detected"], vals["limit"], cshift)
        bc = None
        for name in GRIDS:
            if GRIDS[name][0] == (45, 121, 89):   # 1073 rows x 243,157 nodes exceeds memory unchunked; see DEVIATIONS.md
                out["A1"].setdefault(name, {})["c25t"] = {"not_run": "exceeds GPU memory for this model's row count"}
                continue
            dd, gg = cm25t.on_device(dc, built[name], dev) if hasattr(cm25t, "on_device") else (dc, built[name])
            with torch.no_grad():
                v = cm25t.event_log_likelihood(torch.tensor(thc_fit, dtype=torch.float64, device=dev), dd, gg).cpu().numpy()
            if bc is None:
                bc = v
            out["A1"].setdefault(name, {})["c25t"] = {"loss": float(-v.sum()),
                                                      "max_rel_event": float(np.max(np.abs(np.expm1(v - bc))))}
            print("A1 c25t", name, json.dumps(out["A1"][name]["c25t"]), flush=True)
    except Exception as e:
        out["A1_c25t_error"] = repr(e)
        print("A1 c25t skipped:", repr(e)[:200], flush=True)
    # A2: refits of the primary on G1 and G2 from the five units
    inputs = {"geo": geo, "y": y, "detected": det, "groups": None, "detection_only": False}
    for name in ("G1", "G2"):
        nodes, radius = GRIDS[name]
        if out["grids"][name]["nodes_kept"] * 1015 * 8 > 1.5e9:   # one row x node tensor above 1.5 GB: the two-stage fit will not fit in 16 GB
            out["A2"][name] = {"not_run": f"refit skipped: {out['grids'][name]['nodes_kept']} nodes x 1015 rows "
                                          f"exceeds GPU memory for the two-stage fit; part A1 reports this grid's "
                                          f"likelihood at the stored theta instead"}
            print("A2", name, "skipped for memory", flush=True)
            continue
        tries = []
        for shift in rm.real_data.STARTS:
            data, fine = rm.real_data.estimator_inputs(inputs, shift)
            data, fine = v2.on_device(data, v2.even_grid(*nodes, radius=radius), dev)
            rough = tuple(g.to(dev) for g in gate.start_grid())
            t0 = time.time()
            r = v2.fit_two_stage(data, rough, fine)
            th = r["theta"].copy(); th[0] -= shift
            tries.append({"shift": shift, "loss": float(r["loss"]), "s1": float(th[3]), "se_s1": float(r["se"][3]),
                          "converged": bool(r["converged"]), "seconds": time.time() - t0})
            print("A2", name, f"shift {shift:+.1f} loss {r['loss']:.6f} s1 {th[3]:+.6f} ({tries[-1]['seconds']:.0f}s)", flush=True)
        best = min(tries, key=lambda t: t["loss"] if math.isfinite(t["loss"]) else math.inf)
        out["A2"][name] = {"best": best, "starts": tries, "delta_s1_vs_frozen": best["s1"] - 0.04175114466590031}
        print("A2", name, json.dumps(out["A2"][name]["best"]), flush=True)
    (HERE / "A_RESULT.json").write_text(json.dumps(out, indent=2))
    print("part A written")


# ------------------------------------------------------------------ parts B and D: synthetic

_S = {}


def _pick(queue):
    import torch
    gpu = queue.get()
    _S["device"] = torch.device(f"cuda:{gpu}") if gpu is not None else torch.device("cpu")


def _setup():
    if "geo" in _S:
        return _S
    import robust_model as rm
    import simulate_x as sx
    rm.real_data.DEVICE = _S["device"]
    geo, y, det, lnv, m, sd = rm.primary()
    limit = rm.gate.tensors(geo, y, det)["limit"].numpy()
    th12 = np.array(json.loads(INPUTS["real_result.json"].read_text())["results"]["primary"]["theta"], float)
    thT = np.array(json.loads(INPUTS["tail_real_tail_result.json"].read_text())["primary"]["theta"], float)
    early = np.asarray(geo["year"], int) <= 2017
    _S.update(rm=rm, sx=sx, geo=geo, y=y, det=det, limit=limit, th12=th12, thT=thT, early=early)
    return _S


def _best_of_five(rm, geo, y, det, gap):
    tries = []
    for shift in rm.real_data.STARTS:
        r = rm.frozen_fit(geo, y, det, shift); r["shift"] = shift
        tries.append(r)
    best = min(tries, key=lambda t: t["loss"] if math.isfinite(t["loss"]) else math.inf)
    s1, se = float(best["theta"][3]), float(best["se"][3])
    valid = bool(best["converged"] and math.isfinite(best["loss"]) and np.isfinite(se) and se > 0 and not best["at_bound"])
    return {"s1": s1, "se_s1": se, "ratio": math.exp(s1 * gap), "gap": gap, "valid": valid,
            "declared": bool(valid and abs(s1 / se) > 1.96), "loss": best["loss"], "shift": best["shift"],
            "at_bound": best["at_bound"], "converged": best["converged"]}


def one(job):
    part, rep, seed = job
    t0 = time.time()
    try:
        S = _setup(); rm, sx = S["rm"], S["sx"]
        geo, limit = S["geo"], S["limit"]
        row = {"job": [part, rep, seed], "part": part, "rep": rep, "error": None}
        rng = np.random.default_rng([seed, rep])
        if part.startswith("b"):
            sigma = PARTS[part]["sigma"]
            truth = np.concatenate([S["th12"], [math.log(2.0)]]); truth[3] = 0.0
            lim_true = limit + sigma * rng.standard_normal(limit.size)
            y, d, kept = rm.simulate_g(geo, lim_true, truth, rng)
            g0, yy, dd = geo, y, d
            if not kept.all():
                g0, yy, dd, _ = rm.real_data.subset(geo, y, d, kept[geo["event"]])
            est = rm.gate.tensors(g0, yy, dd)["limit"].numpy()
            craft = np.asarray(g0["craft"])
            gaps = [float(np.median(est[craft == c]) - np.mean(lim_true[np.asarray(geo["craft"]) == c])) for c in sorted(set(craft.tolist()))]
            row.update(sigma=sigma, dropped=int((~kept).sum()), limit_gap_by_craft=gaps,
                       fit=_best_of_five(rm, g0, yy, dd, Z_GAP))
        else:  # part d: model-T truth, s1 = 0, on the 2009-2017 subset
            early = S["early"]
            keep_rows = early[np.asarray(geo["event"])]
            ge, ye, de, _ = rm.real_data.subset(geo, S["y"], S["det"], keep_rows)
            lim_e = rm.gate.tensors(ge, ye, de)["limit"].numpy()
            th15, lp, dt = sx.theta_from_T(S["thT"]); th15 = th15.copy(); th15[3] = 0.0
            y, d, kept = sx.simulate(ge, lim_e, th15, lp, dt, rng)
            g0, yy, dd = ge, y, d
            if not kept.all():
                g0, yy, dd, _ = rm.real_data.subset(ge, y, d, kept[ge["event"]])
            z = np.asarray(g0["z"], float)
            first = np.array([np.flatnonzero(np.asarray(g0["event"]) == e)[0] for e in range(int(g0["n_events"]))])
            ze = z[first] if z.size == np.asarray(g0["event"]).size else z
            gap = float(ze[ze > np.quantile(ze, 2 / 3)].mean() - ze[ze <= np.quantile(ze, 1 / 3)].mean())
            row.update(dropped=int((~kept).sum()), eruptions=int(g0["n_events"]), gap=gap,
                       fit=_best_of_five(rm, g0, yy, dd, gap))
        row["seconds"] = time.time() - t0
    except Exception as e:
        row = {"job": [part, rep, seed], "part": part, "rep": rep, "error": repr(e),
               "trace": traceback.format_exc()[-1200:], "seconds": time.time() - t0}
    return row


def store(part):
    return HERE / f"rows_{part}_{code_hash()[:12]}.jsonl"


def run(part, practice=False):
    check(code=not practice)
    seed = PRACTICE_SEED if practice else PARTS[part]["seed"]
    reps = 4 if practice else PARTS[part]["reps"]
    path = HERE / f"practice_{part}.jsonl" if practice else store(part)
    done = set()
    if path.exists():
        for line in path.read_text().splitlines():
            r = json.loads(line)
            if not r.get("error"):
                done.add(tuple(r["job"]))
    jobs = [(part, rep, seed) for rep in range(reps) if (part, rep, seed) not in done]
    gpus = [int(g) for g in os.environ.get("REF_GPUS", "1,2,3,4,5,6,7").split(",") if g]
    per = int(os.environ.get("REF_PER_GPU", "2"))
    ctx = get_context("spawn"); q = ctx.Queue()
    for g in gpus * per:
        q.put(g)
    print(f"{path.name}: {len(jobs)} jobs, GPUs {gpus} x {per}", flush=True)
    with ctx.Pool(len(gpus) * per, initializer=_pick, initargs=(q,)) as pool, path.open("a") as out:
        for k, row in enumerate(pool.imap_unordered(one, jobs), 1):
            out.write(json.dumps(row) + "\n"); out.flush()
            if k % 10 == 0 or row.get("error"):
                print(time.strftime("%H:%M:%S"), k, "/", len(jobs), part, row["rep"],
                      "error " + row["error"][:110] if row.get("error") else f"{row['seconds']:.0f}s", flush=True)
    print("finished", part, flush=True)


# ------------------------------------------------------------------ part C: added-observer censoring

def part_c():
    check()
    import c25_inputs as ci
    import real_c25
    import c25_model as cm
    out = {}
    geo, y, det = ci.primary()
    added = ci.added_geometry(geo)
    vals = ci.added_values(added, True)  # read in the counted C25 stage 2; this stage is a follow-up on the same values
    base_lim = np.asarray(vals["limit"], float).copy()
    nd = ~np.asarray(vals["detected"], bool)
    craft = np.asarray(added["craft"])
    for tag, bump in RAISES.items():
        v = {k: (np.array(x) if isinstance(x, np.ndarray) else x) for k, x in vals.items()}
        v["limit"] = base_lim.copy(); v["limit"][nd] += bump
        above = 0
        for c in sorted(set(craft.tolist())):
            m = craft == c
            dets = np.asarray(vals["y"], float)[m & ~nd]
            if dets.size:
                above += int(np.sum(v["limit"][m & nd] > dets.min()))
        r = real_c25.fit_best(geo, y, det, added, v, label=f"C25 {tag}")
        z = r["s1_late"] / r["se_s1_late"] if r["se_s1_late"] > 0 else float("nan")
        out[f"C25_{tag}"] = {"raise_ln": bump, "s1_late": float(r["s1_late"]), "se": float(r["se_s1_late"]), "z": float(z),
                             "ratio_late": math.exp(float(r["s1_late"]) * 2.192), "loss": float(r["loss"]),
                             "shift": r["shift"], "valid": bool(r["valid"]),
                             "declared_at_registered_c": bool(abs(z) > C25_C),
                             "raised_limits_above_a_detection": above, "non_detections_raised": int(nd.sum())}
        print("C25", tag, json.dumps(out[f"C25_{tag}"]), flush=True)
    # the same two raises through model C25T (the follow-up with a far component), five units, lowest loss
    try:
        import c25t_model as mt
        import torch
        dev = torch.device(f"cuda:{os.environ.get('REF_GPU','0')}" if torch.cuda.is_available() else "cpu")
        for tag, bump in RAISES.items():
            lim = base_lim.copy(); lim[nd] += bump
            tries = []
            for shift in ci.real_data.STARTS:
                t0 = time.time()
                data = mt.build(geo, y, det, added, vals["y"], vals["detected"], lim, shift)
                r = mt.estimate(data, mt.gate.start_grid(), mt.gate.integration_grid(), dev)
                th = np.array(r["theta"], float)
                for k in ("a0e", "a0l"):
                    th[mt.I[k]] -= shift
                tries.append({"shift": shift, "loss": float(r["loss"]), "valid": bool(r.get("valid", True)),
                              "theta": [float(x) for x in th], "se": [float(x) for x in np.asarray(r["se"], float)],
                              "seconds": time.time() - t0})
                print(f"  C25T {tag} shift {shift:+.1f}: loss {r['loss']:.4f} ({tries[-1]['seconds']:.0f}s)", flush=True)
            best = min(tries, key=lambda t: t["loss"] if math.isfinite(t["loss"]) else math.inf)
            i_s1l = mt.I["s1l"] if "s1l" in mt.I else mt.I.get("s1_late")
            s1l, sel = best["theta"][i_s1l], best["se"][i_s1l]
            out[f"C25T_{tag}"] = {"raise_ln": bump, "s1_late": s1l, "se": sel,
                                  "z": (s1l / sel if sel > 0 else float("nan")),
                                  "core_ratio_late": math.exp(s1l * 2.192), "loss": best["loss"],
                                  "shift": best["shift"], "valid": best["valid"]}
            print("C25T", tag, json.dumps(out[f"C25T_{tag}"]), flush=True)
    except Exception as e:
        out["C25T_error"] = repr(e)
        print("C25T skipped:", repr(e)[:220], flush=True)
    (HERE / "C_RESULT.json").write_text(json.dumps({"inputs": inputs_block(), "fits": out}, indent=2))
    print("part C written")


# ------------------------------------------------------------------ summary

def _wilson(k, n):
    if not n:
        return None
    p, z = k / n, 1.96
    den = 1 + z * z / n
    c = (p + z * z / (2 * n)) / den
    h = z * math.sqrt(p * (1 - p) / n + z * z / (4 * n * n)) / den
    return [c - h, c + h]


def _q(v, qs=(0.025, 0.5, 0.975)):
    v = np.asarray([x for x in v if x is not None and np.isfinite(x)], float)
    return [float(x) for x in np.quantile(v, qs)] if v.size else None


def _rates(fits, truth=0.0):
    valid = [f for f in fits if f["valid"]]
    n, nv = len(fits), len(valid)
    k = sum(1 for f in valid if f["declared"])
    s1 = np.array([f["s1"] for f in valid]); se = np.array([f["se_s1"] for f in valid])
    o = {"attempted": n, "valid": nv, "valid_share": nv / n if n else None,
         "declaration_rate": k / nv if nv else None, "wilson95": _wilson(k, nv),
         "s1_quantiles": _q(s1), "ratio_quantiles": _q([f["ratio"] for f in valid]),
         "median_s1": float(np.median(s1)) if nv else None,
         "median_bias": (float(np.median(s1)) - truth) if nv else None,
         "sd_s1": float(np.std(s1, ddof=1)) if nv > 1 else None, "median_se": float(np.median(se)) if nv else None,
         "k_factor": float(max(1.0, np.std(s1, ddof=1) / np.median(se))) if nv > 1 else None}
    if nv:
        b = o["median_bias"]; kf = o["k_factor"]
        o["coverage"] = {"nominal": float(np.mean(np.abs((s1 - truth) / se) <= 1.96)),
                         "k_widened": float(np.mean(np.abs((s1 - truth) / (kf * se)) <= 1.96)),
                         "bias_shifted": float(np.mean(np.abs((s1 - b - truth) / se) <= 1.96))}
    return o


def _rows(part):
    """Every rows_<part>_*.jsonl, whatever code hash wrote it; the hashes are reported with the result."""
    rows, err, files = {}, 0, []
    for p in sorted(HERE.glob(f"rows_{part}_*.jsonl")):
        files.append(p.name)
        for line in p.read_text().splitlines():
            r = json.loads(line)
            if r.get("error"):
                err += 1
            else:
                rows[r["rep"]] = r
    return [rows[k] for k in sorted(rows)], err, files


def summary():
    check()
    out = {"code": code_hash(), "rules_sha256": (HERE / "REF_RULES.sha256").read_text().split()[0],
           "inputs": inputs_block(), "parts": {}}
    if (HERE / "A_RESULT.json").exists():
        a = json.loads((HERE / "A_RESULT.json").read_text())
        d1 = a["A2"].get("G1", {}).get("delta_s1_vs_frozen")
        d2 = a["A2"].get("G2", {}).get("delta_s1_vs_frozen")
        worst = max(abs(x) for x in (d1, d2) if x is not None) if (d1 is not None or d2 is not None) else None
        a["reading"] = (None if worst is None else
                        "(A-i) the frozen grid resolves the integral at the real noise" if worst <= 0.0029 else
                        "(A-ii) the grid moves s1 by less than half a standard error; the frozen value stands, the finer-grid value is reported beside it"
                        if worst <= 0.0144 else
                        "(A-iii) the frozen grid does not resolve the integral; the finer-grid refit becomes the quoted estimate")
        a["worst_delta_s1"] = worst
        out["parts"]["A"] = a
    for part in ("b03", "b06"):
        R, err, files = _rows(part)
        if not R:
            continue
        e = {"sigma_L": PARTS[part]["sigma"], "attempted": len(R), "errors": err, "row_files": files,
             "complete": len(R) == PARTS[part]["reps"] and err == 0, **_rates([r["fit"] for r in R])}
        gaps = np.array([r["limit_gap_by_craft"] for r in R], float)
        e["median_limit_gap_by_craft"] = [float(np.median(gaps[:, j])) for j in range(gaps.shape[1])]
        r_ = e["declaration_rate"]
        e["reading"] = (None if r_ is None else
                        f"random limits of sd {PARTS[part]['sigma']} inflate the size to {r_:.2f}, above the registered {LIMIT_BAR:.2f}"
                        if r_ > LIMIT_BAR else
                        f"random limits of sd {PARTS[part]['sigma']} do not inflate the size ({r_:.2f} at or below {LIMIT_BAR:.2f})")
        out["parts"][part] = e
    R, err, files_d = _rows("d")
    if R:
        real = json.loads(INPUTS["real_result.json"].read_text())["results"]
        er = real.get("R5 2009-2017") or real.get("R5 2009-2017".replace(" ", ""))
        s1e, see = float(er["theta"][3]), float(er["se_all"][3] if "se_all" in er else er["se"][3])
        gap_e = float(np.median([r["gap"] for r in R]))
        e = {"attempted": len(R), "errors": err, "row_files": files_d, "complete": len(R) == PARTS["d"]["reps"] and err == 0,
             "eruptions": R[0]["eruptions"], "gap_early": gap_e, "s1_early": s1e, "se_early": see,
             **_rates([r["fit"] for r in R])}
        b, kf, rate = e["median_bias"], e["k_factor"], e["declaration_rate"]
        if b is not None:
            e["size_label"] = "correctly sized" if rate <= SIZE_BAR else "mildly over-sized" if rate <= SIZE_HIGH else "over-sized"
            e["bias_label"] = "no material bias" if abs(b) <= BIAS_BAR else f"biased ({'+' if b > 0 else '-'})"
            e["early_companion"] = {"ratio": math.exp((s1e - b) * gap_e),
                                    "interval": [math.exp((s1e - b + k * 1.96 * kf * see) * gap_e) for k in (-1, 1)]}
        out["parts"]["d"] = e
    if (HERE / "C_RESULT.json").exists():
        c = json.loads((HERE / "C_RESULT.json").read_text())
        f = c["fits"]
        survives = all(v.get("declared_at_registered_c") for k, v in f.items() if k.startswith("C25_"))
        c["reading"] = ("the declared widening of 2018-2023 does not rest on the level at which the added non-detections are censored"
                        if survives else "the declaration depends on that level; the unresolved reading of 2018-2023 is reinforced")
        out["parts"]["C"] = c
    (HERE / "REF_RESULT.json").write_text(json.dumps(out, indent=2))
    print(json.dumps({k: (v.get("reading") or {kk: vv for kk, vv in v.items() if kk in ("declaration_rate", "median_bias", "size_label", "bias_label", "early_companion", "reading", "complete")})
                      for k, v in out["parts"].items()}, indent=1, default=str)[:4000])


if __name__ == "__main__":
    cmd = sys.argv[1]
    if cmd == "lock":
        check(code=False); (HERE / "REF_CODE.sha256").write_text(code_hash() + "  ref code\n"); print("locked", code_hash())
    elif cmd == "a":
        part_a()
    elif cmd == "c":
        part_c()
    elif cmd == "run":
        run(sys.argv[2])
    elif cmd == "practice":
        run(sys.argv[2], practice=True)
    elif cmd == "summary":
        summary()
