"""cal2 stage.  Rules: CAL2_RULES.md.  Parts: A (part Q's 100 null sets refitted best-of-five, plain and corrected),
B1/B2/B4 (size, bias, coverage under the far component as fitted, the cusp as fitted, the asymmetric far component as
fitted), C (power at s1 = 0.10 under B1's truth).  Usage:
  python run_cal2.py precheck B1|B2|B4|C      detection shares of the truth (20 practice sets, CPU)
  python run_cal2.py practice A|B1|B2|B4|C    4-set dry run on practice seeds (may change the code, never the rules)
  python run_cal2.py lock                     write CAL2_CODE.sha256
  python run_cal2.py run A|B1|B2|B4|C         counted run (resumable rows_<part>_<codehash>.jsonl)
  python run_cal2.py summary                  CAL2_RESULT.json
GPUs: CAL2_GPUS (default 1,2,3,4,5,6,7) x CAL2_PER_GPU (default 2); every GPU must show at least 8 GB free."""
from __future__ import annotations

import hashlib
import json
import math
import os
import platform
import subprocess
import sys
import time
import traceback
from multiprocessing import get_context
from pathlib import Path

import numpy as np

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE))
for d in ("conf", "robust", "tail", "c25", "simx", "fpe"):
    sys.path.insert(0, str(HERE.parent / d))
ROOT = HERE.parents[1]
RES = ROOT / "paper_apj" / "results"
CODE = [HERE / "run_cal2.py", HERE / "CAL2_RULES.md", HERE.parent / "simx" / "simulate_x.py", HERE.parent / "simx" / "test_simx.py",
        HERE.parent / "robust" / "robust_model.py", HERE.parent / "tail" / "tail_model.py", HERE.parent / "conf" / "conf_model.py",
        HERE.parent / "v2" / "model.py", HERE.parent / "v2" / "gate.py", HERE.parent / "v2" / "real_data.py", HERE.parent / "model.py",
        ROOT / "rows.npz"]
INPUTS = {"rows_q": None, "real_result.json": RES / "real_result.json", "tail_real_tail_result.json": RES / "tail_real_tail_result.json",
          "robust_rows_stage2.jsonl": HERE.parent / "robust" / "rows_stage2.jsonl", "fpe_real_fpe_result.json": HERE.parent / "fpe" / "real_fpe_result.json"}
PARTS = {"A": {"reps": 100, "seed": 26700}, "B1": {"reps": 200, "seed": 27000}, "B2": {"reps": 200, "seed": 27010},
         "B4": {"reps": 200, "seed": 27020}, "C": {"reps": 100, "seed": 27100}}
PRACTICE = {"A": 27090, "B1": 27190, "B2": 27191, "B4": 27192, "C": 27193, "dry": 27290}
S1_C = 0.10
LAMBDA_MIN = 30.0
Z_GAP = 2.1924
SIZE_BAR, SIZE_BAR_HIGH, POWER_BAR, VALID_FLOOR = 0.08, 0.15, 0.80, 0.95
PRIMARY_S1, PRIMARY_SE = 0.0418, 0.0287
BIAS_BAR = PRIMARY_SE / 3.0
REAL_PZ_RATIO, REAL_PZ_Z = 1.1445, 2.2015
REGEN_TOL_S1, REGEN_TOL_SE = 1e-5, 1e-4
OBSERVED_SHARE, SHARE_TOL = 709 / 1015, 0.03
TRUTH_LABEL = {"B1": "the far component as fitted (model T)", "B2": "the cusp as fitted (model G)",
               "B4": "the asymmetric far component as fitted (variant TEW)", "C": "the far component as fitted (model T), s1 = 0.10"}


def sha(p):
    return hashlib.sha256(Path(p).read_bytes()).hexdigest()


def code_hash():
    h = hashlib.sha256()
    for p in CODE:
        h.update(p.name.encode())
        h.update(p.read_bytes())
    return h.hexdigest()


def rows_q_file():
    files = sorted((HERE.parent / "conf").glob("rows_q_*.jsonl"))
    if len(files) != 1:
        raise SystemExit(f"expected one rows_q file, found {files}")
    return files[0]


def inputs_block():
    out = {k: sha(v) for k, v in INPUTS.items() if v is not None}
    out["rows_q"] = sha(rows_q_file())
    return out


def check_rules(code=True):
    if sha(HERE / "CAL2_RULES.md") != (HERE / "CAL2_RULES.sha256").read_text().split()[0]:
        raise SystemExit("CAL2_RULES.md does not match CAL2_RULES.sha256: STOP")
    if code and (HERE / "CAL2_CODE.sha256").read_text().split()[0] != code_hash():
        raise SystemExit("code differs from CAL2_CODE.sha256: STOP")


def stored_q_rows():
    rows = [json.loads(l) for l in rows_q_file().read_text().splitlines()]
    return {r["rep"]: r for r in rows if not r.get("error")}


# ------------------------------------------------------------------ truths

def truths():
    """(theta15, log_p, dt) per part, in the unit frame of the primary limits; nothing but s1 changed."""
    import simulate_x as sx
    th12 = np.array(json.loads((RES / "real_result.json").read_text())["results"]["primary"]["theta"], float)
    thT = np.array(json.loads((RES / "tail_real_tail_result.json").read_text())["primary"]["theta"], float)
    g_rows = [json.loads(l) for l in (HERE.parent / "robust" / "rows_stage2.jsonl").read_text().splitlines()]
    g = [r for r in g_rows if r.get("variant") == "p free" and float(r.get("shift", 9)) == 0.0 and not r.get("error")]
    if len(g) != 1:
        raise SystemExit(f"expected one model-G 'p free' row at shift 0.0, found {len(g)}")
    thG = np.array(g[0]["theta"], float)
    thEW = np.array(json.loads((HERE.parent / "fpe" / "real_fpe_result.json").read_text())["TEW"]["best"]["theta"], float)
    out = {}
    t, lp, dt = sx.theta_from_T(thT); t = t.copy(); t[3] = 0.0; out["B1"] = (t, lp, dt)
    t, lp, dt = sx.theta_from_G(thG); t = t.copy(); t[3] = 0.0; out["B2"] = (t, lp, dt)
    t, lp, dt = sx.theta_from_EW(thEW); t = t.copy(); t[3] = 0.0; out["B4"] = (t, lp, dt)
    t, lp, dt = sx.theta_from_T(thT); t = t.copy(); t[3] = S1_C; out["C"] = (t, lp, dt)
    out["A12"] = th12
    return out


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
    import simulate_x as sx
    rm.real_data.DEVICE = _S["device"]
    geo, y, det, lnv, m, sd = rm.primary()
    data = rm.gate.tensors(geo, y, det)
    _S.update(rm=rm, cm=cm, sx=sx, geo=geo, limit=data["limit"].numpy(), truths=truths())
    return _S


def _best_of_five(rm, geo, y, det, gap):
    tries = []
    for shift in rm.real_data.STARTS:
        r = rm.frozen_fit(geo, y, det, shift)
        r["shift"] = shift
        tries.append(r)
    best = min(tries, key=lambda t: t["loss"] if math.isfinite(t["loss"]) else math.inf)
    s1, se = float(best["theta"][3]), float(best["se"][3])
    valid = bool(best["converged"] and math.isfinite(best["loss"]) and np.isfinite(se) and se > 0 and not best["at_bound"])
    s0 = [t for t in tries if t["shift"] == 0.0][0]
    return {"s1": s1, "se_s1": se, "z": (s1 / se if valid else float("nan")), "ratio": math.exp(s1 * gap), "gap": gap,
            "declared": bool(valid and abs(s1 / se) > 1.96), "a1": float(best["theta"][1]), "s0": float(best["theta"][2]),
            "loss": best["loss"], "shift": best["shift"], "converged": best["converged"], "at_bound": best["at_bound"],
            "valid": valid, "theta": [float(x) for x in best["theta"]],
            "shift0": {"s1": float(s0["theta"][3]), "se_s1": float(s0["se"][3]), "loss": s0["loss"], "converged": s0["converged"], "at_bound": s0["at_bound"]},
            "starts": [{"shift": t["shift"], "loss": t["loss"], "s1": float(t["theta"][3])} for t in tries]}


def one(job):
    part, rep, seed = job
    start = time.time()
    try:
        S = _setup()
        rm, cm, sx, geo, limit = S["rm"], S["cm"], S["sx"], S["geo"], S["limit"]
        row = {"job": [part, rep, seed], "part": part, "rep": rep, "seed": seed, "error": None}
        if part == "A":
            truth = np.concatenate([S["truths"]["A12"], [math.log(2.0)]])
            truth[3] = 0.0
            y, d, kept = rm.simulate_g(geo, limit, truth, np.random.default_rng([seed, rep]))
            g0, yy, dd = geo, y, d
            if not kept.all():
                g0, yy, dd, _ = rm.real_data.subset(geo, y, d, kept[geo["event"]])
            plain = _best_of_five(rm, g0, yy, dd, Z_GAP)
            gcor, gap_c, missing = cm.projected_geo(g0, LAMBDA_MIN, False)
            corr = _best_of_five(rm, gcor, yy, dd, gap_c)
            row.update(dropped=int((~kept).sum()), gap_corrected=gap_c, eruptions_without_L1=missing, plain=plain, corrected=corr)
        else:
            theta, log_p, dt = S["truths"][part]
            y, d, kept = sx.simulate(geo, limit, theta, log_p, dt, np.random.default_rng([seed, rep]))
            g0, yy, dd = geo, y, d
            if not kept.all():
                g0, yy, dd, _ = rm.real_data.subset(geo, y, d, kept[geo["event"]])
            fit = _best_of_five(rm, g0, yy, dd, Z_GAP)
            row.update(dropped=int((~kept).sum()), detections=int(dd.sum()), rows=int(dd.size), fit=fit,
                       truth_s1=float(theta[3]), truth_p=math.exp(log_p), truth_dt=dt)
        row["seconds"] = time.time() - start
    except Exception as e:
        row = {"job": [part, rep, seed], "part": part, "rep": rep, "seed": seed, "error": repr(e), "trace": traceback.format_exc()[-1500:],
               "seconds": time.time() - start}
    return row


def store(part):
    return HERE / f"rows_{part}_{code_hash()[:12]}.jsonl"


def _done(path):
    done = set()
    if path.exists():
        for line in path.read_text().splitlines():
            r = json.loads(line)
            if not r.get("error"):
                done.add(tuple(r["job"]))
    return done


def _check_regeneration(row, stored):
    ref = stored.get(row["rep"])
    if ref is None:
        raise SystemExit(f"no stored single-unit row for rep {row['rep']}")
    s0 = row["plain"]["shift0"]
    ds, dse = abs(s0["s1"] - ref["s1_uncorrected"]), abs(s0["se_s1"] - ref["se_s1_uncorrected"])
    print(f"regeneration check rep {row['rep']}: |delta s1| {ds:.2e} (tol {REGEN_TOL_S1}), |delta se| {dse:.2e} (tol {REGEN_TOL_SE}), "
          f"dropped {row['dropped']} (stored {ref['dropped']})", flush=True)
    return ds <= REGEN_TOL_S1 and dse <= REGEN_TOL_SE and row["dropped"] == ref["dropped"]


def _gpus():
    gpus = [int(g) for g in os.environ.get("CAL2_GPUS", "1,2,3,4,5,6,7").split(",") if g]
    try:
        q = subprocess.run(["nvidia-smi", "--query-gpu=index,memory.free", "--format=csv,noheader,nounits"], capture_output=True, text=True, timeout=20).stdout
        free = {int(a): float(b) for a, b in (l.split(",") for l in q.strip().splitlines())}
        kept = [g for g in gpus if free.get(g, 0) >= 8000]
        if kept != gpus:
            print("GPUs dropped for < 8 GB free:", sorted(set(gpus) - set(kept)), flush=True)
        gpus = kept
    except Exception as e:
        print("nvidia-smi unavailable:", e, flush=True)
    if not gpus:
        raise SystemExit("no GPU with 8 GB free")
    return gpus


def _run_jobs(jobs, path, first_alone=None, stored=None):
    gpus = _gpus()
    per = int(os.environ.get("CAL2_PER_GPU", "2"))
    ctx = get_context("spawn")
    if first_alone is not None:
        queue = ctx.Queue()
        queue.put(gpus[0])
        with ctx.Pool(1, initializer=_pick, initargs=(queue,)) as pool, path.open("a") as out:
            row = pool.apply(one, (first_alone,))
            if row.get("error"):
                raise SystemExit("first job failed: " + row["error"])
            if stored is not None and not _check_regeneration(row, stored):
                raise SystemExit("the regenerated data set does not reproduce the stored single-unit fit: STOP (rules)")
            out.write(json.dumps(row) + "\n")
        jobs = [j for j in jobs if tuple(j) != tuple(first_alone)]
    queue = ctx.Queue()
    for g in gpus * per:
        queue.put(g)
    print(f"{path.name}: {len(jobs)} jobs, GPUs {gpus} x {per}", flush=True)
    with ctx.Pool(len(gpus) * per, initializer=_pick, initargs=(queue,)) as pool, path.open("a") as out:
        for k, row in enumerate(pool.imap_unordered(one, jobs), 1):
            out.write(json.dumps(row) + "\n")
            out.flush()
            if k % 10 == 0 or row.get("error"):
                print(time.strftime("%H:%M:%S"), k, "/", len(jobs), row["part"], row["rep"],
                      "error " + row["error"][:120] if row.get("error") else f"{row['seconds']:.0f}s", flush=True)


def run(part):
    check_rules(code=True)
    path = store(part)
    done = _done(path)
    seed = PARTS[part]["seed"]
    jobs = [(part, rep, seed) for rep in range(PARTS[part]["reps"]) if (part, rep, seed) not in done]
    first = None
    stored = None
    if part == "A":
        stored = stored_q_rows()
        if set(stored) != set(range(PARTS["A"]["reps"])):
            raise SystemExit("the stored rows_q reps are not 0..99: STOP")
        if (part, 0, seed) in [tuple(j) for j in jobs]:
            first = (part, 0, seed)
    _run_jobs(jobs, path, first_alone=first, stored=stored)
    print("finished", part, flush=True)


def practice(part):
    check_rules(code=False)
    seed = PRACTICE["dry"] if part != "A" else PRACTICE["A"]
    path = HERE / f"practice_{part}.jsonl"
    jobs = [(part, rep, seed) for rep in range(4)]
    _run_jobs(jobs, path)
    rows = [json.loads(l) for l in path.read_text().splitlines()]
    for r in rows:
        if r.get("error"):
            print("PRACTICE ERROR", r["error"][:300])
        else:
            f = r.get("fit") or r.get("plain")
            print(f"practice {part} rep {r['rep']}: s1 {f['s1']:+.4f} se {f['se_s1']:.4f} valid {f['valid']} unit {f['shift']} ({r['seconds']:.0f}s)")


def precheck(part):
    """Rules: the simulated detection share of a truth against the observed table (20 practice sets, CPU)."""
    check_rules(code=False)
    import torch
    _S["device"] = torch.device("cpu")
    S = _setup()
    theta, log_p, dt = S["truths"][part]
    geo, limit = S["geo"], S["limit"]
    shares, thirds, bands = [], [], []
    z = np.asarray(geo["z"], float)
    q1, q2 = np.quantile(z, 1 / 3), np.quantile(z, 2 / 3)
    third = np.where(z <= q1, 0, np.where(z > q2, 2, 1))[geo["event"]]
    dist = np.abs((geo["shift"] - geo["L"] - S["rm"].v2.OFFSET + 180.0) % 360.0 - 180.0)
    band = np.minimum((dist // 30).astype(int), 5)
    for rep in range(20):
        y, d, kept = S["sx"].simulate(geo, limit, theta, log_p, dt, np.random.default_rng([PRACTICE[part], rep]))
        shares.append(d.mean())
        tb = np.zeros((3, 6))
        for t in range(3):
            for b in range(6):
                sel = (third == t) & (band == b)
                tb[t, b] = d[sel].mean() if sel.any() else np.nan
        bands.append(tb)
    med = float(np.median(shares))
    out = {"part": part, "truth_label": TRUTH_LABEL[part], "simulated_share_median": med, "simulated_share_95": [float(np.quantile(shares, 0.025)), float(np.quantile(shares, 0.975))],
           "observed_share": OBSERVED_SHARE, "within_tolerance": bool(abs(med - OBSERVED_SHARE) <= SHARE_TOL),
           "share_by_third_and_band_median": np.nanmedian(np.stack(bands), axis=0).round(3).tolist(),
           "theta15": [float(x) for x in theta], "log_p": float(log_p), "dt": float(dt)}
    (HERE / f"precheck_{part}.json").write_text(json.dumps(out, indent=2))
    print(json.dumps({k: v for k, v in out.items() if k not in ("theta15",)}, indent=1))


def lock():
    check_rules(code=False)
    (HERE / "CAL2_CODE.sha256").write_text(code_hash() + "  cal2 code\n")
    print("locked", code_hash())


# ------------------------------------------------------------------ summary

def _wilson(k, n):
    if n == 0:
        return None
    p, zc = k / n, 1.96
    den = 1 + zc ** 2 / n
    c = (p + zc ** 2 / (2 * n)) / den
    h = zc * math.sqrt(p * (1 - p) / n + zc ** 2 / (4 * n ** 2)) / den
    return [c - h, c + h]


def _q(v, qs=(0.025, 0.5, 0.975)):
    v = np.asarray([x for x in v if x is not None and np.isfinite(x)], float)
    return [float(x) for x in np.quantile(v, qs)] if v.size else None


def _rates(fits, truth_s1=0.0):
    valid = [f for f in fits if f["valid"]]
    n, nv = len(fits), len(valid)
    k = sum(1 for f in valid if f["declared"])
    s1 = np.array([f["s1"] for f in valid]); se = np.array([f["se_s1"] for f in valid])
    out = {"attempted": n, "valid": nv, "valid_share": nv / n if n else None,
           "declaration_rate": k / nv if nv else None, "wilson95": _wilson(k, nv),
           "declaration_rate_all_invalid_declared": (k + (n - nv)) / n if n else None,
           "declaration_rate_all_invalid_not": k / n if n else None,
           "s1_quantiles": _q(s1), "ratio_quantiles": _q([f["ratio"] for f in valid]),
           "median_s1": float(np.median(s1)) if nv else None, "median_bias": (float(np.median(s1)) - truth_s1) if nv else None,
           "sd_s1": float(np.std(s1, ddof=1)) if nv > 1 else None, "median_se": float(np.median(se)) if nv else None,
           "k_factor": float(max(1.0, np.std(s1, ddof=1) / np.median(se))) if nv > 1 else None,
           "median_a1": float(np.median([f["a1"] for f in valid])) if nv else None,
           "median_s0": float(np.median([f["s0"] for f in valid])) if nv else None,
           "bounds_hit": sorted({b for f in fits for b in (f["at_bound"] or [])})}
    if nv:
        b = out["median_bias"]; kf = out["k_factor"]
        cov_nom = np.mean(np.abs((s1 - truth_s1) / se) <= 1.96)
        cov_k = np.mean(np.abs((s1 - truth_s1) / (kf * se)) <= 1.96)
        cov_bias = np.mean(np.abs((s1 - b - truth_s1) / se) <= 1.96)
        out["coverage"] = {"nominal": float(cov_nom), "k_widened": float(cov_k), "bias_shifted": float(cov_bias)}
    return out


def _rows(part):
    path = store(part)
    rows = {}
    errors = 0
    if path.exists():
        for line in path.read_text().splitlines():
            r = json.loads(line)
            if r.get("error"):
                errors += 1
            else:
                rows[r["rep"]] = r
    return [rows[k] for k in sorted(rows)], errors


def summary():
    check_rules(code=True)
    out = {"code": code_hash(), "rules_sha256": (HERE / "CAL2_RULES.sha256").read_text().split()[0], "inputs": inputs_block(),
           "environment": {"python": platform.python_version(), "numpy": np.__version__}, "parts": {}}
    try:
        import torch
        out["environment"]["torch"] = torch.__version__
    except Exception:
        pass
    A, errA = _rows("A")
    if A:
        stored = stored_q_rows()
        pa = _rates([r["plain"] for r in A]); ca = _rates([r["corrected"] for r in A])
        pair = {"plain": {"both": 0, "five_only": 0, "single_only": 0, "neither": 0, "discordant": []},
                "corrected": {"both": 0, "five_only": 0, "single_only": 0, "neither": 0, "discordant": []}}
        regen, dplain, dcorr, improve = [], [], [], []
        for r in A:
            ref = stored.get(r["rep"])
            ok = _check_regeneration_quiet(r, ref)
            regen.append(ok)
            if ref is None or not ok:
                continue
            for key, zkey, skey in (("plain", "z_uncorrected", "s1_uncorrected"), ("corrected", "z", "s1")):
                f = r[key]
                if not f["valid"] or not ref["valid"]:
                    continue
                five, single = f["declared"], abs(ref[zkey]) > 1.96
                cell = "both" if five and single else "five_only" if five else "single_only" if single else "neither"
                pair[key][cell] += 1
                if five != single:
                    pair[key]["discordant"].append({"rep": r["rep"], "z_five": f["z"], "z_single": ref[zkey]})
                (dplain if key == "plain" else dcorr).append(abs(f["s1"] - ref[skey]))
            improve.append(r["plain"]["shift0"]["loss"] - r["plain"]["loss"])
        corr_valid = [r["corrected"] for r in A if r["corrected"]["valid"]]
        zc = np.array([f["z"] for f in corr_valid])
        five_rate = ca["declaration_rate"]
        out["parts"]["A"] = {
            "attempted": len(A), "errors": errA, "complete": len(A) == PARTS["A"]["reps"] and errA == 0,
            "regeneration_failed_reps": [r["rep"] for r, ok in zip(A, regen) if not ok],
            "plain_five_unit": pa, "corrected_five_unit": ca, "paired": pair,
            "abs_s1_change": {"plain": {"median": float(np.median(dplain)), "max": float(np.max(dplain))} if dplain else None,
                              "corrected": {"median": float(np.median(dcorr)), "max": float(np.max(dcorr))} if dcorr else None},
            "loss_improvement_over_shift0": {"share_above_1e-6": float(np.mean(np.array(improve) > 1e-6)) if improve else None,
                                             "median": float(np.median(improve)) if improve else None, "max": float(np.max(improve)) if improve else None},
            "single_unit_rates_stored": {"plain": float(np.mean([abs(v["z_uncorrected"]) > 1.96 for v in stored.values() if v["valid"]])),
                                         "corrected": float(np.mean([abs(v["z"]) > 1.96 for v in stored.values() if v["valid"]]))},
            "part_Q_reading_five_unit": ("(i) at most 0.15: the bound is conservative with respect to projection, subject to Precedence" if five_rate is not None and five_rate <= 0.15
                                         else "(ii) above 0.15: part P is a diagnostic that does not qualify the bound" if five_rate is not None else None),
            "qj_replacements_five_unit": {"QjRate": five_rate, "QjRatePlain": pa["declaration_rate"],
                                          "QjRatioMed": (float(np.median([f["ratio"] for f in corr_valid])) if corr_valid else None),
                                          "QjShare_ratio_ge_real": (float(np.mean([f["ratio"] >= REAL_PZ_RATIO for f in corr_valid])) if corr_valid else None),
                                          "QjShareZ_ge_real": (float(np.mean(zc >= REAL_PZ_Z)) if zc.size else None),
                                          "z_percentiles_2.5_95_97.5": _q(zc, (0.025, 0.95, 0.975))},
            "size_statement": (None if pa["declaration_rate"] is None else
                               f"over-sized at the fitted noise under the Gaussian truth: five-unit plain rate {pa['declaration_rate']:.3f} > {SIZE_BAR}; k_A = {pa['k_factor']:.3f} quoted beside the primary interval"
                               if pa["declaration_rate"] > SIZE_BAR else f"five-unit plain rate {pa['declaration_rate']:.3f} at or below {SIZE_BAR}; no widening needed; k_A = {pa['k_factor']:.3f}"),
            "sec4_sentence": (f"its data sets were fitted from one unit; Part A measured the single-to-five-unit difference on part Q's null (median |delta s1| = {np.median(dplain):.2e}, maximum = {np.max(dplain):.2e})" if dplain else None)}
    for part in ("B1", "B2", "B4", "C"):
        R, err = _rows(part)
        if not R:
            continue
        truth_s1 = R[0]["truth_s1"]
        rates = _rates([r["fit"] for r in R], truth_s1)
        entry = {"truth_label": TRUTH_LABEL[part], "truth_s1": truth_s1, "truth_p": R[0]["truth_p"], "truth_dt": R[0]["truth_dt"],
                 "attempted": len(R), "errors": err, "complete": len(R) == PARTS[part]["reps"] and err == 0, **rates,
                 "detections_simulated": _q([r["detections"] for r in R]), "detections_real": 709}
        if rates["valid_share"] is not None and rates["valid_share"] < VALID_FLOOR:
            entry["label"] = f"calibration failure under {TRUTH_LABEL[part]} (valid share {rates['valid_share']:.2f})"
        elif part != "C" and rates["declaration_rate"] is not None:
            r_ = rates["declaration_rate"]; b = rates["median_bias"]; kf = rates["k_factor"]
            entry["size_label"] = "correctly sized" if r_ <= SIZE_BAR else "mildly over-sized" if r_ <= SIZE_BAR_HIGH else "over-sized"
            entry["bias_label"] = "no material bias" if abs(b) <= BIAS_BAR else f"biased ({'+' if b > 0 else '-'})"
            cov = rates["coverage"]
            if entry["size_label"] != "correctly sized" or entry["bias_label"] != "no material bias":
                adj_point = math.exp((PRIMARY_S1 - b) * Z_GAP)
                adj_ci = [math.exp((PRIMARY_S1 - b + k * 1.96 * kf * PRIMARY_SE) * Z_GAP) for k in (-1, 1)]
                driver = ("spread" if (kf > 1.1 and abs(b) <= BIAS_BAR) else "bias" if (abs(b) > BIAS_BAR and kf <= 1.1) else "both")
                quoted = ("bias-shifted" if cov["bias_shifted"] >= 0.85 else "k_widened" if cov["k_widened"] >= 0.85 else "none reaches 0.85: not calibrated under this truth; quote the model-T core ratio 0.88 (0.71 to 1.08)")
                entry["consequence"] = {"bias_corrected_pooled_ratio": adj_point, "interval": adj_ci, "driver": driver, "interval_quoted": quoted,
                                        "sign_sentence": ("overstates s1 by b; the primary point estimate is not read as evidence of widening" if b > 0 else "understates s1 by |b|; the adjusted upper bound is the one to read"),
                                        "excludes_1": bool(adj_ci[0] > 1.0 or adj_ci[1] < 1.0)}
            else:
                entry["consequence"] = "none: correctly sized and no material bias"
        elif part == "C" and rates["declaration_rate"] is not None:
            p = rates["declaration_rate"]
            entry["power"] = p
            entry["statement"] = ("a slope of 0.10 would be detected under the far component as fitted" if p >= POWER_BAR else
                                  f"power {p:.2f} under the far component as fitted, below 0.80") + (f"; more than 10 points below C4's 0.91" if p < 0.81 else "")
        out["parts"][part] = entry
    labels = [out["parts"][p].get("size_label") for p in ("B1", "B2", "B4") if p in out["parts"]]
    order = {"correctly sized": 0, "mildly over-sized": 1, "over-sized": 2}
    if labels and all(l in order for l in labels):
        out["headline_calibration_worst_case"] = max(labels, key=lambda l: order[l])
    (HERE / "CAL2_RESULT.json").write_text(json.dumps(out, indent=2))
    print(json.dumps({k: {kk: vv for kk, vv in v.items() if kk in ("attempted", "errors", "complete", "declaration_rate", "wilson95", "median_bias", "k_factor",
                                                                   "coverage", "size_label", "bias_label", "consequence", "power", "statement", "part_Q_reading_five_unit",
                                                                   "size_statement", "regeneration_failed_reps", "valid_share")} for k, v in out["parts"].items()}, indent=1))
    return out


def _check_regeneration_quiet(row, ref):
    if ref is None:
        return False
    s0 = row["plain"]["shift0"]
    return (abs(s0["s1"] - ref["s1_uncorrected"]) <= REGEN_TOL_S1 and abs(s0["se_s1"] - ref["se_s1_uncorrected"]) <= REGEN_TOL_SE
            and row["dropped"] == ref["dropped"])


if __name__ == "__main__":
    cmd = sys.argv[1]
    if cmd == "run":
        run(sys.argv[2])
    elif cmd == "practice":
        practice(sys.argv[2])
    elif cmd == "precheck":
        precheck(sys.argv[2])
    elif cmd == "lock":
        lock()
    elif cmd == "summary":
        summary()
