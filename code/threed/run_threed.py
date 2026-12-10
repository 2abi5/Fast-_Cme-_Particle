#!/usr/bin/env python
"""THREED_RULES.md: deprojected CME speeds from HELCATS HIGeoCAT against the catalog's plane-of-sky speeds.

    THREED_GPUS=2,3,4,5,6,7 python -I run_threed.py match | fit | report
Nothing in ../v2, ../c25, ../conf is modified; the frozen estimator and the part P correction are imported.
"""
from __future__ import annotations

import csv
import hashlib
import json
import math
import os
import sys
import time
import traceback
from datetime import datetime
from multiprocessing import get_context
from pathlib import Path

import numpy as np

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE))
sys.path.insert(0, str(HERE.parent / "conf"))
sys.path.insert(0, str(HERE.parent / "robust"))
sys.path.insert(0, str(HERE.parent / "c25"))
ROOT = HERE.parents[1]
INV = ROOT.parent / "parker_multisc_inventory" / "observations.csv"
CAT = HERE / "data" / "higeocat.json"
WINDOWS_H = (2.0, 4.0, 6.0)        # 4 h is primary (rules)
PRIMARY_WINDOW = 4.0
DIRECTION_LIMIT = 60.0             # deg, rules
LAMBDA_MIN = 30.0                  # part P de-projection, for variant T4
COLS = {"id": 0, "date": 1, "sc": 2, "quality": 7,
        "fp_v": 9, "fp_lon": 13, "fp_launch": 16,
        "sse_v": 17, "sse_err": 18, "sse_lon": 21, "sse_launch": 24,
        "hm_v": 25, "hm_lon": 29, "hm_launch": 32}
VARIANTS = ("T1", "T2", "T3", "T4", "T5", "T6")
CODE = [HERE / "run_threed.py", HERE / "THREED_RULES.md", CAT,
        HERE.parent / "conf" / "conf_model.py", HERE.parent / "v2" / "real_data.py",
        HERE.parent / "v2" / "model.py", HERE.parent / "v2" / "gate.py", HERE.parent / "model.py"]


def code_hash():
    h = hashlib.sha256()
    for f in CODE:
        h.update(f.read_bytes())
    return h.hexdigest()


def check_rules():
    if hashlib.sha256((HERE / "THREED_RULES.md").read_bytes()).hexdigest() != (HERE / "THREED_RULES.sha256").read_text().split()[0]:
        raise SystemExit("THREED_RULES.md changed")


def _time(text):
    text = (text or "").strip()
    for fmt in ("%Y-%m-%d %H:%M:%S", "%Y-%m-%d %H:%M"):
        try:
            return datetime.strptime(text, fmt)
        except ValueError:
            pass
    return None


def wrap(a):
    return (a + 180.0) % 360.0 - 180.0


def catalog_rows():
    d = json.loads(CAT.read_text())
    out = []
    for row in d["data"]:
        t = _time(row[COLS["sse_launch"]])
        v = (row[COLS["sse_v"]] or "").strip()
        if t is None or not v:
            continue
        def num(key):
            s = (row[COLS[key]] or "").strip()
            try:
                return float(s)
            except ValueError:
                return float("nan")
        out.append({"id": row[COLS["id"]], "sc": row[COLS["sc"]], "quality": row[COLS["quality"]],
                    "launch": t, "sse_v": float(v), "sse_err": num("sse_err"), "sse_lon": num("sse_lon"),
                    "fp_v": num("fp_v"), "hm_v": num("hm_v")})
    return out


def anchors(names):
    want = set(names)
    out = {}
    for r in csv.DictReader(INV.open()):
        if r["catalog"] == "primary" and r["event"] in want and r["event"] not in out:
            out[r["event"]] = datetime.fromisoformat(r["anchor_utc"])
    return out


def match(geo):
    """Rules: nearest SSE launch inside the window, with the direction test where lambda_E is known."""
    import conf_model as cm
    names = list(geo["name"])
    A = anchors(names)
    lam_e = cm.earth_longitude(geo)
    rows = catalog_rows()
    first = np.array([np.flatnonzero(geo["event"] == e)[0] for e in range(geo["n_events"])])
    v_cat = np.asarray(geo["speed"], float)[first]
    out = {"window_counts": {}, "direction_removed": {}, "matched": {}, "duplicates": []}
    for window in WINDOWS_H:
        matched = {}
        removed = 0
        for i, name in enumerate(names):
            a = A[name]
            cands = [c for c in rows if abs((c["launch"] - a).total_seconds()) <= window * 3600.0]
            if not cands:
                continue
            if np.isfinite(lam_e[i]):
                kept = [c for c in cands if not np.isfinite(c["sse_lon"]) or abs(wrap(c["sse_lon"] - lam_e[i])) <= DIRECTION_LIMIT]
                removed += len(cands) - len(kept)
                cands = kept
            if not cands:
                continue
            best = min(cands, key=lambda c: abs((c["launch"] - a).total_seconds()))
            matched[name] = {"event": i, "offset_h": abs((best["launch"] - a).total_seconds()) / 3600.0,
                             "v_cat": float(v_cat[i]), "lambda_E": (float(lam_e[i]) if np.isfinite(lam_e[i]) else None),
                             "n_candidates": len(cands),
                             "duplicate_speeds": sorted(float(c["sse_v"]) for c in cands),
                             **{k: (float(best[k]) if np.isfinite(best[k]) else None)
                                for k in ("sse_v", "sse_err", "sse_lon", "fp_v", "hm_v")},
                             "id": best["id"], "sc": best["sc"], "quality": best["quality"]}
        out["window_counts"][str(window)] = len(matched)
        out["direction_removed"][str(window)] = removed
        if window == PRIMARY_WINDOW:
            out["matched"] = matched
    return out


def speeds_for(variant, geo, m):
    """Per-ROW speed array and the z used, for one variant (rules T1 to T6)."""
    import conf_model as cm
    names = list(geo["name"])
    v_cat = np.asarray(geo["speed"], float)
    if variant == "T4":
        corrected, _ = cm.deprojected_speed(geo, LAMBDA_MIN)
        per_event = None
    else:
        key = {"T2": "sse_v", "T3": "sse_v", "T5": "fp_v", "T6": "hm_v"}.get(variant)
        per_event = np.array([float(m[n][key]) if (n in m and m[n].get(key)) else np.nan for n in names]) \
            if key else np.full(len(names), np.nan)
        corrected = None
    if variant == "T1":
        return v_cat.copy(), v_cat.copy()
    if variant == "T4":
        return v_cat.copy(), corrected          # base law at V_cat, z from the corrected speeds
    rowwise = per_event[geo["event"]]
    if variant == "T3":
        return rowwise, rowwise                 # both terms use the deprojected speed
    return v_cat.copy(), rowwise                # z only


def subset_geo(geo, y, det, keep_events):
    """Keep only the matched eruptions (rows of other eruptions dropped), renumbering events."""
    keep_rows = np.isin(geo["event"], np.asarray(sorted(keep_events)))
    names_kept, renumbered = np.unique(geo["event"][keep_rows], return_inverse=True)
    out = {k: np.asarray(geo[k])[keep_rows] for k in ("speed", "L", "shift", "craft", "r")}
    out.update(event=renumbered, n_events=names_kept.size, z=np.asarray(geo["z"])[names_kept],
               name=np.asarray(geo["name"])[names_kept], late=np.asarray(geo["late"])[names_kept],
               year=np.asarray(geo["year"])[names_kept])
    return out, y[keep_rows], det[keep_rows], names_kept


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
    _S.update(rm=rm, cm=cm, geo=geo, y=y, det=det, matched=json.loads((HERE / "match.json").read_text())["matched"])
    return _S


def one(variant):
    start = time.time()
    try:
        S = _setup()
        rm, geo, y, det, m = S["rm"], S["geo"], S["y"], S["det"], S["matched"]
        keep = sorted({v["event"] for v in m.values()})
        sub, sy, sdet, kept_names = subset_geo(geo, y, det, keep)
        base_speed, z_speed = speeds_for(variant, sub, m)
        if not np.all(np.isfinite(z_speed)):
            raise SystemExit(f"{variant}: {int(np.sum(~np.isfinite(z_speed)))} rows without a speed")
        first = np.array([np.flatnonzero(sub["event"] == e)[0] for e in range(sub["n_events"])])
        lnv = np.log(z_speed[first])
        z = (lnv - lnv.mean()) / lnv.std(ddof=0)
        g = dict(sub)
        g["z"], g["speed"] = z, base_speed
        gap = float(z[z > np.quantile(z, 2 / 3)].mean() - z[z <= np.quantile(z, 1 / 3)].mean())
        tries = []
        for shift in rm.real_data.STARTS:
            r = rm.frozen_fit(g, sy, sdet, shift)
            r["shift"] = shift
            tries.append(r)
        best = min(tries, key=lambda t: t["loss"] if math.isfinite(t["loss"]) else math.inf)
        s1, se = float(best["theta"][3]), float(best["se"][3])
        row = {"variant": variant, "eruptions": int(sub["n_events"]), "rows": int(sub["event"].size),
               "gap": gap, "s1": s1, "se_s1": se, "z": (s1 / se if se > 0 else float("nan")),
               "ratio": math.exp(s1 * gap), "ratio_95": [math.exp((s1 + k * 1.96 * se) * gap) for k in (-1, 1)],
               "a1": float(best["theta"][1]), "loss": best["loss"], "shift": best["shift"],
               "converged": best["converged"], "at_bound": best["at_bound"],
               "declared": bool(se > 0 and abs(s1 / se) > 1.96),
               "valid": bool(best["converged"] and not best["at_bound"]),
               "theta": [float(x) for x in best["theta"]], "seconds": time.time() - start, "error": None}
    except Exception as e:
        row = {"variant": variant, "error": repr(e), "trace": traceback.format_exc()[-1200:],
               "seconds": time.time() - start}
    return row


def diagnostics(m):
    """Rules: how the two speed catalogs differ, and whether they differ by projection."""
    v_cat = np.array([v["v_cat"] for v in m.values()])
    v_sse = np.array([v["sse_v"] for v in m.values()])
    lam = np.array([v["lambda_E"] if v["lambda_E"] is not None else np.nan for v in m.values()])
    ok = np.isfinite(v_cat) & np.isfinite(v_sse) & (v_cat > 0) & (v_sse > 0)
    out = {"matched": int(ok.sum()),
           "pearson_ln": float(np.corrcoef(np.log(v_cat[ok]), np.log(v_sse[ok]))[0, 1]),
           "median_ratio_sse_over_cat": float(np.median(v_sse[ok] / v_cat[ok])),
           "v_cat_median": float(np.median(v_cat[ok])), "v_sse_median": float(np.median(v_sse[ok]))}
    with_lam = ok & np.isfinite(lam)
    if with_lam.sum() >= 20:
        x = np.log(np.sin(np.radians(np.clip(np.abs(lam[with_lam]), 5.0, 175.0))))
        yv = np.log(v_sse[with_lam] / v_cat[with_lam])
        slope, intercept = np.polyfit(x, yv, 1)
        resid = yv - (slope * x + intercept)
        se = float(np.sqrt(np.sum(resid ** 2) / (len(x) - 2) / np.sum((x - x.mean()) ** 2)))
        out["projection_regression"] = {"n": int(with_lam.sum()), "slope": float(slope), "se": se,
                                        "intercept": float(intercept),
                                        "slope_95": [float(slope - 1.96 * se), float(slope + 1.96 * se)],
                                        "expected_if_projection": -1.0,
                                        "consistent_with_projection": bool(abs(slope + 1.0) < 1.96 * se),
                                        "consistent_with_no_projection": bool(abs(slope) < 1.96 * se)}
    dup = [v["duplicate_speeds"] for v in m.values() if len(v["duplicate_speeds"]) > 1]
    if dup:
        spreads = [max(d) / min(d) for d in dup if min(d) > 0]
        out["duplicates"] = {"eruptions": len(dup), "median_speed_ratio_between_spacecraft": float(np.median(spreads)),
                             "ratio_95": [float(np.quantile(spreads, 0.025)), float(np.quantile(spreads, 0.975))]}
    return out


if __name__ == "__main__":
    mode = sys.argv[1]
    check_rules()
    if mode == "match":
        sys.path.insert(0, str(HERE.parent / "c25"))
        import c25_inputs as ci
        geo, _, _ = ci.primary()
        res = match(geo)
        offs = [v["offset_h"] for v in res["matched"].values()]
        res["offset_quantiles_h"] = [float(np.quantile(offs, q)) for q in (0.5, 0.9, 1.0)] if offs else None
        res["years"] = sorted({v["id"][8:12] for v in res["matched"].values()})
        res["code"] = code_hash()
        res["rules_sha256"] = (HERE / "THREED_RULES.sha256").read_text().split()[0]
        (HERE / "match.json").write_text(json.dumps(res, indent=2))
        print(json.dumps({k: v for k, v in res.items() if k != "matched"}, indent=1))
        print("matched eruptions:", len(res["matched"]))
    elif mode == "fit":
        gpus = [int(g) for g in os.environ.get("THREED_GPUS", "2,3,4,5,6,7").split(",") if g]
        ctx = get_context("spawn")
        queue = ctx.Queue()
        for g in gpus:
            queue.put(g)
        with ctx.Pool(len(gpus), initializer=_pick, initargs=(queue,)) as pool:
            rows = list(pool.imap_unordered(one, VARIANTS))
        rows.sort(key=lambda r: r["variant"])
        (HERE / "fits.json").write_text(json.dumps(rows, indent=2))
        for r in rows:
            if r.get("error"):
                print(r["variant"], "ERROR", r["error"][:160])
            else:
                print(f"{r['variant']}: s1 {r['s1']:+.4f} se {r['se_s1']:.4f} z {r['z']:+.2f} "
                      f"ratio {r['ratio']:.3f} {[round(x, 3) for x in r['ratio_95']]} declared {r['declared']} "
                      f"valid {r['valid']} bound {r['at_bound']} ({r['seconds']:.0f}s)")
    elif mode == "report":
        m = json.loads((HERE / "match.json").read_text())["matched"]
        fits = json.loads((HERE / "fits.json").read_text())
        d = diagnostics(m)
        by = {r["variant"]: r for r in fits}
        t1, t2 = by.get("T1", {}), by.get("T2", {})
        reading = ("T2 declares and T1 does not: deprojected speeds show a width change that projected speeds hide"
                   if t2.get("declared") and not t1.get("declared") else
                   "neither T1 nor T2 declares: measured deprojected speeds do not uncover a width change"
                   if not t2.get("declared") and not t1.get("declared") else
                   "both declare: the matched subset itself shows a widening"
                   if t2.get("declared") and t1.get("declared") else
                   "T1 declares and T2 does not: the projected speeds show a change that deprojected speeds do not")
        out = {"code": code_hash(), "rules_sha256": (HERE / "THREED_RULES.sha256").read_text().split()[0],
               "diagnostics": d, "fits": fits, "reading": reading}
        (HERE / "THREED_RESULT.json").write_text(json.dumps(out, indent=2))
        print(json.dumps({"diagnostics": d, "reading": reading}, indent=1))
