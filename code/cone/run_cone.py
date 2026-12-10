"""Cone-model (DONKI) CME speeds on the matched subset.  Rules: CONE_RULES.md (locked before the match step).
Modes: match | fit | boot | null | report.   GPUs: CONE_GPUS (default 5,6,7) x CONE_PER_GPU (default 2)."""
from __future__ import annotations

import csv
import hashlib
import json
import math
import os
import re
import sys
import time
import traceback
from datetime import datetime, timedelta
from multiprocessing import get_context
from pathlib import Path

import numpy as np

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE))
for d in ("conf", "robust", "c25", "simx"):
    sys.path.insert(0, str(HERE.parent / d))
ROOT = HERE.parents[1]
INV = ROOT.parent / "parker_multisc_inventory" / "observations.csv"
RAW = HERE / "data" / "donki_raw"
MANIFEST = RAW / "MANIFEST.json"
THREED_MATCH = HERE.parent / "threed" / "match.json"
BEFORE_H, AFTER_H = 1.0, 4.0            # primary window [anchor - 1 h, anchor + 4 h]
SYM_WINDOWS_H = (2.0, 4.0, 6.0)         # symmetric windows: counts only (4 h = the threed-comparable sensitivity)
DIRECTION_LIMIT = 60.0
LAMBDA_MIN = 30.0                       # part P de-projection for K4 and V_corr
HALF_ANGLE_FIXED = 45.0                 # counts only
MIN_FIT, MIN_REG = 30, 20
BOOT_B, BOOT_SEED = 200, 20261205
NULL_REPS, NULL_SEED = 100, 28000
DIAG_SEED, DIAG_DRAWS = 20261204, 10_000
SINGLE_VIEW = re.compile(r"single|only|triangulation not possible|one.coronagraph|one viewpoint|source region was used", re.I)
VARIANTS = ("K0", "K1", "K2", "K3", "K4", "K1e", "K2e", "J1", "J2", "J3", "H1", "H2", "H3", "H4")
CODE = [HERE / "run_cone.py", HERE / "CONE_RULES.md", MANIFEST, HERE.parent / "conf" / "conf_model.py",
        HERE.parent / "robust" / "robust_model.py", HERE.parent / "c25" / "c25_inputs.py",
        HERE.parent / "v2" / "real_data.py", HERE.parent / "v2" / "model.py", HERE.parent / "v2" / "gate.py",
        HERE.parent / "model.py", ROOT / "ml_venue" / "real_values.npz", ROOT / "rows.npz"]


def sha(path):
    return hashlib.sha256(Path(path).read_bytes()).hexdigest()


def code_hash():
    h = hashlib.sha256()
    for p in CODE:
        h.update(p.name.encode())
        h.update(p.read_bytes())
    return h.hexdigest()


def inputs_block():
    return {"threed_match.json": sha(THREED_MATCH), "observations.csv": sha(INV)}


def check_rules():
    if sha(HERE / "CONE_RULES.md") != (HERE / "CONE_RULES.sha256").read_text().split()[0]:
        raise SystemExit("CONE_RULES.md does not match CONE_RULES.sha256: STOP")
    for m in json.loads(MANIFEST.read_text()):
        if "error" in m or sha(RAW / m["file"]) != m["sha256"]:
            raise SystemExit(f"raw file changed or failed since download: {m.get('file')}")


def _time(text):
    if not text:
        return None
    for fmt in ("%Y-%m-%dT%H:%MZ", "%Y-%m-%dT%H:%M:%SZ", "%Y-%m-%dT%H:%M:%S.%fZ"):
        try:
            return datetime.strptime(text, fmt)
        except ValueError:
            continue
    return None


def wrap(a):
    return (a + 180.0) % 360.0 - 180.0


def donki_cmes():
    """Rules, Matching 1-2 and 5: distinct candidate analyses grouped by CME, with medians, flags and counts."""
    counts = {"records": 0, "distinct": 0, "most_accurate": 0, "no_time": 0, "no_speed": 0, "lon_999": 0,
              "plane_of_sky": 0, "candidates": 0}
    seen, by = set(), {}
    for f in sorted(RAW.glob("donki_*.json")):
        for r in json.loads(f.read_text()):
            counts["records"] += 1
            if r.get("link") in seen:
                continue
            seen.add(r.get("link"))
            counts["distinct"] += 1
            if not r.get("isMostAccurate"):
                continue
            counts["most_accurate"] += 1
            t = _time(r.get("associatedCMEstartTime"))
            if t is None:
                counts["no_time"] += 1
                continue
            if not r.get("speed") or float(r["speed"]) <= 0:
                counts["no_speed"] += 1
                continue
            lon = r.get("longitude")
            if lon is None or abs(float(lon)) > 180.0:
                counts["lon_999"] += 1
                continue
            if r.get("measurementTechnique") == "Plane-of-sky":
                counts["plane_of_sky"] += 1
                continue
            counts["candidates"] += 1
            c = by.setdefault(r["associatedCMEID"], {"id": r["associatedCMEID"], "start": t, "analyses": []})
            ha = r.get("halfAngle")
            c["analyses"].append({"speed": float(r["speed"]), "lon": float(lon),
                                  "lat": float(r["latitude"]) if r.get("latitude") is not None else None,
                                  "half": (float(ha) if ha is not None and 0.0 < float(ha) <= 90.0 else None),
                                  "feature": r.get("featureCode"), "technique": r.get("measurementTechnique"),
                                  "height": r.get("speedMeasuredAtHeight"), "level": r.get("dataLevel"),
                                  "catalog": r.get("catalog"), "note": r.get("note") or ""})
    shock_only = 0
    for c in by.values():
        non_sh = [a for a in c["analyses"] if a["feature"] != "SH"]
        if non_sh:
            c["analyses"] = non_sh
            c["shock_only"] = False
        else:
            c["shock_only"] = True
            shock_only += 1
        sp = [a["speed"] for a in c["analyses"]]
        halfs = [a["half"] for a in c["analyses"] if a["half"] is not None]
        c["speed"] = float(np.median(sp))
        c["lon"] = float(np.median([a["lon"] for a in c["analyses"]]))
        c["half_angle"] = float(np.median(halfs)) if halfs else None
        c["n_analyses"] = len(sp)
        c["speed_spread"] = (max(sp) / min(sp)) if len(sp) > 1 else None
        c["single_viewpoint"] = any(SINGLE_VIEW.search(a["note"]) for a in c["analyses"])
    counts["cmes"] = len(by)
    counts["shock_only_cmes"] = shock_only
    counts["multi_analysis_cmes"] = sum(1 for c in by.values() if c["n_analyses"] > 1)
    return list(by.values()), counts


def anchors(names):
    want, out = set(names), {}
    for r in csv.DictReader(INV.open()):
        if r["catalog"] == "primary" and r["event"] in want and r["event"] not in out:
            out[r["event"]] = datetime.fromisoformat(r["anchor_utc"])
    return out


def _nearest(cands, a):
    return min(cands, key=lambda c: (abs((c["start"] - a).total_seconds()), c["id"]))


def match(geo):
    import conf_model as cm
    names = list(geo["name"])
    A = anchors(names)
    lam_e = cm.earth_longitude(geo)
    cmes, counts = donki_cmes()
    first = np.array([np.flatnonzero(geo["event"] == e)[0] for e in range(geo["n_events"])])
    v_cat = np.asarray(geo["speed"], float)[first]
    z = np.asarray(geo["z"], float)
    q1, q2 = np.quantile(z, 1 / 3), np.quantile(z, 2 / 3)
    third = np.where(z <= q1, "slowest", np.where(z > q2, "fastest", "middle"))
    year = np.asarray(geo["year"], int)
    # STEREO angle for the far-side group: the STEREO row with the smaller |L| per eruption (craft 1 = STA, 2 = STB)
    st_lambda = np.full(geo["n_events"], np.nan)
    for e in range(geo["n_events"]):
        rows = np.flatnonzero((geo["event"] == e) & np.isin(geo["craft"], [1, 2]))
        if rows.size:
            st_lambda[e] = float(geo["L"][rows[np.argmin(np.abs(geo["L"][rows]))]])

    def window_match(lo_h, hi_h, direction=True):
        matched, removed = {}, 0
        for i, name in enumerate(names):
            a = A[name]
            cands = [c for c in cmes if -lo_h * 3600.0 <= (c["start"] - a).total_seconds() <= hi_h * 3600.0]
            if not cands:
                continue
            if direction and np.isfinite(lam_e[i]):
                kept = [c for c in cands if abs(wrap(c["lon"] - lam_e[i])) <= DIRECTION_LIMIT]
                removed += len(cands) - len(kept)
                cands = kept
            if not cands:
                continue
            matched[name] = (i, _nearest(cands, a), len(cands))
        return matched, removed

    prim, removed = window_match(BEFORE_H, AFTER_H)
    out = {"source_counts": counts, "primary_window_h": [-BEFORE_H, AFTER_H], "matched": {}, "sym_window_counts": {},
           "direction_removed_primary": removed}
    for w in SYM_WINDOWS_H:
        m_w, rem_w = window_match(w, w)
        out["sym_window_counts"][str(w)] = {"matched": len(m_w), "direction_removed": rem_w}
        if w == 4.0:
            diff = sum(1 for n in set(prim) & set(m_w) if prim[n][1]["id"] != m_w[n][1]["id"])
            out["symmetric_4h_assigns_a_different_cme"] = diff
            out["symmetric_4h_only"] = sorted(set(m_w) - set(prim))
            out["primary_only"] = sorted(set(prim) - set(m_w))
    # sign confirmation over time-window candidates (primary window, before the direction test)
    pairs = []
    for i, name in enumerate(names):
        if not np.isfinite(lam_e[i]):
            continue
        a = A[name]
        for c in cmes:
            if -BEFORE_H * 3600.0 <= (c["start"] - a).total_seconds() <= AFTER_H * 3600.0:
                pairs.append((c["lon"], lam_e[i]))
    if pairs:
        lo, le = np.array(pairs).T
        reg = float(np.mean(np.abs(wrap(lo - le)) <= DIRECTION_LIMIT))
        flip = float(np.mean(np.abs(wrap(-lo - le)) <= DIRECTION_LIMIT))
        r = float(np.corrcoef(lo, le)[0, 1]) if len(pairs) > 2 else float("nan")
        out["sign_confirmation"] = {"pairs": len(pairs), "pearson_r": r, "within_60_registered": reg,
                                    "within_60_flipped": flip, "passed": bool(r > 0 and reg >= flip)}
    else:
        out["sign_confirmation"] = {"pairs": 0, "passed": False}
    for name, (i, best, ncand) in prim.items():
        out["matched"][name] = {"event": i, "offset_h": (best["start"] - A[name]).total_seconds() / 3600.0,
                                "v_cat": float(v_cat[i]), "lambda_E": (float(lam_e[i]) if np.isfinite(lam_e[i]) else None),
                                "lambda_ST": (float(st_lambda[i]) if np.isfinite(st_lambda[i]) else None),
                                "third": str(third[i]), "year": int(year[i]), "early": bool(year[i] <= 2017),
                                "n_candidates": ncand, "cone_v": best["speed"], "half_angle": best["half_angle"],
                                "lon": best["lon"], "n_analyses": best["n_analyses"], "speed_spread": best["speed_spread"],
                                "shock_only": best["shock_only"], "single_viewpoint": best["single_viewpoint"],
                                "heights": [a["height"] for a in best["analyses"]],
                                "techniques": [a["technique"] for a in best["analyses"]],
                                "levels": [a["level"] for a in best["analyses"]], "id": best["id"]}
    m = out["matched"]
    offs = [v["offset_h"] for v in m.values()]
    out["offset_h"] = {"signed_quantiles": [float(np.quantile(offs, q)) for q in (0.05, 0.5, 0.95)] if offs else None,
                       "abs_quantiles": [float(np.quantile(np.abs(offs), q)) for q in (0.5, 0.9, 1.0)] if offs else None}
    out["coverage_by_third"] = {t: {"matched": sum(1 for v in m.values() if v["third"] == t), "sample": int(np.sum(third == t))}
                                for t in ("slowest", "middle", "fastest")}
    out["coverage_by_year"] = {str(y): {"matched": sum(1 for v in m.values() if v["year"] == y), "sample": int(np.sum(year == y))}
                               for y in sorted(set(year.tolist()))}
    out["coverage_by_period"] = {"2009-2017": {"matched": sum(1 for v in m.values() if v["early"]), "sample": int(np.sum(year <= 2017))},
                                 "2018-2023": {"matched": sum(1 for v in m.values() if not v["early"]), "sample": int(np.sum(year > 2017))}}
    lam_m = np.array([abs(v["lambda_E"]) for v in m.values() if v["lambda_E"] is not None])
    lam_u = np.array([abs(lam_e[i]) for i, n in enumerate(names) if n not in m and np.isfinite(lam_e[i])])
    out["abs_lambda_E"] = {"matched_quantiles": [float(np.quantile(lam_m, q)) for q in (0.25, 0.5, 0.75)] if lam_m.size else None,
                           "unmatched_quantiles": [float(np.quantile(lam_u, q)) for q in (0.25, 0.5, 0.75)] if lam_u.size else None,
                           "matched_beyond_90": int(np.sum(lam_m > 90)), "unmatched_beyond_90": int(np.sum(lam_u > 90))}
    out["heights"] = _counter(str(h) for v in m.values() for h in v["heights"])
    out["techniques"] = _counter(str(t) for v in m.values() for t in v["techniques"])
    out["levels"] = _counter(str(l) for v in m.values() for l in v["levels"])
    out["flags"] = {"shock_only": sum(1 for v in m.values() if v["shock_only"]),
                    "single_viewpoint": sum(1 for v in m.values() if v["single_viewpoint"]),
                    "multi_analysis": sum(1 for v in m.values() if v["n_analyses"] > 1),
                    "median_speed_spread_multi": (float(np.median([v["speed_spread"] for v in m.values() if v["n_analyses"] > 1]))
                                                  if any(v["n_analyses"] > 1 for v in m.values()) else None)}
    ha = np.array([v["half_angle"] for v in m.values() if v["half_angle"] is not None], float)
    cut = float(np.median(ha)) if ha.size else None
    out["half_angle"] = {"with_value": int(ha.size), "median_cut": cut,
                         "wide": int(np.sum(ha > cut)) if cut is not None else 0, "narrow": int(np.sum(ha <= cut)) if cut is not None else 0,
                         "at_or_above_45": int(np.sum(ha >= HALF_ANGLE_FIXED)), "below_45": int(np.sum(ha < HALF_ANGLE_FIXED)),
                         "quantiles": [float(np.quantile(ha, q)) for q in (0.1, 0.25, 0.5, 0.75, 0.9)] if ha.size else None}
    for v in m.values():
        v["wide"] = bool(v["half_angle"] is not None and cut is not None and v["half_angle"] > cut)
        v["narrow"] = bool(v["half_angle"] is not None and cut is not None and v["half_angle"] <= cut)
    m3 = json.loads(THREED_MATCH.read_text())["matched"]
    sym4, _ = window_match(4.0, 4.0)
    out["intersection"] = {"primary": sorted(set(m) & set(m3)), "symmetric_4h": len(set(sym4) & set(m3)),
                           "threed_matches_outside_primary_window": len(set(m3) - set(m)),
                           "threed_matched": len(m3)}
    return out


def _counter(items):
    out = {}
    for x in items:
        out[x] = out.get(x, 0) + 1
    return dict(sorted(out.items(), key=lambda kv: -kv[1]))


# ------------------------------------------------------------------ fits

def subset_names(variant, m, m3, geo_names):
    if variant == "K0":
        return sorted(set(geo_names) - set(m))
    if variant in ("K1e", "K2e"):
        return sorted(n for n, v in m.items() if v["early"])
    if variant[0] == "K":
        return sorted(m)
    if variant[0] == "J":
        return sorted(set(m) & set(m3))
    if variant in ("H1", "H2"):
        return sorted(n for n, v in m.items() if v["narrow"])
    return sorted(n for n, v in m.items() if v["wide"])


def subset_geo(geo, y, det, keep_events, m, m3):
    """Rows of the kept eruptions, renumbered; per-row cone and SSE speeds carried along."""
    keep_rows = np.isin(geo["event"], np.asarray(sorted(keep_events)))
    names_kept, renumbered = np.unique(geo["event"][keep_rows], return_inverse=True)
    out = {k: np.asarray(geo[k])[keep_rows] for k in ("speed", "L", "shift", "craft", "r")}
    names = np.asarray(geo["name"])[names_kept]
    cone = np.array([m[n]["cone_v"] if n in m else np.nan for n in names])
    sse = np.array([float(m3[n]["sse_v"]) if n in m3 else np.nan for n in names])
    out.update(event=renumbered, n_events=names_kept.size, z=np.asarray(geo["z"])[names_kept], name=names,
               late=np.asarray(geo["late"])[names_kept], year=np.asarray(geo["year"])[names_kept],
               cone=cone[renumbered], sse=sse[renumbered])
    return out, y[keep_rows], det[keep_rows]


def speeds_for(variant, sub):
    """Per-ROW (base-law speed, speed for z)."""
    import conf_model as cm
    v_cat = np.asarray(sub["speed"], float)
    if variant == "K4":
        corrected, _ = cm.deprojected_speed(sub, LAMBDA_MIN)
        return v_cat.copy(), corrected
    if variant in ("K0", "K1", "K1e", "J1", "H1", "H3"):
        return v_cat.copy(), v_cat.copy()
    if variant == "J3":
        return v_cat.copy(), np.asarray(sub["sse"], float)
    if variant == "K3":
        return np.asarray(sub["cone"], float), np.asarray(sub["cone"], float)
    return v_cat.copy(), np.asarray(sub["cone"], float)


def standardise(sub, z_speed, constants=None):
    first = np.array([np.flatnonzero(sub["event"] == e)[0] for e in range(sub["n_events"])])
    lnv = np.log(z_speed[first])
    mu, sd = (lnv.mean(), lnv.std(ddof=0)) if constants is None else constants
    z = (lnv - mu) / sd
    gap = float(z[z > np.quantile(z, 2 / 3)].mean() - z[z <= np.quantile(z, 1 / 3)].mean())
    return z, gap, (float(mu), float(sd))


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
    geo, y, det, lnv, mu, sd = rm.primary()
    _S.update(rm=rm, cm=cm, geo=geo, y=y, det=det, matched=json.loads((HERE / "match.json").read_text())["matched"],
              m3=json.loads(THREED_MATCH.read_text())["matched"])
    return _S


def _fit_rows(rm, g, y, det, shifts):
    tries = []
    for shift in shifts:
        r = rm.frozen_fit(g, y, det, shift)
        r["shift"] = shift
        tries.append(r)
    best = min(tries, key=lambda t: t["loss"] if math.isfinite(t["loss"]) else math.inf)
    s1, se = float(best["theta"][3]), float(best["se"][3])
    valid = bool(best["converged"] and math.isfinite(best["loss"]) and np.isfinite(se) and se > 0 and not best["at_bound"])
    return best, tries, s1, se, valid


def _row(best, tries, s1, se, valid, gap, v2width):
    return {"s1": s1, "se_s1": se, "z": (s1 / se if (np.isfinite(se) and se > 0) else float("nan")), "gap": gap,
            "ratio": math.exp(s1 * gap), "ratio_95": [math.exp((s1 + k * 1.96 * se) * gap) for k in (-1, 1)] if np.isfinite(se) else None,
            "a1": float(best["theta"][1]), "s0": float(best["theta"][2]), "width_mean_speed_deg": float(v2width * math.exp(best["theta"][2])),
            "loss": best["loss"], "shift": best["shift"], "converged": best["converged"], "at_bound": best["at_bound"],
            "declared": bool(valid and abs(s1 / se) > 1.96), "sign": ("+" if s1 > 0 else "-"), "valid": valid,
            "theta": [float(x) for x in best["theta"]],
            "starts": [{"shift": t["shift"], "loss": t["loss"], "s1": float(t["theta"][3])} for t in tries]}


def one(variant):
    start = time.time()
    try:
        S = _setup()
        rm, geo, y, det, m, m3 = S["rm"], S["geo"], S["y"], S["det"], S["matched"], S["m3"]
        names = subset_names(variant, m, m3, list(geo["name"]))
        if len(names) < MIN_FIT:
            raise RuntimeError(f"not fitted (n = {len(names)} < {MIN_FIT})")
        idx = {n: i for i, n in enumerate(geo["name"])}
        sub, sy, sdet = subset_geo(geo, y, det, [idx[n] for n in names], m, m3)
        base_speed, z_speed = speeds_for(variant, sub)
        if not np.all(np.isfinite(z_speed)) or np.any(z_speed <= 0):
            raise RuntimeError(f"{int(np.sum(~np.isfinite(z_speed) | (z_speed <= 0)))} rows without a usable speed")
        constants = None
        if variant[0] == "H":   # rules: z for the halves standardised with the whole matched subset's constants
            all_names = sorted(m)
            full, _, _ = subset_geo(geo, y, det, [idx[n] for n in all_names], m, m3)
            _, fz = speeds_for("K1" if variant in ("H1", "H3") else "K2", full)
            _, _, constants = standardise(full, fz)
        z, gap, consts = standardise(sub, z_speed, constants)
        g = dict(sub)
        g["z"], g["speed"] = z, base_speed
        best, tries, s1, se, valid = _fit_rows(rm, g, sy, sdet, rm.real_data.STARTS)
        row = {"variant": variant, "eruptions": int(sub["n_events"]), "rows": int(sub["event"].size),
               "detections": int(sdet.sum()), "z_constants": consts, "error": None}
        row.update(_row(best, tries, s1, se, valid, gap, rm.v2.WIDTH))
        row["seconds"] = time.time() - start
    except Exception as e:
        row = {"variant": variant, "error": repr(e), "trace": traceback.format_exc()[-1200:], "seconds": time.time() - start}
    return row


def _matched_subset(S):
    geo, y, det, m, m3 = S["geo"], S["y"], S["det"], S["matched"], S["m3"]
    idx = {n: i for i, n in enumerate(geo["name"])}
    return subset_geo(geo, y, det, [idx[n] for n in sorted(m)], m, m3)


def resample_geo(sub, y, det, chosen):
    """Cluster bootstrap: each chosen eruption (with repetition) becomes a new eruption with all its rows."""
    parts, ys, ds, ev = [], [], [], []
    for k, e in enumerate(chosen):
        rows = np.flatnonzero(sub["event"] == e)
        parts.append(rows)
        ev.append(np.full(rows.size, k))
    rows = np.concatenate(parts)
    out = {key: np.asarray(sub[key])[rows] for key in ("speed", "L", "shift", "craft", "r", "cone", "sse")}
    out.update(event=np.concatenate(ev), n_events=len(chosen), z=np.asarray(sub["z"])[np.asarray(chosen)],
               name=np.asarray(sub["name"])[np.asarray(chosen)], late=np.asarray(sub["late"])[np.asarray(chosen)],
               year=np.asarray(sub["year"])[np.asarray(chosen)])
    return out, y[rows], det[rows]


def one_boot(b):
    start = time.time()
    try:
        S = _setup()
        rm = S["rm"]
        sub, sy, sdet = _matched_subset(S)
        rng = np.random.default_rng([BOOT_SEED, b])
        chosen = rng.integers(0, sub["n_events"], size=sub["n_events"])
        g0, yy, dd = resample_geo(sub, sy, sdet, chosen)
        out = {"b": b, "error": None}
        for name, variant in (("K1", "K1"), ("K2", "K2")):
            base_speed, z_speed = speeds_for(variant, g0)
            z, gap, _ = standardise(g0, z_speed)
            g = dict(g0)
            g["z"], g["speed"] = z, base_speed
            best, tries, s1, se, valid = _fit_rows(rm, g, yy, dd, (0.0,))
            out[name] = {"s1": s1, "se_s1": se, "gap": gap, "valid": valid, "loss": best["loss"]}
        out["delta"] = out["K2"]["s1"] - out["K1"]["s1"]
        out["seconds"] = time.time() - start
    except Exception as e:
        out = {"b": b, "error": repr(e), "trace": traceback.format_exc()[-1200:], "seconds": time.time() - start}
    return out


def one_null(rep):
    start = time.time()
    try:
        S = _setup()
        rm = S["rm"]
        sub, sy, sdet = _matched_subset(S)
        fits = {r["variant"]: r for r in json.loads((HERE / "fits.json").read_text())}
        k1 = fits["K1"]
        truth = np.concatenate([np.asarray(k1["theta"][:12], float), [math.log(2.0)]])
        truth[3] = 0.0
        # the geometry the K1 fit used: z from catalog speeds standardised on the subset
        base_speed, z_speed = speeds_for("K1", sub)
        z, gap1, _ = standardise(sub, z_speed)
        g1 = dict(sub)
        g1["z"], g1["speed"] = z, base_speed
        limit = rm.gate.tensors(g1, sy, sdet)["limit"].numpy()
        y, d, kept = rm.simulate_g(g1, limit, truth, np.random.default_rng([NULL_SEED, rep]))
        out = {"rep": rep, "dropped": int((~kept).sum()), "error": None}
        gk, yy, dd = g1, y, d
        if not kept.all():
            gk, yy, dd, _ = rm.real_data.subset(g1, y, d, kept[g1["event"]])
        best, tries, s1, se, valid = _fit_rows(rm, gk, yy, dd, (0.0,))
        out["K1"] = {"s1": s1, "se_s1": se, "valid": valid, "declared": bool(valid and abs(s1 / se) > 1.96), "sign": "+" if s1 > 0 else "-"}
        # K2-type: z from the cone speeds of the same (kept) eruptions
        g2 = dict(gk)
        _, z_speed2 = speeds_for("K2", gk)
        z2, gap2, _ = standardise(gk, z_speed2)
        g2["z"] = z2
        best, tries, s1, se, valid = _fit_rows(rm, g2, yy, dd, (0.0,))
        out["K2"] = {"s1": s1, "se_s1": se, "valid": valid, "declared": bool(valid and abs(s1 / se) > 1.96), "sign": "+" if s1 > 0 else "-"}
        out["seconds"] = time.time() - start
    except Exception as e:
        out = {"rep": rep, "error": repr(e), "trace": traceback.format_exc()[-1200:], "seconds": time.time() - start}
    return out


def _pool(jobs, fn, path, key):
    done = set()
    if path.exists():
        for line in path.read_text().splitlines():
            r = json.loads(line)
            if not r.get("error"):
                done.add(r[key])
    jobs = [j for j in jobs if j not in done]
    gpus = [int(g) for g in os.environ.get("CONE_GPUS", "5,6,7").split(",") if g]
    per = int(os.environ.get("CONE_PER_GPU", "2"))
    ctx = get_context("spawn")
    queue = ctx.Queue()
    for g in gpus * per:
        queue.put(g)
    print(f"{path.name}: {len(jobs)} jobs, {len(done)} done, GPUs {gpus} x {per}", flush=True)
    with ctx.Pool(len(gpus) * per, initializer=_pick, initargs=(queue,)) as pool, path.open("a") as out:
        for k, row in enumerate(pool.imap_unordered(fn, jobs), 1):
            out.write(json.dumps(row) + "\n")
            out.flush()
            if k % 10 == 0 or row.get("error"):
                print(time.strftime("%H:%M:%S"), k, "/", len(jobs), "error " + row["error"][:120] if row.get("error") else f"{row['seconds']:.0f}s", flush=True)


# ------------------------------------------------------------------ diagnostics and reading

def _boot_median_ratio(num, den, rng):
    r = num / den
    idx = rng.integers(0, r.size, size=(DIAG_DRAWS, r.size))
    meds = np.median(r[idx], axis=1)
    return {"median": float(np.median(r)), "ci95": [float(np.quantile(meds, 0.025)), float(np.quantile(meds, 0.975))], "n": int(r.size)}


def _ols(x, yv):
    ok = np.isfinite(x) & np.isfinite(yv)
    if ok.sum() < MIN_REG:
        return {"n": int(ok.sum()), "note": f"not computed (n < {MIN_REG})"}
    x, yv = x[ok], yv[ok]
    slope, intercept = np.polyfit(x, yv, 1)
    resid = yv - (slope * x + intercept)
    se = float(np.sqrt(np.sum(resid ** 2) / (len(x) - 2) / np.sum((x - x.mean()) ** 2)))
    return {"n": int(ok.sum()), "slope": float(slope), "se": se, "intercept": float(intercept),
            "slope_95": [float(slope - 1.96 * se), float(slope + 1.96 * se)]}


def _projection_block(v_cat, v_cone, lam, half, rng):
    """Rules, PROJECTION with the cone geometry, over eruptions with |lambda| <= 90 and a half-angle."""
    ok = np.isfinite(lam) & np.isfinite(half) & (np.abs(lam) <= 90.0) & (v_cat > 0) & (v_cone > 0)
    f = np.sin(np.radians(np.minimum(np.abs(lam) + half, 90.0)))
    grp_i = ok & (np.abs(lam) + half < 90.0)
    grp_ii = ok & (np.abs(lam) + half >= 90.0)
    out = {"n_near_side": int(ok.sum()), "n_group_i": int(grp_i.sum()), "n_group_ii": int(grp_ii.sum())}
    offset = None
    if grp_ii.sum() >= MIN_REG:
        lr = np.log(v_cone[grp_ii] / v_cat[grp_ii])
        idx = rng.integers(0, lr.size, size=(DIAG_DRAWS, lr.size))
        meds = np.median(lr[idx], axis=1)
        offset = float(np.median(lr))
        out["method_offset_ln"] = {"median": offset, "ci95": [float(np.quantile(meds, 0.025)), float(np.quantile(meds, 0.975))],
                                   "factor": math.exp(offset), "n": int(lr.size)}
    else:
        out["method_offset_ln"] = {"note": f"not computed (n < {MIN_REG})"}
    reg = _ols(np.log(f[grp_i]), np.log(v_cat[grp_i] / v_cone[grp_i]) + (offset if offset is not None else 0.0))
    reg["method_offset_removed"] = offset is not None
    out["cone_regression"] = reg       # pure cone projection: slope +1, intercept 0
    return out


def _reading_P(reg):
    if "slope" not in reg:
        return "not computed"
    lo, hi = reg["slope_95"]
    has1, has0 = lo <= 1.0 <= hi, lo <= 0.0 <= hi
    if has1 and not has0:
        return "(P1) consistent with cone projection"
    if has0 and not has1:
        return "(P2) no measurable projection beyond the method offset"
    if has0 and has1:
        return f"(P3) the matched subset cannot tell cone projection from none ({lo:.2f} to {hi:.2f})"
    if 0.0 < reg["slope"] < 1.0:
        return f"(P4) about {reg['slope']:.2f} of the projection a cone predicts ({lo:.2f} to {hi:.2f})"
    return f"(P5) outside the projection range ({lo:.2f} to {hi:.2f}), not read as a fraction"


def diagnostics(m, m3):
    rng = np.random.default_rng(DIAG_SEED)
    names = sorted(m)
    v_cat = np.array([m[n]["v_cat"] for n in names]); v_cone = np.array([m[n]["cone_v"] for n in names])
    lam = np.array([m[n]["lambda_E"] if m[n]["lambda_E"] is not None else np.nan for n in names])
    lam_st = np.array([m[n]["lambda_ST"] if m[n]["lambda_ST"] is not None else np.nan for n in names])
    half = np.array([m[n]["half_angle"] if m[n]["half_angle"] is not None else np.nan for n in names])
    sv = np.array([m[n]["single_viewpoint"] for n in names])
    out = {"matched": len(names), "pearson_ln_cone_cat": float(np.corrcoef(np.log(v_cat), np.log(v_cone))[0, 1]),
           "v_cat_median": float(np.median(v_cat)), "v_cone_median": float(np.median(v_cone)),
           "cone_over_cat": _boot_median_ratio(v_cone, v_cat, rng)}
    out["projection"] = {"all": _projection_block(v_cat, v_cone, lam, half, rng),
                         "without_single_viewpoint": _projection_block(v_cat[~sv], v_cone[~sv], lam[~sv], half[~sv], rng)}
    far = np.isfinite(lam) & (np.abs(lam) > 90.0)
    out["far_side_group"] = {"n": int(far.sum()), "label": "measuring viewpoint unknown",
                             "point_source_vs_lambda_E": _ols(np.log(np.sin(np.radians(np.clip(np.abs(lam[far]), 5.0, 175.0)))), np.log(v_cone[far] / v_cat[far])),
                             "cone_vs_stereo_angle": _projection_block(v_cat[far], v_cone[far], lam_st[far], half[far], rng)}
    clip = np.log(np.sin(np.radians(np.clip(np.abs(lam), 5.0, 175.0))))
    out["point_source_secondary"] = {"cone_over_cat_vs_ln_sin": _ols(clip, np.log(v_cone / v_cat)), "label": "the wrong null for wide CMEs; no reading"}
    ang = np.radians(np.clip(np.abs(lam), LAMBDA_MIN, 180.0 - LAMBDA_MIN))
    v_corr = np.where(np.isfinite(lam), v_cat / np.sin(ang), np.nan)
    out["point_source_secondary"]["cone_over_corr_vs_ln_sin"] = _ols(clip, np.log(v_cone / v_corr))
    both = sorted(set(m) & set(m3))
    if len(both) >= MIN_REG:
        c = np.array([m[n]["cone_v"] for n in both]); s = np.array([float(m3[n]["sse_v"]) for n in both])
        k = np.array([m[n]["v_cat"] for n in both]); l2 = np.array([m[n]["lambda_E"] if m[n]["lambda_E"] is not None else np.nan for n in both])
        vc2 = np.where(np.isfinite(l2), k / np.sin(np.radians(np.clip(np.abs(l2), LAMBDA_MIN, 180.0 - LAMBDA_MIN))), np.nan)
        out["hi_to_corona"] = {"n": len(both), "sse_over_cone": _boot_median_ratio(s, c, rng), "sse_over_cat": _boot_median_ratio(s, k, rng),
                               "cone_over_cat": _boot_median_ratio(c, k, rng), "pearson_ln_sse_cone": float(np.corrcoef(np.log(s), np.log(c))[0, 1]),
                               "ln_ratio_vs_ln_cone_speed": _ols(np.log(c), np.log(s / c)),
                               "sse_over_corr_vs_ln_sin": _ols(np.log(np.sin(np.radians(np.clip(np.abs(l2), 5.0, 175.0)))), np.log(s / vc2))}
    else:
        out["hi_to_corona"] = {"n": len(both), "note": f"not computed (n < {MIN_REG})"}
    return out


def _wilson(k, n):
    if n == 0:
        return None
    p, zc = k / n, 1.96
    den = 1 + zc ** 2 / n
    c = (p + zc ** 2 / (2 * n)) / den
    h = zc * math.sqrt(p * (1 - p) / n + zc ** 2 / (4 * n ** 2)) / den
    return [c - h, c + h]


def reading(fits, d, boot, null):
    by = {r["variant"]: r for r in fits}
    k1, k2 = by.get("K1", {}), by.get("K2", {})
    out = {}
    # paired contrast
    valid_b = [b for b in boot if not b.get("error") and b["K1"]["valid"] and b["K2"]["valid"]]
    deltas = np.array([b["delta"] for b in valid_b])
    delta_point = (k2.get("s1", np.nan) - k1.get("s1", np.nan)) if k1.get("valid") and k2.get("valid") else None
    out["paired_contrast"] = {"delta": delta_point, "ci95": [float(np.quantile(deltas, 0.025)), float(np.quantile(deltas, 0.975))] if deltas.size else None,
                              "resamples_valid": int(deltas.size), "resamples": len(boot), "label": "single-unit; the single-to-five-unit difference is measured by cal2 Part A",
                              "smallest_declarable_change_K2_ratio": (math.exp(1.96 * k2["se_s1"] * k2["gap"]) if k2.get("valid") else None),
                              "min_detectable_s1_80pct_K1": (2.80 * k1["se_s1"] if k1.get("valid") else None)}
    ci = out["paired_contrast"]["ci95"]
    delta_excl0 = bool(ci and (ci[0] > 0 or ci[1] < 0))
    delta_below0 = bool(ci and ci[1] < 0)
    # null calibration
    vn = [r for r in null if not r.get("error")]
    out["null_calibration"] = {"sets": len(vn)}
    if vn:
        for key in ("K1", "K2"):
            v = [r[key] for r in vn if r[key]["valid"]]
            k = sum(1 for x in v if x["declared"])
            out["null_calibration"][key] = {"valid": len(v), "declaration_rate": k / len(v) if v else None, "wilson95": _wilson(k, len(v)),
                                            "sd_s1_over_median_se": (float(np.std([x["s1"] for x in v], ddof=1) / np.median([x["se_s1"] for x in v])) if len(v) > 1 else None)}
        pat = {"a": 0, "b": 0, "c": 0, "d": 0}
        for r in vn:
            d1, d2 = r["K1"]["declared"], r["K2"]["declared"]
            pat["a" if (d2 and not d1) else "b" if (not d1 and not d2) else "c" if (d1 and d2) else "d"] += 1
        out["null_calibration"]["pattern_rates"] = {k: v / len(vn) for k, v in pat.items()}
        rates = [out["null_calibration"][k]["declaration_rate"] for k in ("K1", "K2") if out["null_calibration"].get(k, {}).get("declaration_rate") is not None]
        out["null_calibration"]["bar_10pct_passed"] = bool(rates and max(rates) <= 0.10)
    uncal = not out["null_calibration"].get("bar_10pct_passed", False)
    # primary comparison, sign-aware
    if not (k1.get("valid") and k2.get("valid")):
        prim = "(e) the stage could not be read: K1 or K2 invalid or not fitted"
    elif k1["declared"] and k2["declared"] and k1["sign"] != k2["sign"]:
        prim = "(f) the two speed sources disagree in sign on the same eruptions"
    elif k2["declared"] and k2["s1"] < 0:
        prim = "(a-) cone speeds declare a narrowing on the matched subset; the conservative clause is withdrawn"
    elif k2["declared"] and not k1["declared"]:
        prim = "(a) K2 declares and K1 does not" + (" [cannot be stated: null calibration above 10%]" if uncal else "") + \
               ("; 'uncover' allowed (Delta interval excludes 0)" if delta_excl0 else "; 'the difference between the two speed sources is not resolved'")
    elif not k1["declared"] and not k2["declared"]:
        prim = "(b) neither declares: cone-model speeds do not uncover a width change (no evidence of; smallest declarable change reported)"
    elif k1["declared"] and k2["declared"]:
        prim = "(c) both declare with s1 > 0: K0 is printed beside K1 and the primary; the pooled bound rests on eruptions DONKI did not analyse"
    else:
        prim = "(d) K1 declares and K2 does not: " + ("'projection in the plane-of-sky speed is a candidate source' (Delta interval below 0)" if delta_below0
                                                      else "'the cone speeds carry more scatter and the subset loses the power to declare'")
    if uncal and k1.get("valid") and k2.get("valid"):
        prim += " [declarations labelled nominal, uncalibrated at this sample size]"
    out["primary"] = prim
    # period reading
    k1e, k2e = by.get("K1e", {}), by.get("K2e", {})
    out["period_2009_2017"] = ("not read (K1e or K2e invalid or not fitted)" if not (k1e.get("valid") and k2e.get("valid")) else
                               "K1e and K2e both declare: the headline period shows a widening on the matched subset" if (k1e["declared"] and k2e["declared"] and k1e["s1"] > 0 and k2e["s1"] > 0) else
                               "K2e declares and K1e does not: the headline sentence gains 'at plane-of-sky speeds'" if (k2e["declared"] and not k1e["declared"] and k2e["s1"] > 0) else
                               "K2e does not declare: a pooled-subset declaration is attributed to the period mix; the headline is unchanged" if not k2e["declared"] else
                               "K2e declares (K1e too or negative): described")
    # projection reading
    out["projection"] = {"all": _reading_P(d["projection"]["all"]["cone_regression"]),
                         "without_single_viewpoint": _reading_P(d["projection"]["without_single_viewpoint"]["cone_regression"]),
                         "method_offset": d["projection"]["all"].get("method_offset_ln")}
    # HI-to-corona reading
    h = d.get("hi_to_corona", {})
    if "sse_over_cone" in h:
        lo, hi = h["sse_over_cone"]["ci95"]
        state = "(H1) Heliospheric Imager speeds are lower than the cone speeds" if hi < 1.0 else "(H2) Heliospheric Imager speeds exceed the cone speeds" if lo > 1.0 else "(H3) the two are not distinguished on this intersection"
        reg = h["ln_ratio_vs_ln_cone_speed"]
        decel = bool("slope" in reg and reg["slope"] < 0 and reg["slope_95"][1] < 0)
        out["hi_to_corona"] = {"statement": state, "deceleration_word_allowed": decel,
                               "wording": ("the ratio falls with speed, as drag toward the ambient wind predicts: deceleration plus method" if decel
                                           else "a speed-independent offset between the two methods, which this stage cannot attribute to deceleration")}
    else:
        out["hi_to_corona"] = {"statement": "not computed", "deceleration_word_allowed": False}
    # half-angle contrast H4 - H2
    h2, h4 = by.get("H2", {}), by.get("H4", {})
    if h2.get("valid") and h4.get("valid"):
        diff = h4["s1"] - h2["s1"]; se = math.sqrt(h2["se_s1"] ** 2 + h4["se_s1"] ** 2)
        wd = h4["width_mean_speed_deg"] - h2["width_mean_speed_deg"]
        out["half_angle_contrast"] = {"wide_minus_narrow_s1": diff, "se": se, "z": diff / se, "differs_at_nominal_5pct": bool(abs(diff / se) > 1.96),
                                      "min_detectable_delta_80pct": 2.80 * se, "width_wide_minus_narrow_deg": wd}
    else:
        out["half_angle_contrast"] = {"note": "one half invalid or not fitted"}
    return out


if __name__ == "__main__":
    mode = sys.argv[1]
    check_rules()
    if mode == "match":
        import c25_inputs as ci
        geo, _, _ = ci.primary()
        res = match(geo)
        res["code"] = code_hash()
        res["rules_sha256"] = (HERE / "CONE_RULES.sha256").read_text().split()[0]
        res["inputs"] = inputs_block()
        (HERE / "match.json").write_text(json.dumps(res, indent=2))
        print(json.dumps({k: v for k, v in res.items() if k not in ("matched", "intersection", "symmetric_4h_only", "primary_only")}, indent=1))
        print("matched:", len(res["matched"]), "| intersection (primary):", len(res["intersection"]["primary"]),
              "| sign confirmation passed:", res["sign_confirmation"]["passed"])
        if not res["sign_confirmation"]["passed"]:
            raise SystemExit("SIGN CONFIRMATION FAILED: STOP and show the owner (rules, Matching 6)")
    elif mode == "fit":
        m = json.loads((HERE / "match.json").read_text())
        variants = list(VARIANTS)
        if m["flags"]["shock_only"] > 0.10 * len(m["matched"]):
            variants.append("K2s")
        gpus = [int(g) for g in os.environ.get("CONE_GPUS", "5,6,7").split(",") if g]
        ctx = get_context("spawn")
        queue = ctx.Queue()
        for g in gpus * int(os.environ.get("CONE_PER_GPU", "2")):
            queue.put(g)
        with ctx.Pool(len(gpus) * int(os.environ.get("CONE_PER_GPU", "2")), initializer=_pick, initargs=(queue,)) as pool:
            rows = list(pool.imap_unordered(one, variants))
        rows.sort(key=lambda r: variants.index(r["variant"]))
        (HERE / "fits.json").write_text(json.dumps(rows, indent=2))
        for r in rows:
            if r.get("error"):
                print(r["variant"], "ERROR", r["error"][:200])
            else:
                print(f"{r['variant']}: n {r['eruptions']} s1 {r['s1']:+.4f} se {r['se_s1']:.4f} z {r['z']:+.2f} ratio {r['ratio']:.3f} "
                      f"{[round(x, 3) for x in r['ratio_95']] if r['ratio_95'] else None} declared {r['declared']} valid {r['valid']} unit {r['shift']} ({r['seconds']:.0f}s)")
    elif mode == "boot":
        _pool(list(range(BOOT_B)), one_boot, HERE / "boot.jsonl", "b")
    elif mode == "null":
        _pool(list(range(NULL_REPS)), one_null, HERE / "null.jsonl", "rep")
    elif mode == "report":
        mj = json.loads((HERE / "match.json").read_text())
        m, m3 = mj["matched"], json.loads(THREED_MATCH.read_text())["matched"]
        fits = json.loads((HERE / "fits.json").read_text())
        boot = [json.loads(l) for l in (HERE / "boot.jsonl").read_text().splitlines()] if (HERE / "boot.jsonl").exists() else []
        null = [json.loads(l) for l in (HERE / "null.jsonl").read_text().splitlines()] if (HERE / "null.jsonl").exists() else []
        d = diagnostics(m, m3)
        out = {"code": code_hash(), "rules_sha256": (HERE / "CONE_RULES.sha256").read_text().split()[0], "inputs": inputs_block(),
               "sign_confirmation": mj["sign_confirmation"], "diagnostics": d, "fits": fits, "reading": reading(fits, d, boot, null)}
        (HERE / "CONE_RESULT.json").write_text(json.dumps(out, indent=2))
        print(json.dumps({"reading": out["reading"], "projection": d["projection"]["all"], "hi_to_corona": d.get("hi_to_corona")}, indent=1))
