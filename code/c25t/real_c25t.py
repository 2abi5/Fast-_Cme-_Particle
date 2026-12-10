#!/usr/bin/env python
"""Real-data follow-up of C25T_RULES.md (one run; only if the counted synthetic study is complete and S1, S2 passed).
    python -I real_c25t.py          (GPUs: C25T_GPUS, default 4,5,6,7)  ->  c25t_real_result.json
Every statement is a FOLLOW-UP of observations already examined (C25 stage 2), not independent confirmation."""
from __future__ import annotations

import json
import math
import os
import sys
import time
from multiprocessing import get_context
from pathlib import Path

import numpy as np

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE))
import study  # noqa: E402

OUT = HERE / "c25t_real_result.json"
PREFIX = "In a follow-up analysis of observations already examined (not independent confirmation), "
BANDS = (0, 30, 60, 90, 120, 150, 180)
VARIANTS = {"full": None, "E1 (s1_late = 0, t1 = 0)": {"s1l": 0.0, "t1": 0.0}, "E2 (t1 = 0)": {"t1": 0.0},
            "E3 (s1_late = 0)": {"s1l": 0.0}}
VARIANTS.update({f"profile t1 = {v}": {"t1": v} for v in (-1.0, 0.8, 1.6, 2.4)})
VARIANTS.update({f"profile s1_late = {v}": {"s1l": v} for v in (0.08, 0.159, 0.24)})
VARIANTS["primary rows only"] = {"sc_solo": 0.0, "sc_psp": 0.0}  # no data for these two; alpha stays free (rules)


def stage_allowed():
    study.check_rules()
    if (HERE / "C25T_CODE.sha256").read_text().split()[0] != study.code_hash():
        raise SystemExit("code differs from C25T_CODE.sha256")
    s = study.summary("confirm")
    if not s.get("complete") or s.get("code") != study.code_hash():
        raise SystemExit("the counted synthetic study is not complete for the locked code: no real C25T fit")
    stored = json.loads((HERE / "study_confirm_summary.json").read_text())
    if json.dumps(stored, sort_keys=True) != json.dumps(json.loads(json.dumps(s)), sort_keys=True):
        raise SystemExit("study_confirm_summary.json differs from the summary recomputed from the counted rows")
    if s["stop"]:
        raise SystemExit("STOP (rules S1 or S2 failed): no real C25T fit; show the owner")
    return s


_STATE = {}


def _pick(queue):
    import torch
    gpu = queue.get()
    _STATE["device"] = torch.device(f"cuda:{gpu}") if gpu is not None else torch.device("cpu")


def one(job):
    name, shift, fixed, inputs = job
    t = time.time()
    try:
        import c25t_model as m
        geo, y, det, added, vals = inputs
        if name == "primary rows only":
            data = m.build(geo, y, det, shift=shift)
        else:
            data = m.build(geo, y, det, added, vals["y"], vals["detected"], vals["limit"], shift)
        r = m.estimate(data, m.gate.start_grid(), m.gate.integration_grid(), _STATE["device"], fixed=fixed)
        for k in ("a0e", "a0l"):
            r["theta"][m.I[k]] -= shift  # back to the unshifted unit, as real_data.fit_best
        r["a0_late"] = r["theta"][m.I["a0l"]]
    except Exception as e:  # a failed start drops out of the lowest-loss choice; recorded
        r = {"loss": math.inf, "valid": False, "error": repr(e)}
    r.update(variant=name, shift=shift, seconds=time.time() - t)
    return r


def classify(r, s):
    if not r["valid"]:
        return "invalid"
    cs = r["z_s"] is not None and r["z_s"] > s["c_s"]
    ct = r["z_t"] is not None and r["z_t"] > s["c_t"]
    return "both" if cs and ct else "core only" if cs else "far only" if ct else "neither"


def statement(cls, d, s):
    R = f"R_late {d['R_late']:.2f} (95% {d['R_late_95'][0]:.2f} to {d['R_late_95'][1]:.2f})"
    T = (f"t1 {d['t1']:.2f} (95% {d['t1_95'][0]:.2f} to {d['t1_95'][1]:.2f})" if d["t1_95"] else f"t1 {d['t1']:.2f} (interval undefined)")
    if cls == "invalid":
        return 0, "the C25T fit is not valid: no statement"
    if cls == "core only":
        if s["D3_far_not_read_as_core"]:
            text = f"with a far component in the model, the 2018-2023 core still widens with CME speed: {R}"
        else:  # rules: the qualified clause replaces the core claim
            text = (f"with a far component in the model, the 2018-2023 core widens or the far component grows with CME "
                    f"speed; this geometry cannot separate them: {R}")
        return 1, PREFIX + text
    if cls == "far only":
        text = (f"the 2018-2023 widening is carried by a far component that grows with CME speed ({T}); "
                f"a core-width slope is not established ({R}); this does not show that the core is fixed")
        if not s["D4_core_not_read_as_far"]:
            text += "; or the core widens (the geometry cannot separate them)"
        if not s["D1_core_power"]:
            text += "; the core slope is given only as an estimate with its interval (low power)"
        return 2, PREFIX + text
    if cls == "both":
        text = f"both the core width and the far component grow with CME speed: {R}; {T}"
        if not (s["D3_far_not_read_as_core"] and s["D4_core_not_read_as_far"]):
            text += "; qualified: in simulation one slope was read as the other too often to separate them"
        return 3, PREFIX + text
    text = (f"with both terms in the model, neither slope is established, so the 2018-2023 widening cannot be attributed "
            f"to the core or to the far component: {R}; {T}")
    if not (s["D1_core_power"] and s["D2_far_power"]):
        text += "; the test has low power for at least one slope, so this means the data are uninformative, not that the slopes are zero"
    return 4, PREFIX + text


def describe(r, s):
    k_s, k_t, gap = s["k_s"], s["k_t"], study_gap()
    lo, hi = r["s1_late"] - 1.96 * k_s * r["se_s1_late"], r["s1_late"] + 1.96 * k_s * r["se_s1_late"]
    t95 = [r["t1"] - 1.96 * k_t * r["se_t1"], r["t1"] + 1.96 * k_t * r["se_t1"]] if r["z_t"] is not None else None
    return {"valid": r["valid"], "z_s": r["z_s"], "z_t": r["z_t"], "c_s": s["c_s"], "c_t": s["c_t"],
            "s1_late": r["s1_late"], "s1_late_95": [lo, hi], "R_late": math.exp(gap * r["s1_late"]),
            "R_late_95": [math.exp(gap * lo), math.exp(gap * hi)], "t1": r["t1"], "t1_95": t95, "t0": r["t0"],
            "t0_low": r["t0_low"], "W_deg": r["W_deg"], "a0_late": r["a0_late"], "a1_late": r["a1_late"],
            "s1_early": r["s1_early"], "se_s1_early": r["se_s1_early"], "alpha": r["alpha"], "sc_solo": r["sc_solo"],
            "sc_psp": r["sc_psp"], "loss": r["loss"], "problem_bounds": r["problem_bounds"],
            "harmless_bounds": r["harmless_bounds"], "corr_names": None, "corr": r["corr_real_key"]}


def study_gap():
    import c25t_model as m
    return m.Z_GAP


def shares_by_band(theta, geo, y, det, added, vals, model, device="cpu"):
    """Observed vs predicted SolO/PSP detection shares by band; detected rows get their spacecraft's weakest detection
    as the probe limit, non-detections their own background (as real_c25.shares_by_band)."""
    import torch
    lim = np.where(vals["detected"], np.nan, vals["limit"])
    for craft in (3, 4):
        mine = added["craft"] == craft
        seen = vals["y"][mine & vals["detected"]]
        if seen.size:
            lim[mine & vals["detected"]] = seen.min() - 1e-9
    probe = model.build(geo, y, det, added, np.zeros(added["event"].size), np.zeros(added["event"].size, bool), lim)
    dev = torch.device(device if torch.cuda.is_available() or device == "cpu" else "cpu")
    probe, grid = model.on_device(probe, model.gate.integration_grid(), dev)
    p = model.detection_shares(np.asarray(theta), probe, grid)[geo["event"].size:]
    distance = np.abs((added["shift"] - added["L"] - model.v2.OFFSET + 180.0) % 360.0 - 180.0)
    band = np.digitize(distance, BANDS[1:-1])
    rows = []
    for craft, name in ((3, "SolO"), (4, "PSP")):
        for b in range(len(BANDS) - 1):
            msk = (added["craft"] == craft) & (band == b)
            if msk.any():
                rows.append({"craft": name, "band": f"{BANDS[b]}-{BANDS[b + 1]}", "rows": int(msk.sum()),
                             "observed": float(vals["detected"][msk].mean()), "predicted": float(p[msk].mean())})
    return rows


def main():
    s = stage_allowed()
    sys.path.insert(0, str(study.C25))
    import c25_inputs as ci
    import c25t_model as m
    geo, y, det = ci.primary()
    added = ci.added_geometry(geo)
    vals = ci.added_values(added, True)  # read in C25 stage 2 already; this stage is a follow-up on the same values
    inputs = (geo, y, det, added, {k: vals[k] for k in ("y", "detected", "limit")})
    starts = ci.real_data.STARTS
    jobs = [(name, shift, fixed, inputs) for name, fixed in VARIANTS.items() for shift in starts]
    gpus = [int(g) for g in os.environ.get("C25T_GPUS", "4,5,6,7").split(",") if g]
    ctx = get_context("spawn")
    queue = ctx.Queue()
    for g in gpus:
        queue.put(g)
    out = {"label": "FOLLOW-UP of observations already examined (C25 stage 2); not independent confirmation",
           "rules_sha256": (HERE / "C25T_RULES.sha256").read_text().split()[0], "code": study.code_hash(),
           "study": {k: s[k] for k in ("c_s", "c_t", "k_s", "k_t", "S1_validity", "S2_bias", "D1_core_power",
                                       "D2_far_power", "D3_far_not_read_as_core", "D4_core_not_read_as_far")},
           "added_rows": int(added["event"].size), "fits": {}}
    tries = {}
    with ctx.Pool(len(gpus), initializer=_pick, initargs=(queue,)) as pool:
        for r in pool.imap_unordered(one, jobs):
            tries.setdefault(r["variant"], []).append(r)
            print(f"  {r['variant']} shift {r['shift']:+.1f}: loss {r['loss']:.4f} valid {r['valid']} ({r['seconds']:.0f}s)"
                  + (f" ERROR {r['error']}" if r.get("error") else ""), flush=True)
            if len(tries[r["variant"]]) == len(starts):
                ok = [q for q in tries[r["variant"]] if not q.get("error")]
                record = sorted((q["shift"], q["loss"], q["valid"], q.get("error")) for q in tries[r["variant"]])
                if not ok:
                    out["fits"][r["variant"]] = {"error": "all starts failed", "starts": record}
                else:
                    best = min(ok, key=lambda q: q["loss"] if math.isfinite(q["loss"]) else math.inf)
                    out["fits"][r["variant"]] = describe(best, s) | {"starts": record, "theta": best["theta"]}
                OUT.write_text(json.dumps(out, indent=2))
    full = out["fits"]["full"]
    cls = classify({"valid": full["valid"], "z_s": full["z_s"], "z_t": full["z_t"]}, s)
    number, words = statement(cls, full, s)
    out["primary"] = {"class": cls, "statement": number, "words": words}
    out["corr_names"] = list(m.REAL_KEY)
    out["likelihood_ratio_vs_full"] = {k: 2.0 * (out["fits"][k]["loss"] - full["loss"])
                                       for k in out["fits"] if k.startswith("E") and "loss" in out["fits"][k]}
    OUT.write_text(json.dumps(out, indent=2))  # the registered statement is saved before the report-only band table
    print(json.dumps(out["primary"], indent=1), flush=True)
    c25_theta = json.loads((study.C25 / "c25_real_result.json").read_text())["primary"]["theta"]
    dev = f"cuda:{gpus[0]}" if gpus else "cpu"
    out["shares_by_band"] = {"C25T": shares_by_band(full["theta"], geo, y, det, added, vals, m, dev),
                             "C25": shares_by_band(c25_theta, geo, y, det, added, vals, m.c25, dev)}
    OUT.write_text(json.dumps(out, indent=2))
    print("wrote", OUT)


if __name__ == "__main__":
    main()
