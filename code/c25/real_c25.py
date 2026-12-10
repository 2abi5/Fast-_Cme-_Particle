#!/usr/bin/env python
"""Stage 2 of C25_RULES.md: model C25 on the real data, one run, only if the counted power check allows it
(G1 and G2 passed and G3 passed).    CUDA_VISIBLE_DEVICES=7 python -I real_c25.py  -> c25_real_result.json"""
from __future__ import annotations

import json
import math
import re
import sys
import time
from pathlib import Path

import numpy as np

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE))
import c25_inputs as ci  # noqa: E402
import c25_model as cm  # noqa: E402
import power  # noqa: E402

BANDS = (0, 30, 60, 90, 120, 150, 180)
OUT = HERE / "c25_real_result.json"
MASKED = re.compile(r"mask|decay of (the )?previous|previous event", re.I)
ORIENTATION = re.compile(r"nominal(ly)? orient", re.I)


def stage2_allowed(here=HERE):
    """Recomputes the counted summary from store('confirm') (tied to the locked code) instead of trusting the JSON,
    and returns it.  Refuses unless the counted run is complete and G1, G2 and G3 passed."""
    power.check_rules()
    if (here / "C25_CODE.sha256").read_text().split()[0] != power.code_hash():
        raise SystemExit("code differs from C25_CODE.sha256")
    s = power.summary("confirm")
    if s.get("phase") != "confirm" or not s.get("complete") or s.get("code") != power.code_hash():
        raise SystemExit("the counted power check is not complete for the locked code: SolO/PSP values are not read")
    stored = json.loads((here / "power_confirm_summary.json").read_text())
    if json.dumps(stored, sort_keys=True) != json.dumps(json.loads(json.dumps(s)), sort_keys=True):
        raise SystemExit("power_confirm_summary.json differs from the summary recomputed from store('confirm')")
    if s.get("stop", True):
        raise SystemExit("STOP: G1 or G2 failed in the counted power check (rules): SolO/PSP values are not read")
    if not s.get("read_values", False):
        raise SystemExit("G3 failed (rules): SolO/PSP values are not read; report the expected interval from N0")
    return s


def device():
    import torch
    return torch.device("cuda:0" if torch.cuda.is_available() else "cpu")


def fit_at(geo, y, det, added, vals, shift, fixed=None):
    data = cm.build(geo, y, det, added, vals["y"], vals["detected"], vals["limit"], shift)
    r = cm.estimate(data, cm.gate.start_grid(), cm.gate.integration_grid(), device(), fixed=fixed)
    for name in ("a0e", "a0l"):
        r["theta"][cm.I[name]] -= shift  # back to the unshifted unit, as real_data.fit_best
    r["shift"] = shift
    return r


def fit_best(geo, y, det, added, vals, fixed=None, label=""):
    """The rules' real-data estimator: every equivalent unit in real_data.STARTS, lowest finite loss kept."""
    tries = []
    for shift in ci.real_data.STARTS:
        t0 = time.time()
        r = fit_at(geo, y, det, added, vals, shift, fixed)
        print(f"  {label} shift {shift:+.1f}: loss {r['loss']:.4f} valid {r['valid']} ({time.time() - t0:.0f}s)", flush=True)
        tries.append(r)
    best = min(tries, key=lambda r: r["loss"] if math.isfinite(r["loss"]) else math.inf)
    best["starts"] = [(r["shift"], r["loss"], r["valid"]) for r in tries]
    return best


def describe(r, c, k, k_d):
    z = r["s1_late"] / r["se_s1_late"] if r["se_s1_late"] > 0 else float("nan")
    lo, hi = r["s1_late"] - 1.96 * k * r["se_s1_late"], r["s1_late"] + 1.96 * k * r["se_s1_late"]
    out = {"valid": r["valid"], "z_s1_late": z, "critical_value_c": c, "declared": bool(r["valid"] and z > c),
           "R_late": math.exp(cm.Z_GAP * r["s1_late"]), "R_late_95": [math.exp(cm.Z_GAP * lo), math.exp(cm.Z_GAP * hi)],
           "s1_late": r["s1_late"], "s1_late_95": [lo, hi], "s1_early": r["s1_early"], "se_s1_early": r["se_s1_early"],
           "D": r["D"], "D_95": [r["D"] - 1.96 * k_d * r["se_D"], r["D"] + 1.96 * k_d * r["se_D"]],
           "alpha": r["alpha"], "sc_solo": r["sc_solo"], "sc_psp": r["sc_psp"], "loss": r["loss"],
           "problem_bounds": r["problem_bounds"], "harmless_bounds": r["harmless_bounds"]}
    return out


def statement(d):
    if not d["valid"]:
        return 0, "the C25 fit is not valid (not converged, or a parameter on a non-harmless bound): no statement"
    if d["declared"]:
        return 1, "with Solar Orbiter and Parker Solar Probe, the core width grows with CME speed in 2018-2023"
    if d["R_late_95"][1] <= 1.5:
        return 2, "no widening is found in 2018-2023 either; at most U"
    return 3, "2018-2023 remains weakly constrained even with SolO and PSP"


def shares_by_band(r, geo, y, det, added, vals):
    # predicted P(detected | in sample) needs each added row's own limit, also for detections: use the weakest
    # detection of that spacecraft as the limit of detected rows (as v2 does for its spacecraft)
    lim = np.where(vals["detected"], np.nan, vals["limit"])
    for craft in (3, 4):
        mine = added["craft"] == craft
        seen = vals["y"][mine & vals["detected"]]
        if seen.size:
            lim[mine & vals["detected"]] = seen.min() - 1e-9
    probe = cm.build(geo, y, det, added, np.zeros(added["event"].size), np.zeros(added["event"].size, bool), lim)
    probe, grid = cm.on_device(probe, cm.gate.integration_grid(), device())
    p = cm.detection_shares(np.array(r["theta"]), probe, grid)[geo["event"].size:]
    distance = np.abs((added["shift"] - added["L"] - cm.v2.OFFSET + 180.0) % 360.0 - 180.0)
    band = np.digitize(distance, BANDS[1:-1])
    rows = []
    for craft, name in ((3, "SolO"), (4, "PSP")):
        for b in range(len(BANDS) - 1):
            m = (added["craft"] == craft) & (band == b)
            if m.any():
                rows.append({"craft": name, "band": f"{BANDS[b]}-{BANDS[b + 1]}", "rows": int(m.sum()),
                             "observed": float(vals["detected"][m].mean()), "predicted": float(p[m].mean())})
    return rows


def keep_rows(added, vals, mask):
    a = cm.subset_added(added, mask)
    v = {k: (vals[k][mask] if k in ("y", "detected", "limit", "comments") else vals[k]) for k in vals}
    return a, v


def main(here=HERE, inputs=None):
    summary = stage2_allowed(here)
    allowed = True
    c, k, k_d = summary["critical_value_c"], summary["interval_factor_k"], summary["interval_factor_k_D"]
    if inputs is None:
        geo, y, det = ci.primary()
        added = ci.added_geometry(geo)
        vals = ci.added_values(added, allowed)
        extra_entries = ci.one_detection()
        extra = ci.added_geometry(geo, extra_entries)
        extra_vals = ci.added_values(extra, allowed, extra_entries)
    else:  # dry run on simulated values
        geo, y, det, added, vals, extra, extra_vals = inputs
    counts = ci.eligible()[1]  # rule E counts, from L1/STA fields only
    out = {"rules_sha256": (HERE / "C25_RULES.sha256").read_text().split()[0], "code": power.code_hash(),
           "gate": {k_: summary[k_] for k_ in ("G1_validity", "G2_bias", "G3_worth_reading")},
           "eligible_eruptions": int(counts["serpentine_both"]), "eligibility_counts": counts,
           "eruptions_with_added_rows": int(np.unique(added["event"]).size), "added_rows": int(added["event"].size),
           "added_detected": {"SolO": int(vals["detected"][added["craft"] == 3].sum()), "PSP": int(vals["detected"][added["craft"] == 4].sum())},
           "conflicts": vals["conflicts"]}
    if len(vals["conflicts"]) > 3:
        out["stop"] = "more than 3 rows with conflicting status: STOP, show the owner (rules)"
        (here / OUT.name).write_text(json.dumps(out, indent=2))
        raise SystemExit(out["stop"])
    best = fit_best(geo, y, det, added, vals, label="primary")
    d = describe(best, c, k, k_d)
    number, words = statement(d)
    if number == 2:
        words = words.replace("U", f"{d['R_late_95'][1]:.2f}")
    out["primary"] = d | {"statement": number, "words": words, "theta": best["theta"], "se": best["se"],
                          "shift": best["shift"], "starts": best["starts"]}
    print(json.dumps({k_: v for k_, v in out["primary"].items() if k_ not in ("theta", "se")}, indent=1), flush=True)
    (here / OUT.name).write_text(json.dumps(out, indent=2))

    report = {}
    out["report_only"] = report

    def variant(name, fit, **extra_fields):
        report[name] = describe(fit, c, k, k_d) | {"starts": fit["starts"]} | extra_fields
        (here / OUT.name).write_text(json.dumps(out, indent=2))  # saved after each variant

    variant("alpha_fixed_1.9", fit_best(geo, y, det, added, vals, fixed={"alpha": 1.9}, label="alpha 1.9"))
    psp_flag = (added["craft"] == 4) & np.array([bool(ORIENTATION.search(s)) for s in vals["comments"]])
    variant("without_psp_not_nominal", fit_best(geo, y, det, *keep_rows(added, vals, ~psp_flag), label="no PSP off-nominal"),
            removed=int(psp_flag.sum()))
    masked = np.array([bool(MASKED.search(s)) for s in vals["comments"]])
    variant("without_masked_or_on_decay", fit_best(geo, y, det, *keep_rows(added, vals, ~masked), label="no masked"),
            removed=int(masked.sum()))
    measured = np.asarray(added["measured_wind"], bool)
    variant("measured_wind_only", fit_best(geo, y, det, *keep_rows(added, vals, measured), label="measured wind"),
            removed=int((~measured).sum()))
    both = {kk: np.concatenate([added[kk], extra[kk]]) for kk in added}
    both_vals = {kk: (np.concatenate([vals[kk], extra_vals[kk]]) if kk in ("y", "detected", "limit", "comments") else vals[kk] + extra_vals[kk]) for kk in vals}
    variant("with_one_detection_events (selected on outcome)", fit_best(geo, y, det, both, both_vals, label="one-detection added"),
            added=int(extra["event"].size), conflicts=list(extra_vals["conflicts"]))
    report["detection_shares_by_band"] = shares_by_band(best, geo, y, det, added, vals)
    (here / OUT.name).write_text(json.dumps(out, indent=2))
    print(json.dumps(report, indent=1))
    print("one-detection rows with conflicting status:", extra_vals["conflicts"])
    print("wrote", here / OUT.name)


if __name__ == "__main__":
    main()
