"""perside stage: extent, reach and the reach decomposition on EACH side of the footpoint, from the stored
side-asymmetric fit (variant EW, 'TEW') of the fpe stage.  Rules: PERSIDE_RULES.md.  Usage:
  python run_perside.py check     reproduce the stored symmetric quantities from model_T.theta_fit with dt = 0 (allowed before locking)
  python run_perside.py lock      write PERSIDE_CODE.sha256
  python run_perside.py run       the counted per-side run (one GPU for the covariance)"""
from __future__ import annotations

import hashlib
import json
import math
import sys
from pathlib import Path

import numpy as np

HERE = Path(__file__).resolve().parent
FPE, TAIL, ROBUST, C25, SIMX = (HERE.parent / d for d in ("fpe", "tail", "robust", "c25", "simx"))
for d in (HERE, FPE, TAIL, ROBUST, C25, SIMX):
    sys.path.insert(0, str(d))
import fpe_model as fm  # noqa: E402
import study  # noqa: E402  (fpe constants)
import tail_model as tm  # noqa: E402
import test_tail  # noqa: E402
import real_data  # noqa: E402

v2 = tm.v2
STORED = FPE / "real_fpe_result.json"
STUDY = FPE / "study_confirm_summary.json"
CALIB = HERE / "CALIB_RESULT.json"
CONE_MATCH = HERE.parent / "cone" / "match.json"
DRAW_SEED = 27300
SIDES = {"plus": 1.0, "minus": -1.0}
CORE_SHARE = 0.1          # a rung is core-determined when the far share at the extent is below this on both sides
CODE = [HERE / "run_perside.py", HERE / "calib_perside.py", HERE / "test_perside.py", HERE / "PERSIDE_RULES.md",
        FPE / "fpe_model.py", FPE / "study.py", STORED, STUDY, TAIL / "tail_model.py", TAIL / "test_tail.py",
        SIMX / "simulate_x.py", HERE.parent / "v2" / "real_data.py", HERE.parent / "v2" / "model.py",
        HERE.parent / "v2" / "gate.py", HERE.parent / "model.py"]


def sha(p):
    return hashlib.sha256(Path(p).read_bytes()).hexdigest()


def code_hash():
    h = hashlib.sha256()
    for p in CODE:
        h.update(p.name.encode())
        h.update(p.read_bytes())
    return h.hexdigest()


def check_rules(code=True):
    if sha(HERE / "PERSIDE_RULES.md") != (HERE / "PERSIDE_RULES.sha256").read_text().split()[0]:
        raise SystemExit("PERSIDE_RULES.md does not match PERSIDE_RULES.sha256: STOP")
    if code:
        if (HERE / "PERSIDE_CODE.sha256").read_text().split()[0] != code_hash():
            raise SystemExit("code differs from PERSIDE_CODE.sha256: STOP")
        import test_perside
        test_perside.run_all()


def inputs_block():
    out = {"real_fpe_result.json": sha(STORED), "study_confirm_summary.json": sha(STUDY),
           "tail_real_tail_result.json": sha(HERE.parents[1] / "paper_apj" / "results" / "tail_real_tail_result.json")}
    if CONE_MATCH.exists():
        out["cone_match.json"] = sha(CONE_MATCH)
    return out


# ------------------------------------------------------------------ per-side functionals (fpe definitions, one side)

def far_amplitude(theta, z, side):
    th = fm._rows(theta)
    return np.exp(th[:, 12] + side * th[:, 15] + th[:, 13] * z)


def profile_side(theta, d, z_core, z_floor, side, parts=False):
    th = fm._rows(theta)
    d = np.broadcast_to(np.asarray(d, float), (len(th),))
    w = fm.core_width(th, z_core)
    core = np.exp(-d ** 2 / (2.0 * w ** 2))
    W = np.exp(th[:, 14])
    far = far_amplitude(th, z_floor, side) * np.exp(-d ** 2 / (2.0 * W ** 2))
    return (core, far) if parts else core + far


def extent_side(theta, z, q, side):
    th = fm._rows(theta)
    peak = profile_side(th, 0.0, z, z, side)
    d, _, censored = fm._solve(lambda dd: profile_side(th, dd, z, z, side) / peak, np.asarray(q, float), len(th))
    return d, censored


def far_share_at(theta, d, z, side):
    core, far = profile_side(theta, d, z, z, side, parts=True)
    return far / (core + far)


def reach_side(theta, threshold, z_level, speed, z_core, z_floor, side):
    th = fm._rows(theta)
    level = v2.SLOPE * float(speed) + th[:, 0] + th[:, 1] * float(z_level)
    target = np.exp(float(threshold) - level)
    return fm._solve(lambda dd: profile_side(th, dd, z_core, z_floor, side), target, len(th))


def reach_parts_side(theta, threshold, slow, fast, side):
    zs, vs = slow
    zf, vf = fast
    out = {}
    for name, (zl, sp, zc, zfl) in {"slow": (zs, vs, zs, zs), "full": (zf, vf, zf, zf), "level_only": (zf, vf, zs, zs),
                                    "core_only_change": (zs, vs, zf, zs), "floor_only": (zs, vs, zs, zf)}.items():
        d, below, censored = reach_side(theta, threshold, zl, sp, zc, zfl, side)
        out[name] = {"deg": d, "peak_below": below, "censored": censored}
    for name in study.REACH_PARTS:
        out[name]["minus_slow"] = out[name]["deg"] - out["slow"]["deg"]
    return out


def _bound(point_plus, point_minus, cens_plus, cens_minus, kind):
    """A difference or ratio with a censored side is a bound (rules, Censoring)."""
    if cens_plus and cens_minus:
        return {"value": None, "note": "both sides censored at 180; not reported"}
    if kind == "diff":
        v = point_plus - point_minus
        return {"value": float(v), "bound": ("at least" if cens_plus else "at most" if cens_minus else None)}
    v = point_plus / point_minus if point_minus > 0 else None
    return {"value": (float(v) if v is not None else None), "bound": ("at least" if cens_plus else "at most" if cens_minus else None)}


def quantities_side(theta, sample, threshold, side):
    point = np.atleast_2d(np.asarray(theta, float))
    out = {"extent": {}, "reach": {}, "reach_diff": {}, "far_amplitude": {}}
    for name, z in (("slow", study.SLOW[0]), ("fast", study.FAST[0])):
        out["far_amplitude"][name] = float(far_amplitude(point, z, side)[0])
    for q in study.QS:
        key = f"{q:g}"
        entry = {}
        for name, z in (("slow", study.SLOW[0]), ("fast", study.FAST[0])):
            p, c = extent_side(point, z, q, side)
            e_core = fm.extent(point, z, q, core_only=True)[0]
            entry[name] = {"deg": float(p[0]), "censored": bool(c[0]), "far_share_at_extent": float(far_share_at(point, p, z, side)[0]),
                           "core_only_deg": float(e_core[0]), "abs_diff_from_core_deg": float(abs(p[0] - e_core[0]))}
            if sample is not None:
                s, cs = extent_side(sample, z, q, side)
                entry[name]["ci"] = fm.interval(s)
                entry[name]["censored_share"] = float(np.mean(cs))
        entry["ratio"] = entry["fast"]["deg"] / entry["slow"]["deg"] if entry["slow"]["deg"] > 0 else None
        entry["core_determined_this_side"] = bool(entry["slow"]["far_share_at_extent"] < CORE_SHARE and entry["fast"]["far_share_at_extent"] < CORE_SHARE)
        if sample is not None:
            rs = extent_side(sample, study.SLOW[0], q, side)[0]
            rf = extent_side(sample, study.FAST[0], q, side)[0]
            entry["ratio_ci"] = fm.interval(np.where(rs > 0, rf / np.where(rs > 0, rs, 1.0), np.nan))
        out["extent"][key] = entry
    parts_p = reach_parts_side(point, threshold, study.SLOW, study.FAST, side)
    parts_s = reach_parts_side(sample, threshold, study.SLOW, study.FAST, side) if sample is not None else None
    for name, p in parts_p.items():
        out["reach"][name] = {"deg": float(p["deg"][0]), "censored": bool(p["censored"][0]), "peak_below": bool(p["peak_below"][0])}
        if parts_s:
            out["reach"][name]["ci"] = fm.interval(parts_s[name]["deg"])
            out["reach"][name]["censored_share"] = float(np.mean(parts_s[name]["censored"]))
    for name in study.REACH_PARTS:
        out["reach_diff"][name] = {"deg": float(parts_p[name]["minus_slow"][0]),
                                   "flag": ("censored" if (parts_p[name]["censored"][0] or parts_p["slow"]["censored"][0]) else None)}
        if parts_s:
            out["reach_diff"][name]["ci"] = fm.interval(parts_s[name]["minus_slow"])
    return out


def between_sides(theta, sample, threshold):
    point = np.atleast_2d(np.asarray(theta, float))
    out = {"reach_plus_minus_minus": {}, "extent_ratio_plus_over_minus": {}}
    for name, (z, sp) in (("slow", study.SLOW), ("fast", study.FAST)):
        dp, _, cp = reach_side(point, threshold, z, sp, z, z, +1.0)
        dm, _, cm_ = reach_side(point, threshold, z, sp, z, z, -1.0)
        entry = _bound(dp[0], dm[0], bool(cp[0]), bool(cm_[0]), "diff")
        entry.update(plus_deg=float(dp[0]), minus_deg=float(dm[0]), plus_censored=bool(cp[0]), minus_censored=bool(cm_[0]))
        if sample is not None:
            sp_, _, csp = reach_side(sample, threshold, z, sp, z, z, +1.0)
            sm_, _, csm = reach_side(sample, threshold, z, sp, z, z, -1.0)
            entry["ci"] = fm.interval(sp_ - sm_)
            entry["censored_share"] = {"plus": float(np.mean(csp)), "minus": float(np.mean(csm))}
            entry["ci_label"] = "from clipped draws" if (np.mean(csp) > 0 or np.mean(csm) > 0) else "raw percentiles"
        out["reach_plus_minus_minus"][name] = entry
        out["extent_ratio_plus_over_minus"][name] = {}
        for q in study.QS:
            ep, cep = extent_side(point, z, q, +1.0)
            em, cem = extent_side(point, z, q, -1.0)
            e = _bound(ep[0], em[0], bool(cep[0]), bool(cem[0]), "ratio")
            if sample is not None:
                sp2, c2p = extent_side(sample, z, q, +1.0)
                sm2, c2m = extent_side(sample, z, q, -1.0)
                e["ci"] = fm.interval(np.where(sm2 > 0, sp2 / np.where(sm2 > 0, sm2, 1.0), np.nan))
                e["censored_share"] = {"plus": float(np.mean(c2p)), "minus": float(np.mean(c2m))}
            out["extent_ratio_plus_over_minus"][name][f"{q:g}"] = e
    return out


def widen(block, k_reach, k_ext):
    for name, r in list(block["reach_diff"].items()) + list(block["reach"].items()):
        if r.get("ci"):
            r["ci_widened"] = [r["deg"] + k_reach * (r["ci"][i] - r["deg"]) for i in (0, 1)]
    for key, e in block["extent"].items():
        for side in ("slow", "fast"):
            if e[side].get("ci"):
                e[side]["ci_widened"] = [e[side]["deg"] + k_ext * (e[side]["ci"][i] - e[side]["deg"]) for i in (0, 1)]
        if e.get("ratio_ci") and e.get("ratio"):
            e["ratio_ci_widened"] = [math.exp(math.log(e["ratio"]) + k_ext * (math.log(e["ratio_ci"][i]) - math.log(e["ratio"]))) for i in (0, 1)]


def statements(out):
    """Rules: exactly one statement of each kind."""
    st = {}
    cal = out.get("calibration") or {}
    e0 = cal.get("E0", {})
    lr_real, dt_z = out["LR_against_T"], abs(out["dt"] / out["dt_se"]) if out.get("dt_se") else None
    if e0.get("LR_95th") is not None and e0.get("share_dt_declared") is not None:
        st["asymmetry"] = ("(N1) the side difference exceeds what a symmetric far component produces in 95% of synthetic data sets"
                           if (lr_real > e0["LR_95th"] and e0["share_dt_declared"] < 0.05 and dt_z and dt_z > 1.96)
                           else "(N2) the side difference is within what a symmetric far component produces; the asymmetry is not declared")
    else:
        st["asymmetry"] = "calibration E0 not available: no asymmetry statement"
    for third in ("slow", "fast"):
        b = out["between_sides"]["reach_plus_minus_minus"][third]
        rp, rm_ = out["sides"]["plus"]["reach"][("full" if third == "fast" else "slow")], out["sides"]["minus"]["reach"][("full" if third == "fast" else "slow")]
        if rp["peak_below"] or rm_["peak_below"]:
            st[f"reach_{third}"] = "(R4) below the limit at the footpoint on a side"
        elif b["plus_censored"] and b["minus_censored"]:
            st[f"reach_{third}"] = "(R3) both sides reach 180 degrees; no difference is measurable"
        elif b["plus_censored"] or b["minus_censored"]:
            st[f"reach_{third}"] = f"(R2) one side detectable at every longitude; the difference is at least {abs(b['value']):.0f} degrees"
        else:
            st[f"reach_{third}"] = f"(R1) detectable out to {b['plus_deg']:.0f} on one side and {b['minus_deg']:.0f} on the other"
            ci = b.get("ci")
            st[f"between_{third}"] = (f"(S1) the reach differs between the sides by {b['value']:.0f} degrees ({ci[0]:.0f} to {ci[1]:.0f})"
                                      if ci and (ci[0] > 0 or ci[1] < 0) else
                                      f"(S2) the difference ({ci[0]:.0f} to {ci[1]:.0f}) is not resolved; the symmetric reach stands" if ci else "no interval")
    ur = out.get("unit_range", {}).get("reach_diff_fast_signs")
    if ur:
        st["units"] = "(U1) the sign of A(+) - A(-) at the fastest third is the same at all five units" if len(set(ur)) == 1 else "(U2) not robust to the equivalent unit; not reported as a number"
    fc = out["first_censored_q"]
    if fc["plus"] is None and fc["minus"] is None:
        st["first_censored"] = "(D1) both per-side profiles fall to 1e-4 of their peak within 180 degrees"
    elif fc["plus"] == fc["minus"]:
        st["first_censored"] = f"(D2) the far component holds the profile up at q = {fc['plus']} on both sides"
    else:
        st["first_censored"] = f"(D3) censoring first at q = {fc['plus']} on side + and q = {fc['minus']} on side -"
    rungs = {}
    for q in study.QS:
        key = f"{q:g}"
        both = out["sides"]["plus"]["extent"][key]["core_determined_this_side"] and out["sides"]["minus"]["extent"][key]["core_determined_this_side"]
        rungs[key] = "core-determined on both sides" if both else "far component shapes the extent on at least one side"
    st["core_determined_rungs"] = rungs
    st["shallowest_non_core_q"] = next((k for k, v in rungs.items() if "far" in v), None)
    above1 = {}
    for side in SIDES:
        for q in study.QS:
            if q < 1e-3:
                continue
            e = out["sides"][side]["extent"][f"{q:g}"]
            ci = e.get("ratio_ci_widened") or e.get("ratio_ci")
            if ci and ci[0] > 1.0:
                above1[f"{side}@{q:g}"] = ci
    st["fast_slow_ratio_widened_interval_above_1_at_q_ge_1e-3"] = above1 or "none: the Sec 6.5 sentences stand"
    return st


def main(mode):
    import torch
    check_rules(code=(mode == "run"))
    device = torch.device("cuda:0" if torch.cuda.is_available() else "cpu")
    stored = json.loads(STORED.read_text())
    if mode == "check":
        # allowed before locking: model_T.theta_fit with dt = 0 must reproduce the stored symmetric point values
        th = np.concatenate([np.asarray(stored["model_T"]["theta_fit"], float), [0.0]])
        q = {s: quantities_side(th, None, study.THRESHOLD, side) for s, side in SIDES.items()}
        ref = stored["model_T"]
        worst = 0.0
        for s in SIDES:
            for name in ("slow", "full", "level_only", "core_only_change", "floor_only"):
                worst = max(worst, abs(q[s]["reach"][name]["deg"] - ref["reach"][name]["deg"]))
            for key in ref["extent"]:
                for third in ("slow", "fast"):
                    worst = max(worst, abs(q[s]["extent"][key][third]["deg"] - ref["extent"][key][third]["deg"]))
        print(f"check: worst |difference| from the stored symmetric quantities over both sides = {worst:.2e} (must be <= 1e-6)")
        if worst > 1e-6:
            raise SystemExit("per-side functions do not reproduce the symmetric stage at dt = 0")
        return
    if mode == "lock":
        (HERE / "PERSIDE_CODE.sha256").write_text(code_hash() + "  perside code\n")
        print("locked", code_hash())
        return
    best = stored["TEW"]["best"]
    shift = float(best["shift"])
    theta = np.array(best["theta"], float)
    if theta.size != 16:
        raise SystemExit("the stored TEW theta is not 16 parameters")
    theta_fit = theta.copy()
    theta_fit[0] += shift
    plan, _ = test_tail.real_inputs()
    data, fine = real_data.estimator_inputs(plan["primary"], shift)
    data, fine = v2.on_device(data, fine, device)
    lim_med = float(np.median(data["limit"].cpu().numpy()))
    # gate.tensors places every estimated limit "a hair below the weakest detection" (minus 1e-9), so the median limit
    # is ln 0.1 + shift - 1e-9 by construction; the rules' "equal ... to 1e-9" is read against that construction
    # (the fpe stage recorded the same 1e-9 as threshold_is_rule_value False).  DEVIATIONS.md 2026-12-04 03:55.
    if abs(lim_med - (study.THRESHOLD + shift - 1e-9)) > 1e-9:
        raise SystemExit(f"the median limit {lim_med} is not ln 0.1 + shift - 1e-9: STOP")
    with torch.no_grad():
        loss = float(-fm.event_log_likelihood(torch.tensor(theta_fit, dtype=torch.float64, device=device), data, fine, "EW").sum())
    if abs(loss - float(best["loss"])) > 1e-6:
        raise SystemExit(f"the stored TEW fit does not reproduce: {loss} against {best['loss']}: STOP")
    cov, free = fm.sandwich_cov(theta_fit, data, fine, "EW")
    se = np.sqrt(np.clip(np.diag(cov), 0, None))
    rel = np.abs(se - np.asarray(best["se"], float)) / np.maximum(np.abs(np.asarray(best["se"], float)), 1e-12)
    if np.nanmax(rel) > 1e-3:
        raise SystemExit(f"recomputed standard errors differ from the stored ones by up to {np.nanmax(rel):.2e} relative: STOP")
    print(f"stored TEW fit reproduced: loss {loss:.10f}; se within {np.nanmax(rel):.1e} relative; limit median {lim_med:.6f}", flush=True)
    theta_report = theta_fit.copy()
    theta_report[0] -= shift                      # catalog unit, the unit of study.THRESHOLD
    threshold = study.THRESHOLD
    rng = np.random.default_rng([DRAW_SEED, 1])
    sample = fm.draws(theta_report, cov, free, study.DRAWS, rng, "EW")
    bnd = fm.bounds("EW")
    clipped = {fm.names("EW")[i]: {"low": float(np.mean(sample[:, i] <= bnd[i][0] + 1e-9)), "high": float(np.mean(sample[:, i] >= bnd[i][1] - 1e-9))}
               for i in (14, 15)}
    calib = json.loads(CALIB.read_text()) if CALIB.exists() else None
    # Rules, Calibration, stop rule: at least 95% valid fits in E0 and E1, else the real per-side intervals are NOT
    # computed and the stage reports the calibration only (code revised after locking to implement this locked rule;
    # DEVIATIONS.md 2026-12-04).  The asymmetry statement needs only E0 and the stored real LR, so it is still written.
    if calib is None or not calib.get("stop_rule_validity_passed"):
        e0 = (calib or {}).get("E0", {})
        lr_real = float(stored["TEW"]["LR_against_T"])
        dt_z = abs(float(theta[15]) / float(best["se"][15])) if best["se"][15] else None
        asym = ("calibration E0 not available: no asymmetry statement" if not e0.get("LR_95th") else
                "(N1) the side difference exceeds what a symmetric far component produces in 95% of synthetic data sets; a declaration at the nominal level, under a model whose far component sits on its width bound"
                if (lr_real > e0["LR_95th"] and e0["share_dt_declared"] < 0.05 and dt_z and dt_z > 1.96) else
                "(N2) the side difference is within what a symmetric far component produces; the asymmetry is not declared")
        out = {"code": code_hash(), "rules_sha256": (HERE / "PERSIDE_RULES.sha256").read_text().split()[0], "inputs": inputs_block(),
               "stopped": True,
               "reason": ("the registered validity floor (95% valid fits in E0 and E1) was not met: valid shares E0 "
                          f"{(calib or {}).get('E0', {}).get('valid_share')}, E1 {(calib or {}).get('E1', {}).get('valid_share')}; "
                          "by the rules the real per-side intervals are not computed and the stage reports the calibration only"),
               "loss_check": {"recomputed": loss, "stored": float(best["loss"])}, "shift": shift, "limit_median": lim_med,
               "LR_against_T": lr_real, "dt": float(theta[15]), "dt_se_stored": float(best["se"][15]), "calibration": calib,
               "statements": {"asymmetry": asym}}
        (HERE / "PERSIDE_RESULT.json").write_text(json.dumps(out, indent=2))
        print("STOP RULE: " + out["reason"])
        print(json.dumps(out["statements"], indent=1))
        return
    label = (calib["E1"]["label"] if calib and calib.get("E1", {}).get("label") else "not calibrated for this model (raw percentiles)")
    k_reach = (calib["E1"].get("k_reach_diff_fast") if calib else None) or 1.0
    k_ext = (calib["E1"].get("k_extent_ratio_1e-3_fast") if calib else None) or 1.0
    out = {"code": code_hash(), "rules_sha256": (HERE / "PERSIDE_RULES.sha256").read_text().split()[0], "inputs": inputs_block(),
           "loss_check": {"recomputed": loss, "stored": float(best["loss"])}, "shift": shift, "threshold_ln_I": threshold,
           "threshold_in_fitted_unit": threshold + shift, "limit_median": lim_med, "theta": theta_report.tolist(),
           "se_recomputed": [float(x) for x in se], "se_stored": best["se"], "free_parameters": [fm.names("EW")[i] for i in free],
           "draws": study.DRAWS, "seed": [DRAW_SEED, 1], "clipped_share": clipped, "interval_label": label,
           "k_factors": {"reach": k_reach, "extent_ratio": k_ext, "source": ("CALIB_RESULT.json E1" if calib else "none (1.0)")},
           "dt": float(theta_report[15]), "dt_se": float(se[15]) if np.isfinite(se[15]) else None,
           "far_amplitude_ratio_plus_over_minus": math.exp(2.0 * float(theta_report[15])),
           "LR_against_T": float(stored["TEW"]["LR_against_T"]), "calibration": calib, "sides": {}}
    for name, side in SIDES.items():
        block = quantities_side(theta_report, sample, threshold, side)
        widen(block, k_reach, k_ext)
        out["sides"][name] = block
    out["between_sides"] = between_sides(theta_report, sample, threshold)
    for third, entry in out["between_sides"]["reach_plus_minus_minus"].items():
        if entry.get("ci"):
            entry["ci_widened"] = [entry["value"] + k_reach * (entry["ci"][i] - entry["value"]) for i in (0, 1)]
    out["first_censored_q"] = {name: next((f"{q:g}" for q in study.QS if out["sides"][name]["extent"][f"{q:g}"]["fast"]["censored"]), None) for name in SIDES}
    # unit range: point estimates at the other four stored units (report only)
    ur = {"per_unit": [], "reach_diff_fast_signs": []}
    for t in stored["TEW"]["starts"]:
        th = np.asarray(t["theta"], float)
        bs = between_sides(th, None, threshold)
        d_fast = bs["reach_plus_minus_minus"]["fast"]
        ur["per_unit"].append({"shift": t["shift"], "converged": t["converged"], "problem_bounds": t["problem_bounds"], "dt": float(th[15]),
                               "reach_plus_minus_minus_fast": d_fast["value"], "plus_censored": d_fast["plus_censored"], "minus_censored": d_fast["minus_censored"],
                               "extent_ratio_1e-3_fast": bs["extent_ratio_plus_over_minus"]["fast"]["0.001"]["value"]})
        if d_fast["value"] is not None:
            ur["reach_diff_fast_signs"].append("+" if d_fast["value"] > 0 else "-" if d_fast["value"] < 0 else "0")
    out["unit_range"] = ur
    # east or west: only if the cone stage's sign confirmation passed
    side_names = {"plus": "+", "minus": "-"}
    if CONE_MATCH.exists() and json.loads(CONE_MATCH.read_text()).get("sign_confirmation", {}).get("passed"):
        side_names = {"plus": "source east of the observer's footpoint (d > 0)", "minus": "source west of the observer's footpoint (d < 0)"}
    out["side_names"] = side_names
    out["statements"] = statements(out)
    (HERE / "PERSIDE_RESULT.json").write_text(json.dumps(out, indent=2))
    for name in SIDES:
        b = out["sides"][name]
        print(f"side {name} ({side_names[name]}): reach slow {b['reach']['slow']['deg']:.1f} fast {b['reach']['full']['deg']:.1f} (censored {b['reach']['full']['censored']}); "
              + "extent ratios " + ", ".join(f"{k}: {v['ratio']:.3f}" if v["ratio"] else f"{k}: censored" for k, v in b["extent"].items()))
    print(json.dumps(out["statements"], indent=1))


if __name__ == "__main__":
    main(sys.argv[1] if len(sys.argv) > 1 else "run")
