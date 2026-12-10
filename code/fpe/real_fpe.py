#!/usr/bin/env python
"""The real-data part of FPE_RULES.md: the extent ladder, the reach and its decomposition at the FROZEN
model-T fit (no refitting), the core-only contrast, and variant TEW (east-west far amplitudes).

    CUDA_VISIBLE_DEVICES=7 python -I real_fpe.py
Runs only if the counted synthetic study passed X1 and X2.  Writes real_fpe_result.json and FPE_RESULT.md."""
from __future__ import annotations

import json
import math
import sys
import time
from pathlib import Path

import numpy as np

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE))
sys.path.insert(0, str(HERE.parent / "tail"))
import fpe_model as fm  # noqa: E402
import study  # noqa: E402
import tail_model as tm  # noqa: E402
import test_tail, real_data, gate  # noqa: E402  (frozen)
import torch  # noqa: E402

DEVICE = torch.device("cuda:0" if torch.cuda.is_available() else "cpu")
STORED = HERE.parent / "tail" / "real_tail_result.json"
FROZEN_T_LOSS = 1683.1547763072158
NO_FAR_T0 = -12.0  # the model's own "no far component" bound, for the core-only contrast
EXTRA_THRESHOLDS = (math.log(0.03), math.log(0.3))


def inputs_at(shift):
    plan, theta_v2 = test_tail.real_inputs()
    data, fine = real_data.estimator_inputs(plan["primary"], shift)
    data, fine = tm.v2.on_device(data, fine, DEVICE)
    rough = tuple(g.to(DEVICE) for g in gate.start_grid())
    return plan, theta_v2, data, fine, rough


def main():
    study.check_rules()
    if (HERE / "FPE_CODE.sha256").read_text().split()[0] != study.code_hash():
        raise SystemExit("code differs from FPE_CODE.sha256")
    summary = json.loads((HERE / "study_confirm_summary.json").read_text())
    if summary.get("stop", True):
        raise SystemExit("the counted synthetic study did not pass X1: STOP (rules)")

    stored = json.loads(STORED.read_text())["primary"]
    shift = float(stored["shift"])
    theta = np.array(stored["theta"], float)
    theta_fit = theta.copy()
    theta_fit[0] += shift  # the stored a0 is in the original unit; the data below carry y + shift
    plan, theta_v2, data, fine, rough = inputs_at(shift)
    with torch.no_grad():
        loss = float(-tm.event_log_likelihood(torch.tensor(theta_fit, dtype=torch.float64, device=DEVICE),
                                              data, fine, "T").sum())
    if abs(loss - FROZEN_T_LOSS) > 1e-6:
        raise SystemExit(f"the stored model-T fit does not reproduce: {loss} against {FROZEN_T_LOSS} (rules)")
    limit = data["limit"].cpu().numpy()
    threshold = float(np.median(limit))
    print(f"frozen model T reproduced: loss {loss:.10f}; threshold ln I = {threshold:.6f} "
          f"(median of {limit.size} limits, min {limit.min():.4f}, max {limit.max():.4f})", flush=True)

    out = {"rules_sha256": (HERE / "FPE_RULES.sha256").read_text().split()[0], "code": study.code_hash(),
           "shift": shift, "loss_check": {"recomputed": loss, "stored": FROZEN_T_LOSS},
           "threshold_ln_I": study.THRESHOLD, "threshold_in_fitted_unit": threshold, "threshold_is_rule_value": bool(abs(threshold - study.THRESHOLD - shift) < 1e-9),
           "study": {k: summary.get(k) for k in ("X1_validity", "X2_coverage", "X2_coverage_values",
                                                 "X3_artefact_rate", "X3_far_component_may_be_called_detected",
                                                 "X3_robust_to_30_deg", "X4_t1_artefact_rate", "X5_p_median",
                                                 "X5_footpoint_errors_make_the_cusp", "X6_interval_label",
                                                 "X7_R20_minus_R0")},
           "interval_label": summary.get("X6_interval_label"), "k_factors": summary.get("k_factors"),
           "worst_coverage": summary.get("X6_worst_coverage")}

    cov, free = fm.sandwich_cov(theta_fit, data, fine, "T")
    # BUG FIX 2026-12-02 (DEVIATIONS.md): report in the unshifted unit, the one the rules' threshold
    # ln(0.1) belongs to. The covariance is unchanged by a location shift of a0, so it carries over.
    theta_report = theta_fit.copy()
    theta_report[0] -= shift
    rng = np.random.default_rng([study.DRAW_SEED, 1])
    out["model_T"] = study.quantities(theta_report, cov, free, rng) | {
        "free_parameters": [tm.NAMES["T"][i] for i in free],
        "theta_fit": theta_report.tolist(), "se": [float(x) for x in np.sqrt(np.clip(np.diag(cov), 0, None))]}
    # the same quantities with the far component switched off, and at the frozen v2 primary fit
    off = theta_report.copy()
    off[12] = NO_FAR_T0
    out["model_T_far_off"] = study.quantities(off)
    v2_ext = np.concatenate([np.asarray(theta_v2, float), [NO_FAR_T0, 0.0, math.log(120.0)]])
    cov_v2, free_v2 = fm.sandwich_cov(np.asarray(theta_v2, float), data, fine, "V2")
    cov_pad = np.full((15, 15), np.nan)
    cov_pad[:12, :12] = cov_v2
    out["primary_v2"] = study.quantities(v2_ext, cov_pad, free_v2, np.random.default_rng([study.DRAW_SEED, 2]))
    # report-only: other thresholds
    out["other_thresholds"] = {}
    for t in EXTRA_THRESHOLDS:
        parts = fm.reach_parts(np.atleast_2d(theta_report), t, study.SLOW, study.FAST)
        out["other_thresholds"][f"{math.exp(t):g}"] = {k: float(v["deg"][0]) for k, v in parts.items()} | {
            "minus_slow": {k: float(parts[k]["minus_slow"][0]) for k in study.REACH_PARTS}}
    if out["interval_label"] != "calibrated":
        widen(out, summary)
    (HERE / "real_fpe_result.json").write_text(json.dumps(out, indent=2))

    print("variant TEW (east-west far amplitudes), five equivalent units", flush=True)
    tries = []
    for s in real_data.STARTS:
        t0 = time.time()
        _, _, d_s, fine_s, rough_s = inputs_at(s)
        base = tm.estimate(d_s, rough_s, fine_s, "T", with_v2_fine=False)
        r = fm.estimate_ew(d_s, rough_s, fine_s, base["theta"])
        th = r["theta"].copy()
        th[0] -= s
        tries.append({"shift": s, "theta": th.tolist(), "se": [float(x) for x in r["se"]], "loss": r["loss"],
                      "T_loss": base["loss"], "converged": r["converged"], "problem_bounds": r["problem_bounds"],
                      "harmless_bounds": r["harmless_bounds"], "seconds": time.time() - t0})
        print(f"  shift {s:+.1f}: TEW loss {r['loss']:.4f} T loss {base['loss']:.4f} "
              f"dt {th[15]:+.3f} +- {r['se'][15]:.3f} ({time.time() - t0:.0f}s)", flush=True)
    best = min(tries, key=lambda t: t["loss"] if math.isfinite(t["loss"]) else math.inf)
    dt, dt_se = best["theta"][15], best["se"][15]
    out["TEW"] = {"best": best, "starts": tries, "dt": dt, "dt_se": dt_se,
                  "dt_95": [dt - 1.96 * dt_se, dt + 1.96 * dt_se] if np.isfinite(dt_se) else None,
                  "LR_against_T": 2.0 * (best["T_loss"] - best["loss"]),
                  "side_ratio": math.exp(2.0 * dt),
                  "declared_asymmetric": bool(np.isfinite(dt_se) and dt_se > 0 and abs(dt / dt_se) > 1.96),
                  "note": "positive distance d = wrap(shift - L - OFFSET - 20*offset20); the physical side is "
                          "not asserted (FPE_RULES.md, AUTHOR CHECK)"}
    (HERE / "real_fpe_result.json").write_text(json.dumps(out, indent=2))
    report(out, summary)
    print("wrote", HERE / "real_fpe_result.json", "and FPE_RESULT.md")


def widen(out, summary):
    """Rules rev. 1, point 3: intervals widened by k about the point estimate, for every part-B quantity."""
    k_reach = (summary.get("k_factors") or {}).get("reach_diff_full")
    k_ext = (summary.get("k_factors") or {}).get("extent_ratio_0.01")
    for block in ("model_T", "primary_v2"):
        q = out.get(block)
        if not q:
            continue
        if k_reach:
            for name, r in list(q["reach_diff"].items()) + list(q["reach"].items()):
                if r.get("ci"):
                    r["ci_widened"] = [r["deg"] + k_reach * (r["ci"][i] - r["deg"]) for i in (0, 1)]
            q["k_reach"] = k_reach
        if k_ext:
            for key, e in q["extent"].items():
                for which, point in (("ci", "deg"),):
                    for side in ("slow", "fast"):
                        if e[side].get(which):
                            e[side]["ci_widened"] = [e[side][point] + k_ext * (e[side][which][i] - e[side][point])
                                                     for i in (0, 1)]
                if e.get("ratio_ci") and e.get("ratio"):
                    e["ratio_ci_widened"] = [math.exp(math.log(e["ratio"]) + k_ext * (math.log(e["ratio_ci"][i])
                                                                                      - math.log(e["ratio"])))
                                             for i in (0, 1)]
            q["k_extent"] = k_ext


def _ci(entry, key="ci"):
    c = entry.get(key + "_widened") or entry.get(key)
    return "n/a" if not c else f"{c[0]:.2f} to {c[1]:.2f}"


def report(out, summary):
    label = out["interval_label"]
    T = out["model_T"]
    lines = ["# Footpoint-error artefact check and the extent / reach measures: result", "",
             f"Rules: FPE_RULES.md (sha256 {out['rules_sha256'][:16]}...). Code: {out['code'][:16]}...",
             f"Counted synthetic study: X1 validity {summary.get('X1_validity')}, X2 coverage "
             f"{summary.get('X2_coverage')} {summary.get('X2_coverage_values')}; intervals are {label}.",
             f"The frozen model-T fit reproduces (loss {out['loss_check']['recomputed']:.6f}); no parameter was refitted.",
             "", "## Part A: does a per-row footpoint error manufacture a far component or a cusp?", "",
             "| footpoint error sd (deg) | far component declared | t1 declared | median shape exponent p |",
             "|---|---|---|---|"]
    for name, sd in (("F0", 0), ("F10", 10), ("F20", 20), ("F30", 30)):
        s = summary["scenarios"][name]
        p = s.get("model_g", {}).get("p_q")
        lines.append(f"| {sd} | {s['far_component_declared']:.2f} | {s['t1_declared_positive']:.2f} | "
                     f"{(f'{p[1]:.2f}' if p else 'n/a')} |")
    a1 = summary.get("X3_far_component_may_be_called_detected")
    lines += ["", ("STATEMENT A1: the far component is not reproduced by per-observer footpoint errors of up to "
                   f"{'30' if summary.get('X3_robust_to_30_deg') else '20'} deg." if a1 else
                   "STATEMENT A2: distant detections exceed a Gaussian core, and per-observer footpoint errors of 20 deg "
                   f"reproduce such an excess in {summary['scenarios']['F20']['far_component_declared']:.0%} of "
                   "simulations; the far component is therefore NOT established as physical."),
              ("The cusp: footpoint errors of 20 deg alone give a median shape exponent of "
               f"{summary['X5_p_median'].get('F20')}, against a truth of 2.0 and a real value of 1.28."
               if summary.get("X5_footpoint_errors_make_the_cusp") is not None else ""),
              "", "## Part B: extent (fraction of the peak) and reach (fixed absolute intensity)", "",
              f"Thresholds and thirds as in the rules; reach threshold ln I = {out['threshold_ln_I']:.4f}.", "",
              "| q | E_q slowest third (deg) | E_q fastest third (deg) | ratio fastest/slowest (95%) |", "|---|---|---|---|"]
    for q, e in T["extent"].items():
        cens = " (censored at 180)" if e["fast"]["censored"] or e["slow"]["censored"] else ""
        ratio = "n/a" if e["ratio"] is None else f"{e['ratio']:.3f} ({_ci(e, 'ratio_ci')})"
        lines.append(f"| {q} | {e['slow']['deg']:.1f} ({_ci(e['slow'])}) | {e['fast']['deg']:.1f} "
                     f"({_ci(e['fast'])}){cens} | {ratio} |")
    lines += ["", "| reach | longitude (deg) | 95% |", "|---|---|---|"]
    for name, r in T["reach"].items():
        lines.append(f"| {name} | {r['deg']:.1f} | {_ci(r)} |")
    lines += ["", "| contribution to the reach, fastest minus slowest third | degrees | 95% |", "|---|---|---|"]
    for name, r in T["reach_diff"].items():
        lines.append(f"| {name} | {r['deg']:+.1f} | {_ci(r)} |")
    lines += ["", "The three single-factor changes do not add up to the full change: the reach is a non-linear "
                  "function of the level, the core width and the far floor.", "",
              f"Core only (far component off): reach difference {out['model_T_far_off']['reach_diff']['full']['deg']:+.1f} deg; "
              f"at the frozen v2 primary fit {out['primary_v2']['reach_diff']['full']['deg']:+.1f} deg "
              f"({_ci(out['primary_v2']['reach_diff']['full'])}).", "",
              "## Variant TEW: is the far component the same on both sides of the footpoint?", "",
              f"dt = {out['TEW']['dt']:+.3f} +- {out['TEW']['dt_se']:.3f}, so one side's far amplitude is "
              f"{out['TEW']['side_ratio']:.2f} times the other's; LR against model T "
              f"{out['TEW']['LR_against_T']:.2f} (1 df); asymmetry declared: {out['TEW']['declared_asymmetric']}.",
              out["TEW"]["note"], ""]
    (HERE / "FPE_RESULT.md").write_text("\n".join(lines) + "\n")


if __name__ == "__main__":
    main()
