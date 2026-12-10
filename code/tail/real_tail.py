#!/usr/bin/env python
"""Model T on the real data.  Rules: TAIL_RULES.md.  Runs only if the counted synthetic check passed G1 and G2.
    CUDA_VISIBLE_DEVICES=7 python -I real_tail.py
Writes real_tail_result.json."""
import hashlib
import json
import math
import sys
import time
from pathlib import Path

import numpy as np

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE))
import gate_tail  # noqa: E402
import tail_model as tm  # noqa: E402
import test_tail  # noqa: E402
import gate, model, real_data  # noqa: E402  (frozen v2)
import torch  # noqa: E402

DEVICE = torch.device("cuda:0" if torch.cuda.is_available() else "cpu")
STARTS = real_data.STARTS
FIT_CHECK_SEED, FIT_CHECK_REPS = 22010, 1000
BANDS = (0, 30, 60, 90, 120, 150, 180)
FROZEN_PRIMARY_LOSS = 1697.7685076031967


def fit_best(inputs, variant):
    tries = []
    for shift in STARTS:
        data, fine = real_data.estimator_inputs(inputs, shift)
        data, fine = tm.v2.on_device(data, fine, DEVICE)
        rough = tuple(g.to(DEVICE) for g in gate.start_grid())
        t = time.time()
        r = tm.estimate(data, rough, fine, variant, with_v2_fine=True)
        theta = r["theta"].copy()
        theta[0] -= shift
        tries.append({"shift": shift, "theta": theta, "se": r["se"], "loss": r["loss"], "converged": r["converged"],
                      "problem_bounds": r["problem_bounds"], "harmless_bounds": r["harmless_bounds"],
                      "v2_fine_loss": r["v2_fine_loss"], "seconds": time.time() - t})
        print(f"  {variant} shift {shift:+.1f}: loss {r['loss']:.4f} v2 {r['v2_fine_loss']:.4f} conv {r['converged']} "
              f"problem {r['problem_bounds']} ({time.time() - t:.0f}s)", flush=True)
    best = min(tries, key=lambda t: t["loss"] if math.isfinite(t["loss"]) else math.inf)
    return best, tries


def describe(best, geo, threshold):
    names = tm.NAMES["T"]
    th, se = best["theta"], best["se"]
    i = {n: names.index(n) for n in names}
    valid = bool(best["converged"] and not best["problem_bounds"])
    tail = bool(th[i["t0"]] > tm.bounds("T")[12][0] + 1e-6)
    lr = 2.0 * (best["v2_fine_loss"] - best["loss"])
    z = lambda n: th[i[n]] / se[i[n]] if se[i[n]] > 0 else float("nan")
    cuts = np.quantile(geo["z"], [1 / 3, 2 / 3])
    gap = float(geo["z"][geo["z"] > cuts[1]].mean() - geo["z"][geo["z"] <= cuts[0]].mean())
    s1, s1se = th[i["s1"]], se[i["s1"]]
    out = {"valid": valid, "far_component_exists": tail, "LR": lr, "LR_threshold": threshold,
           "far_component_present": bool(valid and tail and lr > threshold),
           "t1_declared_positive": bool(valid and tail and z("t1") > 1.96),
           "s1_declared_positive": bool(valid and z("s1") > 1.96),
           "t0": th[i["t0"]], "t0_se": se[i["t0"]], "t1": th[i["t1"]], "t1_se": se[i["t1"]],
           "t1_95": [th[i["t1"]] - 1.96 * se[i["t1"]], th[i["t1"]] + 1.96 * se[i["t1"]]],
           "W_deg": math.exp(th[i["log_W"]]), "s1": s1, "s1_se": s1se,
           "core_width_ratio": math.exp(s1 * gap), "core_width_ratio_95": [math.exp((s1 - 1.96 * s1se) * gap), math.exp((s1 + 1.96 * s1se) * gap)],
           "z_gap": gap, "a1": th[i["a1"]], "a1_se": se[i["a1"]],
           "far_size_fastest_over_slowest_third": math.exp(th[i["t1"]] * gap) if tail else None}
    return out


def statement(d):
    if not d["valid"]:  # rules: statements 1-4 apply to a valid fit only
        return 0, "the model T fit is not valid (not converged, or a parameter on a non-harmless bound): no statement"
    if d["s1_declared_positive"]:
        return 3, "the core widens with CME speed"
    if d["far_component_present"] and d["t1_declared_positive"]:
        return 2, "the core does not widen; the far component grows with CME speed"
    if d["far_component_present"]:
        return 1, ("every eruption has a broad far component; fast eruptions reach farther because they are stronger; "
                   "the core does not widen")
    return 4, "a broad far component does not explain the far reach of fast eruptions; the core does not widen"


def detection_table(theta_t, inputs, theta_v2):
    part, det = inputs["geo"], inputs["detected"]
    data, fine = real_data.estimator_inputs(inputs)
    data, fine = tm.v2.on_device(data, fine, DEVICE)
    p_t = tm.detection_shares(theta_t, data, fine, "T")
    p_v2 = tm.detection_shares(theta_v2, data, fine, "V2")
    distance = np.abs((part["shift"] - part["L"] - model.OFFSET + 180.0) % 360.0 - 180.0)
    third = np.digitize(part["z"], np.quantile(part["z"], [1 / 3, 2 / 3]))[part["event"]]
    band = np.digitize(distance, BANDS[1:-1])
    rows = []
    for t, name in ((0, "slowest"), (1, "middle"), (2, "fastest")):
        for b in range(len(BANDS) - 1):
            m = (third == t) & (band == b)
            rows.append({"third": name, "band": f"{BANDS[b]}-{BANDS[b + 1]}", "cases": int(m.sum()),
                         "observed": float(det[m].mean()), "model_T": float(p_t[m].mean()), "v2_primary": float(p_v2[m].mean())})
    return rows, data["limit"].cpu().numpy()


def all_three_check(theta_t, inputs, limit):
    part, det = inputs["geo"], inputs["detected"]
    Y, D, K = tm.simulate(part, limit, theta_t, np.random.default_rng(FIT_CHECK_SEED), FIT_CHECK_REPS, "T")
    rows = []
    for e in range(part["n_events"]):
        r = np.flatnonzero(part["event"] == e)
        if r.size == 3 and set(part["craft"][r]) == {0, 1, 2}:
            rows.append(r)
    rows = np.array(rows)
    third = np.digitize(part["z"], np.quantile(part["z"], [1 / 3, 2 / 3]))[part["event"][rows[:, 0]]]
    sim = np.stack([D[k][rows].all(1) for k in range(FIT_CHECK_REPS)])
    real = det[rows].all(1)
    out = {}
    for t, name in ((0, "slowest"), (1, "middle"), (2, "fastest")):
        counts = sim[:, third == t].sum(1)
        out[name] = {"observed": int(real[third == t].sum()), "simulated_mean": float(counts.mean()),
                     "simulated_95": [float(x) for x in np.quantile(counts, [0.025, 0.975])],
                     "share_at_or_above_observed": float(np.mean(counts >= real[third == t].sum()))}
    return out


def main():
    gate_tail.check_rules()
    if (HERE / "TAIL_CODE.sha256").read_text().split()[0] != gate_tail.code_hash():
        raise SystemExit("code differs from TAIL_CODE.sha256")
    summary = json.loads((HERE / "gate_confirm_summary.json").read_text())
    if summary.get("stop", True):
        raise SystemExit("synthetic check did not pass G1 and G2: STOP (rules)")
    threshold = summary["lr_threshold_S0_95"]
    plan, theta_v2 = test_tail.real_inputs()
    inputs = plan["primary"]
    out = {"rules_sha256": (HERE / "TAIL_RULES.sha256").read_text().split()[0], "code": gate_tail.code_hash(),
           "gate": {k: summary[k] for k in ("G1_size", "G2_validity", "G3_power", "G4_tail_not_from_core", "G5_core_not_from_tail")},
           "frozen_primary_loss": FROZEN_PRIMARY_LOSS}
    print("primary, model T", flush=True)
    best, tries = fit_best(inputs, "T")
    d = describe(best, inputs["geo"], threshold)
    number, words = statement(d)
    out["primary"] = d | {"statement": number, "words": words, "theta": best["theta"].tolist(), "se": best["se"].tolist(),
                          "loss": best["loss"], "v2_fine_loss": best["v2_fine_loss"], "shift": best["shift"],
                          "harmless_bounds": best["harmless_bounds"], "problem_bounds": best["problem_bounds"],
                          "starts": [{k: (v.tolist() if isinstance(v, np.ndarray) else v) for k, v in t.items() if k not in ("theta", "se")} for t in tries]}
    print(json.dumps({k: v for k, v in out["primary"].items() if k not in ("theta", "se", "starts")}, indent=1), flush=True)
    (HERE / "real_tail_result.json").write_text(json.dumps(out, indent=2))
    table, limit = detection_table(best["theta"], inputs, theta_v2)
    out["detection_table"] = table
    out["all_three_check"] = all_three_check(best["theta"], inputs, limit)
    print(json.dumps(out["all_three_check"], indent=1), flush=True)
    (HERE / "real_tail_result.json").write_text(json.dumps(out, indent=2))
    print("report only: R3, model T", flush=True)
    b3, _ = fit_best(plan["R3"], "T")
    out["R3_model_T"] = describe(b3, plan["R3"]["geo"], threshold) | {"eruptions": int(plan["R3"]["geo"]["n_events"])}
    print("report only: variant H", flush=True)
    bh, _ = fit_best(inputs, "H")
    out["variant_H"] = {"loss": bh["loss"], "te1": float(bh["theta"][12]), "te1_se": float(bh["se"][12]),
                        "converged": bh["converged"], "problem_bounds": bh["problem_bounds"],
                        "loss_minus_v2": bh["loss"] - best["v2_fine_loss"], "loss_minus_T": bh["loss"] - best["loss"],
                        "s1": float(bh["theta"][3]), "s1_se": float(bh["se"][3])}
    (HERE / "real_tail_result.json").write_text(json.dumps(out, indent=2))
    print(json.dumps({"R3_model_T": out["R3_model_T"], "variant_H": out["variant_H"]}, indent=1))
    print("wrote", HERE / "real_tail_result.json")


if __name__ == "__main__":
    main()
