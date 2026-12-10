"""Model T refitted on the resolved grid.  Rules: TMG_RULES.md.   python run_tmg.py lock | run"""
from __future__ import annotations

import hashlib, json, math, os, sys, time
from pathlib import Path
import numpy as np

HERE = Path(__file__).resolve().parent
for d in ("v2", "tail", "robust", "c25"):
    sys.path.insert(0, str(HERE.parent / d))
ROOT = HERE.parents[1]
RES = ROOT / "paper_apj" / "results"
NODES, RADIUS, GAP = (45, 61, 45), 4.5, 2.192
STORED_LOSS_G1 = 1683.139159275973     # the stored theta's loss on G1 (results/ref_A_RESULT.json)
CODE = [HERE / "run_tmg.py", HERE / "TMG_RULES.md", HERE.parent / "tail" / "tail_model.py",
        HERE.parent / "tail" / "real_tail.py", HERE.parent / "v2" / "model.py", HERE.parent / "v2" / "gate.py",
        HERE.parent / "v2" / "real_data.py", HERE.parent / "model.py", ROOT / "rows.npz"]


def sha(p): return hashlib.sha256(Path(p).read_bytes()).hexdigest()


def code_hash():
    h = hashlib.sha256()
    for p in CODE:
        h.update(p.name.encode()); h.update(p.read_bytes())
    return h.hexdigest()


def check(code=True):
    if sha(HERE / "TMG_RULES.md") != (HERE / "TMG_RULES.sha256").read_text().split()[0]:
        raise SystemExit("TMG_RULES.md does not match its hash: STOP")
    if code and (HERE / "TMG_CODE.sha256").read_text().split()[0] != code_hash():
        raise SystemExit("code differs from TMG_CODE.sha256: STOP")


def main():
    check()
    import torch
    import tail_model as tm
    import test_tail, gate, real_data
    import model as v2
    dev = torch.device("cuda:0" if torch.cuda.is_available() else "cpu")
    real_data.DEVICE = dev
    tm.v2  # the frozen module the estimator uses
    plan, _ = test_tail.real_inputs()
    inputs = plan["primary"]
    stored = json.loads((RES / "tail_real_tail_result.json").read_text())["primary"]
    fine_nodes = v2.even_grid(*NODES, radius=RADIUS)
    rows = []
    for shift in real_data.STARTS:
        data, _ = real_data.estimator_inputs(inputs, shift)
        data, fine = v2.on_device(data, fine_nodes, dev)
        rough = tuple(g.to(dev) for g in gate.start_grid())
        t0 = time.time()
        r = tm.estimate(data, rough, fine, "T", with_v2_fine=True)
        th = r["theta"].copy(); th[0] -= shift
        rows.append({"shift": shift, "loss": float(r["loss"]), "s1": float(th[3]), "se_s1": float(r["se"][3]),
                     "converged": bool(r["converged"]), "problem_bounds": r["problem_bounds"],
                     "harmless_bounds": r["harmless_bounds"], "v2_fine_loss": float(r["v2_fine_loss"]),
                     "theta": [float(x) for x in th], "se": [float(x) for x in np.asarray(r["se"], float)],
                     "seconds": time.time() - t0})
        print(f"  T shift {shift:+.1f}: loss {r['loss']:.6f} s1 {th[3]:+.6f} conv {r['converged']} "
              f"problem {r['problem_bounds']} ({rows[-1]['seconds']:.0f}s)", flush=True)
    t1 = next(r for r in rows if r["shift"] == float(stored["shift"]))
    best = min(rows, key=lambda r: r["loss"] if math.isfinite(r["loss"]) else math.inf)
    gain = STORED_LOSS_G1 - best["loss"]
    d_s1 = best["s1"] - float(stored["theta"][3])
    out = {"rules_sha256": (HERE / "TMG_RULES.sha256").read_text().split()[0], "code": code_hash(),
           "grid": {"nodes": list(NODES), "radius": RADIUS, "nodes_kept": int(fine_nodes[0].numel())},
           "inputs": {"tail_real_tail_result.json": sha(RES / "tail_real_tail_result.json"),
                      "ref_A_RESULT.json": sha(RES / "ref_A_RESULT.json")},
           "T1_registered_unit": t1, "T5_best": best, "all_units": rows,
           "stored": {"shift": stored["shift"], "loss": stored["loss"], "s1": float(stored["theta"][3]),
                      "se_s1": float(stored["se"][3]), "core_ratio": stored["core_width_ratio"],
                      "loss_on_G1": STORED_LOSS_G1},
           "core_ratio_G1": math.exp(best["s1"] * GAP), "delta_s1_vs_stored": d_s1,
           "optimum_gain_over_stored_on_G1": gain}
    out["reading_optimum"] = ("the stored fit is also an optimum of the resolved likelihood (no G1 fit beats its "
                              f"G1 loss by more than 0.01; best gain {gain:+.4f})" if gain <= 0.01 else
                              f"a better optimum exists on G1 (lower by {gain:.4f}): rule 2 applies")
    out["reading_sensitivity"] = ("the grid resolves model T's width slope" if abs(d_s1) <= 0.0048 else
                                  "the shift is reported beside the stored value" if abs(d_s1) <= 0.0242 else
                                  "the G1 value is the one to quote, under rule 2's addendum")
    (HERE / "TMG_RESULT.json").write_text(json.dumps(out, indent=2))
    print(json.dumps({k: out[k] for k in ("core_ratio_G1", "delta_s1_vs_stored", "optimum_gain_over_stored_on_G1",
                                           "reading_optimum", "reading_sensitivity")}, indent=1))


if __name__ == "__main__":
    if sys.argv[1] == "lock":
        check(code=False); (HERE / "TMG_CODE.sha256").write_text(code_hash() + "  tmg code\n"); print("locked", code_hash())
    else:
        main()
