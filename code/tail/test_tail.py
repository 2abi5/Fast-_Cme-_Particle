"""Checks for tail_model.py.  python -I test_tail.py  (CPU; about a minute)."""
import json
import math
import sys
from pathlib import Path

import numpy as np
import torch

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE))
import tail_model as tm  # noqa: E402

sys.path.insert(0, str(tm.V2_DIR))
import gate, model, real_data  # noqa: E402

PAPER = HERE.parents[1] / "paper_apj"


def real_inputs():
    v = np.load(HERE.parents[1] / "ml_venue" / "real_values.npz")
    rows = real_data.analysis_rows()
    plan = real_data.analyses(gate.geometry(), v["y"], v["detected"], rows["year"],
                              real_data.location_doubt(rows["event"]), v["lower"])
    theta = np.array(json.loads((PAPER / "results" / "real_result.json").read_text())["results"]["primary"]["theta"])
    return plan, theta


def main():
    plan, theta = real_inputs()
    inputs = plan["primary"]
    data, fine = real_data.estimator_inputs(inputs)
    data = {k: (v.cpu() if torch.is_tensor(v) else v) for k, v in data.items()}
    fine = tuple(g.cpu() for g in fine)
    t = torch.tensor(theta, dtype=torch.float64)
    frozen = model.event_log_likelihood(t, data, fine).numpy()
    mine = tm.event_log_likelihood(t, data, fine, "V2").numpy()
    assert np.max(np.abs(frozen - mine)) < 1e-10, "V2 variant differs from the frozen likelihood"
    print("1. V2 variant equals frozen v2 likelihood: max diff", np.max(np.abs(frozen - mine)))

    tiny = torch.tensor(np.concatenate([theta, [-60.0, 0.0, math.log(120.0)]]), dtype=torch.float64)
    d = np.max(np.abs(tm.event_log_likelihood(tiny, data, fine, "T").numpy() - frozen))
    assert d < 1e-9, d
    print("2. T with a vanishing far component equals v2: max diff", d)
    flat = torch.tensor(np.concatenate([theta, [0.0]]), dtype=torch.float64)
    d = np.max(np.abs(tm.event_log_likelihood(flat, data, fine, "H").numpy() - frozen))
    assert d < 1e-10, d
    print("3. H with te1 = 0 equals v2: max diff", d)

    share_frozen = real_data.detection_shares(theta, *real_data.estimator_inputs(inputs))
    share_mine = tm.detection_shares(theta, data, fine, "V2")
    assert np.max(np.abs(share_frozen - share_mine)) < 1e-10
    print("4. detection shares equal real_data.detection_shares")

    part, limit = inputs["geo"], data["limit"].numpy()
    fixed = theta.copy()
    fixed[3] = 0.0
    tail = np.concatenate([fixed, [-4.0, 1.0, math.log(120.0)]])
    for name, th, variant in (("T", tail, "T"), ("H", np.concatenate([fixed, [0.3]]), "H")):
        Y, D, K = tm.simulate(part, limit, th, np.random.default_rng(21960 if variant == "T" else 21961), 2000, variant)
        pred = tm.detection_shares(th, data, fine, variant)
        sim = D.sum(0) / np.maximum(K[:, part["event"]].sum(0), 1)
        diff = np.abs(sim - pred)
        zs = (sim - pred) / np.sqrt(np.clip(pred * (1 - pred), 1e-4, None) / 2000)
        print(f"5{name}. simulator vs likelihood ({variant}): mean |diff| {diff.mean():.4f}, max {diff.max():.4f}, "
              f"z sd {zs.std():.2f}, detection share sim {D.sum() / K[:, part['event']].sum():.4f} pred {pred.mean():.4f}")
        assert diff.mean() <= 0.015 and diff.max() <= 0.06

    g = torch.tensor(tail, dtype=torch.float64, requires_grad=True)
    tm.event_log_likelihood(g, data, tuple(x for x in gate.start_grid()), "T").sum().backward()
    assert torch.isfinite(g.grad).all()
    print("6. gradients finite for T")
    print("all tail checks passed")


if __name__ == "__main__":
    main()
