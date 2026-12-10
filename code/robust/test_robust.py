"""Checks for robust_model.py.  CUDA_VISIBLE_DEVICES= python -I test_robust.py  (CPU, a few minutes)."""
import json
import math
import sys
from pathlib import Path

import numpy as np
import torch

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE))
import robust_model as rm  # noqa: E402

PRIMARY = HERE.parents[1] / "paper_apj" / "results" / "real_result.json"


def main():
    geo, y, det, lnv, m, sd = rm.primary()
    th12 = np.array(json.loads(PRIMARY.read_text())["results"]["primary"]["theta"])
    data = rm.gate.tensors(geo, y, det)
    fine = rm.gate.integration_grid()
    # 1. model G with p = 2 is the frozen v2 likelihood (up to the EPS term)
    a = rm.v2.event_log_likelihood(torch.tensor(th12), data, fine).numpy()
    b = rm.event_log_likelihood(torch.tensor(np.concatenate([th12, [math.log(2.0)]])), data, fine).numpy()
    d = np.max(np.abs(a - b))
    assert d < 1e-5, d
    print(f"1. model G at p = 2 equals the frozen v2 likelihood (max diff {d:.1e})")
    # 2. zero noise reproduces the primary inputs exactly
    g = rm.noisy_geo(geo, lnv, m, sd, np.zeros(lnv.size))
    assert np.max(np.abs(g["z"] - geo["z"])) < 1e-12 and np.max(np.abs(g["speed"] - geo["speed"])) < 1e-9
    print(f"2. zero SIMEX noise reproduces z and speed; var(ln V) = {lnv.var():.4f} (sd {lnv.std():.3f}), z sd constant {sd:.4f}")
    # 3. simulator vs likelihood (p = 1.2, s1 = 0.185)
    truth = np.concatenate([th12, [math.log(1.2)]])
    truth[rm.I["s1"]] = 0.185
    limit = data["limit"].numpy()
    rng = np.random.default_rng(25990)
    count, kept_n = np.zeros(geo["event"].size), np.zeros(geo["event"].size)
    for _ in range(1500):
        _, dd, kept = rm.simulate_g(geo, limit, truth, rng)
        count += dd
        kept_n += kept[geo["event"]]
    sim = count / np.maximum(kept_n, 1)
    pred = rm.detection_shares(truth, data, fine)
    diff = np.abs(sim - pred)
    print(f"3. simulator vs likelihood (p 1.2): mean |diff| {diff.mean():.4f}, max {diff.max():.4f}, share sim {sim.mean():.4f} pred {pred.mean():.4f}")
    assert diff.mean() <= 0.015 and diff.max() <= 0.08
    # 4. gradients finite at p < 1
    t = torch.tensor(np.concatenate([th12, [math.log(0.8)]]), requires_grad=True)
    rm.event_log_likelihood(t, data, rm.gate.start_grid()).sum().backward()
    assert torch.isfinite(t.grad).all()
    print("4. gradients finite at p = 0.8")
    print("all robustness checks passed")


if __name__ == "__main__":
    main()
