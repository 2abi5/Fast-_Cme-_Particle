"""Checks for model C25T.  CUDA_VISIBLE_DEVICES= python -I test_c25t.py  (CPU, a few minutes).  Reads no SolO/PSP value."""
import json
import math
import sys
from pathlib import Path

import numpy as np
import torch

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE))
import c25t_model as m  # noqa: E402

sys.path.insert(0, str(HERE.parent / "c25"))
import c25_inputs as ci  # noqa: E402

sys.path.insert(0, str(HERE.parent / "tail"))
import tail_model  # noqa: E402

C25_REAL = HERE.parent / "c25" / "c25_real_result.json"
TAIL_REAL = HERE.parent / "tail" / "real_tail_result.json"


def main():
    geo, y, det = ci.primary()
    rough, fine = m.gate.start_grid(), m.gate.integration_grid()
    th19 = np.array(json.loads(C25_REAL.read_text())["primary"]["theta"])
    added = ci.added_geometry(geo)
    ay = np.where(np.arange(added["event"].size) % 2 == 0, 3.0, 0.0)
    ad = ay > 0
    data = m.build(geo, y, det, added, ay, ad, np.where(ad, np.nan, 2.0))

    # 1. a vanishing far component gives exactly the C25 likelihood (with SolO/PSP rows)
    a = m.c25.event_log_likelihood(torch.tensor(th19), data, fine).numpy()
    b = m.event_log_likelihood(torch.tensor(np.concatenate([th19, [-60.0, 0.0, math.log(120.0)]])), data, fine).numpy()
    d = np.max(np.abs(a - b))
    assert d < 1e-9, d
    print(f"1. far component vanishing: C25T = C25 (max diff {d:.1e}); added rows {added['event'].size}")

    # 2. without SolO/PSP rows, tied periods, alpha = 0: C25T = TAIL model T at the tail real fit
    t15 = np.array(json.loads(TAIL_REAL.read_text())["primary"]["theta"])
    v = dict(zip(tail_model.NAMES["T"], t15))
    lines = [v[k] for k in ("a0", "a1", "s0", "s1")] * 2
    shared = [v[k] for k in m.c25.SHARED]
    th22 = np.array(lines + shared + [0.0, 0.0, 0.0] + [v["t0"], v["t1"], v["log_W"]])
    plain = m.build(geo, y, det)
    a = tail_model.event_log_likelihood(torch.tensor(t15), plain, fine, "T").numpy()
    b = m.event_log_likelihood(torch.tensor(th22), plain, fine).numpy()
    d = np.max(np.abs(a - b))
    assert d < 1e-9, d
    print(f"2. no added rows, tied periods, alpha 0: C25T = TAIL model T (max diff {d:.1e})")

    # 3. simulator agrees with the likelihood (detection shares), with a speed-dependent far component
    truth = np.concatenate([th19, [-5.0, 0.5, math.log(150.0)]])
    lim = np.full(added["event"].size, 2.0)
    with_added = m.build(geo, y, det, added, np.zeros(added["event"].size), np.zeros(added["event"].size, bool), lim)
    plim = plain["limit"].numpy()
    rng = np.random.default_rng(24990)
    n = geo["event"].size
    cp, kp, ca, ka = np.zeros(n), np.zeros(n), np.zeros(added["event"].size), np.zeros(added["event"].size)
    for _ in range(1500):
        _, dd, _, adt, keep, kept = m.simulate(geo, plim, added, lim, truth, rng)
        cp += dd
        kp += kept[geo["event"]]
        ca += adt & keep
        ka += keep
    pred = m.detection_shares(truth, with_added, fine)
    for label, sim, pr in (("primary", cp / np.maximum(kp, 1), pred[:n]), ("added", ca / np.maximum(ka, 1), pred[n:])):
        diff = np.abs(sim - pr)
        print(f"3{label[0]}. simulator vs likelihood, {label} rows: mean |diff| {diff.mean():.4f}, max {diff.max():.4f}, "
              f"share sim {sim.mean():.4f} pred {pr.mean():.4f}")
        assert diff.mean() <= 0.015 and diff.max() <= 0.08

    # 4. gradients finite; 5. equivalent unit
    g = torch.tensor(truth, dtype=torch.float64, requires_grad=True)
    m.event_log_likelihood(g, data, rough).sum().backward()
    assert torch.isfinite(g.grad).all()
    print("4. gradients finite")
    moved = m.build(geo, y, det, added, ay, ad, np.where(ad, np.nan, 2.0), shift=0.5)
    l0 = float(m.event_log_likelihood(torch.tensor(truth), data, rough).sum())
    t5 = truth.copy()
    t5[m.I["a0e"]] += 0.5
    t5[m.I["a0l"]] += 0.5
    l1 = float(m.event_log_likelihood(torch.tensor(t5), moved, rough).sum())
    assert abs(l0 - l1) < 1e-8, (l0, l1)
    print(f"5. equivalent unit: {l0:.6f} vs {l1:.6f}")

    # 6. bounds and the harmless list as the rules say
    assert m.BOUNDS[m.I["alpha"]] == (0.0, 6.0) and m.BOUNDS[m.I["t0"]] == (-12.0, 0.0) and m.BOUNDS[m.I["t1"]] == (-3.0, 3.0)
    assert abs(math.exp(m.BOUNDS[m.I["log_W"]][0]) - 90) < 1e-9 and abs(math.exp(m.BOUNDS[m.I["log_W"]][1]) - 600) < 1e-9
    assert {("alpha", "low"), ("t0", "low"), ("t1", "high"), ("log_W", "high")} <= m.HARMLESS
    print("6. bounds and harmless list as C25T_RULES.md")
    print("all C25T checks passed")


if __name__ == "__main__":
    main()
