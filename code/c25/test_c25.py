"""Checks for model C25.  CUDA_VISIBLE_DEVICES= python -I test_c25.py  (CPU, a few minutes).  Reads no SolO/PSP value."""
import json
import math
import sys
from pathlib import Path

import numpy as np
import torch

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE))
import c25_inputs as ci  # noqa: E402
import c25_model as cm  # noqa: E402

sys.path.insert(0, str(HERE.parents[1] / "paper_apj" / "analyses"))
import period  # noqa: E402

PRIMARY = HERE.parents[1] / "paper_apj" / "results" / "real_result.json"


def main():
    geo, y, det = ci.primary()
    fine = cm.gate.integration_grid()
    rough = cm.gate.start_grid()
    p = dict(zip(cm.v2.NAMES, json.loads(PRIMARY.read_text())["results"]["primary"]["theta"]))
    tied = [p[k] for k in ("a0", "a1", "s0", "s1")] * 2 + [p[k] for k in cm.SHARED]

    # 1. without added rows, alpha = 0: C25 equals the period joint likelihood (and so the frozen v2 when tied)
    data = cm.build(geo, y, det)
    th = torch.tensor(tied + [0.0, 0.0, 0.0], dtype=torch.float64)
    mine = cm.event_log_likelihood(th, data, fine).numpy()
    pdata = period.gate.tensors(geo, y, det)
    late = torch.tensor(np.asarray(geo["late"], bool))
    theirs = period.loglik(torch.tensor(tied, dtype=torch.float64), pdata, fine, late).numpy()
    frozen = cm.v2.event_log_likelihood(torch.tensor([p[k] for k in cm.v2.NAMES], dtype=torch.float64), pdata, fine).numpy()
    d1, d2 = np.max(np.abs(mine - theirs)), np.max(np.abs(mine - frozen))
    assert d1 < 1e-10 and d2 < 1e-10, (d1, d2)
    print(f"1. C25 (no added rows) = period joint likelihood (max diff {d1:.1e}) = frozen v2 when tied ({d2:.1e})")

    # 2. added rows never enter the selection probability
    added = ci.added_geometry(geo)
    lim = np.full(added["event"].size, 2.0)
    with_added = cm.build(geo, y, det, added, np.zeros(added["event"].size), np.zeros(added["event"].size, bool), lim)
    th2 = torch.tensor(tied + [0.3, -0.4, 1.9], dtype=torch.float64)
    _, _, none_a = cm.log_terms(th2, with_added, rough)
    _, _, none_b = cm.log_terms(th2, cm.build(geo, y, det), rough)
    d = float((none_a - none_b).abs().max())
    assert d < 1e-12, d
    print(f"2. selection term unchanged by the added rows (max diff {d:.1e}); added rows {added['event'].size}")

    # 3. simulator agrees with the likelihood (detection shares of primary and added rows), N0-like truth
    truth = np.array(tied + [0.0, 0.0, 1.9])
    truth[cm.I["s1l"]] = 0.185
    plim = cm.build(geo, y, det)["limit"].numpy()
    reps = 1500
    rng = np.random.default_rng(23990)
    count_p, count_a, kept_p, kept_a = np.zeros(geo["event"].size), np.zeros(added["event"].size), np.zeros(geo["event"].size), np.zeros(added["event"].size)
    for _ in range(reps):
        yy, dd, ay, ad, keep, kept = cm.simulate(geo, plim, added, lim, truth, rng)
        count_p += dd
        kept_p += kept[geo["event"]]
        count_a += ad & keep
        kept_a += keep
    sim_p, sim_a = count_p / np.maximum(kept_p, 1), count_a / np.maximum(kept_a, 1)
    pred = cm.detection_shares(truth, with_added, fine)
    n = geo["event"].size
    for label, sim, pr in (("primary", sim_p, pred[:n]), ("added", sim_a, pred[n:])):
        diff = np.abs(sim - pr)
        print(f"3{label[0]}. simulator vs likelihood, {label} rows: mean |diff| {diff.mean():.4f}, max {diff.max():.4f}, "
              f"share sim {sim.mean():.4f} pred {pr.mean():.4f}")
        assert diff.mean() <= 0.015 and diff.max() <= 0.08

    # 4. gradients finite; 5. equivalent units give the same loss
    g = torch.tensor(truth, dtype=torch.float64, requires_grad=True)
    cm.event_log_likelihood(g, with_added, rough).sum().backward()
    assert torch.isfinite(g.grad).all()
    print("4. gradients finite")
    ay = np.where(np.arange(added["event"].size) % 2 == 0, 3.0, 0.0)
    ad = ay > 0
    base = cm.build(geo, y, det, added, ay, ad, np.where(ad, np.nan, 2.0))
    moved = cm.build(geo, y, det, added, ay, ad, np.where(ad, np.nan, 2.0), shift=0.5)
    th5 = truth.copy()
    l0 = float(cm.event_log_likelihood(torch.tensor(th5), base, rough).sum())
    th5[cm.I["a0e"]] += 0.5
    th5[cm.I["a0l"]] += 0.5
    l1 = float(cm.event_log_likelihood(torch.tensor(th5), moved, rough).sum())
    assert abs(l0 - l1) < 1e-8, (l0, l1)
    print(f"5. equivalent unit: loss {l0:.6f} vs {l1:.6f}")

    # 6. inputs: matching and eligibility as the inventory; COHO geometry agrees with SERPENTINE's
    m = ci.match()
    assert set(m.values()) == {o["event"] for o in ci.observations() if o["catalog"] != "primary"} and len(m) == 45
    el, counts = ci.eligible()
    c = ci.coho_geometry(geo, ci.two_detection_window())
    key = {(nm, k): L for nm, k, L in zip(added["name"], added["craft"], added["L"])}
    diff = [abs((L - key[(nm, k)] + 180) % 360 - 180) for nm, k, L in zip(c["name"], c["craft"], c["L"]) if (nm, k) in key]
    assert np.median(diff) < 5.0
    print(f"6. 45 matched; eligibility {counts}; COHO vs SERPENTINE longitude median {np.median(diff):.1f} deg")

    # 7. scenario M: the calibrated limits give the target shares on the KEPT rows (independent seed)
    import power
    d = power.design()
    lim_m = json.loads((HERE / "calib.json").read_text())["limits"]["M"]
    ma = d["m_added"]
    lim = np.where(ma["craft"] == 3, lim_m["SolO"], lim_m["PSP"])
    rng = np.random.default_rng(23951)
    hits = {3: [0, 0], 4: [0, 0]}
    for _ in range(200):
        _, _, _, ad, keep, _ = cm.simulate(d["geo"], d["limit"], ma, lim, power.truth("M"), rng, keep_top=d["m_keep"])
        for craft in hits:
            m = keep & (ma["craft"] == craft)
            hits[craft][0] += int(ad[m].sum())
            hits[craft][1] += int(m.sum())
    got = {c: h[0] / h[1] for c, h in hits.items()}
    assert abs(got[3] - power.TARGET["SolO"]) < 0.03 and abs(got[4] - power.TARGET["PSP"]) < 0.03, got
    print(f"7. scenario M kept-row shares SolO {got[3]:.3f} (target {power.TARGET['SolO']:.3f}), "
          f"PSP {got[4]:.3f} (target {power.TARGET['PSP']:.3f}); measured wind on {int(ma['measured_wind'].sum())} of {ma['event'].size} rows")
    print("all C25 checks passed")


if __name__ == "__main__":
    main()
