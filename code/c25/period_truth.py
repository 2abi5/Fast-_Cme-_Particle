#!/usr/bin/env python
"""Full parameter vector of the real joint period fit (simulation truth named in C25_RULES.md).
period_real.json stores only part of it; this reruns period.fit from its best start (shift -0.5) and
checks the loss against the stored 1690.853446630992.    CUDA_VISIBLE_DEVICES= python -I period_truth.py"""
import json
import sys
from pathlib import Path

import numpy as np
import torch

HERE = Path(__file__).resolve().parent
ANALYSES = HERE.parents[1] / "paper_apj" / "analyses"
sys.path.insert(0, str(ANALYSES))
import period  # noqa: E402

torch.set_num_threads(8)
stored = json.loads((ANALYSES / "period_real.json").read_text())
best_shift, best_loss = min(stored["starts"], key=lambda t: t[1])
values = np.load(period.ML / "real_values.npz")
geo = period.gate.geometry()
part, y, det, keep = period.real_data.subset(geo, values["y"], values["detected"], np.ones(values["y"].size, bool))
late = torch.tensor(period.event_years(geo)[np.unique(geo["event"][keep])] >= period.SPLIT, device=period.DEVICE)
rough, fine = period.tensors(part, y + best_shift, det, period.DEVICE)
theta, loss, ok = period.fit(rough, fine, late)
theta = np.asarray(theta, float).copy()
theta[period.NAMES.index("a0e")] -= best_shift  # back to the unshifted unit, as real_data.fit_best does
theta[period.NAMES.index("a0l")] -= best_shift
out = {"names": list(period.NAMES), "theta": theta.tolist(), "loss": loss, "stored_loss": best_loss,
       "loss_difference": loss - best_loss, "shift_used": best_shift, "converged": ok,
       "s1_late_stored": stored["s1_late"], "s1_late_refit": float(theta[period.NAMES.index("s1l")])}
(HERE / "period_truth.json").write_text(json.dumps(out, indent=2))
print(json.dumps(out, indent=1))
