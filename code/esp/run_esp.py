#!/usr/bin/env python
"""ESP_RULES.md: do late (probably shock-associated) peaks at the added observers carry the 2018-2023
widening?  CUDA_VISIBLE_DEVICES=7 python -I run_esp.py

Nothing in ../c25 or ../conf is modified; the C25 model, its inputs and the counted fit are imported.
"""
from __future__ import annotations

import csv
import hashlib
import json
import math
import sys
from datetime import datetime
from pathlib import Path

import numpy as np

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE.parent / "c25"))
sys.path.insert(0, str(HERE.parent / "conf"))
ROOT = HERE.parents[1]
INV = ROOT.parent / "parker_multisc_inventory" / "observations.csv"
CUTS_H = {"E36": 36.0, "E24": 24.0}
C25_C, C25_K = 1.96, 1.087
Z_GAP = 2.192
CODE = [HERE / "run_esp.py", HERE / "ESP_RULES.md", HERE.parent / "c25" / "c25_model.py",
        HERE.parent / "c25" / "c25_inputs.py", HERE.parent / "v2" / "model.py"]


def check_rules():
    if hashlib.sha256((HERE / "ESP_RULES.md").read_bytes()).hexdigest() != (HERE / "ESP_RULES.sha256").read_text().split()[0]:
        raise SystemExit("ESP_RULES.md changed")


def anchors(names):
    want, out = set(names), {}
    for r in csv.DictReader(INV.open()):
        if r["catalog"] == "primary" and r["event"] in want and r["event"] not in out:
            out[r["event"]] = datetime.fromisoformat(r["anchor_utc"])
    return out


def delays(geo, added, entries):
    """Delay in hours from the eruption anchor to each added detection's p25MeV peak; NaN where missing."""
    A = anchors(list(geo["name"]))
    craft_name = {v: k for k, v in __import__("c25_inputs").CRAFT.items()}
    out = np.full(added["event"].size, np.nan)
    missing = 0
    for i, (name, craft) in enumerate(zip(added["name"], added["craft"])):
        e = entries[name]
        prefix = craft_name[int(craft)]
        d, t = str(e.get(f"{prefix}_p25MeV_peak_date", "")).strip(), str(e.get(f"{prefix}_p25MeV_peak_time", "")).strip()
        if not d or not t:
            missing += 1
            continue
        for fmt in ("%Y-%m-%d %H:%M:%S", "%Y-%m-%d %H:%M"):
            try:
                peak = datetime.strptime(f"{d} {t}", fmt)
                break
            except ValueError:
                peak = None
        if peak is None:
            missing += 1
            continue
        out[i] = (peak - A[name]).total_seconds() / 3600.0
    return out, missing


def main():
    check_rules()
    import torch
    import c25_inputs as ci
    import c25_model as cm
    device = torch.device("cuda:0" if torch.cuda.is_available() else "cpu")
    geo, y, det = ci.primary()
    added = ci.added_geometry(geo)
    vals = ci.added_values(added, True)   # read in the counted C25 stage; this is a follow-up on them
    entries, _ = ci.eligible()
    fit = json.loads((ROOT / "paper_apj" / "results" / "c25_c25_real_result.json").read_text())["primary"]
    shift = float(fit["shift"])
    theta0 = np.array(fit["theta"], float)
    for nm in ("a0e", "a0l"):
        theta0[cm.I[nm]] += shift
    lag, missing = delays(geo, added, entries)
    detected = np.asarray(vals["detected"], bool)
    out = {"rules_sha256": (HERE / "ESP_RULES.sha256").read_text().split()[0],
           "added_rows": int(added["event"].size), "added_detections": int(detected.sum()),
           "peak_time_missing": int(missing),
           "delay_h_quantiles": [float(np.nanquantile(lag[detected], q)) for q in (0.05, 0.5, 0.95)],
           "delay_h_max": float(np.nanmax(lag[detected])), "cuts": {}}
    print(f"added rows {out['added_rows']}, detections {out['added_detections']}, "
          f"peak time missing {missing}; delay median {out['delay_h_quantiles'][1]:.1f} h, "
          f"max {out['delay_h_max']:.1f} h", flush=True)
    for name, cut in CUTS_H.items():
        drop = detected & np.isfinite(lag) & (lag > cut)
        keep = ~drop
        sub = {k: (v[keep] if isinstance(v, np.ndarray) and v.size == keep.size else v) for k, v in added.items()}
        data = cm.build(geo, y, det, sub, vals["y"][keep], detected[keep], vals["limit"][keep], shift)
        r = cm.estimate(data, cm.gate.start_grid(), cm.gate.integration_grid(), device, start=theta0)
        z = r["s1_late"] / r["se_s1_late"] if r["se_s1_late"] > 0 else float("nan")
        by_craft = {craft: int(np.sum(drop & (added["craft"] == num)))
                    for craft, num in (("SolO", ci.CRAFT["SolO"]), ("PSP", ci.CRAFT["PSP"]))}
        out["cuts"][name] = {"cut_h": cut, "dropped": int(drop.sum()), "dropped_by_craft": by_craft,
                             "added_rows_left": int(keep.sum()), "s1_late": r["s1_late"],
                             "se_s1_late": r["se_s1_late"], "z": z,
                             "ratio_late": math.exp(r["s1_late"] * Z_GAP),
                             "ratio_late_95": [math.exp((r["s1_late"] + k * 1.96 * C25_K * r["se_s1_late"]) * Z_GAP)
                                               for k in (-1, 1)],
                             "declared_at_registered_c": bool(np.isfinite(z) and z > C25_C),
                             "loss": r["loss"], "valid": r["valid"], "problem_bounds": r["problem_bounds"]}
        c = out["cuts"][name]
        print(f"{name} (>{cut:.0f} h): dropped {c['dropped']} {by_craft} | s1_late {c['s1_late']:+.4f} "
              f"se {c['se_s1_late']:.4f} z {c['z']:+.2f} ratio {c['ratio_late']:.3f} "
              f"declared {c['declared_at_registered_c']} valid {c['valid']}", flush=True)
    out["reading"] = ("the declared widening does not rest on late peaks at the added observers"
                      if out["cuts"]["E36"]["declared_at_registered_c"] else
                      "with late peaks removed the widening is no longer declared: it may rest on peaks the "
                      "primary catalog's definition would exclude")
    (HERE / "ESP_RESULT.json").write_text(json.dumps(out, indent=2))
    print("reading:", out["reading"])


if __name__ == "__main__":
    main()
