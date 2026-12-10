#!/usr/bin/env python
"""Operating characteristics of the real-data decision rule, from sim_checks.py output (reported, not a gate).

    python -I sim_summary.py rows_simchecks_5000_<digest>.jsonl

Rows written by the first version of real_data.py (real_data_as_used_by_sim5000.py) list bounds by name
only, and an outlier share there can only be on its upper bound (the lower one was already a floor).
Both are scored with the current rule, under which that bound is harmless.  The fits themselves are the
same in both versions.
"""
import json
import math
import sys
from collections import Counter
from pathlib import Path

import numpy as np

ROOT = Path(__file__).resolve().parent
sys.path.insert(0, str(ROOT))
import gate  # noqa: E402,F401  (keeps the frozen gate.py ahead of the older copy one folder up)
import real_data  # noqa: E402

SHORT = (("declared and holds, positive", "holds, positive"), ("declared and holds, negative", "holds, negative"),
         ("declared, but a counted check disagrees", "check disagrees"),
         ("declared, but a counted check is not interpretable", "check not interpretable"),
         ("not declared", "not declared"), ("not interpretable", "not interpretable"))


def short(text):
    return next(v for k, v in SHORT if text.startswith(k))


def scored(result):
    """A saved fit, with bounds classified by the current rule."""
    problem = [b for b in result["at_bound"] if not b.startswith("outlier_share")]
    return {**result, "at_bound": problem, "error": result.get("error"),
            "share_at_upper_bound": any(b.startswith("outlier_share") for b in result["at_bound"])}


def main():
    rows = [json.loads(line) for line in Path(sys.argv[1]).read_text().splitlines() if line.endswith("}")]
    labels = [k for k in rows[0] if isinstance(rows[0][k], dict)]
    report = {}
    for name in sorted({r["scenario"] for r in rows}):
        part = [{k: (scored(v) if isinstance(v, dict) else v) for k, v in r.items()} for r in rows if r["scenario"] == name]
        block = {"data sets": len(part), "analyses": {}, "verdicts": {}}
        for label in labels:
            fits = [r[label] for r in part]
            s1 = np.array([f["s1"] for f in fits])
            block["analyses"][label] = {
                "declared": float(np.mean([f["declared"] for f in fits])),
                "declared positive": float(np.mean([f["declared"] and f["s1"] > 0 for f in fits])),
                "median s1": float(np.median(s1)), "sd s1": float(s1.std()),
                "median se": float(np.median([f["se"] for f in fits])),
                "not interpretable": int(sum(not real_data.interpretable(f) for f in fits)),
                "bounds": dict(Counter(b for f in fits for b in f["at_bound"])),
                "share on its upper bound (harmless)": int(sum(f["share_at_upper_bound"] for f in fits))}
        for option, counted in real_data.COUNTING.items():
            if set(counted) <= set(labels):  # sim_extra.py fits R1 to R4 only
                block["verdicts"][f"{option} counted"] = dict(Counter(short(real_data.verdict(r, counted)) for r in part))
        if "R1-R5" not in real_data.COUNTING or not set(real_data.COUNTING["R1-R5"]) <= set(labels):
            r4 = ("R1", "R2", "R3") + real_data.R4
            if set(r4) <= set(labels):
                block["verdicts"]["R1-R4 counted"] = dict(Counter(short(real_data.verdict(r, r4)) for r in part))
        moved = [abs(r["primary"]["s1"] - next(s["s1"] for s in r["primary"]["starts"] if s["shift"] == 0.0)) for r in part]
        gain = [next(s["loss"] for s in r["primary"]["starts"] if s["shift"] == 0.0) - r["primary"]["loss"] for r in part]
        block["primary, best of five against the single default start"] = {
            "data sets where s1 moved by more than 0.001": int(sum(m > 1e-3 for m in moved)),
            "largest move in s1": float(max(moved)), "largest loss improvement": float(max(gain))}
        groups = [(t["by"], t["group"]) for t in part[0]["primary"]["fit_check"]]
        block["fit check, mean observed minus predicted detection share"] = {
            f"{by} {group}": float(np.mean([t["observed"] - t["predicted"] for r in part for t in r["primary"]["fit_check"]
                                            if t["by"] == by and t["group"] == group and t["rows"]]))
            for by, group in groups}
        report[name] = block
    out = ROOT / "sim_summary.json"
    out.write_text(json.dumps({"source": sys.argv[1], "report": report}, indent=2))
    for name, block in report.items():
        print(f"\n{name}: {block['data sets']} data sets")
        for label, v in block["analyses"].items():
            print(f"  {label:22s} declared {v['declared']:.2f} (positive {v['declared positive']:.2f}) | median s1 "
                  f"{v['median s1']:+.3f} sd {v['sd s1']:.3f} se {v['median se']:.3f} | not interpretable "
                  f"{v['not interpretable']} {v['bounds'] or ''} | share at upper bound {v['share on its upper bound (harmless)']}")
        for option, counts in block["verdicts"].items():
            print(f"  verdict, {option}: {counts}")
        print("  best of five:", block["primary, best of five against the single default start"])
        print("  fit check:", {k: round(v, 3) for k, v in block["fit check, mean observed minus predicted detection share"].items()})


if __name__ == "__main__":
    main()
