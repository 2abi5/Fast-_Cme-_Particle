#!/usr/bin/env python
"""C25X_RULES.md item 7: validate our background and coverage on SERPENTINE rows (values already examined in C25).
    python -I validate.py [label]   -> validation_<label>.json
Pass: median |ln(ours / SERPENTINE background)| <= 0.5 for each spacecraft, and coverage < 80% on every SERPENTINE
row with no value whose 25 MeV comment mentions a data gap."""
import csv
import json
import math
import re
import sys
from datetime import datetime, timezone
from pathlib import Path

import numpy as np

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE))
import raw_products as rp  # noqa: E402

SERP = HERE.parent / "c25" / "data" / "sep-sc25.csv"
OBS = HERE.parents[2] / "parker_multisc_inventory" / "data" / "serpentine_observers.csv"
NO_EVENT = re.compile(r"^\s*no event", re.I)
GAP = re.compile(r"gap", re.I)


def anchors():
    out = {}
    for r in csv.DictReader(OBS.open()):
        out.setdefault(r["event_id"], datetime.fromisoformat(r["anchor_utc"]).replace(tzinfo=timezone.utc))
    return out


def main(label):
    t_of = anchors()
    rows = list(csv.DictReader(SERP.read_text(encoding="utf-8", errors="replace").splitlines()))
    out = {"label": label, "bg": [], "gap": []}
    for entry in rows:
        key = next(iter(entry.values()))
        t0 = t_of[key]
        for craft in ("SolO", "PSP"):
            val, comment = entry[f"{craft}_p25MeV_peak_flux"].strip(), entry[f"{craft}_p25MeV_comments"].strip()
            try:
                v = float(val)
            except ValueError:
                v = None
            if v is not None and v > 0 and NO_EVENT.match(comment):
                ours = rp.background(craft, t0)
                out["bg"].append({"event": key, "craft": craft, "t0": t0.isoformat(), "serpentine": v, "ours": ours,
                                  "ln_ratio": (math.log(ours / v) if ours and ours > 0 and np.isfinite(ours) else None)})
                print(craft, key, "ours %.3e theirs %.3e" % (ours, v), flush=True)
            if v is None and GAP.search(comment):
                cov = rp.coverage(craft, t0)
                out["gap"].append({"event": key, "craft": craft, "t0": t0.isoformat(), "comment": comment, "coverage": cov,
                                   "flagged_missing": cov < rp.COVER_SHARE})
                print(craft, key, "gap row, coverage %.2f" % cov, flush=True)
    verdict = {}
    for craft in ("SolO", "PSP"):
        r = [b["ln_ratio"] for b in out["bg"] if b["craft"] == craft]
        bad = sum(x is None for x in r)
        good = [abs(x) for x in r if x is not None]
        med = float(np.median(good + [math.inf] * bad)) if r else None
        verdict[craft] = {"rows": len(r), "undefined_ratios": bad, "median_abs_ln_ratio": med,
                          "median_ln_ratio": float(np.median([x for x in r if x is not None])) if good else None,
                          "pass": med is not None and med <= 0.5}
    verdict["gaps"] = {"rows": len(out["gap"]), "all_flagged_missing": all(g["flagged_missing"] for g in out["gap"])}
    verdict["pass"] = bool(verdict["SolO"]["pass"] and verdict["PSP"]["pass"] and verdict["gaps"]["all_flagged_missing"])
    out["verdict"] = verdict
    (HERE / f"validation_{label}.json").write_text(json.dumps(out, indent=2))
    print(json.dumps(verdict, indent=1))


if __name__ == "__main__":
    main(sys.argv[1] if len(sys.argv) > 1 else "v1")
