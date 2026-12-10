#!/usr/bin/env python
"""Write REAL_RESULT.md from real_result.json: the same tables whatever the result.

    python -I real_report.py [real_result.json] [REAL_RESULT.md]
"""

import json
import math
import sys
from pathlib import Path

ROOT = Path(__file__).resolve().parent
ORDER = ("primary", "R1", "R2", "R3", "R4 without L1", "R4 without STEREO-A", "R4 without STEREO-B", "R5 2009-2017",
         "R5 2018-2023", "R6 without lower limits", "detection only")


def number(value, digits=3):
    return "n/a" if value is None or (isinstance(value, float) and not math.isfinite(value)) else f"{value:+.{digits}f}"


def status(r):
    if r.get("error"):
        return f"failed: {r['error']}"
    parts = []
    if not r["converged"]:
        parts.append("not converged")
    if r["at_bound"]:
        parts.append("on a bound: " + ", ".join(r["at_bound"]))
    return "; ".join(parts) if parts else "ok"


def build(report):
    results, counted = report["results"], set(report["counted_checks"])
    ratio = report["width_ratio_fast_to_slow_third"]
    p = results["primary"]
    out = ["# Real-data result (exploratory)", "",
           f"**Verdict:** {report['verdict']}", "",
           f"Width slope s1 = {number(p['s1'])} (95% interval {number(p['low'])} to {number(p['high'])}), "
           f"{p['eruptions']} eruptions, {p['rows']} spacecraft cases, {p['detections']} detections.", "",
           f"Implied width ratio, fastest third to slowest third of eruptions: {ratio['ratio']:.2f} "
           f"(95% interval {ratio['low']:.2f} to {ratio['high']:.2f}).", "",
           "## Every analysis", "",
           "| Analysis | Counts toward 'holds' | s1 | 95% interval | Declared | Eruptions | Status |",
           "|---|---|---|---|---|---|---|"]
    for name in [n for n in ORDER if n in results] + [n for n in results if n not in ORDER]:
        r = results[name]
        role = "primary" if name == "primary" else "yes" if name in counted else "no"
        out.append(f"| {name} | {role} | {number(r['s1'])} | "
                   f"{number(r['low'])} to {number(r['high'])} | {'yes' if r['declared'] else 'no'} | "
                   f"{r.get('eruptions', 'n/a')} | {status(r)} |")
    changed = (report.get("r2") or {}).get("changed_per_spacecraft") or {}
    names = {"0": "L1", "1": "STEREO-A", "2": "STEREO-B"}
    out += ["", "R2 turned these detections into non-detections: "
            + ", ".join(f"{names.get(str(k), k)} {v}" for k, v in changed.items()) + ".", "",
            "## Fit check (observed against predicted detection share)", ""]
    if isinstance(report["fit_check"], dict):
        out.append(f"Failed: {report['fit_check'].get('error')}")
    else:
        out += ["| Grouping | Group | Cases | Observed | Predicted |", "|---|---|---|---|---|"]
        for t in report["fit_check"]:
            observed = "n/a" if t["observed"] is None else f"{t['observed']:.3f}"
            predicted = "n/a" if t["predicted"] is None else f"{t['predicted']:.3f}"
            out.append(f"| {t['by']} | {t['group']} | {t['rows']} | {observed} | {predicted} |")
    env = report["environment"]
    out += ["", "## Provenance", "",
            f"- Lock: `{report['lock_sha256']}`",
            f"- Catalog: {report['catalog']['source']}, sha256 `{report['catalog']['sha256']}`, retrieved "
            f"{report['catalog']['retrieved_utc']}",
            f"- Unit {report['unit']} (MeV s cm^2 sr)^-1; starts {report['starts']}; lower limits used at their value: "
            f"{report['lower_limits']}",
            f"- Python {env['python']}, torch {env['torch']}, numpy {env['numpy']}, scipy {env['scipy']}, "
            f"device {env['device']} ({env['gpu']}); {report['seconds'] / 60:.1f} minutes",
            "", "Exploratory: Cycle 25 was opened before this analysis (inventory protocol). Not a confirmation."]
    return "\n".join(out) + "\n"


def main():
    source = Path(sys.argv[1]) if len(sys.argv) > 1 else ROOT / "real_result.json"
    target = Path(sys.argv[2]) if len(sys.argv) > 2 else ROOT / "REAL_RESULT.md"
    target.write_text(build(json.loads(source.read_text())))
    print(f"wrote {target}")


if __name__ == "__main__":
    main()
