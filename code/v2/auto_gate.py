#!/usr/bin/env python
"""Conditions (a) to (c) of REAL_DATA_RULES.md section 7 on the finished simulation check.

    python -I auto_gate.py rows_simchecks_5000_<digest>.jsonl

Writes SIM_CHECK_RESULT.md.  Exit code 0 only if the simulation is complete and every
condition holds in every scenario it names; otherwise 1, and nothing may be run.
"""

import json
import sys
from collections import Counter
from pathlib import Path

ROOT = Path(__file__).resolve().parent
sys.path.insert(0, str(ROOT))
import gate  # noqa: E402,F401  (keeps the frozen gate.py ahead of the older copy one folder up)
import real_data  # noqa: E402
import sim_summary  # noqa: E402

SCENARIOS = ("C_N8", "C_N9", "C_P2", "C_P3")
NULLS, EFFECTS = ("C_N8", "C_N9"), ("C_P2", "C_P3")
REPLICATES = 100
COUNTED = real_data.COUNTING["R1-R3"]


def evaluate(rows):
    keys = [(r["scenario"], r["replicate"]) for r in rows]
    expected = {(s, i) for s in SCENARIOS for i in range(REPLICATES)}
    complete = len(keys) == len(set(keys)) and set(keys) == expected
    table = {}
    for name in SCENARIOS:
        part = [{k: (sim_summary.scored(v) if isinstance(v, dict) else v) for k, v in r.items()}
                for r in rows if r["scenario"] == name]
        verdicts = [real_data.verdict(r, COUNTED) for r in part]
        n = max(len(part), 1)
        table[name] = {
            "data sets": len(part),
            "verdicts": dict(Counter(sim_summary.short(v) for v in verdicts)),
            "holds (either sign)": sum(v.startswith("declared and holds") for v in verdicts) / n,
            "holds, positive": sum(v.startswith("declared and holds, positive") for v in verdicts) / n,
            "primary or counted check not interpretable": sum(
                any(not real_data.interpretable(r[k]) for k in ("primary",) + COUNTED) for r in part) / n,
            "median s1, primary": sorted(r["primary"]["s1"] for r in part)[len(part) // 2] if part else None}
    conditions = {
        "(a) no width change: 'holds' in at most 10% (C_N8, C_N9)":
            all(table[s]["holds (either sign)"] <= 0.10 for s in NULLS),
        "(b) width slope 0.20: 'holds, positive' in at least 80% (C_P2, C_P3)":
            all(table[s]["holds, positive"] >= 0.80 for s in EFFECTS),
        "(c) primary or a counted check not interpretable in at most 5% (every scenario)":
            all(table[s]["primary or counted check not interpretable"] <= 0.05 for s in SCENARIOS)}
    return complete, table, conditions


def write(path, source, complete, table, conditions):
    passed = complete and all(conditions.values())
    lines = ["# Simulation check of the real-data analyses: result", "",
             f"Source: `{source}`. Counted checks R1 to R3. Conditions from REAL_DATA_RULES.md section 7.", "",
             f"**Simulation complete (4 x {REPLICATES} data sets): {'yes' if complete else 'NO'}**", ""]
    for text, ok in conditions.items():
        lines.append(f"- {'PASS' if ok else 'FAIL'}: {text}")
    lines += ["", f"**Automatic real run allowed: {'yes' if passed else 'NO'}**", "",
              "| Scenario | Data sets | 'Holds' (either sign) | 'Holds, positive' | Not interpretable | Median s1 | Verdicts |",
              "|---|---|---|---|---|---|---|"]
    for name, v in table.items():
        lines.append(f"| {name} | {v['data sets']} | {v['holds (either sign)']:.2f} | {v['holds, positive']:.2f} | "
                     f"{v['primary or counted check not interpretable']:.2f} | "
                     f"{'n/a' if v['median s1, primary'] is None else format(v['median s1, primary'], '+.3f')} | "
                     f"{v['verdicts']} |")
    path.write_text("\n".join(lines) + "\n")
    return passed


def main():
    source = Path(sys.argv[1])
    rows = [json.loads(line) for line in source.read_text().splitlines() if line.endswith("}")]
    complete, table, conditions = evaluate(rows)
    passed = write(ROOT / "SIM_CHECK_RESULT.md", source.name, complete, table, conditions)
    print((ROOT / "SIM_CHECK_RESULT.md").read_text())
    sys.exit(0 if passed else 1)


if __name__ == "__main__":
    main()
