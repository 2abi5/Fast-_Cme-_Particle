#!/usr/bin/env python
"""Lock the approved rules and the real-data code.  Run only after the owner's approval.

    python -I make_lock.py

It stops unless all of these hold, then writes REAL_DATA_LOCK.sha256 (read-only):
  - the frozen estimator and its inputs still match code.sha256;
  - REAL_DATA_RULES.md exists, has a line "Approved by the owner on YYYY-MM-DD: <their words>",
    and a line "Counted checks: R1-R3" or "Counted checks: R1-R5";
  - real_data.COUNTED is the option those rules name;
  - no lock, attempt, partial result or result exists yet.
"""

import hashlib
import re
import sys
from pathlib import Path

ROOT = Path(__file__).resolve().parent
sys.path.insert(0, str(ROOT))
import gate  # noqa: E402,F401  (keeps the frozen gate.py ahead of the older copy one folder up)
import real_data  # noqa: E402


def check_rules(text):
    """The owner's approval and the counted checks, as written in the approved rules."""
    approved = re.search(r"^Approved by the owner on (\d{4}-\d{2}-\d{2}): (.+)$", text, re.M)
    counted = re.search(r"^Counted checks: (R1-R3|R1-R5)$", text, re.M)
    if not approved:
        raise SystemExit("the rules do not record the owner's approval")
    if not counted:
        raise SystemExit("the rules do not say which checks count")
    if real_data.COUNTING[counted[1]] != real_data.COUNTED:
        raise SystemExit(f"real_data.COUNTED does not match the rules ({counted[1]})")
    return approved[1], counted[1]


def main():
    real_data.verify_frozen()
    rules = ROOT / "REAL_DATA_RULES.md"
    if not rules.exists():
        raise SystemExit("REAL_DATA_RULES.md (the approved rules) is missing")
    day, option = check_rules(rules.read_text())
    for path in (real_data.LOCK, real_data.RESULT, real_data.ATTEMPTS, real_data.PARTIAL):
        if path.exists():
            raise SystemExit(f"{path.name} already exists")
    lines = [f"{hashlib.sha256((ROOT / name).read_bytes()).hexdigest()}  {name}" for name in real_data.LOCKED]
    real_data.LOCK.write_text("\n".join(lines) + "\n")
    real_data.LOCK.chmod(0o444)
    real_data.require_lock()
    print(f"locked {len(lines)} files; rules approved {day}; counted checks {option}")


if __name__ == "__main__":
    main()
