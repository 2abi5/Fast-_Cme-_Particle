#!/usr/bin/env python
"""Step 2 of C25TS_RULES.md: re-read the c25tg real fit against the G1 calibration.  No fit is run here.

    python -I post_c25ts.py            -> C25TS_RESULT.json (and C25TS_REREAD.json, the fits with G1 intervals)

Reads study_g1_confirm_summary.json (this stage's counted study) and ../c25tg/C25TG_REAL_RESULT.json (the
resolved-grid fits).  For every fit it recovers the standard errors from the stored estimates and z values
(se = estimate / z, which reproduces the stored intervals exactly), rebuilds the calibrated 95% intervals with
the G1 widening factors k_s and k_t, and classifies the fit with the G1 critical values c_s and c_t.  The
class of the full fit selects one of the four statements fixed in C25T_RULES.md; classify() and statement()
are imported from the stage that wrote them, so the wording and the qualifications are not re-implemented here.
"""
from __future__ import annotations

import hashlib
import json
import math
import sys
from pathlib import Path

HERE = Path(__file__).resolve().parent
C25T = HERE.parent / "c25t"
for d in ("v2", "c25", "c25t"):
    sys.path.insert(0, str(HERE.parent / d))
import real_c25t as rc  # noqa: E402  (classify, statement, PREFIX: the registered wording)

GAP = 2.192  # study_gap() = c25t_model.Z_GAP, the fixed mean-z gap between the fastest and slowest thirds
SUMMARY = HERE / "study_g1_confirm_summary.json"
REAL = HERE.parent / "c25tg" / "C25TG_REAL_RESULT.json"


def sha(p):
    return hashlib.sha256(Path(p).read_bytes()).hexdigest()


def check():
    if sha(HERE / "C25TS_RULES.md") != (HERE / "C25TS_RULES.sha256").read_text().split()[0]:
        raise SystemExit("C25TS_RULES.md does not match its hash: STOP")
    s = json.loads(SUMMARY.read_text())
    if s.get("code") != (HERE / "C25TS_CODE.sha256").read_text().split()[0]:
        raise SystemExit("the counted summary was not written by the locked code: STOP")
    if not s.get("complete") or s.get("phase") != "confirm":
        raise SystemExit("the counted study is not complete: STOP")
    return s


def intervals(f, s):
    """The fit's estimates with 95% intervals calibrated by the G1 widening factors."""
    out = {"valid": f["valid"], "z_s": f["z_s"], "z_t": f["z_t"], "c_s": s["c_s"], "c_t": s["c_t"],
           "s1_late": f["s1_late"], "t1": f["t1"], "t0": f.get("t0"), "t0_low": f.get("t0_low"),
           "W_deg": f.get("W_deg"), "loss": f.get("loss")}
    se_s = f["s1_late"] / f["z_s"] if f.get("z_s") else None
    if se_s is not None:
        lo, hi = f["s1_late"] - 1.96 * s["k_s"] * se_s, f["s1_late"] + 1.96 * s["k_s"] * se_s
        out.update(se_s1_late=se_s, s1_late_95=[lo, hi], R_late=math.exp(GAP * f["s1_late"]),
                   R_late_95=[math.exp(GAP * lo), math.exp(GAP * hi)])
    else:
        out.update(se_s1_late=None, s1_late_95=None, R_late=math.exp(GAP * f["s1_late"]), R_late_95=None)
    se_t = f["t1"] / f["z_t"] if f.get("z_t") else None
    out["se_t1"] = se_t
    out["t1_95"] = [f["t1"] - 1.96 * s["k_t"] * se_t, f["t1"] + 1.96 * s["k_t"] * se_t] if se_t else None
    return out


def main():
    s = check()
    real = json.loads(REAL.read_text())
    if real["grid"]["nodes"] != s["grid"]["nodes"]:
        raise SystemExit(f"grid mismatch: real {real['grid']['nodes']} against study {s['grid']['nodes']}: STOP")
    stop = bool(s.get("stop")) or not (s.get("S1_validity") and s.get("S2_bias"))
    out = {"label": "C25TS: the c25tg resolved-grid fits re-read against the G1 calibration (no fit run here)",
           "rules_sha256": sha(HERE / "C25TS_RULES.md"), "code": s["code"], "grid": real["grid"],
           "study": {k: s[k] for k in ("c_s", "c_t", "k_s", "k_t", "S1_validity", "S2_bias", "D1_core_power",
                                       "D2_far_power", "D3_far_not_read_as_core", "D4_core_not_read_as_far")},
           "coarse_study": real["study"], "stop": stop, "fits": {}}
    for name, f in real["fits"].items():
        if f.get("error") or not f.get("valid"):
            continue
        d = intervals(f, s)
        d["class"] = rc.classify({"valid": d["valid"], "z_s": d["z_s"], "z_t": d["z_t"]}, s)
        out["fits"][name] = d

    if stop:
        out["primary"] = {"class": None, "statement": None,
                          "words": "C25TS_RULES.md declaration 1: a stop rule failed on G1, so this stage "
                                   "reports a calibration only and makes no statement about the real fit."}
    else:
        full = out["fits"]["full"]
        cls = full["class"]
        number, words = rc.statement(cls, full, s)
        out["primary"] = {"class": cls, "statement": number, "words": words,
                          "coarse_class": real["primary"]["class"], "coarse_statement": real["primary"]["statement"]}
    (HERE / "C25TS_RESULT.json").write_text(json.dumps(out, indent=2))

    # the fits in the shape the paper's generator reads, so every quoted interval is the G1-calibrated one
    reread = dict(real)
    reread["label"] = ("RESOLVED-GRID refit (C25TG) re-read against the G1 calibration of stage C25TS; "
                       "estimates are c25tg's, intervals and classes are calibrated by the G1 study")
    reread["study"] = out["study"]
    reread["calibration"] = {"stage": "c25ts", "summary": SUMMARY.name, "code": s["code"],
                             "rules_sha256": out["rules_sha256"]}
    reread["coarse_study"] = real["study"]
    for name, d in out["fits"].items():
        reread["fits"][name].update({k: d[k] for k in ("s1_late_95", "R_late", "R_late_95", "t1_95", "c_s", "c_t")})
    reread["primary"] = out["primary"]
    (HERE / "C25TS_REREAD.json").write_text(json.dumps(reread, indent=2))

    print(json.dumps({"stop": stop, "S1": s.get("S1_validity"), "S2": s.get("S2_bias"),
                      "c_s": s["c_s"], "c_t": s["c_t"], "k_s": s["k_s"], "k_t": s["k_t"],
                      "D1_core_power": s.get("D1_core_power"), "D2_far_power": s.get("D2_far_power"),
                      "D3_far_not_read_as_core": s.get("D3_far_not_read_as_core"),
                      "D4_core_not_read_as_far": s.get("D4_core_not_read_as_far"),
                      "coarse": {"c_s": real["study"]["c_s"], "c_t": real["study"]["c_t"],
                                 "k_s": real["study"]["k_s"], "k_t": real["study"]["k_t"],
                                 "class": real["primary"]["class"]},
                      "new_class": out["primary"]["class"], "statement": out["primary"]["statement"]}, indent=1))
    print(out["primary"]["words"])


if __name__ == "__main__":
    main()
