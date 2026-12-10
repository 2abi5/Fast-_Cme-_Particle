"""Post-processing of the resolved-grid C25T fits into the schema the paper's generator reads.
No fit is re-run: every quantity below is a function of the stored theta, its standard errors and the registered
study constants, except the within-fit correlation matrix of the full fit, which is one sandwich evaluation at the
resolved grid.  Rules: C25TG_RULES.md."""
from __future__ import annotations

import json
import math
import sys
from pathlib import Path

import numpy as np

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE))
for d in ("v2", "c25", "c25t"):
    sys.path.insert(0, str(HERE.parent / d))
import run_c25tg as rg  # noqa: E402
RES = HERE.parents[1] / "paper_apj" / "results"
STORED = json.loads((RES / "c25t_c25t_real_result.json").read_text())
S = STORED["study"]


def main():
    rg.check()
    import torch
    import c25_inputs as ci
    import c25t_model as m
    import model as v2
    import real_c25t as rc
    dev = torch.device("cuda:0" if torch.cuda.is_available() else "cpu")
    ci.real_data.DEVICE = dev
    files = sorted(HERE.glob("rows_*.jsonl"))          # the fits keep the code hash they were written under
    rows = [json.loads(l) for f in files for l in f.read_text().splitlines() if not json.loads(l).get("error")]
    print("read", sum(1 for _ in rows), "fits from", [f.name for f in files], flush=True)
    best = {}
    for r in rows:
        b = best.get(r["variant"])
        if b is None or r["loss"] < b["loss"]:
            best[r["variant"]] = r
    gap = rc.study_gap()
    I = m.I

    def fields(r):
        th, se = np.array(r["theta"], float), np.array(r["se"], float)
        t0_low = bool(th[I["t0"]] <= m.BOUNDS[I["t0"]][0] + 1e-6) if hasattr(m, "BOUNDS") else False
        z_t = (float(th[I["t1"]] / se[I["t1"]]) if se[I["t1"]] > 0 and not t0_low else None)
        return {"valid": r["valid"], "s1_late": float(th[I["s1l"]]), "se_s1_late": float(se[I["s1l"]]),
                "z_s": (float(th[I["s1l"]] / se[I["s1l"]]) if se[I["s1l"]] > 0 else None),
                "t1": float(th[I["t1"]]), "se_t1": float(se[I["t1"]]), "z_t": z_t, "t0": float(th[I["t0"]]),
                "t0_low": t0_low, "W_deg": float(math.exp(th[I["log_W"]])), "a0_late": float(th[I["a0l"]]),
                "a1_late": float(th[I["a1l"]]), "s1_early": float(th[I["s1e"]]), "se_s1_early": float(se[I["s1e"]]),
                "alpha": float(th[I["alpha"]]), "sc_solo": float(th[I["sc_solo"]]), "sc_psp": float(th[I["sc_psp"]]),
                "loss": float(r["loss"]), "problem_bounds": r.get("problem_bounds") or [],
                "harmless_bounds": r.get("harmless_bounds") or [], "corr_real_key": None}

    out = {"label": "RESOLVED-GRID refit of the follow-up (C25T) on grid (45, 61, 45); the counted stage used "
                    "(23, 61, 45), whose quadrature error for this model is 3.2 in loss (ref stage, part A)",
           "rules_sha256": (HERE / "C25TG_RULES.sha256").read_text().split()[0], "code": rg.code_hash(),
           "study": S, "added_rows": STORED["added_rows"], "row_files": [f.name for f in files], "grid": {"nodes": list(rg.NODES), "radius": rg.RADIUS},
           "fits": {}}
    # the full fit's within-fit correlations, the one quantity not recoverable from theta and se
    corr = None
    try:
        geo, y, det = ci.primary()
        added = ci.added_geometry(geo)
        vals = ci.added_values(added, True)
        fr = best["full"]
        th = np.array(fr["theta"], float)
        for k in ("a0e", "a0l"):
            th[I[k]] += fr["shift"]
        data = m.build(geo, y, det, added, vals["y"], vals["detected"], vals["limit"], fr["shift"])
        fine = tuple(x.to(dev) for x in v2.even_grid(*rg.NODES, radius=rg.RADIUS))
        dd, ff = (m.on_device(data, fine, dev) if hasattr(m, "on_device") else (data, fine))
        cov = m.sandwich(torch.tensor(th, dtype=torch.float64, device=dev), dd, ff)
        cov = cov[0] if isinstance(cov, tuple) else cov
        cov = np.asarray(cov, float)
        idx = [I[k] for k in m.REAL_KEY]
        sub = cov[np.ix_(idx, idx)]
        sd = np.sqrt(np.clip(np.diag(sub), 1e-300, None))
        corr = (sub / np.outer(sd, sd)).tolist()
        print("within-fit correlations recomputed on the resolved grid", flush=True)
    except Exception as e:
        print("correlation matrix not recomputed:", repr(e)[:200], flush=True)
    for name, r in best.items():
        d = rc.describe(fields(r), S)
        d["starts"] = sorted((q["shift"], q["loss"], q["valid"]) for q in rows if q["variant"] == name)
        d["theta"] = r["theta"]
        if name == "full" and corr is not None:
            d["corr"] = corr
        out["fits"][name] = d
    full = out["fits"]["full"]
    cls = rc.classify({"valid": full["valid"], "z_s": full["z_s"], "z_t": full["z_t"]}, S)
    number, words = rc.statement(cls, full, S)
    out["primary"] = {"class": cls, "statement": number, "words": words,
                      "frozen_grid_class": STORED["primary"]["class"],
                      "frozen_grid_statement": STORED["primary"]["statement"],
                      "class_changed": cls != STORED["primary"]["class"]}
    out["corr_names"] = list(m.REAL_KEY)
    out["likelihood_ratio_vs_full"] = {k: 2.0 * (v["loss"] - full["loss"]) for k, v in out["fits"].items() if k != "full"}
    out["frozen_grid"] = {k: {"loss": v.get("loss"), "R_late": v.get("R_late"), "t1": v.get("t1"), "z_t": v.get("z_t")}
                          for k, v in STORED["fits"].items()}
    out["shares_by_band"] = STORED.get("shares_by_band")
    (HERE / "C25TG_REAL_RESULT.json").write_text(json.dumps(out, indent=2))
    print(json.dumps({"class": cls, "frozen": STORED["primary"]["class"], "statement": number, "words": words,
                      "R_late": full["R_late"], "R_late_95": full["R_late_95"], "t1": full["t1"], "t1_95": full["t1_95"],
                      "z_s": full["z_s"], "z_t": full["z_t"]}, indent=1))


if __name__ == "__main__":
    main()
