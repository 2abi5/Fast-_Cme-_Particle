"""One practice data set on G1: does the re-run work, and how long does a fit take?"""
import json
import sys
import time

sys.path.insert(0, "/home/dmlab/Abinash/parker_gate_transformer/br_censored/c25ts")
import torch  # noqa: E402

import study_g1 as st  # noqa: E402

st._STATE["device"] = torch.device("cuda:3")
t0 = time.time()
g = st.fine_grid()
print(f"G1 nodes after the radius cut: {g[0].numel()} (coarse grid: see study_g1.summary)", flush=True)
row = st.one(("E3", 24902, 0))
print(json.dumps({k: row.get(k) for k in ("scenario", "seed", "replicate", "seconds", "error")}, indent=1), flush=True)
if row.get("error"):
    print(row.get("trace"))
    raise SystemExit(1)
f = row["c25t"]
print("valid", f["valid"], "s1_late", round(f["s1_late"], 4), "t1", round(f["t1"], 4),
      "z_s", f["z_s"], "z_t", f["z_t"], "wall", round(time.time() - t0, 1), "s", flush=True)
