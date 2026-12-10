#!/usr/bin/env python
"""First use of the real peak ~25 MeV proton intensities.  Rules: REAL_DATA_RULES.md.

    python -I real_data.py check   formats, flags and counts only: no intensity is returned, printed or saved
    python -I real_data.py run     the primary fit and its checks, once; refuses unless rules and code are locked

The estimator is the frozen one (model.py and gate.py, hashes in code.sha256).
This file only reads the catalog, chooses rows, sets the intensity unit and, for
the checks, the detection limits.
"""

from __future__ import annotations

import contextlib
import csv
import hashlib
import importlib.util
import io
import json
import math
import platform
import re
import sys
import time
import urllib.request
from collections import Counter
from datetime import datetime, timedelta, timezone
from pathlib import Path

import numpy as np
import scipy
import torch

ROOT = Path(__file__).resolve().parent
sys.path.insert(0, str(ROOT))
import gate  # noqa: E402  frozen; it imports the frozen model
import model  # noqa: E402

if Path(gate.__file__).resolve().parent != ROOT or Path(model.__file__).resolve().parent != ROOT:
    raise ImportError("a different gate.py or model.py was imported")

INVENTORY = ROOT.parents[2] / "parker_multisc_inventory"
SOURCE = "https://dataverse.harvard.edu/api/access/datafile/10809341"
SOURCE_SHA256 = "476afd99ba678bb5556d991a5f2507dbe2c1295fc2a8f072bbe15f702c1e6b6d"
COLUMN = {"STB": 3, "L1": 5, "STA": 7}  # peak ~25 MeV proton intensity, (MeV s cm^2 sr)^-1
UNIT = 1e-3  # intensities enter as ln(I / UNIT): keeps a0 inside its bounds (rules, section 3)
STARTS = (-1.0, -0.5, 0.0, 0.5, 1.0)  # equivalent unit offsets; the fit with the lowest finite loss is kept
LATE = 2015  # R1: separate limits for 2009-2014 and for 2015 onward
SPLIT = 2018  # R5: 2009-2017 against 2018-2023
RAISE = 0.05  # R2: share of each spacecraft's weakest detections turned into non-detections
R4 = ("R4 without L1", "R4 without STEREO-A", "R4 without STEREO-B")
R5 = ("R5 2009-2017", "R5 2018-2023")
COUNTING = {"R1-R3": ("R1", "R2", "R3"), "R1-R5": ("R1", "R2", "R3") + R4 + R5}
COUNTED = COUNTING["R1-R3"]  # the owner's choice, recorded in REAL_DATA_RULES.md
# Bounds that are harmless: the three lower bounds mean "none", and an outlier share on its upper
# bound is a ridge between the two noise terms (538 of 6,000 confirmation fits ended there with
# unchanged accuracy).  A fit that ends on any other bound is not interpreted.
HARMLESS = (("log_centre_sd", "low"), ("log_width_sd", "low"), ("outlier_share", "low"), ("outlier_share", "high"))
MIN_FREE_GPU_BYTES = 10e9
LOCK = ROOT / "REAL_DATA_LOCK.sha256"
RESULT = ROOT / "real_result.json"
PARTIAL = ROOT / "real_partial.jsonl"
ATTEMPTS = ROOT / "REAL_DATA_ATTEMPTS.log"
LOCKED = ("REAL_DATA_RULES.md", "real_data.py", "test_real.py", "sim_checks.py", "model.py", "gate.py", "code.sha256",
          "../model.py", "../../rows.npz", "../../../parker_multisc_inventory/data/richardson_2009_2023.csv",
          "../../../parker_multisc_inventory/scripts/fetch.py")
DEVICE = torch.device("cuda:0" if torch.cuda.is_available() else "cpu")
_VALUE = re.compile(r"(>\s*)?(\d+(?:\.\d*)?|\.\d+)")


# ---------------------------------------------------------------- reading the catalog

def parse_cell(text, keep_value):
    """(status, value, kind) for one intensity cell, following the catalog's own notes.

    '...'      not detected above about 1e-4 (MeV s cm^2 sr)^-1  -> ('no', None, 'not detected')
    'x'        a peak intensity, x > 0                           -> ('yes', x, 'value')
    '> x'      a lower limit, x > 0                              -> ('yes', x, 'lower limit')
    x <= 0     not a valid peak intensity                        -> ('unknown', None, 'non-positive')
    otherwise  e.g. BG (elevated background) or DG               -> ('unknown', None, 'other')
    With keep_value False the number is dropped here, in the same step."""
    cell = text.strip()
    if cell in ("...", "…"):
        return "no", None, "not detected"
    match = _VALUE.fullmatch(cell)
    if match:
        number = float(match[2])
        if not number > 0:
            return "unknown", None, "non-positive"
        return "yes", (number if keep_value else None), ("lower limit" if match[1] else "value")
    return "unknown", None, "other"


def verify_frozen(root=ROOT):
    """The estimator and its inputs must still be the confirmed versions listed in code.sha256."""
    expected = (root / "code.sha256").read_text().split()
    for digest, name in zip(expected[::2], expected[1::2]):
        path = root / name
        if not path.exists() or hashlib.sha256(path.read_bytes()).hexdigest() != digest:
            raise SystemExit(f"{name} is not the confirmed version")


def lock_digest():
    return hashlib.sha256(LOCK.read_bytes()).hexdigest()


def require_lock():
    """Real intensities may be read only after the approved rules and this code are locked."""
    verify_frozen()
    if not LOCK.exists():
        raise SystemExit(f"{LOCK.name} is missing: the real intensities stay closed")
    listed = {}
    for line in LOCK.read_text().splitlines():
        digest, name = line.split(maxsplit=1)
        listed[name.strip()] = digest
    missing = [name for name in LOCKED if name not in listed]
    if missing:
        raise SystemExit(f"not locked: {missing}")
    for name, digest in listed.items():
        if not (ROOT / name).exists():
            raise SystemExit(f"{name} is missing")
        if hashlib.sha256((ROOT / name).read_bytes()).hexdigest() != digest:
            raise SystemExit(f"{name} changed after it was locked")


def _inventory():
    """The inventory's own catalog helpers: time parsing and the 2009-2023 range."""
    spec = importlib.util.spec_from_file_location("inventory_fetch", INVENTORY / "scripts/fetch.py")
    module = importlib.util.module_from_spec(spec)
    saved, sys.argv = sys.argv, ["x", str(INVENTORY)]
    try:
        spec.loader.exec_module(module)
    finally:
        sys.argv = saved
    return module


def read_catalog(keep_values=False):
    """Parsed intensity cells keyed by (event name, observer), events numbered as in the inventory,
    and where the file came from."""
    if keep_values:
        require_lock()
    helpers = _inventory()
    request = urllib.request.Request(SOURCE, headers={"User-Agent": "research-check"})
    raw = urllib.request.urlopen(request, timeout=300).read()
    info = {"source": SOURCE, "sha256": hashlib.sha256(raw).hexdigest(),
            "retrieved_utc": datetime.now(timezone.utc).isoformat(timespec="seconds")}
    if info["sha256"] != SOURCE_SHA256:
        raise SystemExit("the catalog file differs from the one the sample was built from")
    table = list(csv.reader(io.StringIO(raw.decode("utf-8", "replace")), delimiter="\t"))[1:]
    del raw
    saved = list(csv.DictReader((INVENTORY / "data/richardson_2009_2023.csv").open()))
    cells, index = {}, 0
    for row in table:
        start = helpers.parse_catalog_time(row[0])
        if start is None:
            onset = helpers.parse_catalog_time(row[1])
            if onset is None:
                continue
            start = onset - timedelta(hours=2)
        if helpers.LOW <= start < helpers.HIGH:
            if start.isoformat() != saved[index]["solar_event_utc"]:
                raise SystemExit("catalog rows are not in the inventory's order")
            for observer, column in COLUMN.items():
                cells[f"R{index:04d}", observer] = parse_cell(row[column], keep_values)
            index += 1
    if index != len(saved):
        raise SystemExit("catalog rows do not match the inventory")
    return cells, info


def analysis_rows():
    """The rows gate.geometry() uses, in its order."""
    z = np.load(ROOT.parents[1] / "rows.npz")
    known = z["eruption"][:, 3] == 0
    return {"event": z["event"][known], "observer": z["observer"][known], "year": z["year"][known],
            "flag": z["y"][known] > 0.5}


def location_doubt(events):
    """True for eruptions whose location the catalog marks with D (from the CME direction in DONKI) or ?."""
    saved = list(csv.DictReader((INVENTORY / "data/richardson_2009_2023.csv").open()))
    marked = {f"R{i:04d}" for i, row in enumerate(saved) if any(row[f"{o}_flag"] for o in COLUMN)}
    return np.array([e in marked for e in events])


def detections(cells, rows):
    """Detection status of every analysis row.  Stops unless each one is a detection or a
    non-detection that agrees with the saved flag."""
    status = np.array([cells[e, o][0] for e, o in zip(rows["event"], rows["observer"])])
    bad = int(np.sum(~np.isin(status, ("yes", "no")) | ((status == "yes") != rows["flag"])))
    if bad:
        raise SystemExit(f"{bad} analysis rows disagree with the saved flags: stop")
    return status == "yes"


def log_intensities(cells, rows, detected):
    """ln(I / UNIT) for detections (0 elsewhere), and which detections are lower limits."""
    y, lower = np.zeros(detected.size), np.zeros(detected.size, bool)
    for i, (event, observer) in enumerate(zip(rows["event"], rows["observer"])):
        if detected[i]:
            _, value, kind = cells[event, observer]
            if value is None or not value > 0:
                raise SystemExit("a detection without a positive value")
            y[i], lower[i] = math.log(value / UNIT), kind == "lower limit"
    return y, lower


# ---------------------------------------------------------------- the analyses

def subset(geo, y, detected, keep, relabel=None):
    """Rows `keep`, then without eruptions left with no detection (the selection correction conditions
    on at least one).  z keeps the full-sample scaling, as gate.simulate() does."""
    keep = np.asarray(keep, bool).copy()
    hit = np.zeros(geo["n_events"], bool)
    np.logical_or.at(hit, geo["event"][keep], detected[keep])
    keep &= hit[geo["event"]]
    names, renumbered = np.unique(geo["event"][keep], return_inverse=True)
    out = {k: geo[k][keep] for k in ("speed", "L", "shift", "craft")}
    if relabel is not None:
        out["craft"] = np.asarray(relabel)[out["craft"]]
    out.update(event=renumbered, n_events=names.size, z=geo["z"][names])
    return out, y[keep], detected[keep], keep


def group_limits(y, detected, craft, group):
    """Weakest detection of each (spacecraft, group), minus 1e-9 as in gate.tensors(); a group
    without a detection keeps its spacecraft's limit."""
    limits = gate.estimated_limits(y, detected, craft).astype(float)
    for c in np.unique(craft):
        for g in np.unique(group[craft == c]):
            rows = (craft == c) & (group == g)
            if (detected & rows).any():
                limits[rows] = y[detected & rows].min()
    return limits - 1e-9


def raise_limits(y, detected, craft, share=RAISE):
    """On each spacecraft with n detections, its k = floor(share * n) weakest detections, and every detection
    tied with the k-th weakest, become non-detections.  At least k change, so ties cannot empty the check.
    Returns the new flags and how many changed on each spacecraft."""
    out, changed = detected.copy(), {}
    for c in np.unique(craft):
        values = np.sort(y[detected & (craft == c)])
        k = int(math.floor(share * values.size))
        if k:
            out[(craft == c) & detected & (y <= values[k - 1])] = False
        changed[int(c)] = int((detected & ~out & (craft == c)).sum())
    return out, changed


def analyses(geo, y, detected, years, doubt, lower=None, with_r2=True):
    """Every analysis in the rules, in order; the first is the primary.  R2 needs the values, so check
    mode leaves it out (with_r2=False)."""
    everything = np.ones(y.size, bool)
    raised, changed = raise_limits(y, detected, geo["craft"]) if with_r2 else (None, None)
    plan = {"primary": (everything, detected, None, None, False),
            "R1": (everything, detected, None, years >= LATE, False),
            "R2": (everything, raised, None, None, False),
            "R3": (~doubt, detected, None, None, False),
            "R4 without L1": (geo["craft"] != 0, detected, (0, 0, 1), None, False),
            "R4 without STEREO-A": (geo["craft"] != 1, detected, None, None, False),
            "R4 without STEREO-B": (geo["craft"] != 2, detected, None, None, False),
            "R5 2009-2017": (years < SPLIT, detected, None, None, False),
            "R5 2018-2023": (years >= SPLIT, detected, None, None, False),
            "detection only": (everything, detected, None, None, True)}
    if not with_r2:
        del plan["R2"]
    if lower is not None:
        marked = np.zeros(geo["n_events"], bool)
        np.logical_or.at(marked, geo["event"], lower)
        plan["R6 without lower limits"] = (~marked[geo["event"]], detected, None, None, False)
    out = {}
    for name, (keep, flags, relabel, groups, only) in plan.items():
        part, part_y, part_detected, mask = subset(geo, y, flags, keep, relabel)
        out[name] = {"geo": part, "y": part_y, "detected": part_detected,
                     "groups": None if groups is None else groups[mask], "detection_only": only,
                     "note": {"changed_per_spacecraft": changed} if name == "R2" else None}
    return out


@contextlib.contextmanager
def only_detections():
    """Inside this block the frozen likelihood uses detected or not, never the value: each detection
    contributes P(above its limit) instead of the density at its value."""
    original = model.noise_terms

    def above(residual, limit_residual, tau, share):
        _, below = original(residual, limit_residual, tau, share)
        wide = model.OUTLIER_WIDTH * tau
        up = torch.logaddexp(torch.log1p(-share) + torch.special.log_ndtr(-limit_residual / tau),
                             torch.log(share) + torch.special.log_ndtr(-limit_residual / wide))
        return up, below

    model.noise_terms = above
    try:
        yield
    finally:
        model.noise_terms = original


def estimator_inputs(inputs, shift=0.0):
    """What the frozen estimator sees, with ln intensities shifted by `shift` (an equivalent unit)."""
    y = inputs["y"] + shift
    data = gate.tensors(inputs["geo"], y, inputs["detected"])
    if inputs["groups"] is not None:
        data["limit"] = torch.tensor(group_limits(y, inputs["detected"], inputs["geo"]["craft"], inputs["groups"]),
                                     dtype=torch.float64)
    return model.on_device(data, gate.integration_grid(), DEVICE)


def bounds_reached(fitted):
    """(bounds that make a fit uninterpretable, harmless bounds), as 'name (low|high)'."""
    problem, harmless = [], []
    for name, value, (lo, hi) in zip(model.NAMES, fitted, model.BOUNDS):
        side = "low" if value <= lo + 1e-6 else "high" if value >= hi - 1e-6 else None
        if side:
            (harmless if (name, side) in HARMLESS else problem).append(f"{name} ({side})")
    return problem, harmless


def fit_one(inputs, shift=0.0):
    """The frozen two-stage fit from one starting unit.  theta is returned in the UNIT frame."""
    data, fine = estimator_inputs(inputs, shift)
    rough = tuple(g.to(DEVICE) for g in gate.start_grid())
    with only_detections() if inputs["detection_only"] else contextlib.nullcontext():
        result = model.fit_two_stage(data, rough, fine)
    problem, harmless = bounds_reached(result["theta"])
    theta = result["theta"].copy()
    theta[0] -= shift
    return {"theta": theta, "se": result["se"], "loss": result["loss"], "converged": result["converged"],
            "at_bound": problem, "harmless_bounds": harmless, "shift": shift}


def fit_best(inputs, starts=STARTS):
    """The frozen fit from each equivalent unit; the lowest finite loss is kept (the same maximum likelihood
    estimate, found more reliably)."""
    tries = [fit_one(inputs, shift) for shift in starts]
    best = min(tries, key=lambda t: t["loss"] if math.isfinite(t["loss"]) else math.inf)
    s1, se = float(best["theta"][3]), float(best["se"][3])
    return {"s1": s1, "se": se, "low": s1 - 1.96 * se, "high": s1 + 1.96 * se,
            "declared": bool(np.isfinite(se) and se > 0 and abs(s1 / se) > 1.96),
            "converged": bool(best["converged"] and math.isfinite(best["loss"])), "at_bound": best["at_bound"],
            "harmless_bounds": best["harmless_bounds"], "theta": best["theta"].tolist(), "se_all": best["se"].tolist(),
            "loss": best["loss"], "chosen_shift": best["shift"], "error": None,
            "starts": [{"shift": t["shift"], "loss": t["loss"], "s1": float(t["theta"][3])} for t in tries],
            "eruptions": int(inputs["geo"]["n_events"]), "rows": int(inputs["y"].size),
            "detections": int(inputs["detected"].sum())}


def detection_shares(theta, data, grid):
    """P(detected | the eruption is in the sample) for every row, from the fitted model."""
    captured, original = {}, model.noise_terms

    def spy(residual, limit_residual, tau, share):
        density, below = original(residual, limit_residual, tau, share)
        captured["below"] = below
        return density, below

    model.noise_terms = spy
    try:
        with torch.no_grad():
            model.event_log_likelihood(torch.as_tensor(theta, dtype=torch.float64, device=grid[0].device), data, grid)
    finally:
        model.noise_terms = original
    below, log_w = captured["below"], grid[3]
    seen = -torch.expm1(torch.logsumexp(below + log_w, dim=1))
    index = data["event"].unsqueeze(1).expand(-1, below.shape[1])
    none = torch.zeros(int(data["n_events"]), below.shape[1], dtype=torch.float64, device=below.device).scatter_add(0, index, below)
    any_seen = -torch.expm1(torch.logsumexp(none + log_w, dim=1))
    return (seen / any_seen[data["event"]]).cpu().numpy()


def fit_check(theta, inputs):
    """Observed against predicted detection share, by speed third and by distance from the footpoint."""
    data, fine = estimator_inputs(inputs)
    predicted = detection_shares(theta, data, fine)
    geo, observed = inputs["geo"], inputs["detected"]
    cuts = np.quantile(geo["z"], [1 / 3, 2 / 3])
    third = np.digitize(geo["z"][geo["event"]], cuts)
    distance = np.abs((geo["shift"] - geo["L"] - model.OFFSET - 20.0 * theta[4] + 180.0) % 360.0 - 180.0)
    band = np.digitize(distance, [45.0, 90.0, 135.0])
    table = []
    for by, groups, names in (("speed third", third, ("slow", "middle", "fast")),
                              ("degrees from footpoint", band, ("0-45", "45-90", "90-135", "135-180"))):
        for g, name in enumerate(names):
            m = groups == g
            table.append({"by": by, "group": name, "rows": int(m.sum()),
                          "observed": float(observed[m].mean()) if m.any() else None,
                          "predicted": float(predicted[m].mean()) if m.any() else None})
    return table


def width_ratio(result, geo):
    """Implied width ratio between the fastest and the slowest third of eruptions."""
    cuts = np.quantile(geo["z"], [1 / 3, 2 / 3])
    gap = float(geo["z"][geo["z"] > cuts[1]].mean() - geo["z"][geo["z"] <= cuts[0]].mean())
    return {"z_gap": gap, "ratio": math.exp(result["s1"] * gap), "low": math.exp(result["low"] * gap),
            "high": math.exp(result["high"] * gap)}


def interpretable(result):
    """Converged, no error, and on no bound other than the harmless ones."""
    return result.get("error") is None and bool(result["converged"]) and not result["at_bound"]


def verdict(results, counted=None):
    """The outcome table of REAL_DATA_RULES.md, section 4 (rows are mutually exclusive, checked in order)."""
    counted = COUNTED if counted is None else counted
    primary = results["primary"]
    if not interpretable(primary):
        return "not interpretable: the primary fit did not converge or ended on a bound"
    if not primary["declared"]:
        return "not declared: no clear width change; the interval is the result"
    broken = [k for k in counted if not interpretable(results[k])]
    if broken:
        return f"declared, but a counted check is not interpretable ({', '.join(broken)}): whether it holds is not known"
    sign = math.copysign(1.0, primary["s1"])
    disagree = [k for k in counted if not (results[k]["declared"] and math.copysign(1.0, results[k]["s1"]) == sign)]
    if disagree:
        return f"declared, but a counted check disagrees ({', '.join(disagree)}): the result depends on analysis choices"
    if sign > 0:
        return "declared and holds, positive: in this sample and under this model, fitted width rises with CME speed"
    return "declared and holds, negative: reported as unexpected, with no explanation claimed"


# ---------------------------------------------------------------- commands

def check():
    """Formats, flags and counts only."""
    cells, _ = read_catalog(keep_values=False)
    rows = analysis_rows()
    kinds = Counter(cells[e, o][2] for e, o in zip(rows["event"], rows["observer"]))
    print("catalog file unchanged (sha256 matches); analysis cases by kind:", dict(kinds))
    detected = detections(cells, rows)
    print("every analysis case agrees with the saved flags")
    lower = np.array([cells[e, o][2] == "lower limit" for e, o in zip(rows["event"], rows["observer"])])
    geo = gate.geometry()
    plan = analyses(geo, np.zeros(detected.size), detected, rows["year"], location_doubt(rows["event"]), lower,
                    with_r2=False)
    for name, inputs in plan.items():
        print(f"{name:24s} eruptions {inputs['geo']['n_events']:3d} | rows {inputs['y'].size:4d} | "
              f"detections {int(inputs['detected'].sum()):3d}")
    primary = plan["primary"]
    per_craft = {c: int(primary["detected"][primary["geo"]["craft"] == c].sum()) for c in range(3)}
    print("R2: at least floor(5%) of each spacecraft's detections change (L1, STEREO-A, STEREO-B):",
          {c: math.floor(RAISE * n) for c, n in per_craft.items()}, "; the exact counts need the values")


def _attempt(entry):
    entry = {"time_utc": datetime.now(timezone.utc).isoformat(timespec="seconds"), **entry}
    with ATTEMPTS.open("a") as handle:
        handle.write(json.dumps(entry) + "\n")


def _failed(error):
    return {"error": repr(error), "s1": math.nan, "se": math.nan, "low": math.nan, "high": math.nan,
            "declared": False, "converged": False, "at_bound": [], "harmless_bounds": []}


def run():
    require_lock()
    if RESULT.exists():
        raise SystemExit("the real-data analysis has already been run")
    digest = lock_digest()
    earlier = [json.loads(line) for line in ATTEMPTS.read_text().splitlines()] if ATTEMPTS.exists() else []
    if any(e["lock"] != digest for e in earlier):
        raise SystemExit("an earlier attempt read the values under a different lock: the owner must release it in "
                         "writing, and the change is reported as made after the values were read")
    if DEVICE.type == "cuda":
        free, _ = torch.cuda.mem_get_info(DEVICE)
        if free < MIN_FREE_GPU_BYTES:
            raise SystemExit(f"only {free / 1e9:.1f} GB free on {DEVICE}: choose another GPU before any value is read")
    _attempt({"event": "start, values about to be read", "lock": digest, "earlier_attempts": len(earlier)})
    started = time.time()
    cells, info = read_catalog(keep_values=True)
    rows = analysis_rows()
    detected = detections(cells, rows)
    y, lower = log_intensities(cells, rows, detected)
    del cells
    plan = analyses(gate.geometry(), y, detected, rows["year"], location_doubt(rows["event"]), lower)
    saved = {}
    if PARTIAL.exists():
        for line in PARTIAL.read_text().splitlines():
            entry = json.loads(line)
            if entry["lock"] == digest:
                saved[entry["name"]] = entry["result"]
    results = {}
    with PARTIAL.open("a") as handle:
        for name, inputs in plan.items():
            if name in saved:
                results[name] = saved[name]
                continue
            try:
                results[name] = fit_best(inputs)
            except Exception as error:  # noqa: BLE001  recorded; only the primary is allowed to stop the run
                if name == "primary":
                    _attempt({"event": "primary failed", "lock": digest, "error": repr(error)})
                    raise
                results[name] = _failed(error)
            handle.write(json.dumps({"lock": digest, "name": name, "result": results[name]}) + "\n")
            handle.flush()
    primary = results["primary"]
    try:
        checked = fit_check(np.array(primary["theta"]), plan["primary"])
    except Exception as error:  # noqa: BLE001
        checked = {"error": repr(error)}
    report = {"lock_sha256": digest, "catalog": info, "unit": UNIT, "starts": STARTS, "counted_checks": COUNTED,
              "results": results, "verdict": verdict(results),
              "width_ratio_fast_to_slow_third": width_ratio(primary, plan["primary"]["geo"]),
              "fit_check": checked, "lower_limits": int(lower.sum()), "r2": plan["R2"]["note"],
              "environment": {"python": platform.python_version(), "torch": torch.__version__,
                              "numpy": np.__version__, "scipy": scipy.__version__, "device": str(DEVICE),
                              "gpu": torch.cuda.get_device_name(DEVICE) if DEVICE.type == "cuda" else None},
              "seconds": time.time() - started}
    RESULT.write_text(json.dumps(report, indent=2))
    _attempt({"event": "done", "lock": digest})
    for name, r in results.items():
        print(f"{name:24s} s1 {r['s1']:+.4f} [{r['low']:+.4f}, {r['high']:+.4f}] declared {r['declared']} | "
              f"bound {r['at_bound']} | converged {r['converged']} | error {r.get('error')}")
    print(json.dumps({"verdict": report["verdict"], "width_ratio": report["width_ratio_fast_to_slow_third"]}, indent=1))


if __name__ == "__main__":
    {"check": check, "run": run}[sys.argv[1]]()
