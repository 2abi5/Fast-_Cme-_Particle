"""Inputs for model C25 (rules: C25_RULES.md, hashed).

The frozen v2 primary inputs (435 eruptions) plus Solar Orbiter (SolO) and Parker Solar Probe (PSP) rows
for the eligible eruptions (rule E).  Before stage 2 nothing here returns a SolO/PSP peak value or a SolO/PSP
detection status: `added_geometry` uses only positions, distances, wind and whether a value exists.
`added_values` (statuses and values) refuses to run unless real_c25.stage2_allowed() says so.
"""
from __future__ import annotations

import csv
import hashlib
import math
import re
import sys
from datetime import datetime, timedelta
from pathlib import Path

import numpy as np

HERE = Path(__file__).resolve().parent
ROOT = HERE.parents[1]  # parker_gate_transformer
INVENTORY = ROOT.parent / "parker_multisc_inventory"
sys.path.insert(0, str(HERE.parent / "v2"))
import gate  # noqa: E402  (frozen v2)
import model  # noqa: E402
import real_data  # noqa: E402

SERPENTINE = HERE / "data" / "sep-sc25.csv"
SERPENTINE_SHA256 = "76a1519a71153f8a5a0b2951327dd0acf85a12c4a5b08fc8a9f8be844be2f880"
WINDOW = (datetime(2020, 11, 29), datetime(2023, 5, 17))  # SERPENTINE coverage, 2020-11-29 to 2023-05-16
CRAFT = {"L1": 0, "STA": 1, "STB": 2, "SolO": 3, "PSP": 4}
ADDED = ("SolO", "PSP")
SPLIT = 2018
MATCH = timedelta(hours=3)
UNIT = real_data.UNIT
DEFAULT_WIND = 400.0
NO_EVENT = re.compile(r"^\s*no event", re.I)


# ---------------------------------------------------------------- the frozen primary inputs

def primary():
    """(geo, y, detected) exactly as the v2 primary analysis, plus per-row r and observer, and per-eruption
    name (R####), year and late flag."""
    values = np.load(ROOT / "ml_venue" / "real_values.npz")
    rows = real_data.analysis_rows()
    z = np.load(ROOT / "rows.npz")
    known = z["eruption"][:, 3] == 0
    if not (values["event"] == z["event"][known]).all():
        raise SystemExit("real_values.npz and rows.npz disagree")
    geo = gate.geometry()
    part, y, det, keep = real_data.subset(geo, values["y"], values["detected"], np.ones(values["y"].size, bool))
    names = np.unique(z["event"][known])
    kept = np.unique(geo["event"][keep])
    first = np.array([np.flatnonzero(geo["event"] == e)[0] for e in kept])
    out = dict(part)
    out["r"] = z["r"][known].astype(float)[keep]
    out["observer"] = z["observer"][known][keep]
    out["name"] = names[kept]
    out["year"] = rows["year"][first]
    out["late"] = out["year"] >= SPLIT
    return out, y, det


# ---------------------------------------------------------------- SERPENTINE and the inventory

def serpentine():
    raw = SERPENTINE.read_bytes()
    if hashlib.sha256(raw).hexdigest() != SERPENTINE_SHA256:
        raise SystemExit("sep-sc25.csv differs from the file named in the rules")
    return list(csv.DictReader(raw.decode("utf-8", "replace").splitlines()))


def _read(name):
    return list(csv.DictReader((INVENTORY / name).open()))


def observations():
    return _read("observations.csv")


def match():
    """SERPENTINE id -> primary eruption name, the inventory's rule (closest first, within 3 h, one to one)."""
    secondary = {}
    for row in _read("data/serpentine_observers.csv"):
        secondary.setdefault(row["event_id"], datetime.fromisoformat(row["anchor_utc"]))
    anchors = {}
    for o in observations():
        if o["catalog"] == "primary":
            anchors.setdefault(o["event"], datetime.fromisoformat(o["anchor_utc"]))
    pairs = sorted((abs(a - p), key, name) for key, a in secondary.items() for name, p in anchors.items() if abs(a - p) <= MATCH)
    out, used = {}, set()
    for _, key, name in pairs:
        if key not in out and name not in used:
            out[key] = name
            used.add(name)
    return out


def _numeric(text):
    try:
        v = float(text.strip())
    except ValueError:
        return False
    return math.isfinite(v) and v > 0


def has_value(entry, prefix):
    """Whether the 25 MeV peak field holds a usable number (rows without one are missing, rule 'Missing')."""
    return _numeric(entry[f"{prefix}_p25MeV_peak_flux"])


def _status(entry, prefix):
    """('detection' | 'non-detection' | 'missing', value or None, conflict flag), rules 'Row status'."""
    if not has_value(entry, prefix):
        return "missing", None, False
    value = float(entry[f"{prefix}_p25MeV_peak_flux"].strip())
    timed = bool(entry[f"{prefix}_p25MeV_peak_time"].strip())
    no_event = bool(NO_EVENT.match(entry[f"{prefix}_p25MeV_comments"]))
    conflict = (timed and no_event) or (not timed and not no_event)
    return ("detection" if timed and not no_event else "non-detection"), value, conflict


def eligible():
    """Rule E: in SERPENTINE, detected at L1 and STA in the primary catalog, and SERPENTINE records events at L1
    and STA (value with a peak time).  Uses L1/STA fields only.  Returns {name: SERPENTINE entry} and counts."""
    ids = match()
    detected = {}
    for o in observations():
        if o["catalog"] == "primary":
            detected.setdefault(o["event"], {})[o["observer"]] = o["detected"]
    out, counts = {}, {"in_serpentine": 0, "primary_both": 0, "serpentine_both": 0}
    for entry in serpentine():
        name = ids.get(next(iter(entry.values())))
        if name is None:
            continue
        counts["in_serpentine"] += 1
        both = detected.get(name, {}).get("L1") == "yes" and detected.get(name, {}).get("STA") == "yes"
        counts["primary_both"] += both
        own = all(_status(entry, p)[0] == "detection" for p in ("L1", "STA"))
        counts["serpentine_both"] += both and own
        if both and own:
            out[name] = entry
    return out, counts


def two_detection_window():
    """Primary eruptions in the SERPENTINE window detected at both L1 and STA (scenario M), with their anchors."""
    rows = {}
    for o in observations():
        if o["catalog"] == "primary":
            rows.setdefault(o["event"], []).append(o)
    out = {}
    for name, rs in rows.items():
        when = datetime.fromisoformat(rs[0]["anchor_utc"])
        seen = {r["observer"]: r["detected"] for r in rs}
        if WINDOW[0] <= when < WINDOW[1] and seen.get("L1") == "yes" and seen.get("STA") == "yes":
            out[name] = when
    return out


# ---------------------------------------------------------------- geometry of the added rows

def _wind(row, l1_wind):
    for value in (row.get("wind_km_s", ""), l1_wind):
        try:
            v = float(value)
        except (TypeError, ValueError):
            continue
        if math.isfinite(v) and v > 0:
            return v, value is not l1_wind
    return DEFAULT_WIND, False


def _l1_winds():
    return {o["event"]: o["wind_km_s"] for o in observations() if o["catalog"] == "primary" and o["observer"] == "L1"}


def added_geometry(geo, names=None):
    """Rows for SolO and PSP of the eligible eruptions (or of `names`), where SERPENTINE holds a value.
    Positions and r from the inventory merge; wind measured, else the eruption's L1 wind, else 400 km/s."""
    if names is None:
        entries, _ = eligible()
    else:
        entries = names
    index = {n: i for i, n in enumerate(geo["name"])}
    l1 = _l1_winds()
    found = {(o["event"], o["observer"]): o for o in observations() if o["catalog"] != "primary"}
    rows = []
    for name, entry in entries.items():
        if name not in index:
            raise SystemExit(f"{name} is not a v2 primary eruption")
        for craft in ADDED:
            o = found.get((name, craft))
            if o is None or not o["rel_lon_deg"] or not o["r_au"] or not has_value(entry, craft):
                continue
            wind, measured = _wind(o, l1.get(name))
            r = float(o["r_au"])
            rows.append({"name": name, "event": index[name], "craft": CRAFT[craft], "L": float(o["rel_lon_deg"]), "r": r,
                         "wind": wind, "measured_wind": measured, "shift": float(model.footpoint_shift(r, wind))})
    return _as_arrays(rows, geo)


def _as_arrays(rows, geo):
    out = {k: np.array([r[k] for r in rows]) for k in ("event", "craft", "L", "r", "wind", "shift", "measured_wind")}
    out["name"] = np.array([r["name"] for r in rows])
    out["speed"] = np.array([geo["speed"][np.flatnonzero(geo["event"] == e)[0]] for e in out["event"]]) if rows else np.zeros(0)
    out["event"] = out["event"].astype(int)
    out["craft"] = out["craft"].astype(int)
    return out


def _number(text):
    """The inventory's analyze.number: finite and above the -1e31 fill value, else None."""
    try:
        v = float(text)
    except (TypeError, ValueError):
        return None
    return v if math.isfinite(v) and v > -1e30 else None


def _space(name, speed_field):
    """Hourly (r, heliographic inertial longitude) and solar wind speed tables, as the inventory's load_space."""
    table, speed = {}, {}
    for row in _read(f"data/space_{name}.csv"):
        when = datetime.strptime(row["time"][:16], "%Y-%m-%dT%H:%M")
        r, lon, v = _number(row.get("radialDistance")), _number(row.get("heliographicLongitude")), _number(row.get(speed_field))
        if v is not None:
            speed[when] = v
        if r is not None and lon is not None and 0 < r < 2 and -360 <= lon <= 360:
            table[when] = (r, lon)
    return table, speed


def wind_before(series, anchor):
    """The inventory's design.wind_before: mean of valid hourly speeds in the 6 complete hours before the anchor."""
    top = anchor.replace(minute=0, second=0, microsecond=0)
    good = [v for v in (series.get(top - timedelta(hours=k)) for k in range(1, 7)) if v is not None and 0.0 < v < 2000.0]
    return float(np.mean(good)) if good else None


def _nearest(table, when, hours=240):
    top = when.replace(minute=0, second=0, microsecond=0)
    for k in range(hours + 1):
        for t in (top - timedelta(hours=k), top + timedelta(hours=k)):
            if t in table:
                return table[t]
    return None


def coho_geometry(geo, names):
    """Scenario M only: SolO/PSP rows for primary eruptions `names` ({name: anchor}) from the inventory's hourly
    COHO positions, L_craft = L_STA - wrap(lon_craft - lon_STA) (heliographic inertial longitudes)."""
    index = {n: i for i, n in enumerate(geo["name"])}
    sta, _ = _space("sta", "plasmaSpeed")
    tables = {"SolO": _space("solo", "ProtonSpeed"), "PSP": _space("psp", "ProtonSpeed")}
    l1 = _l1_winds()
    primary_rows = {(o["event"], o["observer"]): o for o in observations() if o["catalog"] == "primary"}
    rows = []
    for name, when in names.items():
        own = primary_rows.get((name, "STA"))
        here = _nearest(sta, when)
        if name not in index or own is None or not own["rel_lon_deg"] or here is None:
            continue
        for craft, (table, speeds) in tables.items():
            pos = _nearest(table, when)
            if pos is None:
                continue
            r, lon = pos
            rel = float((float(own["rel_lon_deg"]) - (((lon - here[1]) + 180.0) % 360.0 - 180.0) + 180.0) % 360.0 - 180.0)
            own_wind = wind_before(speeds, when)  # rules: measured wind first, as the inventory (ADDENDUM item 8)
            wind, measured = _wind({"wind_km_s": "" if own_wind is None else own_wind}, l1.get(name))
            rows.append({"name": name, "event": index[name], "craft": CRAFT[craft], "L": rel, "r": r, "wind": wind,
                         "measured_wind": measured, "shift": float(model.footpoint_shift(r, wind))})
    return _as_arrays(rows, geo)


# ---------------------------------------------------------------- stage 2 only

def one_detection():
    """SERPENTINE events with exactly one primary detection at L1 or STA (report-only check; selected on outcome)."""
    ids = match()
    detected = {}
    for o in observations():
        if o["catalog"] == "primary":
            detected.setdefault(o["event"], {})[o["observer"]] = o["detected"]
    out = {}
    for entry in serpentine():
        name = ids.get(next(iter(entry.values())))
        if name is not None and sum(detected.get(name, {}).get(p) == "yes" for p in ("L1", "STA")) == 1:
            out[name] = entry
    return out


def added_values(added, allowed, entries=None):
    """Statuses and ln values of the added rows (stage 2).  `allowed` must be real_c25.stage2_allowed()."""
    if allowed is not True:
        raise SystemExit("SolO/PSP values may be read only after the counted power check passed (rules, stage 2)")
    if entries is None:
        entries, _ = eligible()
    y = np.zeros(added["event"].size)
    detected = np.zeros(added["event"].size, bool)
    limit = np.full(added["event"].size, np.nan)
    conflicts, comments = [], []
    craft_name = {v: k for k, v in CRAFT.items()}
    for i, (name, craft) in enumerate(zip(added["name"], added["craft"])):
        entry = entries[name]
        prefix = craft_name[int(craft)]
        status, value, conflict = _status(entry, prefix)
        if status == "missing":
            raise SystemExit(f"{name} {prefix}: value vanished")
        ln = math.log(value / UNIT)
        if status == "detection":
            y[i], detected[i] = ln, True
        else:
            limit[i] = ln
        if conflict:
            conflicts.append(f"{name} {prefix}")
        comments.append(entry[f"{prefix}_p25MeV_comments"].strip())
    return {"y": y, "detected": detected, "limit": limit, "conflicts": conflicts, "comments": np.array(comments)}
