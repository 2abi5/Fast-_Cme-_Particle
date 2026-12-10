"""Eligible new eruptions and their Solar Orbiter rows (C25X_RULES.md with amendment 1).

Reads from SOLER only: event ids, dates, flare time and longitude, observer, distance, Carrington longitude, CME link,
and, for L1 and STEREO-A rows only, whether a 25 MeV value with a peak time exists (rule E (iii)).  SolO 25 MeV fields
are read ONLY by solo_status(), which refuses unless called from stage 2 with the gate passed.
"""
from __future__ import annotations

import csv
import hashlib
import json
import math
import sys
from datetime import datetime, timedelta, timezone
from pathlib import Path

import numpy as np

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE.parent / "c25"))
sys.path.insert(0, str(HERE))
import c25_inputs as ci  # noqa: E402
import raw_products as rp  # noqa: E402

SOLER = HERE / "data" / "SOLER_SEP_catalogue.csv"
SOLER_SHA = "b9efefbddc69725df3d96aeffdc38873afa257af84d8999c578dd4e4e5096abc"
CMES = HERE / "data" / "SOLER_CME_catalogue.csv"
INV = HERE.parents[2] / "parker_multisc_inventory"
FLUX, PTIME = "p25MeV peak flux", "p25MeV peak time (HH:MM:SS)"
PREFIX = 'p25MeV peak flux prefix ("")'
OBS_NAME = {"L1": "L1 (SOHO/Wind)", "STA": "STEREO-A", "SolO": "SOLO"}


def _soler_rows():
    raw = SOLER.read_bytes()
    if hashlib.sha256(raw).hexdigest() != SOLER_SHA:
        raise SystemExit("SOLER file changed")
    return list(csv.DictReader(raw.decode("utf-8", "replace").splitlines()))


def _num(text):
    try:
        v = float(str(text).strip())
    except ValueError:
        return None
    return v if math.isfinite(v) else None


def _wrap(a):
    return (a + 180.0) % 360.0 - 180.0


def _cme_times():
    out = {}
    for r in csv.DictReader(CMES.open(encoding="utf-8", errors="replace")):
        for key in ("Start Time (Sun)", "Start Time (Observer)"):
            t = r.get(key, "").strip()
            if t:
                try:
                    out[r["CME_IDX"].strip()] = datetime.fromisoformat(t.replace("Z", "").replace(" ", "T")).replace(tzinfo=timezone.utc)
                    break
                except ValueError:
                    continue
    return out


def events():
    """SOLER events: anchor time, per-observer geometry, L1/STA event existence (no SolO 25 MeV field)."""
    cme_t = _cme_times()
    ev = {}
    for r in _soler_rows():
        e = ev.setdefault(r["event number"], {"rows": {}, "first": r})
        e["rows"][r["Observer"].strip()] = r
    out = {}
    for k, e in ev.items():
        r = e["first"]
        d, t = r["flare date (yyyy-mm-dd)"].strip(), r["flare time (HH:MM:SS)"].strip()
        anchor, source = None, None
        parts = [p for p in t.split(":") if p.strip().isdigit()] if t else []
        if d and len(parts) >= 2:
            hh, mm = int(parts[0]), int(parts[1])
            ss = int(parts[2]) if len(parts) > 2 else 0
            anchor = datetime.fromisoformat(d).replace(hour=hh, minute=mm, second=ss, tzinfo=timezone.utc)
            source = "flare"
        else:
            cme = r["CME_IDX"].strip()
            if cme and cme in cme_t:
                anchor, source = cme_t[cme], "CME"
        start = datetime.fromisoformat(r["Event start date (yyyy-mm-dd)"].strip()).replace(tzinfo=timezone.utc)
        geo = {}
        for name, label in OBS_NAME.items():
            row = e["rows"].get(label)
            geo[name] = None if row is None else {"r": _num(row["S/C distance (au)"]), "carr": _num(row["S/C Carrington longitude (deg)"])}
        has_event = {}
        for name in ("L1", "STA"):
            row = e["rows"].get(OBS_NAME[name])
            has_event[name] = bool(row is not None and _num(row[FLUX]) is not None and row[PTIME].strip())
        out[k] = {"anchor": anchor, "anchor_source": source, "start": start, "geo": geo, "l1_sta_event": has_event}
    return out


def serpentine_times():
    return [datetime.fromisoformat(r["anchor_utc"]).replace(tzinfo=timezone.utc)
            for r in csv.DictReader((INV / "data" / "serpentine_observers.csv").open()) if r["observer"] == "L1"]


def eligible():
    """Rules items 1-3: new events (not within 26 h of a SERPENTINE event), matched to v2 eruptions within 3 h on the
    anchor (closest first, one to one), detected at L1 and STA in the primary catalog, with SOLER events at L1 and STA."""
    ev = events()
    serp = serpentine_times()
    new = {k: v for k, v in ev.items() if not any(abs(v["start"] - s) <= timedelta(hours=26) or
                                                   (v["anchor"] and abs(v["anchor"] - s) <= timedelta(hours=26)) for s in serp)}
    prim, det, l1_lon, l1_wind = {}, {}, {}, {}
    for o in csv.DictReader((INV / "observations.csv").open()):
        if o["catalog"] == "primary":
            prim.setdefault(o["event"], datetime.fromisoformat(o["anchor_utc"]).replace(tzinfo=timezone.utc))
            det.setdefault(o["event"], {})[o["observer"]] = o["detected"]
            if o["observer"] == "L1":
                l1_lon[o["event"]] = _num(o["rel_lon_deg"])
                l1_wind[o["event"]] = o["wind_km_s"]
    pairs = sorted((abs(v["anchor"] - p), k, n) for k, v in new.items() if v["anchor"] for n, p in prim.items()
                   if abs(v["anchor"] - p) <= timedelta(hours=3))
    match, used = {}, set()
    for _, k, n in pairs:
        if k not in match and n not in used:
            match[k] = n
            used.add(n)
    geo, _, _ = ci.primary()
    in_sample = set(geo["name"])
    counts = {"soler_events": len(ev), "new_events": len(new), "new_with_anchor": sum(v["anchor"] is not None for v in new.values()),
              "matched": len(match), "in_v2_sample": 0, "primary_L1_and_STA": 0, "eligible": 0}
    out = {}
    for k, n in match.items():
        if n not in in_sample:
            continue
        counts["in_v2_sample"] += 1
        if not (det.get(n, {}).get("L1") == "yes" and det.get(n, {}).get("STA") == "yes"):
            continue
        counts["primary_L1_and_STA"] += 1
        if not all(new[k]["l1_sta_event"].values()):
            continue
        counts["eligible"] += 1
        out[k] = {"name": n, "anchor": new[k]["anchor"], "anchor_source": new[k]["anchor_source"], "geo": new[k]["geo"],
                  "L_L1": l1_lon.get(n), "l1_wind": l1_wind.get(n)}
    return out, counts


def solo_rows(eligible_map):
    """Geometry, coverage and background of the SolO row of each eligible eruption (no SolO 25 MeV field read)."""
    import model as v2
    tables, speeds = rp_space()
    rows = []
    for k, e in eligible_map.items():
        g, l1 = e["geo"].get("SolO"), e["geo"].get("L1")
        if g is None or l1 is None or g["r"] is None or g["carr"] is None or l1["carr"] is None or e["L_L1"] is None:
            continue
        rel = float(_wrap(e["L_L1"] - _wrap(g["carr"] - l1["carr"])))
        own = ci.wind_before(speeds, e["anchor"].replace(tzinfo=None))
        wind, measured = ci._wind({"wind_km_s": "" if own is None else own}, e["l1_wind"])
        cov = rp.coverage("SolO", e["anchor"])
        bg = rp.background("SolO", e["anchor"])
        rows.append({"soler_event": k, "name": e["name"], "anchor": e["anchor"].isoformat(), "anchor_source": e["anchor_source"],
                     "L": rel, "r": g["r"], "wind": wind, "measured_wind": measured,
                     "shift": float(v2.footpoint_shift(g["r"], wind)), "coverage": cov, "had_data": cov >= rp.COVER_SHARE,
                     "background": bg})
    return rows


def rp_space():
    _, speeds = ci._space("solo", "ProtonSpeed")
    return None, speeds


def solo_status(rows, allowed):
    """Stage 2 only: SOLER SolO status and value per row (rules item 5)."""
    if allowed is not True:
        raise SystemExit("SOLER SolO values may be read only in stage 2 after the power check passed")
    by = {}
    for r in _soler_rows():
        if r["Observer"].strip() == OBS_NAME["SolO"]:
            by[r["event number"]] = r
    out = []
    for row in rows:
        s = by[row["soler_event"]]
        v, t, pre = _num(s[FLUX]), s[PTIME].strip(), s[PREFIX].strip().strip('"')
        if v is not None and v > 0 and t:
            out.append({"status": "detection", "value": v, "lower_limit": pre in (">=", "=>")})
        elif v is None and not t:
            out.append({"status": "non-detection" if row["had_data"] and np.isfinite(row["background"]) and row["background"] > 0
                        else "missing", "value": None, "lower_limit": False})
        else:
            out.append({"status": "unclear", "value": v, "lower_limit": False})
    return out
