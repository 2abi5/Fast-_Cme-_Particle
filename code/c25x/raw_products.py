"""Coverage and pre-event background for Solar Orbiter and Parker Solar Probe (C25X_RULES.md, item 6).

Band fluxes on the SERPENTINE channels: SolO EPD-HET H_Flux bins 19-24 (25.09-41.18 MeV, four sectors averaged),
PSP EPI-Hi HET A_H_Flux bins 8-9 (26.91-38.05 MeV).  Hourly averages of valid samples.
- background(t0): median hourly band flux in [t0 - 24 h, t0 - 1 h];
- coverage(t0): share of hours in [t0, t0 + 72 h] with a valid band value.
BLINDING: the event window is fetched only to build a validity mask; its values are dropped in memory and never
stored, returned or printed.  Pre-event windows may be cached (cache/), event windows never are.
"""
from __future__ import annotations

import csv
import hashlib
import io
import math
import time
import urllib.request
from datetime import datetime, timedelta, timezone
from pathlib import Path

import numpy as np

HERE = Path(__file__).resolve().parent
CACHE = HERE / "cache"
HAPI = "https://cdaweb.gsfc.nasa.gov/hapi/data"
SOLO_SETS = [f"SOLO_L2_EPD-HET-{s}-RATES@0" for s in ("SUN", "ASUN", "NORTH", "SOUTH")]
SOLO_EDGES = [25.09, 27.2, 29.44, 31.97, 34.88, 37.9, 41.18]   # bins 19-24 low edges and the upper edge
SOLO_BINS = list(range(19, 25))
PSP_SET = "PSP_ISOIS-EPIHI_L2-HET-RATES3600"
PSP_BINS = [8, 9]                                               # centers 29.3 and 34.9 MeV
PSP_EDGES = [26.91, math.sqrt(29.3 * 34.9), 38.05]              # geometric split of the 26.91-38.05 MeV band
FILL = -1e30
COVER_HOURS, COVER_SHARE = 72, 0.80
BG_FROM, BG_TO = -24, -1


def _iso(t):
    return t.astimezone(timezone.utc).strftime("%Y-%m-%dT%H:%M:%SZ")


def _get(dataset, parameter, start, stop, cache=True, tries=4):
    """HAPI CSV -> (times as datetime list, values array [n, bins]).  Cached only when cache=True."""
    key = hashlib.sha256(f"{dataset}|{parameter}|{_iso(start)}|{_iso(stop)}".encode()).hexdigest()[:24]
    path = CACHE / f"{key}.csv"
    text = None
    if cache and path.exists():
        text = path.read_text()
    if text is None:
        url = f"{HAPI}?id={dataset}&parameters={parameter}&time.min={_iso(start)}&time.max={_iso(stop)}&format=csv"
        for k in range(tries):
            try:
                req = urllib.request.Request(url, headers={"User-Agent": "research-check"})
                text = urllib.request.urlopen(req, timeout=300).read().decode("utf-8", "replace")
                break
            except Exception as e:  # network or 1201 no-data answers
                if "1201" in str(e) or (hasattr(e, "code") and getattr(e, "code", None) == 404):
                    text = ""
                    break
                if k == tries - 1:
                    raise
                time.sleep(5 * (k + 1))
        if cache:
            CACHE.mkdir(exist_ok=True)
            path.write_text(text)
    times, rows = [], []
    for row in csv.reader(io.StringIO(text)):
        if not row or not row[0][:4].isdigit():
            continue
        times.append(datetime.fromisoformat(row[0].replace("Z", "+00:00")))
        rows.append([float(x) if x not in ("", "NaN") else np.nan for x in row[1:]])
    return times, (np.array(rows, float) if rows else np.zeros((0, 0)))


def _band_solo(values):
    w = np.diff(SOLO_EDGES)
    v = values[:, SOLO_BINS]
    ok = np.all(np.isfinite(v) & (v > FILL), axis=1)
    out = np.where(ok, (np.where(ok[:, None], v, 0.0) * w).sum(1) / w.sum(), np.nan)
    return out


def _band_psp(values):
    w = np.diff(PSP_EDGES)
    v = values[:, PSP_BINS]
    ok = np.all(np.isfinite(v) & (v > FILL), axis=1)
    return np.where(ok, (np.where(ok[:, None], v, 0.0) * w).sum(1) / w.sum(), np.nan)


def _hourly(times, band, start, hours):
    """Mean of valid samples in each of `hours` hours from `start`."""
    out = np.full(hours, np.nan)
    if not times:
        return out
    idx = np.array([int((t - start).total_seconds() // 3600) for t in times])
    for h in range(hours):
        sel = (idx == h) & np.isfinite(band)
        if sel.any():
            out[h] = band[sel].mean()
    return out


def _series(craft, start, hours, cache):
    stop = start + timedelta(hours=hours)
    if craft == "SolO":
        per = []
        for ds in SOLO_SETS:
            t, v = _get(ds, "H_Flux", start, stop, cache=cache)
            per.append(_hourly(t, _band_solo(v) if v.size else np.array([]), start, hours) if t else np.full(hours, np.nan))
        stack = np.vstack(per)
        valid = np.isfinite(stack)
        return np.where(valid.any(0), np.nanmean(np.where(valid, stack, np.nan), axis=0), np.nan)
    t, v = _get(PSP_SET, "A_H_Flux", start, stop, cache=cache)
    return _hourly(t, _band_psp(v) if v.size else np.array([]), start, hours) if t else np.full(hours, np.nan)


PSP_BG_FROM = -72  # tool revision 1 (TOOL_REVISION.md): PSP counts are sparse at 25-40 MeV


def _psp_two_sides(start, hours, cache):
    stop = start + timedelta(hours=hours)
    per = []
    for par in ("A_H_Flux", "B_H_Flux"):
        t, v = _get(PSP_SET, par, start, stop, cache=cache)
        per.append(_hourly(t, _band_psp(v) if v.size else np.array([]), start, hours) if t else np.full(hours, np.nan))
    stack = np.vstack(per)
    valid = np.isfinite(stack)
    return np.where(valid.any(0), np.nanmean(np.where(valid, stack, np.nan), axis=0), np.nan)


def background(craft, t0):
    """SolO: median hourly band flux in [t0 - 24 h, t0 - 1 h] (as validated in v1).
    PSP (tool revision 1): mean hourly band flux in [t0 - 72 h, t0 - 1 h], A and B apertures averaged; 0 -> undefined.
    NaN if no valid hour (or, for PSP, no count at all)."""
    if craft == "PSP":
        start = t0 + timedelta(hours=PSP_BG_FROM)
        s = _psp_two_sides(start, BG_TO - PSP_BG_FROM, cache=True)
        if not np.isfinite(s).any():
            return float("nan")
        m = float(np.nanmean(s))
        return m if m > 0 else float("nan")
    start = t0 + timedelta(hours=BG_FROM)
    s = _series(craft, start, BG_TO - BG_FROM, cache=True)
    return float(np.nanmedian(s)) if np.isfinite(s).any() else float("nan")


def coverage(craft, t0):
    """Share of hours in [t0, t0 + 72 h] with a valid band value.  Values are dropped in memory (blinding)."""
    s = _series(craft, t0, COVER_HOURS, cache=False)
    share = float(np.isfinite(s).mean())
    del s
    return share


def had_data(craft, t0):
    return coverage(craft, t0) >= COVER_SHARE
