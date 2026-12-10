"""Fetch the DONKI CME analyses (cone-model fits) for 2009-01-01 .. 2023-12-31 in 60-day chunks.
Raw JSON is saved untouched, one file per chunk, with a sha256 manifest. Nothing is parsed here."""
import hashlib, json, sys, time, urllib.request
from datetime import date, timedelta
from pathlib import Path
OUT = Path(__file__).resolve().parent / "data" / "donki_raw"
URL = ("https://ccmc.gsfc.nasa.gov/DONKI/WS/get/CMEAnalysis?startDate={a}&endDate={b}"
       "&mostAccurateOnly=false&speed=0&halfAngle=0")
start, stop = date(2009, 1, 1), date(2023, 12, 31)
manifest = []
a = start
while a <= stop:
    b = min(a + timedelta(days=59), stop)
    name = f"donki_{a.isoformat()}_{b.isoformat()}.json"
    path = OUT / name
    for attempt in range(4):
        try:
            req = urllib.request.Request(URL.format(a=a.isoformat(), b=b.isoformat()),
                                         headers={"User-Agent": "research-inventory"})
            with urllib.request.urlopen(req, timeout=300) as r:
                raw = r.read()
            txt = raw.decode("utf-8", "replace")
            if txt.startswith("API Error"):
                raise RuntimeError(txt[:200])
            n = len(json.loads(txt)) if txt.strip() else 0
            path.write_bytes(raw)
            manifest.append({"file": name, "url": URL.format(a=a.isoformat(), b=b.isoformat()),
                             "retrieved_utc": time.strftime("%Y-%m-%dT%H:%M:%SZ", time.gmtime()),
                             "sha256": hashlib.sha256(raw).hexdigest(), "records": n})
            print(name, n, flush=True)
            break
        except Exception as e:
            print("retry", name, attempt, repr(e)[:160], flush=True)
            time.sleep(10 * (attempt + 1))
    else:
        manifest.append({"file": name, "error": "failed after 4 attempts"})
    time.sleep(1.5)
    a = b + timedelta(days=1)
(OUT / "MANIFEST.json").write_text(json.dumps(manifest, indent=1))
print("done; chunks:", len(manifest), "records:", sum(m.get("records", 0) for m in manifest))
