"""Try the gwosc Python client and gwpy fetch_open_data for the 4,096 s strain; record every outcome.

usage: python -I client_attempts.py <route: gwosc|gwpy> <out.json>
"""
import json
import socket
import sys
import time
import traceback

socket.setdefaulttimeout(60)
route, out = sys.argv[1], sys.argv[2]
EVENTS = {"GW150914": 1126259462.4, "GW190519_153544": 1242315362.3}
rec = []
for ev, gps in EVENTS.items():
    for det in ("H1", "L1"):
        t0 = time.time()
        entry = {"route": route, "event": ev, "detector": det, "utc": time.strftime("%Y-%m-%dT%H:%M:%SZ", time.gmtime())}
        try:
            if route == "gwosc":
                import gwosc
                from gwosc.locate import get_event_urls
                entry["client_version"] = gwosc.__version__
                urls = get_event_urls(ev, duration=4096, detector=det, sample_rate=4096, format="hdf5")
                entry["urls"] = urls
                entry["outcome"] = "urls_listed"
            else:
                import gwpy
                from gwpy.timeseries import TimeSeries
                entry["client_version"] = gwpy.__version__
                ts = TimeSeries.fetch_open_data(det, int(gps) - 2048, int(gps) + 2048, sample_rate=4096, cache=False, timeout=60)
                entry["outcome"] = f"fetched {len(ts)} samples"
        except Exception as exc:  # record the exact failure
            entry["outcome"] = "error"
            entry["error"] = f"{type(exc).__name__}: {str(exc)[:400]}"
            entry["trace_tail"] = traceback.format_exc().splitlines()[-3:]
        entry["seconds"] = round(time.time() - t0, 1)
        rec.append(entry)
        print(json.dumps({k: entry.get(k) for k in ("event", "detector", "outcome", "error", "seconds")}), flush=True)
json.dump(rec, open(out, "w"), indent=1)
