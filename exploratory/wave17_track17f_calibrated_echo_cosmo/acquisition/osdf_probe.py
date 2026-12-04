"""Range-probe every OSDF cache listed by the Pelican director for the O3a bulk files around GW190519_153544.

usage: python -I osdf_probe.py <servers.json> <out.jsonl>
Writes one JSON line per (cache, path) probe: HTTP code, bytes, first bytes (hex), seconds.
"""
import json
import subprocess
import sys
import time
from concurrent.futures import ThreadPoolExecutor

servers = json.load(open(sys.argv[1]))
servers = servers["caches"] if isinstance(servers, dict) else servers
caches = [s for s in servers if s.get("type", "").lower() == "cache"]
paths = []
for det in ("H1", "L1"):
    for start in (1242308608, 1242312704, 1242316800):
        paths.append(f"/gwdata/O3a/strain.4k/hdf.v1/{det}/1241513984/{det[0]}-{det}_GWOSC_O3a_4KHZ_R1-{start}-4096.hdf5")


def probe(args):
    cache, path = args
    url = (cache.get("url") or cache.get("webUrl")).rstrip("/") + path
    t0 = time.time()
    p = subprocess.run(["curl", "-sS", "-r", "0-15", "--max-time", "25", "-o", "-", "-w", "\n%{http_code}", url],
                       capture_output=True)
    out = p.stdout
    body, _, code = out.rpartition(b"\n")
    return {"cache": cache.get("name"), "url": url, "code": code.decode(errors="replace"),
            "head_hex": body[:16].hex(), "err": p.stderr.decode(errors="replace")[:160],
            "seconds": round(time.time() - t0, 2)}


jobs = [(c, p) for c in caches for p in paths]
with open(sys.argv[2], "w") as fh, ThreadPoolExecutor(max_workers=6) as ex:
    for r in ex.map(probe, jobs):
        fh.write(json.dumps(r) + "\n")
        fh.flush()
print("probes", len(jobs))
