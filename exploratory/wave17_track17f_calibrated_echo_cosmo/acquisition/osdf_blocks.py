"""Map which byte blocks of the GW190519 O3a bulk files each OSDF cache can serve (16-byte range probes).

usage: python -I osdf_blocks.py <servers.json> <out.jsonl>
"""
import json
import subprocess
import sys
from concurrent.futures import ThreadPoolExecutor

servers = json.load(open(sys.argv[1]))
servers = servers["caches"] if isinstance(servers, dict) else servers
caches = [s for s in servers if s.get("type", "").lower() == "cache"]
P = "/gwdata/O3a/strain.4k/hdf.v1"
files = {"H1": f"{P}/H1/1241513984/H-H1_GWOSC_O3a_4KHZ_R1-1242312704-4096.hdf5",
         "L1": f"{P}/L1/1241513984/L-L1_GWOSC_O3a_4KHZ_R1-1242312704-4096.hdf5"}
BLOCK = 1 << 20  # probe every MiB
SIZE = 140 << 20


def probe(args):
    cache, det, off = args
    url = (cache.get("url") or cache.get("webUrl")).rstrip("/") + files[det]
    p = subprocess.run(["curl", "-sS", "-r", f"{off}-{off + 15}", "--max-time", "12", "-o", "/dev/null", "-w",
                        "%{http_code} %{size_download}", url], capture_output=True)
    code, size = (p.stdout.decode().split() + ["", ""])[:2]
    return {"cache": cache.get("name"), "det": det, "offset": off, "code": code, "size": size}


good = ["AMSTERDAM_ESNET_OSDF_CACHE", "SINGAPORE_INTERNET2_OSDF_CACHE", "Stashcache-UofAP",
        "MGHPCC_NRP_OSDF_CACHE", "JACKSONVILLE_INTERNET2_OSDF_CACHE"]
sel = [c for c in caches if c.get("name") in good]
jobs = [(c, d, k * BLOCK) for c in sel for d in files for k in range(0, SIZE // BLOCK, 4)]
with open(sys.argv[2], "w") as fh, ThreadPoolExecutor(max_workers=6) as ex:
    for r in ex.map(probe, jobs):
        fh.write(json.dumps(r) + "\n")
        fh.flush()
print("probes", len(jobs))
