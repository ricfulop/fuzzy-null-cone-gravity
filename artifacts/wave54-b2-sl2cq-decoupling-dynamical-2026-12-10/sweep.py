"""Run the registered grid and carry the full strict JSON via checked stdout."""

import base64
import gc
import gzip
import hashlib
import json
import os
from pathlib import Path
import resource
import socket
import sys
import threading

from geometry import Particle, SPIN, algebra, spectral, spectral_reference
from exchange import measure as exchange
from matter import measure as matter

ROOT = Path(__file__).resolve().parent
GATE = json.loads((ROOT/"design_gate.json").read_text())


def progress(**fields):
    prefix = bytes((111,114,120)).decode()
    print(f"::{prefix}:: "+json.dumps(fields), flush=True)


def linux_kib(path, field):
    for line in Path(path).read_text().splitlines():
        if line.startswith(field+":"):
            return int(line.split()[1])
    raise RuntimeError(f"missing {field}")


def run(on_step=lambda phase, step, total, metric: None, selected=None):
    areas, depths = GATE["areas"], GATE["shell_depths"]
    profiles = GATE["profiles"]
    refs = {name:spectral_reference(name) for name in SPIN}
    spectral_rows = [
        {"particle":name, "depth":depth, "profile":profile,
         "resolvent_error":spectral(name, depth, profile, ref)}
        for name, (ref, _) in refs.items()
        for depth in depths for profile in profiles
    ]
    m = matter(areas, GATE["matter_words"])
    grid = [(a,d,p) for a in areas for d in depths for p in profiles] if selected is None else selected
    rows = []
    for i, (area, depth, profile) in enumerate(grid,1):
        particles = {n:Particle(n,depth,area,profile) for n in SPIN}
        operators = {n:algebra(p) for n,p in particles.items()}
        r = exchange(particles,depth)
        rows.append({"area":area,"depth":depth,"profile":profile,"algebra":operators,"exchange":r})
        on_step("sweep",i,len(grid),{"mixed_fixed_gram":r["gf"]["fixed_gram_column"],
                                     "mixed_edge_lower_bound":r["gf"]["edge_block_lower_bound"]})
        del particles
        gc.collect()
    classical = {str(depth):{name:algebra(Particle(name,depth,None,"sharp")) for name in SPIN}
                 for depth in depths}
    return {"rows": rows, "classical": classical, "spectral": spectral_rows, "matter":m,
            "seed_measure_moment_error": {name:err for name,(_,err) in refs.items()}}


def transport(result):
    raw = json.dumps(result, allow_nan=False, sort_keys=True, separators=(",",":")).encode()
    packed = gzip.compress(raw, mtime=0)
    encoded = base64.b64encode(packed).decode()
    chunks = [encoded[i:i+1600] for i in range(0,len(encoded),1600)]
    receipt = {"chunks":len(chunks), "raw_bytes":len(raw), "gzip_bytes":len(packed),
               "raw_sha256":hashlib.sha256(raw).hexdigest(),
               "gzip_sha256":hashlib.sha256(packed).hexdigest()}
    for i,c in enumerate(chunks,1):
        print(f"W54_PAYLOAD {i}/{len(chunks)} {c}", flush=True)
    print("W54_RECEIPT "+json.dumps(receipt,sort_keys=True), flush=True)


def main(run_sweep=run):
    if socket.gethostname() != "spark-0808":
        raise RuntimeError("production compute requires spark-0808")
    limits = ("OPENBLAS_NUM_THREADS","OMP_NUM_THREADS")
    assert all(os.environ.get(key) == "2" for key in limits)
    min_available = 4*1024*1024
    max_rss = 2_500_000_000
    resource.setrlimit(resource.RLIMIT_AS, (max_rss,max_rss))
    low = linux_kib("/proc/meminfo", "MemAvailable")
    if low < min_available:
        raise RuntimeError("insufficient available host memory")
    done = threading.Event()
    stats = {"mem_available_min_kib":low, "sampled_rss_max_kib":0}

    def monitor():
        while not done.is_set():
            rss = linux_kib("/proc/self/status", "VmRSS")
            avail = linux_kib("/proc/meminfo", "MemAvailable")
            stats["sampled_rss_max_kib"] = max(stats["sampled_rss_max_kib"],rss)
            stats["mem_available_min_kib"] = min(stats["mem_available_min_kib"],avail)
            if rss*1024 > max_rss or avail < min_available:
                print("W54_RESOURCE_LIMIT", file=sys.stderr, flush=True)
                os._exit(2)
            done.wait(0.25)

    watcher = threading.Thread(target=monitor, daemon=True)
    watcher.start()
    progress(plan=[{"phase":"sweep","of":100,"unit":"grid cells"},
                   {"phase":"transport","of":1,"unit":"payloads"}])
    payload = run_sweep(lambda phase,step,total,metric: progress(phase=phase,step=step,of=total,m=metric))
    progress(phase="transport",step=0,of=1)
    done.set()
    watcher.join()
    rss = resource.getrusage(resource.RUSAGE_SELF).ru_maxrss
    assert rss*1024 <= max_rss
    payload["execution"] = {"host":socket.gethostname(),"workers":1,"threads":2,
                            "paid_usd":0,"peak_rss_kib":rss,**stats}
    transport(payload)
    progress(phase="transport",step=1,of=1)
    print("W54_COMPLETE",flush=True)


if __name__ == "__main__":
    main()
