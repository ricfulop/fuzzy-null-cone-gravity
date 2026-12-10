"""Compute the coupled threshold cube and transport a digest-bound result."""
from concurrent.futures import ProcessPoolExecutor
from hashlib import sha256
from itertools import product
import json
from pathlib import Path
import platform
import os
from resource import RUSAGE_SELF, getrusage
import socket
from time import perf_counter
from zlib import compress

import numpy as np
import scipy

from coupled_flow import MP, record_state, shoot

HERE = Path(__file__).resolve().parent
CARD = json.loads((HERE/"input_parameters.json").read_text())
WORKERS = 3


def at_grid(task):
    ratio, offsets, *warm = task
    started = perf_counter()
    guess = tuple(np.log(warm[0])) if warm else None
    row, flow = shoot(CARD,offsets,ratio,tol=8e-10,knots=96,guess=guess)
    central_trajectory = None
    if ratio == 12 and offsets == (0,0,0):
        samples = np.linspace(np.log(1e11),np.log(MP),240)
        central_trajectory = [{"ln_mu":float(t),**record_state(flow,t)} for t in samples]
        central_trajectory += [
            {"ln_mu":float(np.log(m)),**record_state(flow,np.log(m))}
            for m in (CARD["M_S"],CARD["M_Phi1"],row["M_D"],CARD["M_Phi2"],row["M_Q"],
                      (2*CARD["lambda_PQ"])**0.5*CARD["f_a"])
        ]
    row["process_rss_record"] = [os.getpid(),getrusage(RUSAGE_SELF).ru_maxrss]
    return row, central_trajectory, perf_counter()-started


def report_progress(step, total):
    marker = bytes((58,58,111,114,120,58,58)).decode("ascii")
    payload = {"phase":"coupled_box","step":step,"of":total,"unit":"rows","m":{"rows":step}}
    print(marker,json.dumps(payload,separators=(",",":")),flush=True)


def main():
    print("HOST",socket.gethostname(),flush=True)
    print("VERSIONS",platform.python_version(),np.__version__,scipy.__version__,flush=True)
    mem = next(int(line.split()[1]) for line in Path("/proc/meminfo").read_text().splitlines()
               if line.startswith("MemAvailable:"))
    if mem < 4_194_304:
        raise RuntimeError("Insufficient available memory at admission")
    tasks = [(12,(0,0,0)),(1,(0,0,0))]
    tasks += [(12,row) for row in product(range(-3,4),repeat=3) if row!=(0,0,0)]
    tasks += [(1,row) for row in product((-3,0,3),repeat=3) if row!=(0,0,0)]
    manifest = HERE/"shard_input.json"
    if manifest.is_file():
        shard = json.loads(manifest.read_text())
        tasks = [(r["ratio"],tuple(r["offsets"]),r["initial_masses_GeV"]) for r in shard["tasks"]]
        print("SHARD",shard["index"],len(tasks),flush=True)
    else:
        shard = {"index":0}
    total = len(tasks)
    report_progress(0,total)
    records = {"mass_split":[],"control":[],"mem_available_KiB":mem,"workers":WORKERS,"shard":shard["index"]}
    peaks = {}
    with ProcessPoolExecutor(max_workers=WORKERS) as pool:
        for i,(row,traj,elapsed) in enumerate(pool.map(at_grid,tasks),1):
            group = "mass_split" if row["r_QD"]==12 else "control"
            pid, peak = row.pop("process_rss_record")
            peaks[pid] = max(peaks.get(pid,0),peak)
            records[group].append(row)
            if traj:
                records["central_trajectory"] = traj
            print("COUPLED_ROW",i,int(row["r_QD"]),*row["offsets"],f"{elapsed:.3f}",flush=True)
            report_progress(i,total)
    for key in ("mass_split","control"):
        records[key].sort(key=lambda r: r["offsets"])
    records["peak_tree_RSS_upper_KiB"] = sum(peaks.values())+getrusage(RUSAGE_SELF).ru_maxrss
    records["host"] = socket.gethostname()
    records["paid_usd"] = 0
    raw = json.dumps(records,sort_keys=True,separators=(",",":"),allow_nan=False).encode()
    stream = compress(raw,9).hex()
    pieces = [stream[i:i+9000] for i in range(0,len(stream),9000)]
    for i,part in enumerate(pieces):
        print("COUPLED_DATA",i,part,flush=True)
    print("COUPLED_DIGEST",sha256(raw).hexdigest(),len(pieces),len(raw),flush=True)


if __name__ == "__main__":
    main()
