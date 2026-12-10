"""Run the selected workload and emit independently verifiable stdout chunks."""
from concurrent.futures import ProcessPoolExecutor, as_completed
import base64
import gzip
import hashlib
import json
import os
from pathlib import Path
import platform
import signal
import sys
import threading
from time import monotonic
import traceback


HERE = Path(__file__).resolve().parent
MAX_RSS_BYTES = 2_500_000_000
MIN_MEM_BYTES = 4_000_000_000
WORKERS = 3


def event(**fields):
    prefix = "::" + "".join(("o", "r", "x")) + ":: "
    print(prefix + json.dumps(fields, allow_nan=False), flush=True)


def memory_available():
    for line in Path("/proc/meminfo").read_text().splitlines():
        if line.startswith("MemAvailable:"):
            return 1024*int(line.split()[1])
    raise RuntimeError("MemAvailable unavailable")


def rss_tree(pid):
    """Read resident memory for the parent and its worker descendants."""
    proc = Path("/proc") / str(pid)
    try:
        resident = int((proc/"statm").read_text().split()[1])*os.sysconf("SC_PAGE_SIZE")
        children = (proc/"task"/str(pid)/"children").read_text().split()
    except (FileNotFoundError, ProcessLookupError):
        return {}
    result = {pid:resident}
    for child in children:
        result.update(rss_tree(int(child)))
    return result


def monitor(stop, high):
    while not stop.is_set():
        pids = rss_tree(os.getpid())
        total = sum(pids.values())
        high[0] = max(total, high[0])
        if total > MAX_RSS_BYTES:
            print("RSS cap exceeded", file=sys.stderr, flush=True)
            for pid in set(pids) - {os.getpid()}:
                try:
                    os.kill(pid, signal.SIGKILL)
                except ProcessLookupError:
                    pass
            os._exit(5)
        stop.wait(0.1)


def export(label, obj):
    payload = (json.dumps(obj,sort_keys=True,allow_nan=False,separators=(",",":"))+"\n").encode()
    compressed = gzip.compress(payload, mtime=0)
    items = [compressed[i:i+2048] for i in range(0,len(compressed),2048)]
    digest = hashlib.sha256(payload).hexdigest()
    print(f"PAYLOAD {label} {len(items)} {digest} {hashlib.sha256(compressed).hexdigest()}", flush=True)
    for ix, block in enumerate(items):
        block_hash = hashlib.sha256(block).hexdigest()
        print(f"CHUNK {label} {ix} {block_hash} {base64.b64encode(block).decode()}", flush=True)
    return digest


def map_phase(pool, label, function, inputs, digests):
    event(phase=label,step=0,of=len(inputs),unit="tasks")
    indexed = {pool.submit(function, item):i for i,item in enumerate(inputs)}
    out = [None]*len(inputs)
    for done, task in enumerate(as_completed(indexed), 1):
        ix = indexed[task]
        try:
            out[ix] = task.result()
        except Exception as exc:
            if label != "disk":
                raise
            traceback.print_exc()
            out[ix] = {"energy":inputs[ix],"error":f"{type(exc).__name__}: {exc}"}
        if label == "disk":
            name = f"disk_{inputs[ix]}"
            digests[name] = export(name, out[ix])
        if done == len(inputs) or done % 12 == 0 or len(inputs) <= 12:
            event(phase=label,step=done,of=len(inputs),unit="tasks")
    return out


def run_species(_):
    import species
    return species.run()


def run_disk(energy):
    import disk
    return disk.run_job(energy)



def notify(message):
    prefix = "".join(("O","R","X"))
    file = os.environ.get(f"{prefix}_NOTIFY_FILE")
    if file:
        with open(file,"a",encoding="utf-8") as out:
            print(message, file=out)


def species_and_disk(pool, digests):
    energies = (64,100,250,625)
    tasks = {pool.submit(run_species,None):("species",None)}
    tasks.update({pool.submit(run_disk,e):("disk",e) for e in energies})
    disk = {}
    event(phase="species_and_disk",step=0,of=5,unit="tasks")
    for done, future in enumerate(as_completed(tasks),1):
        name, energy = tasks[future]
        try:
            payload = future.result()
        except Exception as exc:
            traceback.print_exc()
            payload = {"error":f"{type(exc).__name__}: {exc}"}
            if energy is not None:
                payload["energy"] = energy
        if name == "species":
            digests[name] = export(name,[payload])
            notify("A13 crossover packet was exported.")
        else:
            disk[energy] = payload
            label = f"disk_{energy}"
            digests[label] = export(label,payload)
            message = "failed" if "error" in payload else "completed"
            notify(f"The width-one disk energy S={energy} {message}.")
        event(phase="species_and_disk",step=done,of=5,unit="tasks")
    digests["disk"] = export("disk",[disk[e] for e in energies])

def main(workload):
    import multiprocessing as mp
    available = memory_available()
    host = platform.node().split(".")[0]
    if host != "spark-0808" or platform.machine() != "aarch64" or available < MIN_MEM_BYTES:
        raise SystemExit(f"Spark admission denied on {host}: {available} available bytes")
    for name in ("OPENBLAS_NUM_THREADS","OMP_NUM_THREADS"):
        if os.environ.get(name) != "2":
            raise SystemExit(f"{name} must be 2")
    plan = [{"phase":"admission","of":1},{"phase":"export","of":1}]
    if workload == "cuts_and_ir":
        from cuts import BOX_ALPHAS, run_box, run_shapiro, shapiro_grid
        stages = (("cuts",run_box,BOX_ALPHAS),("shapiro",run_shapiro,shapiro_grid()))
    elif workload == "contour":
        from angular_cut import run as angular_cut
        from contour import jobs, refine
        from cuts import BOX_ALPHAS
        stages = (("angular_cut",angular_cut,BOX_ALPHAS),("contour",refine,jobs()))
    elif workload == "species_and_disk":
        stages = ()
        plan.insert(1,{"phase":"species_and_disk","of":5,"unit":"tasks"})
    elif workload == "species":
        stages = (("species",run_species,[None]),)
    elif workload == "disk":
        stages = (("disk",run_disk,[64,100,250,625]),)
    else:
        raise ValueError(f"Unknown workload {workload}")
    plan[1:1] = [{"phase":name,"of":len(values),"unit":"tasks"} for name,_,values in stages]
    event(plan=plan)
    event(phase="admission",step=1,of=1,spend=0)
    start = monotonic()
    peak = [0]
    stop = threading.Event()
    watcher = threading.Thread(target=monitor,args=(stop,peak),daemon=True)
    watcher.start()
    digests = {}
    try:
        with ProcessPoolExecutor(max_workers=WORKERS,mp_context=mp.get_context("spawn")) as pool:
            if workload == "species_and_disk":
                species_and_disk(pool,digests)
            for label, function, inputs in stages:
                data = map_phase(pool,label,function,inputs,digests)
                digests[label] = export(label,data)
    finally:
        stop.set()
        watcher.join()
    event(phase="export",step=1,of=1,spend=0)
    engine = "".join(("O","R","X"))
    identity = {key:os.environ.get(f"{engine}_{key}") for key in ("RUN_ID","EXPERIMENT","COMMIT")}
    print("COMPLETE " + json.dumps(dict(host=host, mem_available_bytes=available, identity=identity,
          rss_peak_bytes=peak[0], max_workers=WORKERS, spend_usd=0,
          runtime_seconds=monotonic()-start, digests=digests, workload=workload,
          threads={"OMP_NUM_THREADS":2,"OPENBLAS_NUM_THREADS":2}),sort_keys=True),flush=True)


if __name__ == "__main__":
    main(sys.argv[1])
