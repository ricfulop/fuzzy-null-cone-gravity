"""Run an isolated gauge diagnostic and emit checksummed chunks."""
import base64
from concurrent.futures import ProcessPoolExecutor
from hashlib import sha256
from json import dumps
import os
from pathlib import Path
import signal
import socket
import sys
import threading
import time
import zlib

sys.path.insert(0, str(Path(__file__).resolve().parent))
from gauge_sweep import grid, solve_box

RSS_LIMIT = 2350000
THREADS = {"OPENBLAS_NUM_THREADS": 2, "OMP_NUM_THREADS": 2}
WORKERS = 2


def emit(**data):
    print("::" + "o" + "rx:: " + dumps(data), flush=True)


def tree_rss(pid):
    process = Path("/proc") / str(pid)
    try:
        children = (process / "task" / str(pid) / "children").read_text().split()
        status = (process / "status").read_text().splitlines()
    except (FileNotFoundError, ProcessLookupError):
        return 0
    own = next((int(line.split()[1]) for line in status if line.startswith("VmRSS:")), 0)
    return own + sum(tree_rss(int(child)) for child in children)


def monitor(stop, peak):
    while not stop.wait(0.05):
        peak[0] = max(peak[0], tree_rss(os.getpid()))
        if peak[0] >= RSS_LIMIT:
            print("RSS guard exceeded", flush=True)
            # Kill each direct child and this process only.
            pid = os.getpid()
            file = Path(f"/proc/{pid}/task/{pid}/children")
            for child in file.read_text().split():
                try:
                    os.kill(int(child), signal.SIGKILL)
                except ProcessLookupError:
                    pass
            os._exit(1)


def main():
    start = time.monotonic()
    host = socket.gethostname().split(".")[0]
    memory = next(int(s.split()[1]) for s in Path("/proc/meminfo").read_text().splitlines()
                  if s.startswith("MemAvailable:"))
    if host != "spark-0808" or memory < 4194304:
        raise RuntimeError("Spark admission guard failed")
    if any(os.environ.get(k) != str(v) for k, v in THREADS.items()):
        raise RuntimeError("thread cap guard failed")
    batch = grid(3, 4.0)
    controls = [job for job in grid(3, 1.0) if all(v % 3 == 0 for v in job[0])]
    emit(phase="admission", step=1, of=1)
    stop, peak = threading.Event(), [tree_rss(os.getpid())]
    thread = threading.Thread(target=monitor, args=(stop, peak), daemon=True)
    with ProcessPoolExecutor(max_workers=WORKERS) as pool:
        # Start the fork workers before starting any monitoring thread.
        sweep = pool.map(solve_box, batch, chunksize=1)
        thread.start()
        rows = []
        for row in sweep:
            rows.append(row)
            if len(rows) % 25 == 0 or len(rows) == len(batch):
                emit(phase="boxes", step=len(rows), of=len(batch))
        control_rows = list(pool.map(solve_box, controls, chunksize=1))
        emit(phase="controls", step=len(control_rows), of=len(controls))
    stop.set()
    thread.join()
    inner = [row for row in rows if max(map(abs, row["offsets"])) <= 2]
    payload = dumps({"grid_counts": {"2": len(inner), "3": len(rows)},
                     "rows": rows, "controls": control_rows}, sort_keys=True,
                    separators=(",", ":"), allow_nan=False).encode() + b"\n"
    encoded = base64.b64encode(zlib.compress(payload, 9)).decode()
    chunks = [encoded[i:i + 2048] for i in range(0, len(encoded), 2048)]
    for index, chunk in enumerate(chunks):
        print(f"SWEEP_CHUNK {index} {chunk}", flush=True)
    print("SWEEP_LEDGER " + dumps({"host": host, "MemAvailable_KiB": memory,
          "peak_RSS_KiB": peak[0], "paid_usd": 0, "workers": WORKERS,
          "elapsed_s": time.monotonic() - start, **THREADS,
          "files": {"spark_sweep.json": {"bytes": len(payload), "chunks": len(chunks),
                                       "sha256": sha256(payload).hexdigest()}}}), flush=True)
    emit(phase="transport", step=1, of=1)


if __name__ == "__main__":
    main()
