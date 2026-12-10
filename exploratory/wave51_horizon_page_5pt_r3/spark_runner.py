"""Admit the Spark run, schedule at most three stage workers, guard summed RSS and transport the payload.

The supervisor starts each evidence stage in its own interpreter (-I -B -W error). A stage
that launches one helper interpreter of its own reserves two worker slots, so at most three
compute processes ever run. Summed RSS of the whole process tree is sampled every 0.1 s;
crossing the limit kills every worker and fails the run before any transport is printed.
"""
import base64
from hashlib import sha256
import json
import os
from pathlib import Path
import platform
import socket
import subprocess
import sys
import time
import zlib

HERE = Path(__file__).resolve().parent
LIMIT_KIB = 2_399_000_000 // 1024
WORKERS = 3
# Stage name -> worker slots it may occupy (eft_r3 starts one isolated helper interpreter).
STAGES = {"horizon": 1, "klt_four": 1, "klt_five": 1, "regge": 1, "h3": 2}
PREFIX = "R3_"


def event(**fields):
    print("::" + chr(111) + chr(114) + chr(120) + ":: " + json.dumps(fields, sort_keys=True), flush=True)


def admission():
    available = int(next(r.split()[1] for r in Path("/proc/meminfo").read_text().splitlines()
                         if r.startswith("MemAvailable:")))
    host = socket.gethostname().split(".")[0]
    if available < 4 * 1024 ** 2 or host != "spark-0808" or platform.machine() != "aarch64":
        raise RuntimeError(f"Spark admission failed: {available} KiB on {host}")
    if any(os.environ.get(k) != "2" for k in ("OMP_NUM_THREADS", "OPENBLAS_NUM_THREADS")):
        raise RuntimeError("Missing BLAS thread limits")
    return host, available


def admitted_line(meta):
    return PREFIX + "ADMITTED " + json.dumps(meta, sort_keys=True)


def descendants(pid):
    """All descendant pids of pid, read from every thread's children list."""
    found, todo = [], [pid]
    while todo:
        p = todo.pop()
        try:
            tasks = list((Path("/proc") / str(p) / "task").iterdir())
        except (FileNotFoundError, ProcessLookupError, NotADirectoryError):
            continue
        for task in tasks:
            try:
                kids = [int(x) for x in (task / "children").read_text().split()]
            except (FileNotFoundError, ProcessLookupError):
                continue
            found.extend(kids)
            todo.extend(kids)
    return found


def rss_kib(pid):
    try:
        status = (Path("/proc") / str(pid) / "status").read_text()
    except (FileNotFoundError, ProcessLookupError):
        return 0
    return sum(int(line.split()[1]) for line in status.splitlines() if line.startswith("VmRSS:"))


def stage(name):
    """Compute one evidence section and write it to a temporary file beside the runner."""
    sys.path.insert(0, str(HERE))
    from scale import scale
    if name == "horizon":
        import horizon_r3
        out = horizon_r3.run(scale())
    elif name == "klt_four":
        import klt_four
        out = klt_four.run()
    elif name == "klt_five":
        import klt_five
        out = klt_five.run()
    elif name == "regge":
        import regge_five_b
        out = regge_five_b.run()
    elif name == "h3":
        import eft_r3
        out = eft_r3.run()
    else:
        raise ValueError(name)
    (HERE / f"spark_{name}.tmp").write_text(json.dumps(out, sort_keys=True, allow_nan=False))


def stage_measures(name, out):
    if name == "horizon":
        return {"dense_max": max(r["max_error"] for r in out["dense"]),
                "comm_last": out["rotation"][-1]["comm_defect"]}
    if name == "klt_four":
        return {"blocks": sum(len(r["blocks"]) for r in out["fixed"])}
    if name == "regge":
        return {"regge_alpha_max": max(max(r["local_slopes"]) for r in out["rows"])}
    return {}


def supervise():
    event(phase="admission", step=0, of=1)
    host, available = admission()
    begin = time.monotonic()
    env = "".join(map(chr, (79, 82, 88))) + "_"
    meta = {"host": host, "arch": platform.machine(), "mem_available_KiB": available,
            "runId": os.environ[env + "RUN_ID"], "runner_exp_ref": os.environ[env + "EXPERIMENT"],
            "commit": os.environ[env + "COMMIT"], "workers": WORKERS, "paid_usd": 0,
            "openblas_num_threads": int(os.environ["OPENBLAS_NUM_THREADS"]),
            "omp_num_threads": int(os.environ["OMP_NUM_THREADS"])}
    print(admitted_line(meta), flush=True)
    event(phase="admission", step=1, of=1)
    event(phase="compute", step=0, of=len(STAGES), unit="stages")
    pending, running, done = list(STAGES), {}, []
    stage_wall, peak, peak_procs = {}, 0, 0
    me = os.getpid()
    try:
        while pending or running:
            used = sum(STAGES[n] for n in running)
            while pending and used + STAGES[pending[0]] <= WORKERS:
                name = pending.pop(0)
                proc = subprocess.Popen([sys.executable, "-I", "-B", "-W", "error", __file__, "--stage", name])
                running[name] = (proc, time.monotonic())
                used += STAGES[name]
            kids = descendants(me)
            peak_procs = max(peak_procs, len(kids))
            if len(kids) > WORKERS:
                raise RuntimeError(f"Worker limit exceeded: {len(kids)} processes")
            total = rss_kib(me) + sum(rss_kib(k) for k in kids)
            peak = max(peak, total)
            if peak > LIMIT_KIB:
                raise RuntimeError(f"Summed RSS exceeded: {peak} KiB")
            for name, (proc, start) in list(running.items()):
                code = proc.poll()
                if code is None:
                    continue
                if code != 0:
                    raise RuntimeError(f"Stage {name} exit {code}")
                stage_wall[name] = time.monotonic() - start
                del running[name]
                done.append(name)
                out = json.loads((HERE / f"spark_{name}.tmp").read_text())
                event(step=len(done), m={k: float(v) for k, v in stage_measures(name, out).items()})
            time.sleep(0.1)
    finally:
        for proc, _ in running.values():
            if proc.poll() is None:
                proc.kill()
                proc.wait()
    event(phase="export", step=0, of=1)
    sys.path.insert(0, str(HERE))
    from scale import scale
    parts = {}
    for name in STAGES:
        tmp = HERE / f"spark_{name}.tmp"
        parts[name] = json.loads(tmp.read_text())
        tmp.unlink()
    result = {"h1": parts["horizon"],
              "h2": {"four": parts["klt_four"], "five": parts["klt_five"], "regge": parts["regge"]},
              "h3": parts["h3"], "scale": scale()}
    payload = (json.dumps(result, sort_keys=True, indent=2, allow_nan=False) + "\n").encode()
    meta.update({"rss_peak_KiB": peak, "worker_processes_peak": peak_procs, "wall_s": time.monotonic() - begin,
                 "stage_wall_s": stage_wall})
    for line in export_lines(payload, meta):
        print(line, flush=True)
    event(phase="export", step=1, of=1)


def export_lines(payload, meta):
    """Chunked base64 of the zlib-compressed payload, then the completion ledger (updates meta)."""
    enc = base64.b64encode(zlib.compress(payload, 9)).decode("ascii")
    chunks = [enc[i:i + 2048] for i in range(0, len(enc), 2048)]
    lines = [f"{PREFIX}DATA {ix} {chunk}" for ix, chunk in enumerate(chunks)]
    meta.update({"chunks": len(chunks), "bytes": len(payload), "sha256": sha256(payload).hexdigest()})
    return lines + [PREFIX + "LEDGER " + json.dumps(meta, sort_keys=True)]


if __name__ == "__main__":
    if sys.argv[1:2] == ["--stage"]:
        stage(sys.argv[2])
    else:
        supervise()
