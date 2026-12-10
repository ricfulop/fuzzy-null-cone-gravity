"""W50-XCINF-EIKONAL Spark runner: admission, <= 3 worker processes, RSS guard, lossless stdout transport.

The runner never imports W49 modules itself; every evaluation happens in spawned worker processes
(spark_probe.init_worker). Results leave the host only as chunked base64(zlib(json bytes)) lines with a
SHA-256 per payload, followed by one LEDGER line.
"""
import base64
from concurrent.futures import ProcessPoolExecutor, as_completed
from hashlib import sha256
import importlib.metadata
import json
import multiprocessing as mp
import os
from pathlib import Path
import platform
import threading
import time
import zlib

HERE = Path(__file__).resolve().parent
DESIGN = json.loads((HERE / "design_gate.json").read_text())
SPARK = DESIGN["spark"]
MARKER = "::" + bytes([111, 114, 120]).decode() + "::"
HEARTBEAT_S = 60.0
ENV_PREFIX = bytes([79, 82, 88]).decode()


def progress(phase, step, **items):
    print(MARKER, json.dumps(dict(phase=phase, step=step, **items), allow_nan=False), flush=True)


def mem_available_kib():
    for row in Path("/proc/meminfo").read_text().splitlines():
        if row.startswith("MemAvailable:"):
            return int(row.split()[1])
    raise RuntimeError("MemAvailable missing")


def admission():
    host, arch = platform.node(), platform.machine()
    avail = mem_available_kib()
    probe = {
        "host": host,
        "arch": arch,
        "python": platform.python_version(),
        "mem_available_kib": avail,
        "load_average": list(os.getloadavg()),
        "logical_cpus": os.cpu_count(),
        "omp_threads": os.environ.get("OMP_NUM_THREADS"),
        "openblas_threads": os.environ.get("OPENBLAS_NUM_THREADS"),
    }
    print("ADMISSION", json.dumps(probe, sort_keys=True), flush=True)
    if host.split(".")[0] != SPARK["host"] or arch != SPARK["arch"]:
        raise RuntimeError(f"unexpected host or arch: {host} {arch}")
    if avail < SPARK["min_mem_available_kib"]:
        raise RuntimeError(f"MemAvailable {avail} KiB below {SPARK['min_mem_available_kib']} KiB")
    if probe["omp_threads"] != str(SPARK["omp_threads"]) or probe["openblas_threads"] != str(SPARK["openblas_threads"]):
        raise RuntimeError("thread environment differs from the frozen contract")
    return probe


def versions(probe):
    import numpy
    import scipy

    probe.update(numpy=numpy.__version__, scipy=scipy.__version__)
    for pkg in ("mpmath", "flint"):
        try:
            probe[pkg] = importlib.metadata.version(pkg)
        except importlib.metadata.PackageNotFoundError:
            probe[pkg] = None
    try:
        import mpmath  # noqa: F401

        probe["mpmath_importable"] = True
    except ImportError:
        probe["mpmath_importable"] = False
    return probe


def _children(pid):
    out = []
    for entry in Path("/proc").iterdir():
        if entry.name.isdigit():
            try:
                fields = (entry / "stat").read_text().rsplit(")", 1)[1].split()
            except OSError:
                continue
            if int(fields[1]) == pid:
                out.append(int(entry.name))
    return out


def _rss_mb(pid):
    try:
        for row in Path(f"/proc/{pid}/status").read_text().splitlines():
            if row.startswith("VmRSS:"):
                return int(row.split()[1]) / 1024.0
    except OSError:
        return 0.0
    return 0.0


class RssGuard(threading.Thread):
    """Sum VmRSS over the runner and its descendants once a second; trip above the frozen ceiling."""

    def __init__(self, limit_mb):
        super().__init__(daemon=True)
        self.limit = limit_mb
        self.peak = 0.0
        self.tripped = False
        self.stop = threading.Event()
        self.started = time.monotonic()
        self.done = 0

    def total(self):
        root = os.getpid()
        seen, stack, total = set(), [root], 0.0
        while stack:
            pid = stack.pop()
            if pid in seen:
                continue
            seen.add(pid)
            total += _rss_mb(pid)
            stack.extend(_children(pid))
        return total

    def heartbeat(self, tot):
        """Liveness line every HEARTBEAT_S: per-worker state, CPU seconds and RSS, plus host memory and load."""
        tick = os.sysconf("SC_CLK_TCK")
        workers = []
        for pid in _children(os.getpid()):
            try:
                fields = Path(f"/proc/{pid}/stat").read_text().rsplit(")", 1)[1].split()
                workers.append([fields[0], round((int(fields[11]) + int(fields[12])) / tick, 1), round(_rss_mb(pid), 1)])
            except (OSError, IndexError, ValueError):
                continue
        print("HEARTBEAT", json.dumps({"elapsed_s": round(time.monotonic() - self.started, 1), "done": self.done,
                                       "rss_sum_mb": round(tot, 1), "peak_mb": round(self.peak, 1),
                                       "workers": workers, "mem_available_kib": mem_available_kib(),
                                       "load": [round(x, 2) for x in os.getloadavg()]}), flush=True)

    def run(self):
        last = time.monotonic()
        while not self.stop.is_set():
            tot = self.total()
            self.peak = max(self.peak, tot)
            if time.monotonic() - last >= HEARTBEAT_S:
                last = time.monotonic()
                try:
                    self.heartbeat(tot)
                except Exception as exc:  # a diagnostics failure must not stop the memory guard
                    print("HEARTBEAT_ERROR", repr(exc)[:200], flush=True)
            if tot > self.limit:
                self.tripped = True
                print("RSS_GUARD tripped", round(tot, 1), flush=True)
                for pid in _children(os.getpid()):
                    try:
                        os.kill(pid, 9)
                    except OSError:
                        pass
                return
            self.stop.wait(1.0)


def serialize(payload):
    return (json.dumps(payload, sort_keys=True, allow_nan=False, separators=(",", ":")) + "\n").encode()


def emit(filename, payload):
    raw = serialize(payload)
    encoded = base64.b64encode(zlib.compress(raw, level=9)).decode("ascii")
    size = 2048
    total = (len(encoded) + size - 1) // size
    for offset in range(0, len(encoded), size):
        print("DATA", filename, offset // size + 1, total, encoded[offset: offset + size], flush=True)
    digest = sha256(raw).hexdigest()
    print("HASH", filename, digest, len(raw), flush=True)
    return digest, len(raw)


def build_tasks():
    import spark_probe as P

    tasks = []
    alphas_pw = P.dense_pw_alphas()
    tasks += [("dense_pw", (float(a),)) for a in alphas_pw]
    tasks += [("dense_pw_cross", (float(a),)) for a in DESIGN["p1"]["dense_pw"]["focus_alphas"]]
    alphas_e2 = P.dense_e2_alphas()
    edges = DESIGN["p2"]["boundary"]["alphas"]
    for i, a in enumerate(alphas_e2):
        do_q = (i % 8 == 0) or any(abs(a - e) < 1e-12 for e in edges) or i == len(alphas_e2) - 1
        tasks.append(("dense_e2", (float(a), bool(do_q))))
    for a in P.variant_alphas():
        tasks.append(("variants", (float(a), None)))
        for mu2 in (1e-10, 1e-8, 1e-6, 1e-4):
            tasks.append(("variants", (float(a), mu2)))
    tasks += [("ws", (float(a),)) for a in P.ws_alphas()]
    tasks += [("boundary", (float(a),)) for a in edges]
    tasks += [("tp", (float(a),)) for a in P.tp_alphas()]
    tasks.append(("tp_junction", ()))
    tasks += [("box", (float(a),)) for a in P.BOX_ALPHAS]
    tasks += [("species", (float(a),)) for a in P.SPECIES_ALPHAS]
    tasks.append(("saddle", ()))
    return tasks


def v0_tasks():
    """The W49 committed grid (alpha_ladder) is built inside a worker to keep W49 out of the runner."""
    import spark_probe as P

    with ProcessPoolExecutor(max_workers=1, mp_context=mp.get_context("spawn"), initializer=P.init_worker) as pool:
        alphas = pool.submit(P.w49_alpha_ladder).result()
    return [("v0_control", (float(a),)) for a in alphas]


def cost(spec):
    kind, args = spec
    a = args[0] if args else 1.0
    base = {"box": 50.0, "boundary": 20.0, "species": 10.0, "saddle": 5.0, "tp_junction": 2.0}.get(kind, 1.0)
    return base * (1.0 + (a if isinstance(a, float) else 1.0) ** 0.5 / 10.0)


def main():
    started = time.monotonic()
    progress("admission", 0, of=1, unit="probe")
    probe = versions(admission())
    print("HARDWARE", json.dumps(probe, sort_keys=True), flush=True)
    progress("admission", 1, of=1, unit="probe")

    import sys

    sys.path.insert(0, str(HERE))
    import spark_probe as P

    guard = RssGuard(SPARK["max_peak_rss_sum_mb"])
    guard.start()
    tasks = v0_tasks() + build_tasks()
    tasks.sort(key=cost, reverse=True)
    total = len(tasks)
    progress("sweep", 0, of=total, unit="tasks")
    results = {}
    errors = []
    workers = SPARK["max_workers"]
    done = 0
    with ProcessPoolExecutor(max_workers=workers, mp_context=mp.get_context("spawn"), initializer=P.init_worker) as pool:
        futures = {pool.submit(P.run_task, spec): spec for spec in tasks}
        for fut in as_completed(futures):
            spec = futures[fut]
            try:
                kind, args, res = fut.result()
                results.setdefault(kind, []).append({"args": list(args), "result": res})
            except Exception as exc:  # recorded, reported, and fails the run below
                errors.append({"kind": spec[0], "args": list(spec[1]), "error": repr(exc)})
            done += 1
            guard.done = done
            if done <= 100 or done % 10 == 0 or done == total:
                progress("sweep", done, of=total, unit="tasks", m={"errors": len(errors), "rss_mb": round(guard.peak, 1)})
            if guard.tripped:
                raise RuntimeError("RSS guard tripped")
    guard.stop.set()
    guard.join(timeout=5)
    if guard.tripped:
        raise RuntimeError("RSS guard tripped")

    progress("export", 0, of=1, unit="ledger")
    hashes, sizes = {}, {}
    for kind in sorted(results):
        rows = sorted(results[kind], key=lambda r: json.dumps(r["args"]))
        hashes[f"{kind}.json"], sizes[f"{kind}.json"] = emit(f"{kind}.json", {"kind": kind, "rows": rows})
    ledger = {
        "host": probe["host"],
        "arch": probe["arch"],
        "expId": os.environ.get(ENV_PREFIX + "_EXPERIMENT", "local"),
        "runId": os.environ.get(ENV_PREFIX + "_RUN_ID", "local"),
        "commit": os.environ.get(ENV_PREFIX + "_COMMIT", "local"),
        "wall_s": time.monotonic() - started,
        "peak_rss_sum_mb": guard.peak,
        "paid_usd": 0,
        "max_workers": workers,
        "omp_threads": int(probe["omp_threads"]),
        "openblas_threads": int(probe["openblas_threads"]),
        "mem_available_kib": probe["mem_available_kib"],
        "tasks": total,
        "task_errors": errors,
        "sha256": hashes,
        "bytes": sizes,
        "hardware": probe,
    }
    print("LEDGER", json.dumps(ledger, sort_keys=True, allow_nan=False), flush=True)
    progress("export", 1, of=1, unit="ledger")
    if errors:
        raise RuntimeError(f"{len(errors)} task errors")
    print("SUMMARY complete", flush=True)


if __name__ == "__main__":
    main()
