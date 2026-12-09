"""DGX Spark production sweep for Wave 49 Track 4 (W49-MOONSHOT-CC-DYNAMICAL-P3D).

Runs the four lane modules (w1_unimodular, w2_ckn_regulator, w3_p3d_ramp, w4_sequester) through their uniform
parts() / run_part() / assemble() interface. At most three worker processes run at once: one is reserved for
the memory-heavy W3 exchange parts, the others take every light part. Each process uses four BLAS threads.
The strict-JSON results travel through the run log as chunked DATA lines (base64 of zlib), one HASH line per
file, one LEDGER line and a final "SUMMARY complete". Timings and host facts go to the ledger only, never into
a results file.

Usage on the authorised box: bash spark_run.sh (the run command). Local smoke test:
    python3 -B spark_sweep.py --mode smoke --local
"""
from __future__ import annotations

import argparse
import base64
import hashlib
import importlib
import json
import math
import multiprocessing as mp
import os
import platform
import resource
import subprocess
import sys
import threading
import time
import traceback
import zlib
from concurrent.futures import FIRST_COMPLETED, ProcessPoolExecutor, wait
from pathlib import Path

HERE = Path(__file__).resolve().parent
TAG = "::" + bytes([111, 114, 120]).decode("ascii") + "::"
ENV = bytes([79, 82, 88]).decode("ascii")
THREAD_VARS = ("OMP_NUM_THREADS", "OPENBLAS_NUM_THREADS", "MKL_NUM_THREADS", "VECLIB_MAXIMUM_THREADS",
               "NUMEXPR_NUM_THREADS")
THREADS = 4
MAX_WORKERS = 3
HOST = "spark-0808"
FORBIDDEN_HOSTS = ("ricfulopdgx", "spark-5da5")
MIN_MEM_AVAILABLE_KIB = 6 * 1024 ** 2
RSS_ABORT_MB = 4000.0
MODULES = ("w1_unimodular", "w2_ckn_regulator", "w3_p3d_ramp", "w4_sequester")


def report(payload: dict) -> None:
    print(TAG, json.dumps(payload, separators=(",", ":"), allow_nan=False), flush=True)


def say(*items) -> None:
    print(*items, flush=True)


# ------------------------------------------------------------------------------------------------------------
# admission and hardware probe (stdlib first; numerical libraries only after the thread caps are verified)
# ------------------------------------------------------------------------------------------------------------
def _meminfo_kib(key: str):
    try:
        for row in Path("/proc/meminfo").read_text().splitlines():
            if row.startswith(key + ":"):
                return int(row.split()[1])
    except OSError:
        return None
    return None


def admission(local: bool) -> dict:
    host = platform.node().split(".")[0]
    arch = platform.machine()
    probe = {"host": host, "arch": arch, "python": platform.python_version(), "system": platform.system(),
             "logical_cpus": os.cpu_count(), "load_average": list(os.getloadavg()),
             "mem_available_kib": _meminfo_kib("MemAvailable"), "mem_total_kib": _meminfo_kib("MemTotal"),
             "thread_env": {k: os.environ.get(k) for k in THREAD_VARS}}
    say("ADMISSION", json.dumps(probe, sort_keys=True))
    if any(host.lower().startswith(bad) for bad in FORBIDDEN_HOSTS):
        raise RuntimeError(f"forbidden compute host {host}")
    if any(os.environ.get(k) != str(THREADS) for k in THREAD_VARS):
        raise RuntimeError("thread caps are not all set to 4")
    if not local:
        if host != HOST or arch != "aarch64":
            raise RuntimeError(f"unexpected compute host or architecture: {host} {arch}")
        if probe["mem_available_kib"] is None or probe["mem_available_kib"] < MIN_MEM_AVAILABLE_KIB:
            raise RuntimeError("less than 6 GiB MemAvailable on the shared box")
    free_cores = (os.cpu_count() or 1) - probe["load_average"][0]
    workers = MAX_WORKERS if free_cores >= 3 * THREADS else (2 if free_cores >= 2 * THREADS else 1)
    probe["workers_admitted"] = workers
    return probe


def hardware(probe: dict) -> dict:
    import mpmath
    import numpy
    import scipy

    probe.update(numpy=numpy.__version__, scipy=scipy.__version__, mpmath=mpmath.__version__)
    query = ["nvidia-smi", "--query-gpu=name,driver_version,memory.total,memory.used,utilization.gpu",
             "--format=csv,noheader"]
    try:
        out = subprocess.run(query, text=True, capture_output=True, timeout=15, check=False)
        probe["nvidia_smi"] = {"exit_code": out.returncode, "gpus": [r.strip() for r in out.stdout.splitlines()
                                                                     if r.strip()]}
    except (FileNotFoundError, subprocess.TimeoutExpired) as exc:
        probe["nvidia_smi"] = {"exit_code": None, "error": type(exc).__name__}
    return probe


# ------------------------------------------------------------------------------------------------------------
# memory accounting
# ------------------------------------------------------------------------------------------------------------
def _status_mb(pid, key: str):
    try:
        for row in Path(f"/proc/{pid}/status").read_text().splitlines():
            if row.startswith(key + ":"):
                return int(row.split()[1]) / 1024.0
    except OSError:
        return None
    return None


def self_peak_mb() -> float:
    hwm = _status_mb("self", "VmHWM")
    if hwm is not None:
        return hwm
    raw = resource.getrusage(resource.RUSAGE_SELF).ru_maxrss
    return raw / (1024.0 * 1024.0) if platform.system() == "Darwin" else raw / 1024.0


def _child_pids() -> list:
    """Direct children of this process, read from /proc/<pid>/stat (Linux; empty elsewhere)."""
    me, out = os.getpid(), []
    try:
        entries = os.listdir("/proc")
    except OSError:
        return out
    for name in entries:
        if not name.isdigit():
            continue
        try:
            stat = Path(f"/proc/{name}/stat").read_text()
        except OSError:
            continue
        fields = stat[stat.rfind(")") + 2:].split()
        if len(fields) > 1 and fields[1] == str(me):
            out.append(int(name))
    return out


class RssSampler(threading.Thread):
    """Samples the summed resident set of this process and its live children every second (Linux only)."""

    def __init__(self):
        super().__init__(daemon=True)
        self.peak_mb = 0.0
        self.over_limit = False
        self._halt = threading.Event()

    def run(self):
        while not self._halt.is_set():
            pids = ["self"] + _child_pids()
            vals = [_status_mb(p, "VmRSS") for p in pids]
            total = sum(v for v in vals if v is not None)
            self.peak_mb = max(self.peak_mb, total)
            if total > RSS_ABORT_MB:
                self.over_limit = True
            self._halt.wait(1.0)

    def stop(self):
        self._halt.set()


# ------------------------------------------------------------------------------------------------------------
# worker side
# ------------------------------------------------------------------------------------------------------------
def _load(modname: str):
    sys.dont_write_bytecode = True
    if str(HERE) not in sys.path:
        sys.path.insert(0, str(HERE))
    return importlib.import_module(modname)


def run_one(modname: str, part: str, mode: str):
    """Executed in a spawned worker: returns (modname, part, result, pid, peak_mb, wall_s)."""
    started = time.monotonic()
    mod = _load(modname)
    label = f"[{mod.MECHANISM}:{part}]"

    def progress(*items, **kw):
        print(label, *items, flush=True)

    result = mod.run_part(part, mode=mode, progress=progress)
    json.dumps(result, allow_nan=False)
    return modname, part, result, os.getpid(), self_peak_mb(), time.monotonic() - started


def is_heavy(modname: str, part: str) -> bool:
    return modname == "w3_p3d_ramp" and part.startswith("exchange")


# ------------------------------------------------------------------------------------------------------------
# transport
# ------------------------------------------------------------------------------------------------------------
def serialize(obj) -> bytes:
    return (json.dumps(obj, indent=1, sort_keys=True, allow_nan=False, ensure_ascii=True) + "\n").encode("ascii")


def emit(name: str, raw: bytes) -> str:
    encoded = base64.b64encode(zlib.compress(raw, 9)).decode("ascii")
    size = 2048
    total = max(1, (len(encoded) + size - 1) // size)
    for i in range(total):
        say("DATA", name, i + 1, total, encoded[i * size:(i + 1) * size])
    digest = hashlib.sha256(raw).hexdigest()
    say("HASH", name, digest)
    return digest


def _non_finite_paths(obj, path="$"):
    if isinstance(obj, float) and not math.isfinite(obj):
        yield path
    elif isinstance(obj, dict):
        for k, v in obj.items():
            yield from _non_finite_paths(v, f"{path}.{k}")
    elif isinstance(obj, (list, tuple)):
        for i, v in enumerate(obj):
            yield from _non_finite_paths(v, f"{path}[{i}]")


# ------------------------------------------------------------------------------------------------------------
# driver
# ------------------------------------------------------------------------------------------------------------
def main(argv=None) -> int:
    ap = argparse.ArgumentParser()
    ap.add_argument("--mode", default="full", choices=("full", "smoke"))
    ap.add_argument("--local", action="store_true", help="skip the host check (local smoke test only)")
    ap.add_argument("--only", default="", help="comma-separated module names (local debugging only)")
    args = ap.parse_args(argv)
    started = time.monotonic()
    report({"plan": [{"phase": "admission", "of": 1, "unit": "probe"}, {"phase": "compute", "unit": "parts"},
                     {"phase": "export", "unit": "files"}]})
    report({"phase": "admission", "step": 0, "of": 1, "unit": "probe"})
    probe = hardware(admission(args.local))
    say("HARDWARE", json.dumps(probe, sort_keys=True))
    report({"phase": "admission", "step": 1, "of": 1, "unit": "probe"})

    modnames = [m for m in MODULES if not args.only or m in args.only.split(",")]
    mods = {m: _load(m) for m in modnames}
    jobs = [(m, p) for m in modnames for p in mods[m].parts(args.mode)]
    heavy = [j for j in jobs if is_heavy(*j)]
    light = [j for j in jobs if not is_heavy(*j)]
    workers = probe["workers_admitted"]
    n_light = max(1, workers - (1 if heavy and workers > 1 else 0))
    say("PLAN", json.dumps({"mode": args.mode, "parts": len(jobs), "heavy": len(heavy), "light": len(light),
                            "workers": workers, "light_workers": n_light}, sort_keys=True))
    report({"phase": "compute", "step": 0, "of": len(jobs), "unit": "parts"})

    ctx = mp.get_context("spawn")
    sampler = RssSampler()
    sampler.start()
    results: dict = {m: {} for m in modnames}
    part_wall, worker_peak, errors = {}, {}, []
    done = 0
    pools = []
    try:
        light_pool = ProcessPoolExecutor(max_workers=n_light, mp_context=ctx)
        pools.append(light_pool)
        heavy_pool = light_pool
        if heavy and workers > 1:
            heavy_pool = ProcessPoolExecutor(max_workers=1, mp_context=ctx)
            pools.append(heavy_pool)
        futures = {}
        for m, p in heavy:
            futures[heavy_pool.submit(run_one, m, p, args.mode)] = (m, p)
        for m, p in light:
            futures[light_pool.submit(run_one, m, p, args.mode)] = (m, p)
        pending = set(futures)
        while pending:
            finished, pending = wait(pending, timeout=5.0, return_when=FIRST_COMPLETED)
            if sampler.over_limit:
                raise RuntimeError(f"summed RSS exceeded {RSS_ABORT_MB} MB; aborting to protect the shared box")
            for fut in finished:
                m, p = futures[fut]
                try:
                    _, _, res, pid, peak, wall = fut.result()
                except Exception:  # keep the other parts; the run fails closed at the end
                    errors.append(f"{m}:{p}")
                    say("ERROR", m, p)
                    say(traceback.format_exc())
                    done += 1
                    report({"step": done})
                    continue
                results[m][p] = res
                part_wall[f"{m}:{p}"] = round(wall, 3)
                worker_peak[pid] = max(worker_peak.get(pid, 0.0), peak)
                done += 1
                say("PART_DONE", m, p, f"wall_s={wall:.1f}", f"worker_peak_mb={peak:.0f}")
                report({"step": done, "m": {"summed_rss_mb": round(sampler.peak_mb, 1)}})
                report({"row": "parts", "m": {"part": f"{m}:{p}", "wall_s": round(wall, 1),
                                              "worker_peak_mb": round(peak, 1)}})
    finally:
        for pool in pools:
            pool.shutdown(wait=True, cancel_futures=True)
        sampler.stop()

    report({"phase": "export", "step": 0, "of": len(modnames) + 1, "unit": "files"})
    hashes, k = {}, 0
    for m in modnames:
        mod = mods[m]
        missing = [p for p in mod.parts(args.mode) if p not in results[m]]
        if missing:
            errors.append(f"{m}: missing parts {missing}")
            raw = serialize({"mechanism": mod.MECHANISM, "partial_parts": {p: r for p, r in results[m].items()}})
            emit(f"partial_{mod.RESULTS_NAME}", raw)
            continue
        try:
            obj = mod.assemble(results[m], mode=args.mode)
            bad = list(_non_finite_paths(obj))
            if bad:
                raise ValueError(f"non-finite floats at {bad[:5]}")
            raw = serialize(obj)
        except Exception:
            errors.append(f"{m}: assemble failed")
            say("ERROR", m, "assemble")
            say(traceback.format_exc())
            emit(f"partial_{mod.RESULTS_NAME}", serialize({"mechanism": mod.MECHANISM, "partial_parts": results[m]}))
            continue
        hashes[mod.RESULTS_NAME] = emit(mod.RESULTS_NAME, raw)
        k += 1
        report({"step": k})

    parent_peak = self_peak_mb()
    conservative = parent_peak + sum(worker_peak.values())
    ledger = {"host": probe["host"], "arch": probe["arch"], "paid_usd": 0.0,
              "peak_rss_mb": round(max(conservative, sampler.peak_mb), 3),
              "peak_rss_mb_rule": "parent VmHWM plus the sum of every worker's VmHWM (an upper bound on the "
                                  "concurrent total), or the sampled concurrent total if larger",
              "peak_rss_mb_sampled_total": round(sampler.peak_mb, 3),
              "parent_peak_rss_mb": round(parent_peak, 3),
              "worker_peak_rss_mb": sorted(round(v, 3) for v in worker_peak.values()),
              "threads": THREADS, "max_workers": workers, "light_workers": n_light,
              "mode": args.mode, "summary_complete": not errors, "errors": errors,
              "file_sha256": hashes, "part_wall_s": part_wall, "wall_s": round(time.monotonic() - started, 3),
              "experiment": os.environ.get(ENV + "_EXPERIMENT"), "run": os.environ.get(ENV + "_RUN_ID"),
              "commit": os.environ.get(ENV + "_COMMIT"), "hardware": probe}
    say("LEDGER", json.dumps(ledger, sort_keys=True, allow_nan=False))
    report({"step": len(modnames) + 1})
    if errors:
        say("SUMMARY failed", json.dumps(errors))
        return 1
    say("SUMMARY complete")
    return 0


if __name__ == "__main__":
    sys.exit(main())
