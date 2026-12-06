"""Single-threaded, tracked Spark admission, fixed-case checks and evidence."""
import argparse
import base64
import hashlib
import json
import os
from pathlib import Path
import platform
import resource
import signal
import sys
import time
import zlib

ROOT = Path(__file__).resolve().parent
OUT = ROOT / "results"
DESIGN = json.loads((ROOT / "design_gate.json").read_text())
THREADS = ("OMP_NUM_THREADS", "OPENBLAS_NUM_THREADS", "MKL_NUM_THREADS",
           "BLIS_NUM_THREADS", "VECLIB_MAXIMUM_THREADS", "NUMEXPR_NUM_THREADS")


def marker(phase, step, total, unit, **measures):
    tag = bytes([111, 114, 120]).decode()
    event = dict(phase=phase, step=step, unit=unit, m=measures)
    if total is not None:
        event["of"] = total
    print(f"::{tag}:: " + json.dumps(event, allow_nan=False), flush=True)


def identity():
    return dict(host=platform.node(), arch=platform.machine(), os=sys.platform,
                exp_run_id=os.getenv(bytes([79, 82, 88]).decode() + "_RUN_ID"),
                threads=1, paid_usd=0)


def admission():
    conf = DESIGN["load"]
    minimum = max(conf["min_mem_gb"], conf["mem_peak_factor"] * conf["peak_est_GB"])
    load = os.getloadavg()[0]
    memory = next(int(line.split()[1]) * 1024 / 1e9 for line in
                  Path("/proc/meminfo").read_text().splitlines()
                  if line.startswith("MemAvailable:"))
    return dict(load1=load, mem_avail_gb=memory, mem_floor_gb=minimum,
                admitted=load <= conf["max_load1"] and memory >= minimum)


def meter(start):
    rss = resource.getrusage(resource.RUSAGE_SELF).ru_maxrss
    return dict(wall_s=time.monotonic() - start,
                core_s=time.process_time(),
                peak_rss_mb=rss * (1024 if sys.platform.startswith("linux") else 1) / 1e6)


def strict(obj):
    return json.dumps(obj, allow_nan=False, sort_keys=True)


def evidence(name, raw):
    encoded = base64.b64encode(zlib.compress(raw, 1)).decode()
    total = (len(encoded) + 2999) // 3000
    for i in range(total):
        print(f"DATA {name} {i+1} {total} {encoded[3000*i:3000*(i+1)]}", flush=True)
    print(f"HASH {name} {hashlib.sha256(raw).hexdigest()}", flush=True)


def compare(current, archive, mac):
    from kernel.check import FIELDS, grade, relative
    import numpy as np

    conf = DESIGN["kernel"]
    limits = dict(action=conf["portable_action_phase_limit"],
                  phase=conf["portable_action_phase_limit"],
                  force=conf["portable_force_limit"],
                  determinant_phase=conf["portable_action_phase_limit"])
    rows = []
    for c, a, m in zip(current["cases"], archive["cases"], mac["cases"], strict=True):
        if not c["index"] == a["index"] == m["index"]:
            raise ValueError("case identities differ")
        row = dict(action=abs(c["action"] - m["action"]),
                   phase=abs(complex(*c["phase"]) - complex(*m["phase"])),
                   force=relative(np.array(c["gradient"]), np.array(m["gradient"])),
                   determinant_phase=abs(complex(*c["determinant_unit_phase"]) -
                                         complex(*a["determinant_unit_phase"])))
        row["archive_residual_deltas"] = {k: abs(c[k] - a[k]) for k in FIELDS}
        row["config_exact"] = c["config"] == m["config"]
        row["passed"] = (row["config_exact"] and
                         all(row[k] <= v for k, v in limits.items()) and
                         all(row["archive_residual_deltas"][k] <= conf[v] for k, v in FIELDS.items()))
        rows.append(row)
    passed = (grade(current) == grade(archive) == grade(mac) == "PASS"
              and len(rows) == conf["mac_cases"] and all(r["passed"] for r in rows))
    return dict(passed=passed, limits=limits, cases=rows)


def spark_versions():
    import numpy as np
    import scipy

    versions = dict(python=platform.python_version(), numpy=np.__version__, scipy=scipy.__version__)
    print("VERSIONS " + strict(versions), flush=True)
    if versions != dict(python="3.12.3", numpy="1.26.4", scipy="1.11.4"):
        raise RuntimeError("Spark dependency pin mismatch")
    return versions


def run_preflight():
    from kernel.check import run

    versions = spark_versions()
    marker("fixed-configurations", 0, 5, "cases")
    current = run(lambda step: marker("fixed-configurations", step, 5, "cases", cases=step))
    marker("archive-agreement", 0, 1, "check")
    archive = json.loads((OUT / "archive_24o_kernel.json").read_text())
    mac = json.loads((OUT / "mac_replay.json").read_text())
    comparison = compare(current, archive, mac)
    result = current | dict(comparison=comparison, versions=versions)
    evidence("kernel.json", (strict(result) + "\n").encode())
    marker("archive-agreement", 1, 1, "check",
           portable_pass=int(comparison["passed"]), cpu_s=time.process_time())
    return "complete" if comparison["passed"] else "portability-failed"


def run_chain(config, row, cpu_base=0.0, prefix=""):
    from hashlib import sha256
    from kernel.check import grade
    from sampler import location, record_chunk

    start, chunk = config["start"], config["chunk"]
    if start not in DESIGN["starts"] or chunk not in (0, 1, 2):
        raise ValueError("invalid start or chunk")
    kernel = OUT / "kernel.json"
    raw = kernel.read_bytes()
    result = json.loads(raw)
    digest = sha256(raw).hexdigest()
    rows = [json.loads(line) for line in (OUT/"cpu_ledger.jsonl").read_text().splitlines()]
    proof = [job for job in rows if job.get("exp_run_id") == config["portability_run_id"]]
    if (digest != config["kernel_sha256"] or grade(result) != "PASS"
            or not result["comparison"]["passed"] or len(proof) != 1):
        raise RuntimeError("Spark portability certificate missing")
    verified = proof[0]
    if (verified["stage"] != "task0" or verified["status"] != "complete"
            or verified.get("artifact_sha256", {}).get("kernel.json") != digest
            or verified["arch"] != "aarch64" or not verified["admitted"]):
        raise RuntimeError("Spark portability provenance differs from the selected run")
    row.update(stage="chain", start=start, chunk=chunk,
               portability_run_id=config["portability_run_id"])
    caps = DESIGN["cpu_caps_s"]
    cap = caps["measurement_chunk"] if chunk else caps["warmup"]
    row["cap_core_s"] = cap
    row["versions"] = spark_versions()
    target = DESIGN["hmc"]["warmup_target_sweeps"] if chunk == 0 else None
    progress = lambda n, a: marker(prefix + "sampling", n, target, "sweeps", sweeps=n, acceptance=a)
    progress(0, 0)
    attrs = record_chunk(start, chunk, cap, row["load1"], cpu_base, progress,
                         previous_sha=config.get("previous_sha256"))
    marker(prefix + "sampling", attrs["sweep_count"], attrs["sweep_count"], "sweeps",
           sweeps=attrs["sweep_count"], acceptance=attrs["acceptance"], c5=attrs["c5"])
    marker(prefix + "checkpoint", 0, 1, "archive")
    path = location(start, chunk)
    evidence(path.name, path.read_bytes())
    marker(prefix + "checkpoint", 1, 1, "archive", cpu_s=time.process_time())
    row.update(attrs)
    return attrs["status"]


def check_identity(row):
    if not (row["exp_run_id"] and row["os"] == "linux" and row["arch"] == "aarch64"
            and row["host"] == DESIGN["host"]["hostname"]):
        raise RuntimeError("tracked Linux aarch64 Spark host required")


def chain_series(config, start_wall):
    """Serial chunks in one tracked job, with a saved archive at every boundary."""
    caps = DESIGN["cpu_caps_s"]
    chunks = config["chunks"]
    if chunks not in ([0, 1, 2], [1, 2], [0], [1], [2]):
        raise ValueError("chunks must be a supported ordered range")
    cap = sum(caps["warmup"] if chunk == 0 else caps["measurement_chunk"] for chunk in chunks)
    resource.setrlimit(resource.RLIMIT_CPU, (cap, cap))
    prior = config.get("previous_sha256")
    previous_cpu = 0.0
    previous_wall = start_wall
    for chunk in chunks:
        row = identity() | dict(stage="chain", status="error", start=config["start"],
                                chunk=chunk, load1=None, mem_avail_gb=None)
        prefix = f"c{chunk}_"
        marker(prefix + "admission", 0, 1, "check")
        try:
            check_identity(row)
            row.update(admission())
            marker(prefix + "admission", 1, 1, "check")
            if not row["admitted"]:
                row["status"] = "resource-blocked"
            else:
                row["status"] = run_chain(config | dict(chunk=chunk, previous_sha256=prior),
                                          row, previous_cpu, prefix)
                prior = row["sha256"]
        finally:
            row.update(meter(previous_wall))
            lifetime_cpu = row["core_s"]
            row["core_s"] -= previous_cpu
            print("LEDGER " + strict(row), flush=True)
            previous_cpu, previous_wall = lifetime_cpu, time.monotonic()
        if row["status"] != "complete":
            print("SUMMARY " + row["status"], flush=True)
            return
    print("SUMMARY complete", flush=True)


def timeout(*_args):
    raise TimeoutError("process CPU deadline reached")


def main():
    args = argparse.ArgumentParser()
    args.add_argument("--mac-replay", action="store_true")
    options = args.parse_args()
    start = time.monotonic()
    if any(os.getenv(k) != "1" for k in THREADS):
        raise RuntimeError("single-thread environment missing")
    if options.mac_replay:
        from kernel.check import run
        (OUT / "mac_replay.json").write_text(strict(run()) + "\n")
        print("LOCAL " + strict(identity() | meter(start)))
        return
    config_path = ROOT / "run_chunk.json"
    config = json.loads(config_path.read_text()) if config_path.exists() else None
    if config and "chunks" in config:
        chain_series(config, start)
        return
    kind = {"stage": "chain", "start": config["start"], "chunk": config["chunk"]} if config else {}
    row = identity() | dict(stage="task0", status="error", start=None,
                            load1=None, mem_avail_gb=None) | kind
    marker("admission", 0, 1, "check")
    try:
        check_identity(row)
        row.update(admission())
        marker("admission", 1, 1, "check")
        if not row["admitted"]:
            row["status"] = "resource-blocked"
            return
        if config:
            caps = DESIGN["cpu_caps_s"]
            cap = caps["measurement_chunk"] if config["chunk"] else caps["warmup"]
            resource.setrlimit(resource.RLIMIT_CPU, (cap, cap))
            row["status"] = run_chain(config, row)
        else:
            signal.signal(signal.SIGPROF, timeout)
            signal.setitimer(signal.ITIMER_PROF, 120)
            row["status"] = run_preflight()
    finally:
        signal.setitimer(signal.ITIMER_PROF, 0)
        row.update(meter(start))
        print("LEDGER " + strict(row), flush=True)
        print("SUMMARY " + row["status"], flush=True)


if __name__ == "__main__":
    main()
