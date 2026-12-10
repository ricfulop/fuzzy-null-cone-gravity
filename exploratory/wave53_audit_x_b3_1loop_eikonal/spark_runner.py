"""Spark compute runner for Wave 53 Track 2A independent adversarial audit (Probes 2, 3, 4)."""
import base64
from concurrent.futures import ProcessPoolExecutor, as_completed
import gzip
import hashlib
import json
import multiprocessing as mp
import os
from pathlib import Path
import platform
import signal
import sys
import threading
from time import monotonic

HERE = Path(__file__).resolve().parent
MAX_RSS_BYTES = 2_500_000_000
MIN_MEM_BYTES = 4_000_000_000
WORKERS = 3


def emit_event(**fields):
    marker = "::" + "".join(("o", "r", "x")) + ":: "
    print(marker + json.dumps(fields, allow_nan=False), flush=True)


def read_mem_available():
    for line in Path("/proc/meminfo").read_text(encoding="utf-8").splitlines():
        if line.startswith("MemAvailable:"):
            return 1024 * int(line.split()[1])
    raise RuntimeError("MemAvailable unavailable")


def rss_tree(pid):
    proc = Path("/proc") / str(pid)
    try:
        resident = int((proc / "statm").read_text(encoding="utf-8").split()[1]) * os.sysconf("SC_PAGE_SIZE")
        children = (proc / "task" / str(pid) / "children").read_text(encoding="utf-8").split()
    except (FileNotFoundError, ProcessLookupError):
        return {}
    out = {pid: resident}
    for ch in children:
        out.update(rss_tree(int(ch)))
    return out


def watch_rss(stop, peak):
    while not stop.is_set():
        pids = rss_tree(os.getpid())
        total = sum(pids.values())
        if total > peak[0]:
            peak[0] = total
        if total > MAX_RSS_BYTES:
            print("RSS limit exceeded", file=sys.stderr, flush=True)
            for pid in set(pids) - {os.getpid()}:
                try:
                    os.kill(pid, signal.SIGKILL)
                except ProcessLookupError:
                    pass
            os._exit(5)
        stop.wait(0.1)


def export_payload(label, obj):
    plain = (json.dumps(obj, sort_keys=True, allow_nan=False, separators=(",", ":")) + "\n").encode("utf-8")
    packed = gzip.compress(plain, mtime=0)
    chunks = [packed[i:i + 2048] for i in range(0, len(packed), 2048)]
    plain_sha = hashlib.sha256(plain).hexdigest()
    packed_sha = hashlib.sha256(packed).hexdigest()
    print(f"PAYLOAD {label} {len(chunks)} {plain_sha} {packed_sha}", flush=True)
    for idx, block in enumerate(chunks):
        block_sha = hashlib.sha256(block).hexdigest()
        print(f"CHUNK {label} {idx} {block_sha} {base64.b64encode(block).decode('ascii')}", flush=True)
    return plain_sha


def _run_disk_task(spec):
    energy, include_real = spec
    import probe4_disk_tanhsinh as p4
    return p4.run_disk_energy(energy, include_real=include_real)


def _run_box_task(alpha):
    import probe2_eikonal_sewing as p2
    return p2.run_box_alpha(alpha)


def _run_unresolved_task(_):
    import probe2_eikonal_sewing as p2
    return p2.run_unresolved_refinement()


def _run_angular_task(alpha):
    import probe2_eikonal_sewing as p2
    return p2.run_angular_sewing(alpha)


def _run_shapiro_task(alpha):
    import probe3_shapiro_a13 as p3
    return p3.run_shapiro_alpha(alpha)


def _run_bump_roots_task(_):
    import probe3_shapiro_a13 as p3
    return p3.refine_lowest_bump_crossing()


def _run_a13_task(_):
    import probe3_shapiro_a13 as p3
    return p3.run_a13_audit()


def map_stage(pool, label, fn, inputs):
    emit_event(phase=label, step=0, of=len(inputs), unit="tasks")
    futs = {pool.submit(fn, item): idx for idx, item in enumerate(inputs)}
    out = [None] * len(inputs)
    for done, fut in enumerate(as_completed(futs), 1):
        out[futs[fut]] = fut.result()
        if done == len(inputs) or done % 20 == 0 or len(inputs) <= 12:
            emit_event(phase=label, step=done, of=len(inputs), unit="tasks")
    return out


def main(workload):
    sys.path.insert(0, str(HERE))
    mem_avail = read_mem_available()
    host = platform.node().split(".")[0]
    if host != "spark-0808" or platform.machine() != "aarch64" or mem_avail < MIN_MEM_BYTES:
        raise SystemExit(f"Spark admission denied on {host}/{platform.machine()}: {mem_avail} bytes")
    for var in ("OPENBLAS_NUM_THREADS", "OMP_NUM_THREADS"):
        if os.environ.get(var) != "2":
            raise SystemExit(f"{var} must be 2")

    t0 = monotonic()
    peak = [0]
    stop = threading.Event()
    watcher = threading.Thread(target=watch_rss, args=(stop, peak), daemon=True)
    watcher.start()
    digests = {}

    try:
        with ProcessPoolExecutor(max_workers=WORKERS, mp_context=mp.get_context("spawn")) as pool:
            if workload == "probes2_3":
                import probe2_eikonal_sewing as p2
                import probe3_shapiro_a13 as p3
                alphas_box = list(p2.BOX_ALPHAS)
                alphas_shapiro = p3.shapiro_alpha_grid()
                emit_event(plan=[
                    {"phase": "admission", "of": 1},
                    {"phase": "probe2_cuts", "of": len(alphas_box), "unit": "tasks"},
                    {"phase": "probe2_unresolved", "of": 1, "unit": "tasks"},
                    {"phase": "probe2_angular", "of": len(alphas_box), "unit": "tasks"},
                    {"phase": "probe3_shapiro", "of": len(alphas_shapiro), "unit": "tasks"},
                    {"phase": "probe3_bump_roots", "of": 1, "unit": "tasks"},
                    {"phase": "probe3_a13", "of": 1, "unit": "tasks"},
                    {"phase": "export", "of": 1},
                ])
                emit_event(phase="admission", step=1, of=1, spend=0)

                cuts_data = map_stage(pool, "probe2_cuts", _run_box_task, alphas_box)
                digests["probe2_cuts"] = export_payload("probe2_cuts", cuts_data)

                unres_data = map_stage(pool, "probe2_unresolved", _run_unresolved_task, [None])[0]
                digests["probe2_unresolved"] = export_payload("probe2_unresolved", unres_data)

                ang_data = map_stage(pool, "probe2_angular", _run_angular_task, alphas_box)
                digests["probe2_angular"] = export_payload("probe2_angular", ang_data)

                shap_data = map_stage(pool, "probe3_shapiro", _run_shapiro_task, alphas_shapiro)
                digests["probe3_shapiro"] = export_payload("probe3_shapiro", shap_data)

                bump_data = map_stage(pool, "probe3_bump_roots", _run_bump_roots_task, [None])[0]
                digests["probe3_bump_roots"] = export_payload("probe3_bump_roots", bump_data)

                a13_data = map_stage(pool, "probe3_a13", _run_a13_task, [None])[0]
                digests["probe3_a13"] = export_payload("probe3_a13", a13_data)

            elif workload == "probe4_disk":
                # Submit heaviest job (625) first so all 3 workers stay well load-balanced
                specs = [(625, True), (1600, False), (250, True), (100, True), (64, True)]
                emit_event(plan=[
                    {"phase": "admission", "of": 1},
                    {"phase": "probe4_disk", "of": len(specs), "unit": "tasks"},
                    {"phase": "export", "of": 1},
                ])
                emit_event(phase="admission", step=1, of=1, spend=0)
                emit_event(phase="probe4_disk", step=0, of=len(specs), unit="tasks")
                futs = {pool.submit(_run_disk_task, sp): sp[0] for sp in specs}
                results_by_e = {}
                for done, fut in enumerate(as_completed(futs), 1):
                    energy = futs[fut]
                    res = fut.result()
                    results_by_e[energy] = res
                    lbl = f"probe4_disk_{energy}"
                    digests[lbl] = export_payload(lbl, res)
                    emit_event(phase="probe4_disk", step=done, of=len(specs), unit="tasks")
                ordered = [results_by_e[e] for e in (64, 100, 250, 625, 1600)]
                digests["probe4_disk"] = export_payload("probe4_disk", ordered)
            elif workload == "probe3_a13_only":
                emit_event(plan=[
                    {"phase": "admission", "of": 1},
                    {"phase": "probe3_a13", "of": 1, "unit": "tasks"},
                    {"phase": "export", "of": 1},
                ])
                emit_event(phase="admission", step=1, of=1, spend=0)
                a13_data = map_stage(pool, "probe3_a13", _run_a13_task, [None])[0]
                digests["probe3_a13"] = export_payload("probe3_a13", a13_data)
            else:
                raise ValueError(f"Unknown workload: {workload}")
    finally:
        stop.set()
        watcher.join()

    emit_event(phase="export", step=1, of=1, spend=0)
    prefix = "".join(("O", "R", "X"))
    identity = {k: os.environ.get(f"{prefix}_{k}") for k in ("RUN_ID", "EXPERIMENT", "COMMIT")}
    completion = {
        "host": host,
        "architecture": platform.machine(),
        "mem_available_bytes": mem_avail,
        "rss_peak_bytes": peak[0],
        "max_workers": WORKERS,
        "spend_usd": 0,
        "runtime_seconds": monotonic() - t0,
        "threads": {"OMP_NUM_THREADS": 2, "OPENBLAS_NUM_THREADS": 2},
        "workload": workload,
        "identity": identity,
        "digests": digests,
    }
    print("COMPLETE " + json.dumps(completion, sort_keys=True, allow_nan=False), flush=True)


if __name__ == "__main__":
    main(sys.argv[1])
