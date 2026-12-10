"""Three-worker DGX Spark complete 69-state 2-loop + 5-field copositivity grid sweep with RSS guard (R5)."""
from __future__ import annotations

import base64
from concurrent.futures import ProcessPoolExecutor
import hashlib
from itertools import product
import json
import multiprocessing
import os
from pathlib import Path
import platform
import signal
import threading
import time
import zlib

WORKERS = 3
RSS_KIB = 2_500_000
MIN_AVAILABLE_KIB = 4 * 1024 * 1024


def memory_kib() -> int:
    return int(
        next(
            line.split()[1]
            for line in Path("/proc/meminfo").read_text().splitlines()
            if line.startswith("MemAvailable:")
        )
    )


def process_tree(pid: int) -> int:
    directory = Path(f"/proc/{pid}")
    try:
        status = (directory / "status").read_text().splitlines()
    except (FileNotFoundError, ProcessLookupError):
        return 0
    rss = next((int(item.split()[1]) for item in status if item.startswith("VmRSS:")), 0)
    children: set[str] = set()
    for child_file in (directory / "task").glob("*/children"):
        try:
            children.update(child_file.read_text().split())
        except (FileNotFoundError, ProcessLookupError):
            continue
    return rss + sum(process_tree(int(child)) for child in children)


def report(**record) -> None:
    prefix = "::" + "".join(chr(c) for c in (111, 114, 120)) + "::"
    print(prefix, json.dumps(record), flush=True)


def send(name: str, value) -> dict:
    raw = (json.dumps(value, sort_keys=True, allow_nan=False, separators=(",", ":")) + "\n").encode()
    digest = hashlib.sha256(raw).hexdigest()
    payload = base64.b64encode(zlib.compress(raw, 9)).decode()
    chunks = [payload[i:i + 3000] for i in range(0, len(payload), 3000)]
    for i, chunk in enumerate(chunks):
        print(f"DATA {name} {i} {len(chunks)} {chunk}", flush=True)
    print(f"HASH {name} {digest}", flush=True)
    return {"sha256": digest, "bytes": len(raw), "chunks": len(chunks)}


def _solve_canonical(offsets: tuple[int, int, int]) -> dict:
    from flow import box_point
    return box_point(offsets)


def _solve_control(task: tuple[str, tuple[int, int, int], float, float, float]) -> dict:
    label, offsets, r_qd, m_phi1, m_phi2 = task
    from flow import box_point
    row = box_point(offsets, r_qd=r_qd, m_phi1=m_phi1, m_phi2=m_phi2)
    row["control_label"] = label
    row["M_Phi1_GeV"] = m_phi1
    row["M_Phi2_GeV"] = m_phi2
    return row


def main() -> None:
    start = time.monotonic()
    report(phase="admission", step=0, of=1)
    available = memory_kib()
    print("ADMISSION", json.dumps({"MemAvailable_KiB": available, "workers": WORKERS}), flush=True)
    if available < MIN_AVAILABLE_KIB:
        raise RuntimeError(f"Spark has less than 4 GiB available ({available} KiB)")

    stop = threading.Event()
    peak = [0]

    def watch() -> None:
        while not stop.is_set():
            rss = process_tree(os.getpid())
            peak[0] = max(rss, peak[0])
            if rss > RSS_KIB:
                print(f"RSS guard exceeded: {rss} KiB > {RSS_KIB} KiB", flush=True)
                os.killpg(os.getpgrp(), signal.SIGTERM)
                return
            stop.wait(0.05)

    import numpy
    import scipy
    from model import GATE, LAMBDA_SP_TIGHT, P, PARAMETER_SHA256

    report(phase="admission", step=1, of=1)

    # 1. Full 343-point +/-3sigma canonical C1a-N1 box (125-point +/-2sigma box first)
    offsets = list(product(range(-3, 4), repeat=3))
    offsets.sort(key=lambda row: (max(map(abs, row)) > 2, row))

    # 2. Control suite: 27-point degenerate r_QD=1.0 cube + 4-point M_Phi1 scan
    ctrl_tasks: list[tuple[str, tuple[int, int, int], float, float, float]] = [
        ("degenerate_rQD1", o, 1.0, float(P["M_Phi1"]), float(P["M_Phi2"]))
        for o in product((-3, 0, 3), repeat=3)
    ]
    for mp1 in (1.5e8, 2.0e8, 3.0e8, 5.0e8):
        ctrl_tasks.append((f"thermal_MPhi1_{mp1:.1e}", (0, 0, 0), float(P["r_QD"]), mp1, 4.0 * mp1))

    rows: list[dict] = []
    ctrl_rows: list[dict] = []

    with ProcessPoolExecutor(max_workers=WORKERS, mp_context=multiprocessing.get_context("spawn")) as pool:
        monitor = threading.Thread(target=watch, daemon=True)
        monitor.start()

        futs_box = [pool.submit(_solve_canonical, row) for row in offsets]
        for i, fut in enumerate(futs_box, 1):
            rows.append(fut.result())
            if i == 125 or i % 15 == 0 or i == len(offsets):
                report(phase="boxes", step=i, of=len(offsets), m={"points": i})

        futs_ctrl = [pool.submit(_solve_control, t) for t in ctrl_tasks]
        for j, fut in enumerate(futs_ctrl, 1):
            ctrl_rows.append(fut.result())
            if j % 8 == 0 or j == len(ctrl_tasks):
                report(phase="controls", step=j, of=len(ctrl_tasks), m={"controls": j})

    stop.set()
    monitor.join()

    report(phase="transport", step=0, of=1)
    grids = {
        "parameter_sha256": PARAMETER_SHA256,
        "2": sorted(rows[:125], key=lambda r: r["offsets"]),
        "3": sorted(rows, key=lambda r: r["offsets"]),
    }
    deg_cube = sorted(
        [r for r in ctrl_rows if r["control_label"] == "degenerate_rQD1"],
        key=lambda r: r["offsets"],
    )
    deg_mus = [float(r["M_U"]) for r in deg_cube]
    deg_central = next(float(r["M_U"]) for r in deg_cube if tuple(r["offsets"]) == (0, 0, 0))
    deg_pass = sum(1 for v in deg_mus if float(GATE["MU_floor_GeV"]) < v < LAMBDA_SP_TIGHT)
    controls_payload = {
        "parameter_sha256": PARAMETER_SHA256,
        "degenerate_rQD1_cube": deg_cube,
        "degenerate_rQD1_summary": {
            "central_M_U_GeV": deg_central,
            "min_M_U_GeV": min(deg_mus),
            "max_M_U_GeV": max(deg_mus),
            "pass_count": deg_pass,
        },
        "thermal_MPhi1_scan": sorted(
            [r for r in ctrl_rows if r["control_label"].startswith("thermal_MPhi1_")],
            key=lambda r: r["M_Phi1_GeV"],
        ),
    }
    files = {
        "spark_boxes.json": send("spark_boxes.json", grids),
        "spark_controls.json": send("spark_controls.json", controls_payload),
    }
    total_knots = sum(int(r.get("knots_evaluated", 0)) for r in rows) + sum(int(r.get("knots_evaluated", 0)) for r in ctrl_rows)
    ledger = {
        "parameter_sha256": PARAMETER_SHA256,
        "MemAvailable_KiB": available,
        "peak_sampled_tree_RSS_KiB": peak[0],
        "rss_limit_KiB": RSS_KIB,
        "workers": WORKERS,
        "thread_caps": {
            key: os.environ.get(key, "")
            for key in ("OPENBLAS_NUM_THREADS", "OMP_NUM_THREADS", "MKL_NUM_THREADS", "VECLIB_MAXIMUM_THREADS", "NUMEXPR_NUM_THREADS")
        },
        "host": platform.node(),
        "architecture": platform.machine(),
        "python": platform.python_version(),
        "numpy": numpy.__version__,
        "scipy": scipy.__version__,
        "rows_boxes": len(rows),
        "rows_controls": len(ctrl_rows),
        "total_knots_evaluated": total_knots,
        "task_errors": 0,
        "elapsed_s": time.monotonic() - start,
        "paid_usd": 0,
        "files": files,
    }
    print("LEDGER", json.dumps(ledger, sort_keys=True), flush=True)
    report(phase="transport", step=1, of=1)
    print("SUMMARY complete", flush=True)


if __name__ == "__main__":
    main()
