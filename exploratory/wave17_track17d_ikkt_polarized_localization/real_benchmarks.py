"""Run only the budgeted fixed-mass quadratures and retain completed sectors."""
from datetime import datetime, timezone
import json
import os
from pathlib import Path
from time import process_time

from localization import BudgetReached, CPU_CAP, OMEGAS, partitions, sector


def write_json(path, data):
    path.write_text(json.dumps(data, indent=2, allow_nan=False) + "\n")


def run(output):
    start = process_time()
    deadline = start + CPU_CAP
    data = dict(start_utc=datetime.now(timezone.utc).isoformat(),
                thread_caps={name: os.environ.get(name) for name in
                             ("OMP_NUM_THREADS", "OPENBLAS_NUM_THREADS", "MKL_NUM_THREADS", "TORCH_NUM_THREADS")},
                cpu_cap=CPU_CAP, stopped=False, sectors=[])
    if list(data["thread_caps"].values()) != ["2", "2", "2", "4"]:
        raise SystemExit("Set the thread caps documented in README.md")
    try:
        for n in (3, 4):
            for omega in OMEGAS:
                for sizes in partitions(n):
                    row = sector(sizes, omega, deadline)
                    data["sectors"].append(row)
                    data["cpu_seconds"] = process_time() - start
                    write_json(output, data)
                    g, a = (row["methods"][name] for name in ("gauss", "adaptive"))
                    print(n, omega, sizes, "CPU", round(row["cpu_seconds"], 3),
                          "relative Z gap", abs(a["Z"]-g["Z"])/g["Z"],
                          [item["status"] for item in row["cubature"]], flush=True)
    except BudgetReached:
        data["stopped"] = True
    data["cpu_seconds"] = process_time() - start
    write_json(output, data)
    return data


if __name__ == "__main__":
    run(Path("real_benchmarks.json"))
