"""Run the six CPU pre-flight points from a frozen snapshot."""

from concurrent.futures import ProcessPoolExecutor, as_completed
import json
from pathlib import Path
from time import perf_counter

from preflight import run_point


def event(**kwargs):
    marker = chr(111) + chr(114) + chr(120)
    print(f"::{marker}:: {json.dumps(kwargs, allow_nan=False)}", flush=True)


def export(name, payload):
    output = Path(__file__).resolve().parent / name
    output.write_text(json.dumps(payload, indent=2, allow_nan=False) + "\n")
    print(f"Saved {output.name}", flush=True)


def main():
    event(step=1, of=1, unit="environment")
    started = perf_counter()
    event(phase="preflight", step=0, of=6, unit="points")
    rows = []
    print("CONFIG 10D Omega=0, m^2=1, E and damped L epsilon=1, N=2,3,4, three seeds per step size",
          flush=True)
    with ProcessPoolExecutor(max_workers=3) as pool:
        futures = [pool.submit(run_point, n, sig) for n in (2, 3, 4) for sig in ("E", "L")]
        for future in as_completed(futures):
            point = future.result()
            rows.append(point)
            print(
                f"GATE {point['signature']} N={point['n']} "
                f"{json.dumps(point['gate']['checks'], allow_nan=False)} "
                f"reference ESS={point['reference']['reference_overlap']['raw_weight_ess']:.3f}",
                flush=True,
            )
            event(row="points", m={
                "point": f"{point['signature']}, N={point['n']}",
                "pass_gate": int(point["gate"]["pass"]),
            })
            event(step=len(rows), t=perf_counter()-started)
    rows.sort(key=lambda row: (row["signature"], row["n"]))
    gate = all(point["gate"]["pass"] for point in rows)
    export("preflight_results.json", {
        "elapsed_cpu_wall_s": perf_counter()-started, "gate_pass": gate, "points": rows,
    })
    print(f"FINAL cpu_preflight_pass={str(gate).lower()} Pass points={sum(p['gate']['pass'] for p in rows)}/6",
          flush=True)
    event(m={"gate_pass": int(gate)})


if __name__ == "__main__":
    main()
