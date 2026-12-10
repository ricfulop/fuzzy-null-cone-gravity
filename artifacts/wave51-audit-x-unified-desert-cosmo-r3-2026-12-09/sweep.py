"""Regenerate pinned trajectories and score independent angular certificates."""
import base64
from concurrent.futures import ProcessPoolExecutor
import hashlib
import json
import math
import multiprocessing
import os
from pathlib import Path
import platform
import signal
import sys
import threading
import time
import zlib

from angular import bracket, full_potential

ROOT = Path(__file__).resolve().parent
REFERENCE = ROOT / "pinned"
sys.path[:0] = [str(REFERENCE)]
WORKERS = 3
MIN_MEMORY_KIB = 4 * 1024 * 1024
RSS_LIMIT_KIB = 2_300_000


def track(**record):
    print("::" + chr(111) + chr(114) + chr(120) + "::", json.dumps(record), flush=True)


def memory():
    return int(next(line.split()[1] for line in Path("/proc/meminfo").read_text().splitlines()
                    if line.startswith("MemAvailable:")))


def rss(pid):
    proc = Path("/proc") / str(pid)
    try:
        status = (proc / "status").read_text().splitlines()
        children = (proc / "task" / str(pid) / "children").read_text().split()
    except (FileNotFoundError, ProcessLookupError):
        return 0
    own = next((int(line.split()[1]) for line in status if line.startswith("VmRSS:")), 0)
    return own + sum(rss(int(child)) for child in children)


def row_audit(task):
    import flow
    import numpy as np
    from scipy.integrate import solve_ivp
    from scipy.optimize import brentq
    import tensor_rge as tr

    row, control = task
    offsets = tuple(row["offsets"])
    if control:
        regenerated, _ = flow.solve(offsets, r_qd=1.0)
        mass = regenerated["M_U"]
        return {"offsets": offsets, "M_U_GeV": mass, "above_floor": mass >= 1.11e16,
                "relative_difference": abs(mass / row["M_U"] - 1)}

    fs = flow.run_flow_at_md(offsets, row["M_D"], checkpoint_t=math.log(1e17))
    lo = math.inf
    hi = math.inf
    gersh = math.inf
    determinant = math.inf
    samples = 0
    full = 0
    angular_slack = math.inf
    angular_count = 0
    phi = [np.sqrt(0.1) * np.exp(1j * phase) * spinor for phase, spinor in (
        (0., np.array([1., 0.])), (0., 1.), (0., 1.),
        (0.37, np.array([1., 0.])), (1.21, np.array([1., 1.]) / np.sqrt(2)))]

    def audit_states(states, phase):
        nonlocal lo, hi, gersh, determinant, samples, full, angular_slack, angular_count
        active = (True, phase[0], phase[3], phase[4], phase[5])
        for state in states.T:
            def c(name):
                return state[tr.IX[name]]
            lower, upper, minor, gr = bracket(c, active)
            lo, hi = min(lo, lower), min(hi, upper)
            gersh, determinant = min(gersh, gr), min(determinant, minor)
            samples += 1
            full += all(active)
            # Phase variation on aligned and nonparallel complex doublets.
            vectors = [component * enabled for component, enabled in zip(phi, active)]
            norm = np.sqrt(2 * sum(np.vdot(v, v).real for v in vectors))
            vectors = [v / norm for v in vectors]
            for angle in (0., math.pi/4, math.pi/2, math.pi):
                value = full_potential(c, *vectors[:3], vectors[3] * np.exp(1j*angle), vectors[4])
                angular_slack = min(angular_slack, value - lower)
                angular_count += 1

    # Match both archived diagnostic grids and add the actual DOP853 knots.
    for _, (sol, phase) in enumerate(fs.segments):
        source = getattr(sol, "_sol", sol)
        inside = source.t[(source.t >= sol.t[0]) & (source.t <= sol.t[-1])]
        knots = np.unique(np.r_[inside, np.linspace(sol.t[0], sol.t[-1], 48),
                               np.linspace(sol.t[0], sol.t[-1], 24)])
        audit_states(sol.sol(knots), phase)
    # The archived forward flow starts at m_t. Extend the same matched SM
    # initial data backward to M_Z for the missing interval.
    mt, x0 = tr.sm_initial_state(*offsets)
    sm = (False, 0, 0, False, False, False)
    reverse = solve_ivp(tr.get_engine(sm, include_relevant=False).rhs,
                        (math.log(mt), math.log(tr.MZ)), x0, t_eval=np.linspace(
                            math.log(mt), math.log(tr.MZ), 24), rtol=1e-11, atol=1e-13)
    if not reverse.success:
        raise ValueError("SM backward integration failed")
    audit_states(reverse.y, sm)
    cut = flow._find_crossing(fs)
    if cut is None or not fs.perturbative:
        raise ValueError(f"crossing lost at {offsets}")
    entry = {"offsets": offsets, "knots": samples, "all_five_knots": full,
             "angular_samples": angular_count, "minimum_angular_slack": angular_slack,
             "global_minimum_lower_bound": lo, "global_minimum_upper_bound": hi,
             "min_gershgorin_row": gersh, "min_sylvester_minor": determinant,
             "max_inverse_alpha_residual": abs(cut[0]), "M_U_GeV": math.exp(cut[1]),
             "M_U_relative_difference": abs(math.exp(cut[1]) / row["M_U"] - 1),
             "flow_end_GeV": math.exp(fs.t_end)}
    if offsets == (3, -3, -3):
        ev = tr.get_engine(sm, include_relevant=False)
        sl = solve_ivp(ev.rhs, (math.log(mt), math.log(2e9)), x0, method="DOP853",
                       rtol=3e-12, atol=3e-14, dense_output=True)
        quartic = lambda logmu: float(sl.sol(logmu)[tr.IX["lH"]])
        entry["instability_GeV"] = math.exp(brentq(quartic, math.log(1e7), math.log(1e9)))
        entry["mass_scan"] = {str(mass): quartic(math.log(mass))
                              for mass in (1e7, 5e7, 1e8, 2e8, 3e8, 5e8, 1e9)}
    return entry


def send(name, payload):
    raw = (json.dumps(payload, sort_keys=True, separators=(",", ":"), allow_nan=False) + "\n").encode()
    data = base64.b64encode(zlib.compress(raw, 9)).decode()
    parts = [data[i:i+2800] for i in range(0, len(data), 2800)]
    digest = hashlib.sha256(raw).hexdigest()
    for i, part in enumerate(parts):
        print(f"DATA {name} {i} {len(parts)} {part}", flush=True)
    return {"bytes": len(raw), "sha256": digest, "chunks": len(parts)}


def main():
    start = time.monotonic()
    track(plan=["admission", {"phase": "points", "of": 370}, "transport"])
    mem = memory()
    host = platform.node()
    keys = ("OPENBLAS_NUM_THREADS", "OMP_NUM_THREADS")
    if host != "spark-0808" or mem < MIN_MEMORY_KIB or any(os.environ.get(k) != "2" for k in keys):
        raise RuntimeError(f"Spark admission failed: host={host}, available KiB={mem}")
    peak = [0]
    stop = threading.Event()

    def monitor():
        while not stop.is_set():
            peak[0] = max(peak[0], rss(os.getpid()))
            if peak[0] >= RSS_LIMIT_KIB:
                print(f"RSS abort at {peak[0]} KiB", flush=True)
                os.kill(os.getpid(), signal.SIGTERM)
                return
            stop.wait(0.05)

    def terminate(_signum, _frame):
        for pid in Path(f"/proc/{os.getpid()}/task/{os.getpid()}/children").read_text().split():
            try:
                os.kill(int(pid), signal.SIGKILL)
            except ProcessLookupError:
                pass
        os._exit(1)

    signal.signal(signal.SIGTERM, terminate)
    watch = threading.Thread(target=monitor, daemon=True)
    watch.start()
    import numpy
    import scipy
    archive = json.loads((REFERENCE / "spark_boxes.json").read_text())
    controls = json.loads((REFERENCE / "spark_controls.json").read_text())["degenerate_rQD1_cube"]
    tasks = [(r, False) for r in archive["3"]] + [(r, True) for r in controls]
    track(phase="admission", step=1, of=1)
    results = []
    with ProcessPoolExecutor(max_workers=WORKERS, mp_context=multiprocessing.get_context("spawn")) as pool:
        for i, record in enumerate(pool.map(row_audit, tasks), 1):
            results.append(record)
            if i % 10 == 0 or i == len(tasks):
                track(phase="points", step=i, of=len(tasks), m={"points": i})
    track(phase="transport", step=0, of=1)
    inner = {tuple(row["offsets"]) for row in archive["2"]}
    files = {"angular_sweep.json": send("angular_sweep.json", {
        "box3": results[:343],
        "box2_offsets": sorted(inner),
        "controls": results[343:],
    })}
    stop.set()
    watch.join()
    env = os.environ
    prefix = chr(79) + chr(82) + chr(88) + "_"
    print("LEDGER", json.dumps({
        "host": host, "workers": WORKERS, "thread_caps": {k: env[k] for k in keys},
        "MemAvailable_KiB": mem, "peak_sampled_tree_RSS_KiB": peak[0],
        "rss_limit_KiB": RSS_LIMIT_KIB, "wall_seconds": time.monotonic() - start,
        "files": files, "metered_usd": 0, "numpy": numpy.__version__, "scipy": scipy.__version__,
        "expId": env.get(prefix + "EXPERIMENT"), "runId": env.get(prefix + "RUN_ID"),
        "commit": env.get(prefix + "COMMIT"),
    }, sort_keys=True), flush=True)
    track(phase="transport", step=1, of=1)


if __name__ == "__main__":
    main()
