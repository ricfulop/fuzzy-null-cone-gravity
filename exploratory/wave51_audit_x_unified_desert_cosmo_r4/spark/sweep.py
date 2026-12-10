"""Spark re-integration of the audited R4 box grids with lane instrumentation (audit probe B).

Runs from the snapshot repository root (see run.sh).  For the central point, every row of the
+/-3 sigma box (which contains the +/-2 sigma box), the 27 degenerate r_QD = 1 rows and the four
thermal M_Phi1 control rows it re-runs the AUDITED flow solve (object under test, called exactly as
the audited Spark runner's box_point does), instrumented in this process by wrapping two module
functions of the audited flow (no audited file is edited):
  * flow._integrate_piecewise  -> records every piecewise call (events requested, start phase);
  * flow._apply_threshold      -> records every applied threshold event (phase and full state
                                  before and after, so every coupling assignment is visible).
At >= 200 knots per row spanning m_t .. flow end (with knots exactly at and just beside every
threshold, on both sides) it evaluates the lane's independent angular certificate (angular.py), and
for each box offset it runs the lane's independent two-loop SM backward extension (sm_backward.py)
from the audited m_t boundary values (object under test).

Output: progress lines (tagged), per-row timing lines, then each payload as lossless chunked
base64(zlib) DATA lines with a SHA-256 HASH line, then a SUMMARY line and an rss_kib= line.
"""
from __future__ import annotations

import argparse
import base64
from concurrent.futures import FIRST_COMPLETED, ProcessPoolExecutor, wait
import hashlib
import importlib.util
from itertools import product
import json
import math
import multiprocessing
import os
from pathlib import Path
import platform
import resource
import sys
import threading
import time
import zlib

THREAD_KEYS = ("OPENBLAS_NUM_THREADS", "OMP_NUM_THREADS", "MKL_NUM_THREADS",
               "NUMEXPR_NUM_THREADS", "VECLIB_MAXIMUM_THREADS")
for _k in THREAD_KEYS:
    os.environ.setdefault(_k, "2")

import numpy as np  # noqa: E402

SPARK = Path(__file__).resolve().parent
LANE = SPARK.parent
REPO = LANE.parents[1]
R4_DIR = REPO / "exploratory" / "wave51_unified_desert_cosmo_r4"

MAX_WORKERS = 3
MIN_AVAILABLE_KIB = 4194304
MAX_RSS_KIB = 2441406
TAG = "::" + "".join(chr(c) for c in (111, 114, 120)) + "::"
CHUNK = 3000
DEFAULT_KNOTS = 220
EDGE_DELTA = 1e-3
SMOKE = ("central", "box:-3:-3:-3", "box:0:3:0", "deg:0:0:0")


# ---------------------------------------------------------------------------
# helpers shared by parent and workers
# ---------------------------------------------------------------------------
def progress(**rec) -> None:
    print(TAG, json.dumps(rec, separators=(",", ":"), sort_keys=True), flush=True)


def _lane_module(name: str):
    spec = importlib.util.spec_from_file_location(f"lane_probe_b_{name}", LANE / f"{name}.py")
    mod = importlib.util.module_from_spec(spec)
    sys.modules[spec.name] = mod
    spec.loader.exec_module(mod)
    return mod


def _clean(o):
    """JSON-safe copy: numpy scalars to Python, tuples to lists, non-finite floats to None."""
    if isinstance(o, dict):
        return {str(k): _clean(v) for k, v in o.items()}
    if isinstance(o, (list, tuple)):
        return [_clean(v) for v in o]
    if isinstance(o, (bool, np.bool_)):
        return bool(o)
    if isinstance(o, (int, np.integer)):
        return int(o)
    if isinstance(o, (float, np.floating)):
        v = float(o)
        return v if math.isfinite(v) else None
    if o is None or isinstance(o, str):
        return o
    raise TypeError(f"unserialisable {type(o).__name__}")


def _b64(arr: np.ndarray, dtype: str) -> str:
    return base64.b64encode(np.ascontiguousarray(arr, dtype=dtype).tobytes()).decode()


def task_list() -> list[dict]:
    from_params = json.loads((R4_DIR / "parameters.json").read_text())
    tasks = [{"label": "central", "kind": "central", "offsets": [0, 0, 0],
              "r_qd": None, "m_phi1": None, "m_phi2": None}]
    offs = list(product(range(-3, 4), repeat=3))
    offs.sort(key=lambda row: (max(map(abs, row)) > 2, row))  # audited runner order
    for o in offs:
        tasks.append({"label": "box:%d:%d:%d" % o, "kind": "box", "offsets": list(o),
                      "r_qd": None, "m_phi1": None, "m_phi2": None})
    m1, m2 = float(from_params["M_Phi1"]), float(from_params["M_Phi2"])
    for o in product((-3, 0, 3), repeat=3):
        tasks.append({"label": "deg:%d:%d:%d" % o, "kind": "degenerate", "offsets": list(o),
                      "r_qd": 1.0, "m_phi1": m1, "m_phi2": m2})
    for mp1 in (1.5e8, 2.0e8, 3.0e8, 5.0e8):
        tasks.append({"label": f"thermal:{mp1:.1e}", "kind": "thermal", "offsets": [0, 0, 0],
                      "r_qd": float(from_params["r_QD"]), "m_phi1": mp1, "m_phi2": 4.0 * mp1})
    return tasks


# ---------------------------------------------------------------------------
# worker side
# ---------------------------------------------------------------------------
_W: dict = {}


def _init_worker() -> None:
    if _W:
        return
    if str(R4_DIR) not in sys.path:
        sys.path.insert(0, str(R4_DIR))
    import copositivity  # noqa: F401  (audited, object under test)
    import flow
    import tensor_rge as tr
    _W.update(flow=flow, tr=tr, cop=sys.modules["copositivity"],
              ang=_lane_module("angular"), smb=_lane_module("sm_backward"),
              stack=[], log=[])
    orig_int = flow._integrate_piecewise
    orig_apply = flow._apply_threshold

    def integrate(x_start, t_start, t_end, ph_start, events, **kw):
        ctx = {
            "t_start": float(t_start), "t_end": float(t_end), "ph_start": tuple(ph_start),
            "events": [(float(te), str(kind)) for te, kind in events],
            "compute_diag": bool(kw.get("compute_diag", True)),
            "base": kw.get("base_segments") is None, "applied": [],
        }
        _W["log"].append(ctx)
        _W["stack"].append(ctx)
        try:
            return orig_int(x_start, t_start, t_end, ph_start, events, **kw)
        finally:
            _W["stack"].pop()

    def apply(kind, ph, x, **kw):
        ph0 = tuple(ph)
        x0 = np.array(x, dtype=float, copy=True)
        out = orig_apply(kind, ph, x, **kw)
        if _W["stack"]:
            ctx = _W["stack"][-1]
            k = len(ctx["applied"])
            te = ctx["events"][k][0] if k < len(ctx["events"]) else None
            ctx["applied"].append({
                "kind": str(kind), "t": te, "ph_before": ph0, "ph_after": tuple(ph),
                "x_before": x0, "x_after": np.array(x, dtype=float, copy=True),
                "kw": {key: float(v) for key, v in kw.items() if isinstance(v, (int, float)) and not isinstance(v, bool)},
            })
        return out

    flow._integrate_piecewise = integrate
    flow._apply_threshold = apply


def _event_record(ev: dict, ctx_name: str, names) -> dict:
    diff = np.nonzero(ev["x_after"] != ev["x_before"])[0]
    return {
        "ctx": ctx_name, "kind": ev["kind"], "t": ev["t"],
        "mu_GeV": None if ev["t"] is None else math.exp(ev["t"]),
        "ph_before": list(ev["ph_before"]), "ph_after": list(ev["ph_after"]),
        "changed": {names[i]: [float(ev["x_before"][i]), float(ev["x_after"][i])] for i in diff},
        "kw": ev["kw"],
    }


def _knot_grid(segments, n_target: int) -> list[tuple[int, np.ndarray]]:
    t_first = float(segments[0][0].t[0])
    t_last = float(segments[-1][0].t[-1])
    span = t_last - t_first
    out = []
    last = len(segments) - 1
    for j, (sol, _ph) in enumerate(segments):
        t0, t1 = float(sol.t[0]), float(sol.t[-1])
        n = max(6, int(math.ceil(n_target * (t1 - t0) / span)) + 1)
        ts = list(np.linspace(t0, t1, n))
        d = min(EDGE_DELTA, 0.1 * (t1 - t0))
        if j > 0 and d > 0:
            ts.append(t0 + d)       # just above the threshold that opened this segment
        if j < last and d > 0:
            ts.append(t1 - d)       # just below the threshold that closes this segment
        out.append((j, np.array(sorted(set(ts)))))
    return out


def _yuk2(x: np.ndarray, IX: dict, yuk_names) -> float:
    vals = [x[IX[n]] ** 2 for n in yuk_names]
    rows = [x[IX["yt"]] ** 2 + x[IX["yQ"]] ** 2,
            x[IX["d11"]] ** 2 + x[IX["d12"]] ** 2 + x[IX["d21"]] ** 2 + x[IX["d22"]] ** 2]
    return float(max(vals + rows))


def run_task(task: dict, n_knots: int) -> dict:
    _init_worker()
    flow, tr, cop, ang, smb = (_W[k] for k in ("flow", "tr", "cop", "ang", "smb"))
    t_start = time.monotonic()
    out = {k: task[k] for k in ("label", "kind", "offsets", "r_qd", "m_phi1", "m_phi2")}
    _W["log"].clear()
    _W["stack"].clear()
    flow._lower_base_flow.cache_clear()  # so the S event of this row's base flow is recorded
    offsets = tuple(int(v) for v in task["offsets"])
    try:
        row, fl = flow.solve(offsets, r_qd=task["r_qd"], m_phi1=task["m_phi1"],
                             m_phi2=task["m_phi2"], include_relevant=False, rtol=1e-10)
    except Exception as exc:  # recorded, never hidden
        out["error"] = f"{type(exc).__name__}: {exc}"
        out["wall_s"] = time.monotonic() - t_start
        return out
    out["r4_row"] = row
    t_solved = time.monotonic()
    out["n_piecewise_calls"] = len(_W["log"])
    if fl is None:
        out["error"] = "audited solve returned no flow"
        out["wall_s"] = time.monotonic() - t_start
        return out
    base = [c for c in _W["log"] if c["base"]]
    final = [c for c in _W["log"] if (not c["base"]) and c["compute_diag"]]
    events = []
    if base:
        events += [_event_record(e, "base", tr.NAMES) for e in base[0]["applied"]]
    if final:
        events += [_event_record(e, "final", tr.NAMES) for e in final[-1]["applied"]]
        out["final_requested_events"] = [[te, kind] for te, kind in final[-1]["events"]]
    out["n_base_calls"] = len(base)
    out["n_final_calls"] = len(final)
    out["events"] = events
    out["perturbative"] = bool(fl.perturbative)
    out["flow_end_t"] = float(fl.t_end)
    out["segments"] = [{"ph": list(ph), "t0": float(sol.t[0]), "t1": float(sol.t[-1]),
                        "clipped": type(sol).__name__ != "OdeResult"} for sol, ph in fl.segments]

    IX = tr.IX
    yuk_names = tr.YUK_NAMES
    crc = zlib.crc32(task["label"].encode())
    ts_all, seg_all, lb_all, ub_all = [], [], [], []
    r4_lb_min = math.inf
    r4_ub_min = math.inf
    r4_gt = 0
    r4_gt_tol = 0
    r4_excess = -math.inf
    lb_gt_ub = 0
    best = None
    best_ub = None
    max_alpha = max_yuk2 = max_abs_lambda = 0.0
    min_diag = {f: None for f in ang.FIELDS}
    diag_names = dict(zip(ang.FIELDS, ("lH", "lS", "lPQ", "lP1", "lP2")))
    k_index = 0
    for j, ts in _knot_grid(fl.segments, n_knots):
        sol, ph = fl.segments[j]
        ys = np.asarray(sol.sol(ts), dtype=float)
        active = ang.active_from_phase_key(ph)
        for col, tv in enumerate(ts):
            x = ys[:, col]
            c = {n: float(x[IX[n]]) for n in ang.QUARTIC_NAMES}
            cert = ang.certify(c, active, seed=(crc + 7919 * k_index) % (2 ** 32))
            k_index += 1
            lb, ub = cert["lb"], cert["ub"]
            if lb > ub:
                lb_gt_ub += 1
            r4c = cop.certify_active_state(x, ph)
            r4_lb = float(r4c["active_unit_sphere_V4_lower_bound"])
            r4_lb_min = min(r4_lb_min, r4_lb)
            r4_ub_min = min(r4_ub_min, float(r4c["active_unit_sphere_V4_upper_bound"]))
            if r4_lb > ub:
                r4_gt += 1
            if r4_lb > ub + 1e-12 * abs(ub):
                r4_gt_tol += 1
            r4_excess = max(r4_excess, (r4_lb - ub) / abs(ub) if ub != 0.0 else r4_lb - ub)
            ts_all.append(float(tv)); seg_all.append(j); lb_all.append(lb); ub_all.append(ub)
            if best is None or lb < best["lb"]:
                best = {"lb": lb, "ub": ub, "t": float(tv), "seg": j, "face": cert["face"],
                        "active": list(active), "couplings": c}
            if best_ub is None or ub < best_ub["ub"]:
                best_ub = {"ub": ub, "t": float(tv), "seg": j, "x": [float(v) for v in cert["x_ub"]],
                           "active": list(active), "couplings": c}
            max_alpha = max(max_alpha, float(np.max(x[:3] ** 2)) / (4.0 * math.pi))
            max_yuk2 = max(max_yuk2, _yuk2(x, IX, yuk_names))
            for nm in ang.QUARTIC_NAMES:
                if all(active[i] for i in ang._FIELDS_OF[nm]):
                    max_abs_lambda = max(max_abs_lambda, abs(float(x[IX[nm]])))
            for fi, f in enumerate(ang.FIELDS):
                if active[fi]:
                    v = float(x[IX[diag_names[f]]])
                    min_diag[f] = v if min_diag[f] is None else min(min_diag[f], v)
    out["knots"] = {
        "n": len(ts_all),
        "t_f8": _b64(np.array(ts_all), "<f8"),
        "seg_u1": _b64(np.array(seg_all), "u1"),
        "lb_f8": _b64(np.array(lb_all), "<f8"),
        "ub_f8": _b64(np.array(ub_all), "<f8"),
    }
    out["cert"] = {
        "min_lb": best["lb"], "argmin_lb": best, "min_ub": best_ub["ub"], "argmin_ub": best_ub,
        "lb_gt_ub_knots": lb_gt_ub, "r4_knot_lb_min": r4_lb_min, "r4_knot_ub_min": r4_ub_min,
        "r4_knot_lb_gt_lane_ub": r4_gt, "r4_knot_lb_gt_lane_ub_rel1e12": r4_gt_tol,
        "r4_knot_max_rel_excess_over_lane_ub": r4_excess,
    }
    t_cert = time.monotonic()
    out["lane_max_alpha"] = max_alpha
    out["lane_max_yukawa_squared"] = max_yuk2
    out["lane_max_abs_lambda"] = max_abs_lambda
    out["lane_min_diag"] = min_diag

    if task["kind"] in ("central", "box"):
        mt, x0 = tr.sm_initial_state(*offsets)  # audited m_t boundary values (object under test)
        bd = {"g1": x0[IX["g1"]], "g2": x0[IX["g2"]], "g3": x0[IX["g3"]], "yt": x0[IX["yt"]],
              "yb": x0[IX["d11"]], "ytau": x0[IX["ytau"]], "lam": x0[IX["lH"]]}
        bw = smb.run_backward(bd, float(mt))
        lbs = [ang.lower_bound({"lH": lam}, (True, False, False, False, False))["lb"]
               for lam in bw["lambda_H_knots"]]
        bw["boundary_at_mt"] = {k: float(v) for k, v in bd.items()}
        bw["min_knot_lb"] = float(min(lbs))
        bw["certified_knots"] = len(lbs)
        del bw["t_knots"], bw["lambda_H_knots"]
        out["backward_sm"] = bw
    t_end = time.monotonic()
    out["wall_s"] = t_end - t_start
    out["timing_s"] = {"solve": t_solved - t_start, "certificate": t_cert - t_solved,
                       "backward": t_end - t_cert}
    return out


# ---------------------------------------------------------------------------
# parent side
# ---------------------------------------------------------------------------
def _mem_available_kib() -> int | None:
    try:
        for line in Path("/proc/meminfo").read_text().splitlines():
            if line.startswith("MemAvailable:"):
                return int(line.split()[1])
    except OSError:
        return None
    return None


def _tree_rss_kib(pid: int) -> int:
    d = Path(f"/proc/{pid}")
    try:
        status = (d / "status").read_text().splitlines()
    except OSError:
        return 0
    rss = next((int(s.split()[1]) for s in status if s.startswith("VmRSS:")), 0)
    kids: set[str] = set()
    for f in d.glob("task/*/children"):
        try:
            kids.update(f.read_text().split())
        except OSError:
            continue
    return rss + sum(_tree_rss_kib(int(k)) for k in kids)


def _local_peak_kib() -> int:
    scale = 1 if sys.platform.startswith("linux") else 1024  # macOS reports bytes
    own = resource.getrusage(resource.RUSAGE_SELF).ru_maxrss // scale
    kids = resource.getrusage(resource.RUSAGE_CHILDREN).ru_maxrss // scale
    return int(own + kids)


def send(name: str, value) -> dict:
    raw = (json.dumps(value, sort_keys=True, allow_nan=False, separators=(",", ":")) + "\n").encode()
    digest = hashlib.sha256(raw).hexdigest()
    payload = base64.b64encode(zlib.compress(raw, 9)).decode()
    chunks = [payload[i:i + CHUNK] for i in range(0, len(payload), CHUNK)]
    for i, chunk in enumerate(chunks):
        print(f"DATA {name} {i} {len(chunks)} {chunk}", flush=True)
    print(f"HASH {name} {digest} {len(raw)}", flush=True)
    return {"sha256": digest, "bytes": len(raw), "chunks": len(chunks),
            "zlib_bytes": len(payload) * 3 // 4}


def main() -> int:
    ap = argparse.ArgumentParser()
    ap.add_argument("--select", default="", help="comma-separated row labels (default: all rows)")
    ap.add_argument("--smoke", action="store_true", help="central + 2 box rows + 1 degenerate row")
    ap.add_argument("--workers", type=int, default=MAX_WORKERS)
    ap.add_argument("--knots", type=int, default=DEFAULT_KNOTS)
    ap.add_argument("--local", action="store_true", help="allow running without /proc (local smoke)")
    args = ap.parse_args()
    start = time.monotonic()
    workers = max(1, min(MAX_WORKERS, args.workers))
    import scipy

    def summary(code: int, **extra) -> None:
        rec = {
            "exit_code": code, "workers": workers, "MemAvailable_KiB_at_start": avail,
            "peak_sampled_tree_RSS_KiB": peak[0], "rss_limit_KiB": MAX_RSS_KIB,
            "min_mem_available_KiB": MIN_AVAILABLE_KIB,
            "thread_caps": {k: os.environ.get(k, "") for k in THREAD_KEYS},
            "python": platform.python_version(), "numpy": np.__version__, "scipy": scipy.__version__,
            "architecture": platform.machine(), "proc_available": proc_ok, "knots_target": args.knots,
        }
        rec.update(extra)
        print("SUMMARY " + json.dumps(rec, sort_keys=True), flush=True)
        print(f"rss_kib={peak[0]}", flush=True)

    peak = [0]
    progress(phase="admission", step=0, of=1)
    avail = _mem_available_kib()
    proc_ok = avail is not None
    print("ADMISSION " + json.dumps({"MemAvailable_KiB": avail, "workers": workers}), flush=True)
    if not proc_ok and not args.local:
        summary(2, reason="/proc/meminfo unavailable")
        return 2
    if proc_ok and avail < MIN_AVAILABLE_KIB:
        summary(2, reason="MemAvailable below admission floor")
        return 2
    progress(phase="admission", step=1, of=1)

    tasks = task_list()
    if args.smoke:
        wanted = list(SMOKE)
    elif args.select:
        wanted = [s.strip() for s in args.select.split(",") if s.strip()]
    else:
        wanted = None
    if wanted is not None:
        by = {t["label"]: t for t in tasks}
        missing = [w for w in wanted if w not in by]
        if missing:
            raise SystemExit(f"unknown row labels: {missing}")
        tasks = [by[w] for w in wanted]
    box_tasks = [t for t in tasks if t["kind"] in ("central", "box")]
    ctl_tasks = [t for t in tasks if t["kind"] in ("degenerate", "thermal")]

    stop = threading.Event()
    breach = [False]

    def watch() -> None:
        while not stop.is_set():
            rss = _tree_rss_kib(os.getpid()) if proc_ok else _local_peak_kib()
            peak[0] = max(peak[0], rss)
            if rss > MAX_RSS_KIB:
                breach[0] = True
                print(f"RSS guard exceeded: {rss} KiB > {MAX_RSS_KIB} KiB", flush=True)
                for p in multiprocessing.active_children():
                    p.terminate()
                summary(3, reason="RSS guard")
                os._exit(3)
            stop.wait(0.5)

    results: dict[str, dict] = {}
    monitor = threading.Thread(target=watch, daemon=True)
    with ProcessPoolExecutor(max_workers=workers, mp_context=multiprocessing.get_context("spawn"),
                             initializer=_init_worker) as pool:
        monitor.start()
        for phase, group in (("boxes", box_tasks), ("controls", ctl_tasks)):
            if not group:
                continue
            futs = {pool.submit(run_task, t, args.knots): t["label"] for t in group}
            done_n = 0
            knots_cum = 0
            min_lb = math.inf
            pending = set(futs)
            while pending:
                done, pending = wait(pending, return_when=FIRST_COMPLETED)
                for f in done:
                    r = f.result()
                    results[futs[f]] = r
                    done_n += 1
                    knots_cum += r.get("knots", {}).get("n", 0)
                    if "cert" in r:
                        min_lb = min(min_lb, r["cert"]["min_lb"])
                    tm = r.pop("timing_s", {})
                    print(f"ROW {r['label']} wall_s={r.pop('wall_s', -1.0):.2f} "
                          + " ".join(f"{k}_s={v:.2f}" for k, v in tm.items())
                          + f" knots={r.get('knots', {}).get('n', 0)} error={r.get('error', '')}", flush=True)
                    m = {"rows": done_n, "knots": knots_cum}
                    if math.isfinite(min_lb):
                        m["min_lb"] = min_lb
                    progress(phase=phase, step=done_n, of=len(group), unit="rows", m=m)
        stop.set()
    monitor.join(timeout=5)
    if not proc_ok:
        peak[0] = max(peak[0], _local_peak_kib())

    import flow as r4flow  # noqa: F401  (parent import only for the parameter digest)
    from model import PARAMETER_SHA256

    def pack(group):
        return [_clean(results[t["label"]]) for t in group]

    payloads = {
        "spark_payload_boxes.json": {"schema": 1, "parameter_sha256": PARAMETER_SHA256,
                                     "knots_target": args.knots, "rows": pack(box_tasks)},
        "spark_payload_controls.json": {"schema": 1, "parameter_sha256": PARAMETER_SHA256,
                                        "knots_target": args.knots, "rows": pack(ctl_tasks)},
    }
    progress(phase="transport", step=0, of=1)
    files = {name: send(name, obj) for name, obj in payloads.items()}
    progress(phase="transport", step=1, of=1)
    errors = sum(1 for r in results.values() if "error" in r)
    summary(0, files=files, rows=len(results), row_errors=errors,
            elapsed_s=round(time.monotonic() - start, 1))
    return 0


if __name__ == "__main__":
    if str(R4_DIR) not in sys.path:
        sys.path.insert(0, str(R4_DIR))
    sys.exit(main())
