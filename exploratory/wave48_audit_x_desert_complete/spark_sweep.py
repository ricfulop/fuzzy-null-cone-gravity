"""W48-XDESERT Spark sweep: the numerical parts of Probes 1 and 2.

Runs this lane's independent rebuilds on one host with at most four worker
processes and plain Python 3.12 + numpy 1.26 + scipy 1.11:

* P1a  (m_t, alpha_s, m_h) box with offsets -3..3 sigma (7^3 points per
       architecture), Wave 47's declared spectrum, M_VL re-solved for exact
       two-loop unification, plus stability at Wave 47's fixed M_VL.  The +/-2
       sigma sub-box decides A7.  Diagnostics: the same box with the full declared
       spectrum for C1a_N1, and a 13^3 half-sigma box for both architectures.
* P1b  singlet-portal map at Wave 47's M_VL (13 x 10 x 6 x 2 per architecture).
* P1c  decay Yukawas y in [1e-8, 3] at central and +2 sigma top, M_VL re-solved,
       BBN lifetimes, and the large-Yukawa failure boundary found by bisection.
* P1d  Pati-Salam rebuild (ps2l.ps_audit).
* P1e  flavon sector with Majorana Yukawas h_i = M_i / <sigma> (12 x 12 grid).
* F1   the C1 flags of design_gate repair set F1, in both spectrum modes.
* P2   Boltzmann benchmarks (both variants) and the P2a / P2b corridors.

Every result file streams losslessly on stdout:
    DATA <file> <idx> <total> <base64(zlib(bytes))>
    HASH <file> <sha256 of the uncompressed bytes>
followed by one LEDGER <json> line and SUMMARY complete.  Progress lines carry a
tag assembled at run time.  Nothing from the audited Wave 47 lane is imported:
the snapshot copies of the Wave 43 and Wave 47 lanes are only hashed.
"""
from __future__ import annotations

import argparse
import base64
import hashlib
import json
import math
import os
import platform
import resource
import subprocess
import sys
import time
import zlib

for _k in ("OMP_NUM_THREADS", "OPENBLAS_NUM_THREADS", "MKL_NUM_THREADS", "VECLIB_MAXIMUM_THREADS"):
    os.environ.setdefault(_k, "4")
os.environ.setdefault("PYTHONDONTWRITEBYTECODE", "1")
sys.dont_write_bytecode = True

HERE = os.path.dirname(os.path.abspath(__file__))
ROOT = os.path.dirname(os.path.dirname(HERE))
if HERE not in sys.path:
    sys.path.insert(0, HERE)

TAG = "::" + bytes([111, 114, 120]).decode() + "::"
RUN_ID_ENV = bytes([79, 82, 88]).decode() + "_RUN_ID"
MAX_WORKERS = 4
CHUNK = 3000
MEM_ADMIT_MB = 6144
PAID_USD = 0
TIMING_KEYS = ("seconds", "timing", "elapsed", "runtime")
SNAPSHOT_LANES = (
    "exploratory/wave47_desert_complete_stability_unification_neutrinos",
    "exploratory/wave43_w26_1r2_uv_gate_patch",
)
LANE_CODE = ("group_theory.py", "rge2l.py", "boltz.py", "ps2l.py", "spark_sweep.py", "spark_run.sh")

OFFSETS7 = (-3, -2, -1, 0, 1, 2, 3)
OFFSETS13 = tuple(k / 2.0 for k in range(-6, 7))


# ---------------------------------------------------------------------------
# output helpers
# ---------------------------------------------------------------------------
def say(obj: dict) -> None:
    print(TAG + " " + json.dumps(obj, sort_keys=True), flush=True)


def clean(obj, drop_timing: bool = True):
    """Strict-JSON copy: numpy scalars to Python, non-finite floats to None and, for
    result files, timing keys dropped so the files stay deterministic."""
    if isinstance(obj, dict):
        return {str(k): clean(v, drop_timing) for k, v in obj.items()
                if not (drop_timing and any(t in str(k).lower() for t in TIMING_KEYS))}
    if isinstance(obj, (list, tuple)):
        return [clean(v, drop_timing) for v in obj]
    if isinstance(obj, bool) or obj is None or isinstance(obj, str):
        return obj
    if isinstance(obj, int):
        return int(obj)
    if hasattr(obj, "item") and not isinstance(obj, (list, dict)):
        try:
            return clean(obj.item(), drop_timing)
        except Exception:  # noqa: BLE001
            return str(obj)
    if isinstance(obj, float):
        return obj if math.isfinite(obj) else None
    return str(obj)


def dumps(obj) -> bytes:
    return (json.dumps(clean(obj), sort_keys=True, indent=1, allow_nan=False) + "\n").encode()


def emit(name: str, payload: bytes, ledger: dict, out_dir: str | None) -> None:
    blob = base64.b64encode(zlib.compress(payload, 9)).decode()
    parts = [blob[i:i + CHUNK] for i in range(0, len(blob), CHUNK)] or [""]
    for i, part in enumerate(parts):
        print(f"DATA {name} {i} {len(parts)} {part}", flush=True)
    digest = hashlib.sha256(payload).hexdigest()
    print(f"HASH {name} {digest}", flush=True)
    ledger["files"][name] = {"sha256": digest, "bytes": len(payload), "chunks": len(parts)}
    if out_dir:
        os.makedirs(out_dir, exist_ok=True)
        with open(os.path.join(out_dir, name), "wb") as fh:
            fh.write(payload)


def sha256_file(path: str) -> str:
    h = hashlib.sha256()
    with open(path, "rb") as fh:
        for block in iter(lambda: fh.read(1 << 16), b""):
            h.update(block)
    return h.hexdigest()


def peak_rss_mb() -> dict:
    scale = 1.0 / 1024.0 if platform.system() == "Linux" else 1.0 / (1024.0 * 1024.0)
    me = resource.getrusage(resource.RUSAGE_SELF).ru_maxrss * scale
    kids = resource.getrusage(resource.RUSAGE_CHILDREN).ru_maxrss * scale
    return {"parent_mb": round(me, 1), "largest_child_mb": round(kids, 1),
            "bound_parent_plus_4_children_mb": round(me + MAX_WORKERS * kids, 1)}


# ---------------------------------------------------------------------------
# admission and hardware probe (stdlib first)
# ---------------------------------------------------------------------------
def admission_probe() -> dict:
    info: dict = {"node": platform.node(), "machine": platform.machine(), "system": platform.system(),
                  "python": platform.python_version(), "cpu_count": os.cpu_count()}
    try:
        info["loadavg"] = [round(v, 2) for v in os.getloadavg()]
    except OSError:
        info["loadavg"] = None
    mem = None
    try:
        with open("/proc/meminfo", encoding="ascii") as fh:
            for line in fh:
                if line.startswith("MemAvailable:"):
                    mem = int(line.split()[1]) / 1024.0
                elif line.startswith("MemTotal:"):
                    info["mem_total_mb"] = round(int(line.split()[1]) / 1024.0, 1)
    except OSError:
        pass
    info["mem_available_mb"] = None if mem is None else round(mem, 1)
    info["thread_caps"] = {k: os.environ.get(k) for k in
                           ("OMP_NUM_THREADS", "OPENBLAS_NUM_THREADS", "MKL_NUM_THREADS", "VECLIB_MAXIMUM_THREADS")}
    import importlib.metadata as md
    import importlib.util as iu

    for mod in ("numpy", "scipy", "torch"):
        try:
            info[mod] = md.version(mod) if iu.find_spec(mod) is not None else None
        except Exception:  # noqa: BLE001
            info[mod] = None
    try:
        smi = subprocess.run(["nvidia-smi", "--query-gpu=name,memory.total,memory.used,driver_version",
                              "--format=csv,noheader"], capture_output=True, text=True, timeout=20)
        info["nvidia_smi"] = smi.stdout.strip() if smi.returncode == 0 else None
        ver = subprocess.run(["nvidia-smi"], capture_output=True, text=True, timeout=20)
        cuda = [ln for ln in ver.stdout.splitlines() if "CUDA Version" in ln]
        info["cuda"] = cuda[0].split("CUDA Version:")[1].split()[0] if cuda else None
    except (OSError, subprocess.SubprocessError, IndexError):
        info["nvidia_smi"] = None
        info["cuda"] = None
    info["gpu_used"] = False
    info["admitted"] = bool(mem is None or mem >= MEM_ADMIT_MB)
    info["admission_rule"] = f"MemAvailable >= {MEM_ADMIT_MB} MB (skipped when /proc/meminfo is absent)"
    return info


def snapshot_custody() -> dict:
    out: dict = {"lanes": {}, "w48_code": {}}
    for lane in SNAPSHOT_LANES:
        base = os.path.join(ROOT, lane)
        files = {}
        if os.path.isdir(base):
            for dirpath, _dirs, names in os.walk(base):
                for n in sorted(names):
                    full = os.path.join(dirpath, n)
                    files[os.path.relpath(full, ROOT).replace(os.sep, "/")] = sha256_file(full)
        out["lanes"][lane] = {"present": os.path.isdir(base), "file_count": len(files),
                              "files": dict(sorted(files.items()))}
    for n in LANE_CODE:
        p = os.path.join(HERE, n)
        out["w48_code"][n] = sha256_file(p) if os.path.exists(p) else None
    return out


# ---------------------------------------------------------------------------
# worker tasks (module level so the spawn context can pickle them)
# ---------------------------------------------------------------------------
def _err(tag: dict, exc: BaseException) -> dict:
    return {**tag, "error": f"{type(exc).__name__}: {exc}"}


def task_box(args: tuple) -> dict:
    arch, mode, kt, ks, kh = args
    import rge2l as R

    tag = {"arch": arch, "mode": mode, "kt": kt, "ks": ks, "kh": kh}
    try:
        r = R.evaluate(arch, kt=kt, ks=ks, kh=kh, mode=mode, fixed_mvl=R.W47_MVL[arch])
    except Exception as exc:  # noqa: BLE001
        return _err(tag, exc)
    r["a7_reasons"] = a7_reasons(r.get("unification", {}))
    r["a7_pass"] = not r["a7_reasons"]
    return r


def task_box_compact(args: tuple) -> dict:
    r = task_box(args)
    if "error" in r:
        return r
    u = r.get("unification", {})
    fx = r.get("fixed_mvl", {})
    fl = u.get("flow", {}) if u.get("found") else {}
    return {
        "arch": r["arch"], "mode": r["mode"], "kt": r["kt"], "ks": r["ks"], "kh": r["kh"],
        "found": bool(u.get("found")), "M_VL_GeV": u.get("M_VL_GeV"), "M_U_GeV": u.get("M_U_GeV"),
        "alpha_U": u.get("alpha_U"), "superk_floor_GeV": u.get("superk_floor_GeV"),
        "lH_min": fl.get("lH_min"), "lH_at_MP": u.get("lH_at_MP"),
        "stable_and_perturbative": u.get("stable_and_perturbative"),
        "joint_unification_flag": u.get("joint_unification_flag"),
        "fixed_lH_min": fx.get("lH_min"), "fixed_lH_at_MP": fx.get("lH_at_MP"),
        "fixed_stable_and_perturbative": fx.get("stable_and_perturbative"),
        "a7_reasons": r["a7_reasons"], "a7_pass": r["a7_pass"],
    }


def a7_reasons(u: dict) -> list:
    """Failed A7 criteria at one P1a point (M_VL re-solved)."""
    if not u.get("found"):
        return ["no_unification_root"]
    out = []
    if not u["above_superk_floor"]:
        out.append("superk_floor")
    if not u["below_ceiling_20p5"]:
        out.append("ceiling_20p5")
    if not u["below_ceiling_100p5"]:
        out.append("ceiling_100p5")
    f = u["flow"]
    if f.get("lH_min") is None or not f["lH_min"] > 0.0:
        out.append("lambda_H")
    if f.get("lS_min") is not None and not f["lS_min"] > 0.0:
        out.append("lambda_S")
    if f.get("lsig_min") is not None and not f["lsig_min"] > 0.0:
        out.append("lambda_sigma")
    if f.get("portal_margin_S_min") is not None and not f["portal_margin_S_min"] > 0.0:
        out.append("portal_margin_S")
    if f.get("portal_margin_sigma_min") is not None and not f["portal_margin_sigma_min"] > 0.0:
        out.append("portal_margin_sigma")
    four_pi = 4.0 * math.pi
    if (not f.get("perturbative_to_MP") or f.get("max_alpha", 0.0) >= 1.0
            or f.get("max_yuk2", 0.0) >= four_pi or f.get("max_quart", 0.0) >= four_pi):
        out.append("perturbativity_to_MP")
    return out


def task_portal(args: tuple) -> dict:
    arch, kt, ms, dl, ls = args
    import rge2l as R

    tag = {"arch": arch, "kt": kt, "M_S_GeV": ms, "delta_lambda_H": dl, "lambda_S": ls}
    try:
        r = R.evaluate(arch, kt=kt, mode="w47", fixed_mvl=R.W47_MVL[arch], solve=False,
                       portal={"M_S": ms, "delta_lambda_H": dl, "lambda_S": ls})
    except Exception as exc:  # noqa: BLE001
        return _err(tag, exc)
    fx = r["fixed_mvl"]
    keep = ("perturbative_to_MP", "stable_and_perturbative", "lH_min", "lH_at_MP", "lS_min",
            "portal_margin_S_min", "max_quart", "max_yuk2", "max_alpha", "flow_end_GeV")
    return {**tag, "lambda_HS_at_MS": math.sqrt(4.0 * ls * dl), **{k: fx.get(k) for k in keep}}


def task_decay(args: tuple) -> dict:
    arch, kt, y = args
    import rge2l as R

    tag = {"arch": arch, "kt": kt, "y": y}
    try:
        r = R.evaluate(arch, kt=kt, mode="w47", decay_y=y)
    except Exception as exc:  # noqa: BLE001
        return _err(tag, exc)
    u = r["unification"]
    rec = {**tag, "found": bool(u.get("found"))}
    if u.get("found"):
        fl = u["flow"]
        mvl = u["M_VL_GeV"]
        rec.update({
            "M_VL_GeV": mvl, "M_U_GeV": u["M_U_GeV"], "alpha_U": u["alpha_U"],
            "lH_min": fl["lH_min"], "lH_at_MP": u["lH_at_MP"], "max_yuk2": fl["max_yuk2"],
            "max_quart": fl["max_quart"], "perturbative_to_MP": u["perturbative_to_MP"],
            "stable_and_perturbative": u["stable_and_perturbative"],
            "joint_unification_flag": u["joint_unification_flag"],
            "tau_s_16pi": (16.0 * math.pi * 6.582119569e-25 / (y * y * mvl)) if y > 0 else None,
            "y_bbn_min_16pi": R.bbn_min_yukawa(mvl),
        })
    rec["a7_reasons"] = a7_reasons(u)
    rec["pass"] = not rec["a7_reasons"]
    return rec


def task_boundary(args: tuple) -> dict:
    arch, kt, y_lo, y_hi, iters = args
    lo, hi = math.log(y_lo), math.log(y_hi)
    steps = []
    for _ in range(iters):
        mid = 0.5 * (lo + hi)
        rec = task_decay((arch, kt, math.exp(mid)))
        steps.append({"y": math.exp(mid), "pass": bool(rec.get("pass")), "a7_reasons": rec.get("a7_reasons")})
        if rec.get("pass"):
            lo = mid
        else:
            hi = mid
    last_fail = task_decay((arch, kt, math.exp(hi)))
    return {"arch": arch, "kt": kt, "y_last_pass": math.exp(lo), "y_first_fail": math.exp(hi),
            "fail_reasons_at_boundary": last_fail.get("a7_reasons"), "steps": steps}


def task_flavon(args: tuple) -> dict:
    vev, lsig, label = args
    import rge2l as R

    m_rho = 2.0 * math.sqrt(lsig) * vev
    sigma_mass = R.N2_BENCH["M_sigma"] if label == "literal_w47" else m_rho
    tag = {"vev_GeV": vev, "lambda_sigma": lsig, "sigma_threshold_GeV": sigma_mass, "label": label,
           "h_at_threshold": [m / vev for m in R.N2_BENCH["M_N"]]}
    try:
        r = R.evaluate("N2", mode="full", fixed_mvl=R.W47_MVL["N2"], solve=False,
                       vev=vev, lam_sigma=lsig, sigma_mass=sigma_mass)
    except Exception as exc:  # noqa: BLE001
        return _err(tag, exc)
    fx = r["fixed_mvl"]
    keep = ("perturbative_to_MP", "stable_and_perturbative", "lH_min", "lH_at_MP", "lsig_min",
            "portal_margin_sigma_min", "max_majorana_h2", "max_yuk2", "max_quart", "flow_end_GeV")
    rec = {**tag, **{k: fx.get(k) for k in keep}}
    es = fx.get("end_state") or {}
    rec["end_lsig"] = es.get("lsig")
    rec["end_h"] = [es.get("h1"), es.get("h2"), es.get("h3")]
    return rec


def task_c1(args: tuple) -> dict:
    arch, mode = args
    import rge2l as R

    try:
        return R.c1_flags(arch, mode)
    except Exception as exc:  # noqa: BLE001
        return _err({"arch": arch, "mode": mode}, exc)


def task_n1_corridor(args: tuple) -> dict:
    y_nu1, y_u1, m1, r21, variant = args
    import boltz as B

    try:
        return {"variant": variant, **B.n1_corridor_point(y_nu1, y_u1, m1, r21, variant)}
    except Exception as exc:  # noqa: BLE001
        return _err({"variant": variant, "y_nu1": y_nu1, "y_u1": y_u1, "M1": m1, "r21": r21}, exc)


def task_n2_corridor(args: tuple) -> dict:
    m1, ml, zr, zi, z12, variant = args
    import boltz as B

    try:
        return {"variant": variant, **B.n2_corridor_point(m1, ml, zr, zi, z12, variant)}
    except Exception as exc:  # noqa: BLE001
        return _err({"variant": variant, "M1": m1, "m_lightest": ml, "z13_re": zr, "z13_im": zi,
                     "z12_im": z12}, exc)


def task_call(args: tuple):
    mod, fn = args
    m = __import__(mod)
    try:
        return getattr(m, fn)()
    except Exception as exc:  # noqa: BLE001
        return {"error": f"{type(exc).__name__}: {exc}"}


# ---------------------------------------------------------------------------
# grids
# ---------------------------------------------------------------------------
def geomspace(a: float, b: float, n: int) -> list:
    if n == 1:
        return [a]
    la, lb = math.log10(a), math.log10(b)
    return [10 ** (la + (lb - la) * i / (n - 1)) for i in range(n)]


def linspace(a: float, b: float, n: int) -> list:
    return [a + (b - a) * i / (n - 1) for i in range(n)]


def build_grids(smoke: bool) -> dict:
    import boltz as B

    off7 = (-2, 0, 2) if smoke else OFFSETS7
    g: dict = {}
    g["p1a"] = [(a, "w47", kt, ks, kh) for a in ("N1", "N2") for kt in off7 for ks in off7 for kh in off7]
    g["p1a_full_n1"] = [("N1", "full", kt, ks, kh) for kt in off7 for ks in off7 for kh in off7]
    off13 = () if smoke else OFFSETS13
    g["p1a_fine"] = [(a, "w47", kt, ks, kh) for a in ("N1", "N2") for kt in off13 for ks in off13 for kh in off13]
    ms = geomspace(1e5, 1e11, 3 if smoke else 13)
    dl = linspace(0.01, 0.10, 2 if smoke else 10)
    ls = (0.04, 0.32) if smoke else (0.01, 0.02, 0.04, 0.08, 0.16, 0.32)
    g["p1b"] = [(a, kt, m, d, l) for a in ("N1", "N2") for kt in (0, 2) for m in ms for d in dl for l in ls]
    lo = geomspace(1e-8, 1e-2, 3 if smoke else 13)
    hi = geomspace(1e-2, 3.0, 4 if smoke else 25)[1:]
    ys = lo + hi
    g["p1c_y"] = ys
    g["p1c"] = [(a, kt, y) for a in ("N1", "N2") for kt in (0, 2) for y in [0.0] + ys]
    vevs = geomspace(3e11, 1e14, 3 if smoke else 12)
    lsg = geomspace(1e-4, 0.5, 3 if smoke else 12)
    g["p1e"] = [(v, l, "grid") for v in vevs for l in lsg]
    g["p1e"] += [(3e11, 0.04, "literal_w47"), (3e11 / (2.0 * math.sqrt(0.04)), 0.04, "radial_reading")]
    g["c1"] = [(a, m) for a in ("N1", "N2") for m in ("w47", "full")]
    pa, pb = B.P2A_GRID, B.P2B_GRID
    n1 = [(a, b, c, d) for a in pa["y_nu1"] for b in pa["y_u1"] for c in pa["M1"] for d in pa["r21"]]
    n2 = [(a, b, c, d, e) for a in pb["M1"] for b in pb["m_lightest"] for c in pb["z13_re"]
          for d in pb["z13_im"] for e in pb["z12_im"]]
    if smoke:
        n1, n2 = n1[::180], n2[::900]
    g["p2a"] = [(*t, v) for v in B.VARIANTS for t in n1]
    g["p2b"] = [(*t, v) for v in B.VARIANTS for t in n2]
    return g


# ---------------------------------------------------------------------------
# driver
# ---------------------------------------------------------------------------
def run_map(pool, fn, items: list, phase: str, chunksize: int = 4) -> list:
    n = len(items)
    say({"phase": phase, "step": 0, "of": n, "unit": "points"})
    out = []
    last = time.monotonic()
    for i, r in enumerate(pool.map(fn, items, chunksize=chunksize), 1):
        out.append(r)
        now = time.monotonic()
        if now - last > 5.0 or i == n:
            say({"step": i, "of": n})
            last = now
    return out


def summarize_box(recs: list) -> dict:
    out: dict = {}
    for arch in sorted({r["arch"] for r in recs}):
        rs = [r for r in recs if r["arch"] == arch]
        sub = [r for r in rs if max(abs(r["kt"]), abs(r["ks"]), abs(r["kh"])) <= 2]
        fails2 = [{k: r[k] for k in ("kt", "ks", "kh", "a7_reasons")} for r in sub if not r.get("a7_pass")]
        fails3 = [{k: r[k] for k in ("kt", "ks", "kh", "a7_reasons")} for r in rs if not r.get("a7_pass")]
        out[arch] = {"points": len(rs), "points_2sigma": len(sub), "errors": sum(1 for r in rs if "error" in r),
                     "a7_failures_2sigma": fails2, "failures_3sigma": fails3}
    return out


def main() -> int:
    ap = argparse.ArgumentParser(description=__doc__.split("\n")[0])
    ap.add_argument("--smoke", action="store_true", help="tiny grids for a local smoke test")
    ap.add_argument("--out", default=None, help="also write the result files to this directory")
    ap.add_argument("--workers", type=int, default=MAX_WORKERS)
    a = ap.parse_args()
    workers = max(1, min(MAX_WORKERS, a.workers))
    t_start = time.monotonic()

    adm = admission_probe()
    ledger: dict = {"host": adm["node"], "arch": adm["machine"], "run_id": os.environ.get(RUN_ID_ENV),
                    "paid_usd": PAID_USD, "workers": workers, "smoke": bool(a.smoke), "files": {},
                    "admission": adm}
    if not adm["admitted"]:
        print("ADMISSION " + json.dumps(adm, sort_keys=True), flush=True)
        ledger["status"] = "admission_refused"
        print("LEDGER " + json.dumps(clean(ledger, False), sort_keys=True), flush=True)
        print("SUMMARY admission_refused", flush=True)
        return 3

    import multiprocessing as mp
    from concurrent.futures import ProcessPoolExecutor

    grids = build_grids(a.smoke)
    stages = [("p1a_box", "p1a"), ("p1a_full_n1", "p1a_full_n1"), ("p1a_fine", "p1a_fine"),
              ("p1b_portal", "p1b"), ("p1c_decay", "p1c"), ("p1c_boundary", None), ("p1d_pati_salam", 1),
              ("p1e_flavon", "p1e"), ("f1_flags", "c1"), ("p2_benchmarks", 2), ("p2a_corridor", "p2a"),
              ("p2b_corridor", "p2b")]
    plan: list = [{"phase": "admission", "of": 1, "unit": "checks"}]
    for phase, key in stages:
        if key is None:
            plan.append({"phase": phase, "unit": "points"})
            continue
        n = key if isinstance(key, int) else len(grids[key])
        if n:
            plan.append({"phase": phase, "of": n, "unit": "points"})
    n_files = 13 if grids["p1a_fine"] else 12
    plan.append({"phase": "emit", "of": n_files, "unit": "files"})
    say({"plan": plan})
    say({"phase": "admission", "step": 1, "of": 1, "unit": "checks"})
    print("ADMISSION " + json.dumps(adm, sort_keys=True), flush=True)
    results: dict = {}
    with ProcessPoolExecutor(max_workers=workers, mp_context=mp.get_context("spawn")) as pool:
        box = run_map(pool, task_box, grids["p1a"], "p1a_box", 2)
        results["p1a_box.json"] = {"records": box, "summary": summarize_box(box),
                                   "offsets_sigma": list(OFFSETS7) if not a.smoke else [-2, 0, 2]}
        say({"m": {"p1a_a7_fail_N1": len(results["p1a_box.json"]["summary"].get("N1", {}).get("a7_failures_2sigma", [])),
                   "p1a_a7_fail_N2": len(results["p1a_box.json"]["summary"].get("N2", {}).get("a7_failures_2sigma", []))}})
        full = run_map(pool, task_box, grids["p1a_full_n1"], "p1a_full_n1", 2)
        results["p1a_full_n1.json"] = {"records": full, "summary": summarize_box(full)}
        if grids["p1a_fine"]:
            fine = run_map(pool, task_box_compact, grids["p1a_fine"], "p1a_fine", 4)
            results["p1a_fine.json"] = {"records": fine, "summary": summarize_box(fine),
                                        "offsets_sigma": list(OFFSETS13)}
            fs = results["p1a_fine.json"]["summary"]
            say({"m": {"fine_a7_fail_N1": len(fs.get("N1", {}).get("a7_failures_2sigma", [])),
                       "fine_a7_fail_N2": len(fs.get("N2", {}).get("a7_failures_2sigma", []))}})
        portal = run_map(pool, task_portal, grids["p1b"], "p1b_portal", 8)
        results["p1b_portal.json"] = {"records": portal}
        say({"m": {"p1b_stable_frac": sum(1 for r in portal if r.get("stable_and_perturbative")) / max(1, len(portal))}})
        decay = run_map(pool, task_decay, grids["p1c"], "p1c_decay", 1)
        bnd_items = []
        for arch in ("N1", "N2"):
            for kt in (0, 2):
                rs = sorted([r for r in decay if r["arch"] == arch and r["kt"] == kt and r["y"] > 0],
                            key=lambda r: r["y"])
                last_pass, first_fail = None, None
                for r in rs:
                    if r.get("pass"):
                        last_pass = r["y"]
                    elif last_pass is not None:
                        first_fail = r["y"]
                        break
                if last_pass is not None and first_fail is not None:
                    bnd_items.append((arch, kt, last_pass, first_fail, 6 if a.smoke else 24))
        bnd = run_map(pool, task_boundary, bnd_items, "p1c_boundary", 1) if bnd_items else []
        results["p1c_decay.json"] = {"records": decay, "boundaries": bnd, "y_grid": grids["p1c_y"]}
        if bnd:
            say({"m": {"decay_y_boundary": min(b["y_first_fail"] for b in bnd)}})
        ps = run_map(pool, task_call, [("ps2l", "ps_audit")], "p1d_pati_salam", 1)[0]
        results["p1d_pati_salam.json"] = ps
        fla = run_map(pool, task_flavon, grids["p1e"], "p1e_flavon", 2)
        results["p1e_flavon.json"] = {"records": fla}
        say({"m": {"p1e_stable_points": sum(1 for r in fla if r.get("stable_and_perturbative"))}})
        c1 = run_map(pool, task_c1, grids["c1"], "f1_flags", 1)
        results["f1_flags.json"] = {f"{r.get('arch')}_{r.get('mode')}": r for r in c1}
        bench = run_map(pool, task_call, [("boltz", "selftest"), ("ps2l", "selftest")], "p2_benchmarks", 1)
        results["p2_benchmarks.json"] = {"boltz_selftest": bench[0], "ps2l_selftest": bench[1]}
        p2a = run_map(pool, task_n1_corridor, grids["p2a"], "p2a_corridor", 8)
        results["p2a_corridor.json"] = {"records": p2a}
        say({"m": {"p2a_ok_frac": sum(1 for r in p2a if r.get("ok")) / max(1, len(p2a))}})
        p2b = run_map(pool, task_n2_corridor, grids["p2b"], "p2b_corridor", 16)
        results["p2b_corridor.json"] = {"records": p2b}
        say({"m": {"p2b_ok_frac": sum(1 for r in p2b if r.get("ok")) / max(1, len(p2b))}})

    say({"phase": "emit", "step": 0, "of": len(results) + 2, "unit": "files"})
    results["snapshot_custody.json"] = snapshot_custody()
    results["admission.json"] = adm
    for i, name in enumerate(sorted(results), 1):
        emit(name, dumps(results[name]), ledger, a.out)
        say({"step": i})
    errors = 0
    for name, obj in results.items():
        recs = obj.get("records") if isinstance(obj, dict) else None
        if isinstance(recs, list):
            errors += sum(1 for r in recs if isinstance(r, dict) and "error" in r)
    ledger["task_errors"] = errors
    say({"m": {"task_errors": errors}})
    ledger["wall_s"] = round(time.monotonic() - t_start, 1)
    ledger["peak_rss"] = peak_rss_mb()
    ledger["peak_rss_mb"] = ledger["peak_rss"]["bound_parent_plus_4_children_mb"]
    ledger["status"] = "complete"
    print("LEDGER " + json.dumps(clean(ledger, False), sort_keys=True), flush=True)
    print("SUMMARY complete", flush=True)
    return 0


if __name__ == "__main__":
    sys.exit(main())
