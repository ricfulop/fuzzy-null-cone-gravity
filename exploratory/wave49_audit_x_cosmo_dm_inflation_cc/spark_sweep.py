"""W49-XCOSMO Spark sweep: the numerical probes of the W48-COSMO-DM-INFLATION-CC audit.

Runs this lane's independent rebuilds on one host with at most three worker
processes and plain Python 3.12 + numpy 1.26 + scipy 1.11:

* P1a  two-loop and one-loop corridor flows: lambda_S(M_S) in geomspace(1e-9, 1e-3, 61)
       plus the benchmark 5e-7, top offsets -2, 0, +2 sigma, Wave 47's M_VL; diagnostic
       D3 (declared couplings run in "full" mode).
P1b  corridor inflation: lambda_S(M_S) in geomspace(1e-9, 1e-3, 31) plus 5e-7; h = 0
       valley with the running two-loop quartics; xi_S tuned to A_s = 2.10e-9 at N_* = 55
       in three conventions: potential slow roll ("sr"), Hubble-flow first order
       H^2 / (8 pi^2 eps_H) ("hf", the convention W48's printed slow-roll values follow)
       and Mukhanov-Sasaki ("ms"); the corridor ceiling by bisection in each.
P1b dense  (added before the first launch, because the frozen F1 mapping reuses W48's
       2000-point inflation-grid threshold): at every P1b lambda_S a band of 13 xi_S values
       around the HF1-tuned xi_S (steps of 2.5 % in ln xi_S), and W48's own fixed grid
       (lambda_S in geomspace(1e-8, 0.04, 16), xi_S in geomspace(1, 2e4, 72)); every point
       at N_* in {50, 55, 60} with MS and HF1 observables, Planck window plus +2 sigma
       stability as in W48's dense scan, species test M_P / xi_S >= max(Lambda_sp, M_U).
P1c  two-field Einstein-frame background and two-field Mukhanov-Sasaki system at the
       W48 benchmark and at the re-tuned xi_S, with the h-offset, Jordan-prescription and
       frozen-quartic (D2) variants; diagnostic D4 (xi running, S-propagator suppression).
P1d  W26-1R2 scoring audit through the read-only Wave 43 gate (child processes).
P2b  f_a back-reaction box: (m_t, alpha_s, m_h) offsets -2..2 sigma, M_VL re-solved,
       Wave 47 reference spectrum against the f_a-consistent spectrum.
P2c  axion misalignment relic and pre-inflationary isocurvature scan.
P2e  vector-like decay Yukawas by exact rotation at M_VL, stability ceilings.
P3a  supertrace and vacuum-energy recount.

Every result file streams losslessly on stdout:
    DATA <file> <idx> <total> <base64(zlib(bytes))>
    HASH <file> <sha256 of the uncompressed bytes>
followed by one LEDGER <json> line and SUMMARY complete.  Progress lines carry a tag
assembled at run time.  Nothing from the audited Wave 47 or Wave 48 lanes is imported:
the snapshot copies of those lanes are only hashed (and the Wave 43 gate is called in
child processes by w261r2_audit.py).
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
MAX_WORKERS = 3
CHUNK = 3000
MEM_ADMIT_MB = 4096
PAID_USD = 0
TIMING_KEYS = ("seconds", "timing", "elapsed", "runtime")
SNAPSHOT_LANES = (
    "exploratory/wave43_w26_1r2_uv_gate_patch",
    "exploratory/wave47_desert_complete_stability_unification_neutrinos",
    "exploratory/wave48_cosmo_dm_inflation_cc",
)
LANE_CODE = (
    "group_theory.py", "rge2l.py", "rge_corridor.py", "inflation2f.py", "axion_relic.py",
    "supertrace.py", "w261r2_audit.py", "spark_sweep.py", "spark_run.sh",
)
MS_GEV = 1.0e7
BENCH_LS = 5.0e-7
W48_XI_S = {"N1": 33.812109985, "N2": 33.810153191}
TARGET_AS = 2.10e-9
N_LIST = (50, 55, 60)
BAND_DLOG = 0.025  # P1b dense band: xi_S = xi_tuned * exp(BAND_DLOG * k)
DENSE_COLUMNS = ("xi_S", "N_star", "A_s_ms", "n_s_ms", "r_ms", "A_s_hf", "n_s_hf1", "r_hf1", "H_star_GeV",
                 "valid", "planck_ms", "species_ms", "planck_hf", "species_hf")
DENSE_COUNT_KEYS = ("evaluated", "valid", "planck_ms", "species_ms", "planck_hf", "species_hf")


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
            "bound_parent_plus_workers_mb": round(me + MAX_WORKERS * kids, 1)}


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
    out: dict = {"lanes": {}, "lane_code": {}}
    for lane in SNAPSHOT_LANES:
        base = os.path.join(ROOT, lane)
        files = {}
        if os.path.isdir(base):
            for dirpath, _dirs, names in os.walk(base):
                for n in sorted(names):
                    if n.endswith(".pyc"):
                        continue
                    full = os.path.join(dirpath, n)
                    files[os.path.relpath(full, ROOT).replace(os.sep, "/")] = sha256_file(full)
        out["lanes"][lane] = {"present": os.path.isdir(base), "file_count": len(files),
                              "files": dict(sorted(files.items()))}
    for n in LANE_CODE:
        p = os.path.join(HERE, n)
        out["lane_code"][n] = sha256_file(p) if os.path.exists(p) else None
    return out


# ---------------------------------------------------------------------------
# worker tasks (module level so the spawn context can pickle them)
# ---------------------------------------------------------------------------
def _err(tag: dict, exc: BaseException) -> dict:
    return {**tag, "error": f"{type(exc).__name__}: {exc}"}


def task_p1a(args: tuple) -> dict:
    arch, lam_s, kt, loops, mode = args
    tag = {"arch": arch, "lambda_S_MS": lam_s, "kt": kt, "loops": loops, "mode": mode}
    try:
        import rge_corridor as rc
        return rc.corridor_point(arch, lam_s, kt, loops, mode=mode)
    except Exception as exc:  # noqa: BLE001
        return _err(tag, exc)


def _couplings(arch: str, lam_s: float, frozen: bool = False):
    import numpy as np

    import inflation2f as inf
    import rge_corridor as rc

    cf = rc.CorridorFlow(arch, lam_s, kt=0.0, loops=2)
    if frozen:
        q = cf.quartics(math.log(MS_GEV * (1.0 + 1e-9)))
        return cf, inf.Couplings.constant(q[0], q[1], q[2]), None
    tab = cf.table()
    if not tab.get("complete"):
        raise RuntimeError("quartic table incomplete (flow stopped below M_P)")
    coup = inf.Couplings(np.array(tab["t"]), np.array(tab["lH"]), np.array(tab["lHS"]), np.array(tab["lS"]))
    return cf, coup, tab


def _planck_ok(blk: dict, lam_uni: float) -> bool:
    try:
        return bool(
            abs(blk["A_s_ms"] / TARGET_AS - 1.0) <= 0.05 and 0.9607 <= blk["n_s_ms"] <= 0.9691
            and blk["r_ms"] < 0.036 and blk["H_star_GeV"] < lam_uni
        )
    except (KeyError, TypeError):
        return False


def p1b_point(arch: str, lam_s: float, conventions: tuple = ("sr", "hf", "ms")) -> dict:
    import inflation2f as inf
    import rge_corridor as rc

    cf, coup, _tab = _couplings(arch, lam_s)
    lam_sp = rc.species_ceiling(rc.W47_W[arch])
    m_u = rc.W47_MU[arch]
    out: dict = {"arch": rc.ARCH_NAME[arch], "lambda_S_MS": lam_s, "Lambda_sp_GeV": lam_sp, "M_U_GeV": m_u}
    for conv in conventions:
        tu = inf.tune_xi_single(coup, target_As=TARGET_AS, N_star=55, convention=conv, prescription="einstein")
        xi = float(tu["xi_S"])
        val = inf.single_field_valley(coup, xi, N_list=N_LIST, prescription="einstein", ms=True)
        lam_uni = inf.MP / max(xi, 1.0)
        blk = (val.get("N") or {}).get("55", {})
        mu_star = blk.get("mu_star_GeV")
        ls_star = None
        if mu_star:
            q = cf.quartics(math.log(min(mu_star, inf.MP)))
            ls_star = None if q is None else q[2]
        out[conv] = {
            "tune": tu, "xi_S": xi, "valley": val, "Lambda_uni_GeV": lam_uni,
            "ratio_Lambda_uni_to_Lambda_sp": lam_uni / lam_sp, "ratio_Lambda_uni_to_M_U": lam_uni / m_u,
            "species_pass": bool(lam_uni >= max(lam_sp, m_u)),
            "planck_pass": _planck_ok(blk, lam_uni) and bool(val.get("ok")),
            "mu_star_GeV": mu_star, "lambda_S_at_mu_star_flow": ls_star,
        }
    return out


def task_p1b(args: tuple) -> dict:
    arch, lam_s = args
    try:
        return p1b_point(arch, lam_s)
    except Exception as exc:  # noqa: BLE001
        return _err({"arch": arch, "lambda_S_MS": lam_s}, exc)


def task_p1b_crit(args: tuple) -> dict:
    """Largest lambda_S(M_S) whose tuned xi_S keeps M_P / xi_S >= max(Lambda_sp, M_U)."""
    arch, conv, lo, hi, rel_tol = args
    tag = {"arch": arch, "convention": conv, "bracket": [lo, hi]}
    try:
        steps = []
        a, b = math.log(lo), math.log(hi)
        while (b - a) > math.log1p(rel_tol):
            m = 0.5 * (a + b)
            rec = p1b_point(arch, math.exp(m), conventions=(conv,))
            ok = bool(rec[conv]["species_pass"])
            steps.append({"lambda_S_MS": math.exp(m), "xi_S": rec[conv]["xi_S"],
                          "ratio_Lambda_uni_to_Lambda_sp": rec[conv]["ratio_Lambda_uni_to_Lambda_sp"], "pass": ok})
            if ok:
                a = m
            else:
                b = m
        return {**tag, "lambda_S_crit": math.exp(a), "lambda_S_first_fail": math.exp(b), "steps": steps}
    except Exception as exc:  # noqa: BLE001
        return _err(tag, exc)


def _planck_window(a_s: float, n_s: float, r: float) -> bool:
    return bool(abs(a_s / TARGET_AS - 1.0) <= 0.05 and 0.9607 <= n_s <= 0.9691 and r < 0.036)


def task_p1b_dense(args: tuple) -> dict:
    """Dense (xi_S, N_*) scan at one lambda_S(M_S).

    ``kind`` is "band" (``xis`` holds integer steps k around the HF1-tuned xi_S) or
    "w48_grid" (``xis`` holds W48's fixed xi_S values).  A point passes Planck when its
    observables sit in the Planck/BK window, H_* < M_P / max(1, xi_S) and the +2 sigma
    two-loop flow at this lambda_S is stable and perturbative (W48's dense-scan rule); it
    passes species when it also has M_P / xi_S >= max(Lambda_sp, M_U).  A background that
    fails to reach N_* is an invalid point (counted, as W48 counts its invalid points).
    """
    arch, lam_s, kind, xis = args
    tag = {"arch": arch, "lambda_S_MS": lam_s, "grid": kind}
    try:
        import inflation2f as inf
        import rge_corridor as rc

        _cf, coup, _tab = _couplings(arch, lam_s)
        stable2 = bool(rc.corridor_point(arch, lam_s, 2.0, 2)["stable_and_perturbative"])
        lam_sp = rc.species_ceiling(rc.W47_W[arch])
        m_u = rc.W47_MU[arch]
        xi_tuned = None
        if kind == "band":
            tu = inf.tune_xi_single(coup, target_As=TARGET_AS, N_star=55, convention="hf", prescription="einstein")
            xi_tuned = float(tu["xi_S"])
            xis = [xi_tuned * math.exp(BAND_DLOG * k) for k in xis]
        elif kind != "w48_grid":
            raise ValueError(kind)
        rows: list = []
        cnt = dict.fromkeys(DENSE_COUNT_KEYS, 0)
        invalid: dict = {}
        for xi in xis:
            lam_uni = inf.MP / max(xi, 1.0)
            try:
                val = inf.single_field_valley(coup, xi, N_list=N_LIST, prescription="einstein", ms=True)
            except Exception as exc:  # noqa: BLE001  (recorded per point in invalid_reasons)
                val = {"ok": False, "reason": f"{type(exc).__name__}: {str(exc)[:120]}", "N": {}}
            for n in N_LIST:
                cnt["evaluated"] += 1
                blk = (val.get("N") or {}).get(str(n)) or {}
                vals = [blk.get(k) for k in DENSE_COLUMNS[2:9]]
                valid = bool(val.get("ok")) and all(
                    isinstance(v, (int, float)) and not isinstance(v, bool) and math.isfinite(v) for v in vals)
                flags = [False, False, False, False]
                if valid:
                    cnt["valid"] += 1
                    a_ms, n_ms, r_ms, a_hf, n_hf, r_hf, h_star = vals
                    base = bool(h_star < lam_uni and stable2)
                    species = bool(lam_uni >= max(lam_sp, m_u))
                    p_ms = base and _planck_window(a_ms, n_ms, r_ms)
                    p_hf = base and _planck_window(a_hf, n_hf, r_hf)
                    flags = [p_ms, p_ms and species, p_hf, p_hf and species]
                    for key, flag in zip(DENSE_COUNT_KEYS[2:], flags):
                        cnt[key] += int(flag)
                else:
                    why = str(val.get("reason") or "non-finite observables")
                    invalid[why] = invalid.get(why, 0) + 1
                rows.append([float(xi), n] + vals + [valid] + flags)
        return {**tag, "arch_name": rc.ARCH_NAME[arch], "xi_tuned_hf": xi_tuned, "stable_p2sigma": stable2,
                "Lambda_sp_GeV": lam_sp, "M_U_GeV": m_u, "columns": list(DENSE_COLUMNS), "rows": rows,
                "counts": cnt, "invalid_reasons": invalid}
    except Exception as exc:  # noqa: BLE001
        return _err(tag, exc)


def dense_totals(records: list) -> dict:
    out: dict = {"by_arch": {}, "grid_points_evaluated_total": 0}
    for arch in ("N1", "N2"):
        per: dict = {}
        for kind in ("band", "w48_grid", "all"):
            recs = [r for r in records if r.get("arch") == arch and (kind == "all" or r.get("grid") == kind)]
            per[kind] = {k: int(sum((r.get("counts") or {}).get(k, 0) for r in recs)) for k in DENSE_COUNT_KEYS}
            per[kind]["lambda_S_points"] = len(recs)
        out["by_arch"][arch] = per
        out["grid_points_evaluated_total"] += per["all"]["evaluated"]
    return out


def task_p1c(args: tuple) -> dict:
    arch, variant, xi_s = args
    tag = {"arch": arch, "variant": variant, "xi_S": xi_s}
    try:
        import inflation2f as inf

        frozen = variant == "d2_frozen_quartics"
        cf, coup, _tab = _couplings(arch, BENCH_LS, frozen=frozen)
        alpha0 = math.pi / 2.0 - 0.05 if variant == "h_offset" else math.pi / 2.0
        presc = "jordan" if variant == "jordan" else "einstein"
        res = inf.two_field(coup, 1.0, xi_s, alpha0=alpha0, N_list=N_LIST, prescription=presc, ms=True)
        blk = (res.get("N") or {}).get("55", {})
        lam_uni = inf.MP / max(xi_s, 1.0)
        return {**tag, "result": res, "planck_pass": _planck_ok(blk, lam_uni) and bool(res.get("ok")),
                "Lambda_uni_GeV": lam_uni}
    except Exception as exc:  # noqa: BLE001
        return _err(tag, exc)


def task_d4(args: tuple) -> dict:
    arch, xi_s, mu_star = args
    try:
        import rge_corridor as rc

        return rc.d4_nonminimal(arch, BENCH_LS, xi_s, mu_star=mu_star)
    except Exception as exc:  # noqa: BLE001
        return _err({"arch": arch}, exc)


def task_p2b(args: tuple) -> dict:
    arch, kt, ks, kh, spectrum = args
    try:
        import rge_corridor as rc

        return rc.box_point(arch, kt, ks, kh, spectrum)
    except Exception as exc:  # noqa: BLE001
        return _err({"arch": arch, "kt": kt, "ks": ks, "kh": kh, "spectrum": spectrum}, exc)


def task_p2b_lh(args: tuple) -> dict:
    arch, spectrum = args
    try:
        import rge_corridor as rc

        return {"arch": arch, "spectrum": spectrum, "lH_min_top_p2sigma": rc.lh_min_top2(arch, spectrum)}
    except Exception as exc:  # noqa: BLE001
        return _err({"arch": arch, "spectrum": spectrum}, exc)


def task_p2e(args: tuple) -> dict:
    arch, y, kt, structure = args
    try:
        import rge_corridor as rc

        return rc.decay_point(arch, y, kt, structure)
    except Exception as exc:  # noqa: BLE001
        return _err({"arch": arch, "y": y, "kt": kt, "structure": structure}, exc)


def task_p2e_ceiling(args: tuple) -> dict:
    arch, kt, structure = args
    try:
        import rge_corridor as rc

        return {"arch": arch, "kt": kt, "structure": structure, **rc.decay_ceiling(arch, kt, structure)}
    except Exception as exc:  # noqa: BLE001
        return _err({"arch": arch, "kt": kt, "structure": structure}, exc)


def task_call(args: tuple):
    mod, fn, fargs = args
    try:
        m = __import__(mod)
        return getattr(m, fn)(*fargs)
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
    archs = ("N1", "N2")
    ls61 = geomspace(1e-9, 1e-3, 7 if smoke else 61) + [BENCH_LS]
    ls31 = geomspace(1e-9, 1e-3, 4 if smoke else 31) + [BENCH_LS]
    g: dict = {}
    g["p1a"] = [(a, l, kt, lp, "w47") for a in archs for l in ls61 for kt in (-2.0, 0.0, 2.0) for lp in (2, 1)]
    g["p1a_full"] = [(a, l, kt, 2, "full") for a in archs for l in ([BENCH_LS] if smoke else ls31) for kt in (0.0, 2.0)]
    g["p1b"] = [(a, l) for a in archs for l in ls31]
    band = [-1, 0, 1] if smoke else list(range(-6, 7))
    w48_ls = [1.0e-8, 0.04] if smoke else geomspace(1.0e-8, 0.04, 16)
    w48_xi = geomspace(1.0, 2.0e4, 6 if smoke else 72)
    g["p1b_dense"] = ([(a, l, "band", band) for a in archs for l in ([BENCH_LS] if smoke else ls31)]
                      + [(a, l, "w48_grid", w48_xi) for a in archs for l in w48_ls])
    g["p1c_variants"] = ("w48_xi", "retuned_hf", "retuned_sr", "retuned_ms", "h_offset", "jordan",
                         "d2_frozen_quartics")
    off = (-2, 0, 2) if smoke else (-2, -1, 0, 1, 2)
    g["p2b"] = [(a, kt, ks, kh, sp) for sp in ("w47_ref", "fa_consistent") for a in archs
                for kt in off for ks in off for kh in off]
    g["p2b_lh"] = [(a, sp) for a in archs for sp in ("w47_ref", "fa_consistent")]
    ys = geomspace(1e-16, 1e-2, 3 if smoke else 15) + linspace(0.05, 0.80, 4 if smoke else 16)
    g["p2e_y"] = [0.0] + ys
    g["p2e"] = [(a, y, kt, st) for a in archs for kt in (0.0, 2.0) for st in ("rotation_QD", "rotation_D_only")
                for y in g["p2e_y"]]
    g["p2e_ceiling"] = [(a, kt, st) for a in archs for kt in (0.0, 2.0) for st in ("rotation_QD", "rotation_D_only")]
    return g


# ---------------------------------------------------------------------------
# driver
# ---------------------------------------------------------------------------
def run_map(pool, fn, items: list, phase: str, chunksize: int = 1) -> list:
    n = len(items)
    say({"phase": phase, "step": 0, "of": n, "unit": "tasks"})
    out = []
    last = time.monotonic()
    for i, r in enumerate(pool.map(fn, items, chunksize=chunksize), 1):
        out.append(r)
        now = time.monotonic()
        if now - last > 5.0 or i == n:
            say({"step": i, "of": n})
            last = now
    return out


def crit_brackets(p1b: list, conv: str) -> list:
    items = []
    for arch in ("N1", "N2"):
        name = {"N1": "C1a_N1", "N2": "C1a_N2"}[arch]
        rows = sorted([r for r in p1b if r.get("arch") == name and conv in r], key=lambda r: r["lambda_S_MS"])
        last_pass, first_fail = None, None
        for r in rows:
            if r[conv]["species_pass"]:
                last_pass = r["lambda_S_MS"]
            elif last_pass is not None:
                first_fail = r["lambda_S_MS"]
                break
        if last_pass is not None and first_fail is not None:
            items.append((arch, conv, last_pass, first_fail, 1e-3))
    return items


def count_errors(obj) -> int:
    if isinstance(obj, dict):
        return (1 if "error" in obj and isinstance(obj.get("error"), str) else 0) + sum(count_errors(v) for v in obj.values())
    if isinstance(obj, list):
        return sum(count_errors(v) for v in obj)
    return 0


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

    g = build_grids(a.smoke)
    n_p1c = 2 * len(g["p1c_variants"])
    plan = [
        {"phase": "admission", "of": 1, "unit": "checks"},
        {"phase": "p1a_corridor", "of": len(g["p1a"]), "unit": "tasks"},
        {"phase": "p1a_full_mode", "of": len(g["p1a_full"]), "unit": "tasks"},
        {"phase": "p1b_corridor_inflation", "of": len(g["p1b"]), "unit": "tasks"},
        {"phase": "p1b_ceiling", "unit": "tasks"},
        {"phase": "p1b_dense", "of": len(g["p1b_dense"]), "unit": "tasks"},
        {"phase": "p1c_two_field", "of": n_p1c, "unit": "tasks"},
        {"phase": "p1_d4", "of": 2, "unit": "tasks"},
        {"phase": "p2b_fa_box", "of": len(g["p2b"]), "unit": "tasks"},
        {"phase": "p2b_fa_box_lh", "of": len(g["p2b_lh"]), "unit": "tasks"},
        {"phase": "p2e_vl_decay", "of": len(g["p2e"]), "unit": "tasks"},
        {"phase": "p2e_ceiling", "of": len(g["p2e_ceiling"]), "unit": "tasks"},
        {"phase": "singletons", "of": 3, "unit": "tasks"},
        {"phase": "emit", "unit": "files"},
    ]
    say({"plan": plan})
    say({"phase": "admission", "step": 1, "of": 1, "unit": "checks"})
    print("ADMISSION " + json.dumps(adm, sort_keys=True), flush=True)
    res: dict = {}
    with ProcessPoolExecutor(max_workers=workers, mp_context=mp.get_context("spawn")) as pool:
        # singletons first so the slow axion grid overlaps the RGE stages
        fut_axion = pool.submit(task_call, ("axion_relic", "run_grid", (bool(a.smoke),)))
        p1a = run_map(pool, task_p1a, g["p1a"], "p1a_corridor", 4)
        res["p1a_corridor.json"] = {"records": p1a}
        bench = [r for r in p1a if r.get("lambda_S_MS") == BENCH_LS and r.get("loops") == 2 and r.get("kt") == 0.0]
        if bench:
            say({"m": {"lS_MP_over_lS_MS_bench": bench[0].get("lS_growth_MS_to_MP")}})
        full = run_map(pool, task_p1a, g["p1a_full"], "p1a_full_mode", 1)
        res["p1a_full_mode.json"] = {"records": full}
        p1b = run_map(pool, task_p1b, g["p1b"], "p1b_corridor_inflation", 1)
        crit_items = crit_brackets(p1b, "hf") + crit_brackets(p1b, "ms") + crit_brackets(p1b, "sr")
        say({"phase": "p1b_ceiling", "step": 0, "of": len(crit_items), "unit": "tasks"})
        crit = run_map(pool, task_p1b_crit, crit_items, "p1b_ceiling", 1) if crit_items else []
        res["p1b_corridor_inflation.json"] = {"records": p1b, "ceiling": crit}
        for c in crit:
            if "lambda_S_crit" in c:
                say({"m": {f"lambda_S_crit_{c['arch']}_{c['convention']}": c["lambda_S_crit"]}})
        dense = run_map(pool, task_p1b_dense, g["p1b_dense"], "p1b_dense", 1)
        dtot = dense_totals(dense)
        res["p1b_dense_scan.json"] = {"records": dense, "totals": dtot, "band_dlog": BAND_DLOG,
                                      "count_rule": "one point per (lambda_S, xi_S, N_*) evaluated, as W48 counts"}
        say({"m": {"dense_points_total": dtot["grid_points_evaluated_total"],
                   **{f"dense_planck_ms_{a}": dtot["by_arch"][a]["all"]["planck_ms"] for a in ("N1", "N2")},
                   **{f"dense_species_ms_{a}": dtot["by_arch"][a]["all"]["species_ms"] for a in ("N1", "N2")}}})
        # p1c: W48 xi, and the W49 re-tuned xi from the benchmark p1b rows
        items = []
        for arch in ("N1", "N2"):
            name = {"N1": "C1a_N1", "N2": "C1a_N2"}[arch]
            brow = [r for r in p1b if r.get("arch") == name and r.get("lambda_S_MS") == BENCH_LS]
            retuned = {}
            for conv in ("sr", "hf", "ms"):
                retuned["retuned_" + conv] = brow[0][conv]["xi_S"] if brow and conv in brow[0] else W48_XI_S[arch]
            for v in g["p1c_variants"]:
                xi = retuned.get(v, W48_XI_S[arch])
                items.append((arch, v, xi))
        p1c = run_map(pool, task_p1c, items, "p1c_two_field", 1)
        res["p1c_two_field.json"] = {"records": p1c}
        d4_items = []
        for arch in ("N1", "N2"):
            name = {"N1": "C1a_N1", "N2": "C1a_N2"}[arch]
            brow = [r for r in p1b if r.get("arch") == name and r.get("lambda_S_MS") == BENCH_LS]
            if brow and "hf" in brow[0]:
                d4_items.append((arch, brow[0]["hf"]["xi_S"], brow[0]["hf"]["mu_star_GeV"]))
            else:
                d4_items.append((arch, W48_XI_S[arch], None))
        d4 = run_map(pool, task_d4, d4_items, "p1_d4", 1)
        res["p1_d4_nonminimal.json"] = {"records": d4}
        box = run_map(pool, task_p2b, g["p2b"], "p2b_fa_box", 2)
        lh = run_map(pool, task_p2b_lh, g["p2b_lh"], "p2b_fa_box_lh", 1)
        res["p2b_fa_box.json"] = {"records": box, "lH_min_top_p2sigma": lh}
        dec = run_map(pool, task_p2e, g["p2e"], "p2e_vl_decay", 2)
        ceil = run_map(pool, task_p2e_ceiling, g["p2e_ceiling"], "p2e_ceiling", 1)
        res["p2e_vl_decay.json"] = {"records": dec, "ceilings": ceil, "y_grid": g["p2e_y"]}
        say({"phase": "singletons", "step": 0, "of": 3, "unit": "tasks"})
        res["p3a_supertrace.json"] = pool.submit(task_call, ("supertrace", "run_all", (ROOT,))).result()
        say({"step": 1, "of": 3})
        res["p2c_axion_relic.json"] = fut_axion.result()
        say({"step": 2, "of": 3})
    # the worker pool is closed: the gate audit starts one child process at a time
    res["p1d_w261r2.json"] = task_call(("w261r2_audit", "run_all", (ROOT,)))
    say({"step": 3, "of": 3})

    res["snapshot_custody.json"] = snapshot_custody()
    res["admission.json"] = adm
    names = sorted(res)
    say({"phase": "emit", "step": 0, "of": len(names), "unit": "files"})
    for i, name in enumerate(names, 1):
        emit(name, dumps(res[name]), ledger, a.out)
        say({"step": i, "of": len(names)})
    errors = {name: count_errors(clean(obj)) for name, obj in res.items()}
    ledger["task_errors"] = sum(errors.values())
    ledger["task_errors_by_file"] = errors
    say({"m": {"task_errors": ledger["task_errors"]}})
    ledger["wall_s"] = round(time.monotonic() - t_start, 1)
    ledger["peak_rss"] = peak_rss_mb()
    ledger["peak_rss_mb"] = ledger["peak_rss"]["bound_parent_plus_workers_mb"]
    ledger["status"] = "complete"
    print("LEDGER " + json.dumps(clean(ledger, False), sort_keys=True), flush=True)
    print("SUMMARY complete", flush=True)
    return 0


if __name__ == "__main__":
    sys.exit(main())
