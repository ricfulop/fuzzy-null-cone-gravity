"""Differential probe of the AMD-07 BHSR log-space fast path against the frozen owner.

Owner: verdict.py and design_gate.json at 7887dd4. evaluate_bhsr runs the full
conservative-BH exclusion check and the f_CD cutoffs; it has no shortcut.
Matrix: classifier.py at e8927e35. classify_axiverse_bhsr returns WITHIN_SCREEN
from a 60-digit log-space test, ln m_hi(tau_lo, Lambda_hi) < ln(2.6e-21 eV),
without evaluating the exclusion check or f_CD.

The question: whenever the matrix takes that shortcut, does the owner also say
WITHIN_SCREEN? Sources are read with git show. Nothing is written beside them,
and no run is tracked.

Run from anywhere inside the repository:  python3 -I -B verify_amd07_bhsr_fastpath.py
"""

from __future__ import annotations

import hashlib
import json
import math
import random
import subprocess
import sys
import types
from pathlib import Path
from typing import Any

LANE = Path(__file__).resolve().parent
OWNER_COMMIT = "7887dd4"
OWNER_VERDICT = "exploratory/wave25_E_axiverse_fa_superradiance/verdict.py"
OWNER_GATE = "exploratory/wave25_E_axiverse_fa_superradiance/design_gate.json"
MATRIX_COMMIT = "e8927e35"
MATRIX_CLASSIFIER = "exploratory/wave25_E_link4_inverse_filter_matrix/classifier.py"
SWEEP_SEED = 20261204
SWEEP_N = 4000
MISMATCH_EXAMPLES = 25
BOUNDARY_TAUS = (1.0 / math.pi, 1.0, 5.0, 27.0, 60.0)
BOUNDARY_EPS = (-1e-6, -1e-9, 1e-9, 1e-6)
SMBH_FLOOR_EV = 2.6e-21


def git_show(commit: str, rel: str) -> bytes:
    return subprocess.run(
        ["git", "-C", str(LANE), "show", f"{commit}:{rel}"],
        check=True,
        capture_output=True,
    ).stdout


def sha256(data: bytes) -> str:
    return hashlib.sha256(data).hexdigest()


def load_source(name: str, commit: str, rel: str) -> types.ModuleType:
    data = git_show(commit, rel)
    module = types.ModuleType(name)
    module.__file__ = f"{commit}:{rel}"
    sys.modules[name] = module
    exec(compile(data.decode("utf-8"), module.__file__, "exec"), module.__dict__)
    return module


def owner_status(owner: types.ModuleType, gate: dict[str, Any], *, m=None, f=None, tau=None, lam=None) -> str:
    cfg: dict[str, Any] = {"applicable": True, "scope_verified": True}
    if m is not None:
        cfg["m_a_eV"] = list(m)
    if f is not None:
        cfg["f_pert_GeV"] = list(f)
    if tau is not None:
        cfg["tau_a"] = list(tau)
    if lam is not None:
        cfg["instanton_prefactor_GeV"] = list(lam)
    try:
        return owner.evaluate_bhsr(cfg, gate)["status"]
    except Exception as exc:  # recorded as a status, never silently dropped
        return f"EXC:{type(exc).__name__}"


def matrix_result(cl: types.ModuleType, *, m=None, f=None, tau=None, lam=None) -> dict[str, Any]:
    try:
        return cl.classify_axiverse_bhsr(
            m_a_lo_eV=None if m is None else m[0],
            m_a_hi_eV=None if m is None else m[1],
            f_pert_lo_GeV=None if f is None else f[0],
            f_pert_hi_GeV=None if f is None else f[1],
            scope_verified=True,
            tau_a=None if tau is None else list(tau),
            instanton_prefactor_GeV=None if lam is None else list(lam),
        )
    except Exception as exc:
        return {"raw_7887dd4_status": f"EXC:{type(exc).__name__}", "reason": str(exc)}


CONTROLS = (
    (
        "C1 direct m and f, tau given: m=3e-13 f=1e16 tau=10 Lambda=1e14",
        dict(m=(3e-13, 3e-13), f=(1e16, 1e16), tau=(10.0, 10.0), lam=(1e14, 1e14)),
    ),
    (
        "C2 direct m and f, tau given: m=1e-25 f=1e16 tau=27 Lambda=1e16",
        dict(m=(1e-25, 1e-25), f=(1e16, 1e16), tau=(27.0, 27.0), lam=(1e16, 1e16)),
    ),
    ("C3 box m=[1e-22,1e-15] f=1e16", dict(m=(1e-22, 1e-15), f=(1e16, 1e16))),
    ("C4 box m=[1e-15,1e-9] f=1e16", dict(m=(1e-15, 1e-9), f=(1e16, 1e16))),
    ("C5 box m=[1e-22,1e-9] f=1e16", dict(m=(1e-22, 1e-9), f=(1e16, 1e16))),
    (
        "C6 m direct, f missing, tau=10 Lambda=1e14 (owner and matrix both take geometry path)",
        dict(m=(3e-13, 3e-13), tau=(10.0, 10.0), lam=(1e14, 1e14)),
    ),
)


def run_controls(owner: types.ModuleType, gate: dict[str, Any], cl: types.ModuleType) -> list[dict[str, Any]]:
    rows = []
    for label, kwargs in CONTROLS:
        res = matrix_result(cl, **kwargs)
        rows.append(
            {
                "control": label,
                "owner": owner_status(owner, gate, **kwargs),
                "matrix_raw": res.get("raw_7887dd4_status"),
                "matrix_fast_path": bool(res.get("log_space_disjoint_certified", False)),
            }
        )
    return rows


def sample_geometry(rng: random.Random) -> tuple[tuple[float, float], tuple[float, float]]:
    tau_lo = math.exp(rng.uniform(math.log(1.0 / math.pi), math.log(60.0)))
    tau_hi = tau_lo * (1.0 + 0.05 * rng.random())
    lam_hi = math.exp(rng.uniform(math.log(1e2), math.log(1e22)))
    lam_lo = lam_hi / (1.0 + 0.1 * rng.random())
    return (tau_lo, tau_hi), (lam_lo, lam_hi)


def run_sweep(owner: types.ModuleType, gate: dict[str, Any], cl: types.ModuleType, n: int, seed: int) -> dict[str, Any]:
    rng = random.Random(seed)
    report: dict[str, Any] = {
        "sampled": n,
        "seed": seed,
        "fast_path": 0,
        "fast_owner_within_screen": 0,
        "fast_mismatch_count": 0,
        "fast_mismatch_examples": [],
        "geometry_nonfast": 0,
        "geometry_nonfast_agree": 0,
        "nonfast_mismatch_count": 0,
        "nonfast_mismatch_examples": [],
    }
    for _ in range(n):
        tau, lam = sample_geometry(rng)
        res = matrix_result(cl, tau=tau, lam=lam)
        owner_s = owner_status(owner, gate, tau=tau, lam=lam)
        raw = res.get("raw_7887dd4_status")
        row = {"tau": list(tau), "lam": list(lam), "owner": owner_s, "matrix_raw": raw}
        if res.get("log_space_disjoint_certified"):
            report["fast_path"] += 1
            if owner_s == "WITHIN_SCREEN":
                report["fast_owner_within_screen"] += 1
            else:
                report["fast_mismatch_count"] += 1
                if len(report["fast_mismatch_examples"]) < MISMATCH_EXAMPLES:
                    report["fast_mismatch_examples"].append(row)
        else:
            report["geometry_nonfast"] += 1
            if raw == owner_s:
                report["geometry_nonfast_agree"] += 1
            else:
                report["nonfast_mismatch_count"] += 1
                if len(report["nonfast_mismatch_examples"]) < MISMATCH_EXAMPLES:
                    report["nonfast_mismatch_examples"].append(row)
    return report


def owner_m_hi_eV(owner: types.ModuleType, gate: dict[str, Any], tau: float, lam: float) -> float:
    (_, m_hi), _ = owner.map_tau_to_axion_box((tau, tau), (lam, lam), gate["physical_constants"])
    return m_hi


def solve_lam_for_m_hi(owner: types.ModuleType, gate: dict[str, Any], tau: float, target_eV: float) -> float:
    lo, hi = math.log(1e-15), math.log(1e45)
    for _ in range(200):
        mid = 0.5 * (lo + hi)
        if owner_m_hi_eV(owner, gate, tau, math.exp(mid)) < target_eV:
            lo = mid
        else:
            hi = mid
    return math.exp(0.5 * (lo + hi))


def run_boundary(owner: types.ModuleType, gate: dict[str, Any], cl: types.ModuleType) -> list[dict[str, Any]]:
    rows = []
    for tau in BOUNDARY_TAUS:
        for eps in BOUNDARY_EPS:
            target = SMBH_FLOOR_EV * (1.0 + eps)
            lam = solve_lam_for_m_hi(owner, gate, tau, target)
            tau_iv = (tau, tau)
            lam_iv = (lam, lam)
            res = matrix_result(cl, tau=tau_iv, lam=lam_iv)
            m_hi = owner_m_hi_eV(owner, gate, tau, lam)
            rows.append(
                {
                    "tau": tau,
                    "eps": eps,
                    "lam_GeV": lam,
                    "owner_m_hi_eV": m_hi,
                    "solve_ok": abs(m_hi / target - 1.0) < 1e-9,
                    "owner": owner_status(owner, gate, tau=tau_iv, lam=lam_iv),
                    "matrix_raw": res.get("raw_7887dd4_status"),
                    "matrix_fast_path": bool(res.get("log_space_disjoint_certified", False)),
                }
            )
    return rows


def main() -> int:
    owner_text = git_show(OWNER_COMMIT, OWNER_VERDICT)
    gate_text = git_show(OWNER_COMMIT, OWNER_GATE)
    matrix_text = git_show(MATRIX_COMMIT, MATRIX_CLASSIFIER)
    owner = load_source("owner_verdict_7887dd4", OWNER_COMMIT, OWNER_VERDICT)
    cl = load_source("matrix_classifier_e8927e35", MATRIX_COMMIT, MATRIX_CLASSIFIER)
    gate = json.loads(gate_text.decode("utf-8"))
    report = {
        "pins": {
            "owner_verdict_sha256": sha256(owner_text),
            "owner_gate_sha256": sha256(gate_text),
            "matrix_classifier_sha256": sha256(matrix_text),
        },
        "controls": run_controls(owner, gate, cl),
        "sweep": run_sweep(owner, gate, cl, SWEEP_N, SWEEP_SEED),
        "boundary": run_boundary(owner, gate, cl),
    }
    print(json.dumps(report, indent=2, sort_keys=True))
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
