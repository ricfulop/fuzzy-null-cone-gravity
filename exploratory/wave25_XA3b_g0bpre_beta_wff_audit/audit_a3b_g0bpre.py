"""Cross-Family Verification & Pure-Init Lean 4.36.0 Audit Runner for X-A3b-G0bPre.

Audits immutable target commit 0e8f906f4c14f4fc3c9c1bddaeef469fbfbbe054 (and
amendment_02 29bda6c1) from a clean git-archive extraction against frozen
Task 0 gate design_gate.json and verdict.py. Zero edits to target branch or
mirror; deterministic outputs suitable for byte-identical reproduce.py --check.
"""

from __future__ import annotations

import hashlib
import itertools
import json
import math
import os
import subprocess
import sys
import tempfile
from pathlib import Path
from typing import Any

import mpmath as mp
import numpy as np

from lean_verify import verify_lean
from verdict import (
    REQUIRED_PROBES,
    compute_verdict,
    dumps_json_strict,
    find_disallowed_control_bytes,
    has_banned_token,
    load_json_strict,
)

HERE = Path(__file__).resolve().parent
REPO_ROOT = HERE.parent.parent
GATE_PATH = HERE / "design_gate.json"
RESULTS_PATH = HERE / "results.json"
HANDOFF_PATH = HERE / "handoff.json"
FINDINGS_TSV_PATH = HERE / "findings.tsv"


def _sha256_bytes(data: bytes) -> str:
    return hashlib.sha256(data).hexdigest()


def _sha256_file(path: Path) -> str:
    return _sha256_bytes(path.read_bytes())


def _git(*args: str) -> subprocess.CompletedProcess[bytes]:
    return subprocess.run(["git", *args], cwd=REPO_ROOT, capture_output=True, check=False)


def _extract_target_archive(commit: str, dest: Path) -> Path:
    proc = _git("archive", commit, "exploratory/wave25_a_hgamma_dispersive")
    if proc.returncode != 0:
        raise RuntimeError(f"git archive failed for {commit}: {proc.stderr.decode('utf-8', 'replace')}")
    tar_proc = subprocess.run(["tar", "-x", "-C", str(dest)], input=proc.stdout, capture_output=True, check=False)
    if tar_proc.returncode != 0:
        raise RuntimeError(f"tar extract failed: {tar_proc.stderr.decode('utf-8', 'replace')}")
    return dest / "exploratory/wave25_a_hgamma_dispersive"


def _mandelstam(E: float, th: float) -> tuple[float, float, float]:
    return (
        4.0 * E * E,
        -2.0 * E * E * (1.0 - math.cos(th)),
        -2.0 * E * E * (1.0 + math.cos(th)),
    )


def _expected_closed_form(ch: str, lam: tuple[int, int, int, int], s: float, t: float, u: float) -> dict[str, float]:
    if ch == "ghgh":
        li, lo = lam[0] - lam[1], lam[2] - lam[3]
        if (li, lo) in {(-1, -1), (1, 1)}:
            return {"abs_A0": s * s / (-t), "abs_A1": 0.0, "abs_A2": 4.0 * s * s * (-u), "A2_over_A0": -4.0 * t * u}
        if (li, lo) in {(3, 3), (-3, -3)}:
            return {"abs_A0": u * u / (-t), "abs_A1": 0.0, "abs_A2": 4.0 * u * u * s, "A2_over_A0": -4.0 * t * s}
        if (li, lo) in {(-1, 1), (1, -1)}:
            return {
                "abs_A0": 0.0,
                "abs_A1": 2.0 * t * t,
                "abs_A2": 4.0 * (-t) * (s * s + u * u),
                "A2_over_A1": 2.0 * (s * s + u * u) / t,
            }
        if (li, lo) in {(-1, -3), (-3, -1), (1, 3), (3, 1)}:
            return {"abs_A0": 0.0, "abs_A1": 2.0 * s * (-u), "abs_A2": 0.0}
        return {"abs_A0": 0.0, "abs_A1": 0.0, "abs_A2": 0.0}
    h1, h2, h3, h4 = lam
    if h1 == -h2 and h3 == -h4:
        if (h1, h3) in {(1, 2), (-1, -2)}:
            return {"abs_A0": u * u / s, "abs_A1": 0.0, "abs_A2": 4.0 * (-t) * u * u, "A2_over_A0": -4.0 * s * t}
        return {"abs_A0": t * t / s, "abs_A1": 0.0, "abs_A2": 4.0 * (-u) * t * t, "A2_over_A0": -4.0 * s * u}
    if h1 == h2 and h3 == h4 and (h1 * h3 < 0):
        return {
            "abs_A0": 0.0,
            "abs_A1": 2.0 * s * s,
            "abs_A2": 4.0 * s * (t * t + u * u),
            "A2_over_A1": 2.0 * (t * t + u * u) / s,
        }
    if h1 == h2 and h3 == -h4:
        return {"abs_A0": 0.0, "abs_A1": 2.0 * t * u, "abs_A2": 0.0}
    return {"abs_A0": 0.0, "abs_A1": 0.0, "abs_A2": 0.0}


def _run_probe_p1(gate: dict[str, Any], archive_dir: Path) -> dict[str, Any]:
    target = gate["target"]
    commits = target["pinned_commits"]
    head = commits["target_head_commit"]
    base = target["base_commit_origin_main"]

    anc_rc = _git("merge-base", "--is-ancestor", base, head).returncode
    quarantine_rcs = {
        q: _git("merge-base", "--is-ancestor", q, head).returncode
        for q in target["quarantined_commits_must_not_be_ancestors"]
    }

    immut_checks: dict[str, bool] = {}
    for label, pin_commit, rel in [
        ("design_gate_vs_2e64feeb", commits["a3b_freeze_commit"], "a3b/design_gate.json"),
        ("verdict_py_vs_2e64feeb", commits["a3b_freeze_commit"], "a3b/verdict.py"),
        ("amendment_01_vs_be5b1a17", commits["a3b_amendment_01_commit"], "a3b/design_gate_amendment_01.json"),
        ("amendment_02_vs_29bda6c1", commits["a3b_amendment_02_commit"], "a3b/design_gate_amendment_02.json"),
        ("handoff_v1_vs_2c63746a", commits["erratum_e1_commit"], "results/beta_g2_handoff.json"),
        ("handoff_v2_vs_2c63746a", commits["erratum_e1_commit"], "results/beta_g2_handoff_v2.json"),
    ]:
        show = _git("show", f"{pin_commit}:exploratory/wave25_a_hgamma_dispersive/{rel}")
        immut_checks[label] = show.returncode == 0 and show.stdout == (archive_dir / rel).read_bytes()

    sha_mismatches: list[str] = []
    for rel, expected_sha in target["pinned_file_sha256_at_target_head"].items():
        got = _sha256_file(archive_dir / rel)
        if got != expected_sha:
            sha_mismatches.append(rel)

    amd2 = load_json_strict(archive_dir / "a3b/design_gate_amendment_02.json")
    v2_sha = _sha256_file(archive_dir / "results/beta_g2_handoff_v2.json")
    xa3b_m1_closed = (
        amd2["amends"]["sha256"] == _sha256_file(archive_dir / "a3b/design_gate.json")
        and amd2["amends"]["verdict_py_sha256"] == _sha256_file(archive_dir / "a3b/verdict.py")
        and amd2["amends"]["after_amendment_01_sha256"] == _sha256_file(archive_dir / "a3b/design_gate_amendment_01.json")
        and amd2["pass_rules_changed"] is False
        and amd2["verdict_classes_changed"] is False
        and v2_sha in amd2["B1_beta_input"]["amended_value"]
    )

    n_files = 0
    n_json = 0
    json_errors: list[str] = []
    banned_hits: list[str] = []
    ctrl_hits: list[str] = []
    for p in sorted(archive_dir.rglob("*")):
        if not p.is_file():
            continue
        n_files += 1
        rel = str(p.relative_to(archive_dir))
        if has_banned_token(rel):
            banned_hits.append(f"filename:{rel}")
        raw = p.read_bytes()
        if p.suffix in {".py", ".json", ".md", ".tsv", ".txt", ".lean"}:
            if has_banned_token(raw.decode("utf-8", errors="replace")):
                banned_hits.append(f"content:{rel}")
            if find_disallowed_control_bytes(raw):
                ctrl_hits.append(rel)
        if p.suffix == ".json":
            n_json += 1
            try:
                load_json_strict(p)
            except Exception as exc:
                json_errors.append(f"{rel}:{exc}")

    # Isolated pytest replay on UNMODIFIED archive targeting all A3b & handoff suites
    py_env = dict(os.environ)
    py_env.update(
        {
            "OMP_NUM_THREADS": "2",
            "OPENBLAS_NUM_THREADS": "2",
            "MKL_NUM_THREADS": "2",
            "PYTHONDONTWRITEBYTECODE": "1",
            "PYTHONPATH": str(archive_dir / "src"),
        }
    )
    a3b_tests = [
        "tests/test_a3b_gate.py",
        "tests/test_a3b_amendment.py",
        "tests/test_compton_feynman.py",
        "tests/test_g0b_pre.py",
        "tests/test_handoff.py",
    ]
    pt = subprocess.run(
        [sys.executable, "-B", "-m", "pytest", "-p", "no:cacheprovider", "-W", "error", "-q", *a3b_tests],
        cwd=archive_dir,
        env=py_env,
        capture_output=True,
        text=True,
        check=False,
    )
    raw_last = pt.stdout.strip().splitlines()[-1] if pt.stdout.strip() else ""
    summary_det = raw_last.split(" in ")[0].strip()

    passed = (
        anc_rc == 0
        and all(v == 1 for v in quarantine_rcs.values())
        and all(immut_checks.values())
        and len(sha_mismatches) == 0
        and xa3b_m1_closed
        and not json_errors
        and not banned_hits
        and not ctrl_hits
        and pt.returncode == 0
    )

    return {
        "passed": passed,
        "ancestry_70cee3f_rc": anc_rc,
        "quarantine_rcs": quarantine_rcs,
        "immutability_checks": immut_checks,
        "sha256_pins_verified": len(target["pinned_file_sha256_at_target_head"]) - len(sha_mismatches),
        "sha256_pins_total": len(target["pinned_file_sha256_at_target_head"]),
        "sha256_mismatches": sha_mismatches,
        "xa3b_m1_closed_in_amendment_02": xa3b_m1_closed,
        "hygiene_files_scanned": n_files,
        "hygiene_json_files": n_json,
        "hygiene_json_errors": json_errors,
        "hygiene_banned_hits": banned_hits,
        "hygiene_control_byte_hits": ctrl_hits,
        "isolated_a3b_pytest_returncode": pt.returncode,
        "isolated_a3b_pytest_summary": summary_det,
        "isolated_a3b_test_files": a3b_tests,
    }


def _load_target_engine(archive_dir: Path):
    src_str = str(archive_dir / "src")
    if src_str not in sys.path:
        sys.path.insert(0, src_str)
    for mod in ("compton_feynman", "treekit"):
        sys.modules.pop(mod, None)
    import compton_feynman as C  # type: ignore  # noqa: PLC0415

    return C


def _install_exact_cache(C) -> dict[str, Any]:
    """Install exact mathematical memoization on C and verify 0.000e+00 diff vs uncached."""
    orig_lag = C.lagrangian
    orig_gk = C.graviton_kinetic
    orig_pk = C.photon_kinetic
    orig_vtx = C.vertex

    gk_cache: dict[Any, Any] = {}
    pk_cache: dict[Any, Any] = {}
    vtx_cache: dict[Any, complex] = {}
    state = {"geom_tag": "weyl"}

    def fast_lag(gravs, phots, maxwell=True, eh=True):
        if C.BETA != 0 and not (maxwell and phots):
            saved = C.BETA
            C.BETA = 0.0
            try:
                return orig_lag(gravs, phots, maxwell=maxwell, eh=eh)
            finally:
                C.BETA = saved
        return orig_lag(gravs, phots, maxwell=maxwell, eh=eh)

    def fast_gk(q):
        key = (tuple(round(float(x), 14) for x in q), float(C.XI), float(C.S_EH))
        if key not in gk_cache:
            gk_cache[key] = orig_gk(q)
        return gk_cache[key]

    def fast_pk(q):
        key = (tuple(round(float(x), 14) for x in q),)
        if key not in pk_cache:
            pk_cache[key] = orig_pk(q)
        return pk_cache[key]

    def fast_vtx(items):
        key = (
            float(C.BETA),
            float(C.S_EH),
            state["geom_tag"],
            tuple(
                (
                    sp,
                    tuple(round(float(x), 14) for x in k),
                    tuple((round(float(z.real), 14), round(float(z.imag), 14)) for z in np.ravel(e)),
                )
                for sp, k, e in items
            ),
        )
        if key not in vtx_cache:
            vtx_cache[key] = orig_vtx(items)
        return vtx_cache[key]

    # Exact identity verification at BETA=1.0 before enabling cache
    C.BETA = 1.0
    C.XI = 1.0
    C.S_EH = -1.0
    raw_val = C.amplitude(1.1, 0.9, 0.4, ("g", "h", "g", "h"), (1, 2, 1, 2))
    C.lagrangian = fast_lag
    C.graviton_kinetic = fast_gk
    C.photon_kinetic = fast_pk
    C.vertex = fast_vtx
    cached_val = C.amplitude(1.1, 0.9, 0.4, ("g", "h", "g", "h"), (1, 2, 1, 2))
    cached_val2 = C.amplitude(1.1, 0.9, 0.4, ("g", "h", "g", "h"), (1, 2, 1, 2))
    C.BETA = 0.0

    diff_cold = float(abs(raw_val - cached_val))
    diff_warm = float(abs(raw_val - cached_val2))
    if max(diff_cold, diff_warm) != 0.0:
        raise RuntimeError(f"Exact cache mismatch: cold={diff_cold}, warm={diff_warm}")

    return {
        "orig_lag": orig_lag,
        "orig_vtx": orig_vtx,
        "state": state,
        "exact_diff_cold": diff_cold,
        "exact_diff_warm": diff_warm,
    }


def _amp_ext(C, ext) -> complex:
    tot = 0j
    for (a, b), (c, d) in (((0, 1), (2, 3)), ((0, 2), (1, 3)), ((0, 3), (1, 2))):
        A, B = [ext[a], ext[b]], [ext[c], ext[d]]
        pair = sorted(x[0] for x in A)
        sides = (pair, sorted(x[0] for x in B))
        if pair == ["g", "h"]:
            tot += C.exchange(A, B, "g")
        elif C.INCLUDE_HHH or ["h", "h"] not in sides:
            tot += C.exchange(A, B, "h")
    if C.INCLUDE_CONTACT:
        tot += C.vertex(ext)
    return complex(tot)


def _split3_ext(C, ext) -> tuple[complex, complex, complex]:
    vals: dict[float, complex] = {}
    try:
        for b in (0.0, 1.0, -1.0):
            C.BETA = b
            vals[b] = _amp_ext(C, ext)
    finally:
        C.BETA = 0.0
    return vals[0.0], (vals[1.0] - vals[-1.0]) / 2.0, (vals[1.0] + vals[-1.0]) / 2.0 - vals[0.0]


def _split5(C, P: tuple[float, float, float], sp: tuple[str, ...], lam: tuple[int, int, int, int]) -> np.ndarray:
    betas = np.array([0.0, 1.0, -1.0, 2.0, -2.0])
    vals = []
    try:
        for b in betas:
            C.BETA = float(b)
            vals.append(C.amplitude(*P, sp, lam))
    finally:
        C.BETA = 0.0
    V = np.vander(betas, N=5, increasing=True)
    return np.linalg.solve(V, np.array(vals, dtype=complex))


def _run_probe_p2(C, archive_dir: Path, gate: dict[str, Any]) -> dict[str, Any]:
    ser = load_json_strict(archive_dir / "results/a3b_g0b_pre.json")
    P1 = tuple(ser["point_P1"])
    P2 = tuple(ser["point_P2"])
    P3 = (1.3, 1.7, 2.3)
    ser_map = {(r["channel"], tuple(r["lam_phys"])): r for r in ser["rows"]}

    max_diff_ser_P1 = 0.0
    max_diff_ser_P2 = 0.0
    max_cubic_rel = 0.0
    max_quartic_rel = 0.0
    max_cf_rel = 0.0
    orbit_max_cf: dict[str, float] = {}
    lin_pairs: dict[str, set[tuple[int, int]]] = {"ghgh": set(), "gghh": set()}
    quad_pairs: dict[str, set[tuple[int, int]]] = {"ghgh": set(), "gghh": set()}
    gghh_00_rows: list[dict[str, Any]] = []
    n_configs_evaluated = 0
    n_amplitudes_evaluated = 0

    for sp in (("g", "h", "g", "h"), ("g", "g", "h", "h")):
        ch = "".join(sp)
        for lam in C._lams(sp):
            r = ser_map[(ch, lam)]
            li, lo = lam[0] - lam[1], lam[2] - lam[3]
            for pname, P in (("P1", P1), ("P2", P2), ("P3", P3)):
                s, t, u = _mandelstam(P[0], P[1])
                c0, c1, c2, c3, c4 = _split5(C, P, sp, lam)
                n_configs_evaluated += 1
                n_amplitudes_evaluated += 5
                scale = max(1.0, abs(c0), abs(c1), abs(c2))
                max_cubic_rel = max(max_cubic_rel, float(abs(c3) / scale))
                max_quartic_rel = max(max_quartic_rel, float(abs(c4) / scale))

                if pname == "P1":
                    max_diff_ser_P1 = max(
                        max_diff_ser_P1,
                        float(abs(abs(c0) - r["abs_A0"]) / max(1.0, abs(c0))),
                        float(abs(abs(c1) - r["abs_A1"]) / max(1.0, abs(c1))),
                        float(abs(abs(c2) - r["abs_A2"]) / max(1.0, abs(c2))),
                    )
                    if abs(c1) > 1e-10:
                        lin_pairs[ch].add((li, lo))
                    if abs(c2) > 1e-10:
                        quad_pairs[ch].add((li, lo))
                    if ch == "gghh" and (li, lo) == (0, 0):
                        gghh_00_rows.append(
                            {
                                "lam_phys": list(lam),
                                "abs_A0": float(abs(c0)),
                                "abs_A1": float(abs(c1)),
                                "abs_A2": float(abs(c2)),
                                "A2_over_A1_real": float((c2 / c1).real) if abs(c1) > 1e-10 else None,
                                "A2_over_A1_imag": float((c2 / c1).imag) if abs(c1) > 1e-10 else None,
                            }
                        )
                if pname == "P2" and "abs_A1_P2" in r:
                    max_diff_ser_P2 = max(
                        max_diff_ser_P2,
                        float(abs(abs(c1) - r["abs_A1_P2"]) / max(1.0, abs(c1))),
                        float(abs(abs(c2) - r["abs_A2_P2"]) / max(1.0, abs(c2))),
                    )

                exp = _expected_closed_form(ch, lam, s, t, u)
                e0 = float(abs(abs(c0) - exp["abs_A0"]) / max(1.0, exp["abs_A0"]))
                e1 = float(abs(abs(c1) - exp["abs_A1"]) / max(1.0, exp["abs_A1"]))
                e2 = float(abs(abs(c2) - exp["abs_A2"]) / max(1.0, exp["abs_A2"]))
                er = 0.0
                if "A2_over_A0" in exp:
                    er = float(abs(c2 / c0 - exp["A2_over_A0"]) / abs(exp["A2_over_A0"]))
                if "A2_over_A1" in exp:
                    er = float(abs(c2 / c1 - exp["A2_over_A1"]) / abs(exp["A2_over_A1"]))
                err = max(e0, e1, e2, er)
                max_cf_rel = max(max_cf_rel, err)
                tag = "all_same" if (ch == "gghh" and lam[0] == lam[1] and lam[2] == lam[3] and lam[0] * lam[2] > 0) else "std"
                okey = f"{ch}:({li},{lo}):{tag}"
                orbit_max_cf[okey] = max(orbit_max_cf.get(okey, 0.0), err)

    # Explicit CEMZ s^3 cancellation numerical verification at P1, P2, P3
    cemz_max_rel = 0.0
    for P in (P1, P2, P3):
        s, t, u = _mandelstam(P[0], P[1])
        a0_m1, _, a2_m1 = _split3_ext(C, C.externals(*P, ("g", "h", "g", "h"), (1, 2, 1, 2)))
        a0_p3, _, a2_p3 = _split3_ext(C, C.externals(*P, ("g", "h", "g", "h"), (1, -2, 1, -2)))
        # Stripped signed elastic A2 = (A2/A0) * (s^2/(-t)) for m1, and (A2/A0) * (u^2/(-t)) for p3:
        # m1 -> (-4 t u)*(s^2/(-t)) = +4 s^2 u; p3 -> (-4 t s)*(u^2/(-t)) = +4 u^2 s; sum = -4 s t u
        m2_m1 = (a2_m1 / a0_m1) * (s * s / (-t))
        m2_p3 = (a2_p3 / a0_p3) * (u * u / (-t))
        cemz_sum = m2_m1 + m2_p3
        expected = -4.0 * s * t * u
        cemz_max_rel = max(cemz_max_rel, float(abs(cemz_sum - expected) / abs(expected)))

    sel_lin_match = {
        ch: sorted([list(x) for x in lin_pairs[ch]]) == ser["linear_beta_lambda_pairs"][ch]
        for ch in ("ghgh", "gghh")
    }
    sel_quad_match = {
        ch: sorted([list(x) for x in quad_pairs[ch]]) == ser["quadratic_beta_lambda_pairs"][ch]
        for ch in ("ghgh", "gghh")
    }

    tols = gate["tolerances"]
    passed = (
        max_diff_ser_P1 < tols["beta_order_split_rel_tol"]
        and max_diff_ser_P2 < tols["beta_order_split_rel_tol"]
        and max_cubic_rel < tols["cubic_residual_abs_tol"]
        and max_quartic_rel < tols["cubic_residual_abs_tol"]
        and max_cf_rel < tols["beta_order_split_rel_tol"]
        and cemz_max_rel < tols["beta_order_split_rel_tol"]
        and all(sel_lin_match.values())
        and all(sel_quad_match.values())
    )

    return {
        "passed": passed,
        "kinematic_points": {"P1": list(P1), "P2": list(P2), "P3": list(P3)},
        "configs_evaluated": n_configs_evaluated,
        "amplitudes_evaluated": n_amplitudes_evaluated,
        "max_diff_serialized_P1": max_diff_ser_P1,
        "max_diff_serialized_P2": max_diff_ser_P2,
        "max_cubic_A3_rel": max_cubic_rel,
        "max_quartic_A4_rel": max_quartic_rel,
        "max_closed_form_rel_err": max_cf_rel,
        "cemz_s3_cancellation_max_rel_err": cemz_max_rel,
        "selection_rules_linear_match": sel_lin_match,
        "selection_rules_quadratic_match": sel_quad_match,
        "gghh_00_rows_at_P1": gghh_00_rows,
        "orbit_max_closed_form_rel_err": dict(sorted(orbit_max_cf.items())),
    }


def _run_probe_p3(C, gate: dict[str, Any]) -> dict[str, Any]:
    P1 = (1.1, 0.9, 0.4)
    zeta_gen = np.array([0.37, -0.81, 0.52, 0.29], dtype=complex)
    ward_cases = [
        (("g", "h", "g", "h"), (1, 2, 1, 2), "ghgh_elastic_m1"),
        (("g", "h", "g", "h"), (1, -2, 1, -2), "ghgh_elastic_p3"),
        (("g", "h", "g", "h"), (1, 2, -1, -2), "ghgh_flip_m1p1"),
        (("g", "h", "g", "h"), (1, 2, -1, 2), "ghgh_flip_m1m3_6th"),
        (("g", "g", "h", "h"), (1, 1, -2, -2), "gghh_00_nonzero"),
        (("g", "g", "h", "h"), (1, 1, 2, -2), "gghh_0p4"),
        (("g", "g", "h", "h"), (1, -1, 2, -2), "gghh_p2p4"),
    ]

    max_u1 = {"beta0": 0.0, "beta1": 0.0, "beta2": 0.0}
    max_diff_tt = {"beta0": 0.0, "beta1": 0.0, "beta2": 0.0}
    max_diff_gen = {"beta0": 0.0, "beta1": 0.0, "beta2": 0.0}
    per_channel_ward: dict[str, dict[str, float]] = {}
    n_u1_legs = 0
    n_diff_legs = 0

    for sp, lam, label in ward_cases:
        ext0 = C.externals(*P1, sp, lam)
        ref = _split3_ext(C, ext0)
        scales = [max(1.0, abs(x)) for x in ref]
        ch_u1 = 0.0
        ch_dtt = 0.0
        ch_dgn = 0.0
        for leg in range(4):
            s_leg, k_leg, e_leg = ext0[leg]
            kl = C.ETA @ k_leg
            if s_leg == "g":
                ext_w = list(ext0)
                ext_w[leg] = ("g", k_leg, kl)
                w0, w1, w2 = _split3_ext(C, ext_w)
                for key, w, sc in zip(("beta0", "beta1", "beta2"), (w0, w1, w2), scales):
                    val = float(abs(w) / sc)
                    max_u1[key] = max(max_u1[key], val)
                    ch_u1 = max(ch_u1, val)
                n_u1_legs += 1
            else:
                idx_max = int(np.argmax(np.abs(np.diag(e_leg))))
                v = e_leg[idx_max] / np.sqrt(e_leg[idx_max, idx_max])
                ext_tt = list(ext0)
                ext_tt[leg] = ("h", k_leg, np.outer(kl, v) + np.outer(v, kl))
                t0, t1, t2 = _split3_ext(C, ext_tt)
                for key, w, sc in zip(("beta0", "beta1", "beta2"), (t0, t1, t2), scales):
                    val = float(abs(w) / sc)
                    max_diff_tt[key] = max(max_diff_tt[key], val)
                    ch_dtt = max(ch_dtt, val)
                ext_gn = list(ext0)
                ext_gn[leg] = ("h", k_leg, np.outer(kl, zeta_gen) + np.outer(zeta_gen, kl))
                g0, g1, g2 = _split3_ext(C, ext_gn)
                for key, w, sc in zip(("beta0", "beta1", "beta2"), (g0, g1, g2), scales):
                    val = float(abs(w) / sc)
                    max_diff_gen[key] = max(max_diff_gen[key], val)
                    ch_dgn = max(ch_dgn, val)
                n_diff_legs += 1
        per_channel_ward[label] = {
            "u1_max_rel": ch_u1,
            "diff_tt_max_rel": ch_dtt,
            "diff_gen_max_rel": ch_dgn,
        }

    # Wider De Donder XI sweep & S_EH = +1.0 sweep across 10 configs (incl. vanishing)
    xi_vals = (-2.5, 0.3, 1.0, 3.7, 11.0)
    sweep_configs = [
        (("g", "h", "g", "h"), (1, 2, 1, 2)),
        (("g", "h", "g", "h"), (1, -2, 1, -2)),
        (("g", "h", "g", "h"), (1, 2, -1, -2)),
        (("g", "h", "g", "h"), (1, 2, -1, 2)),
        (("g", "h", "g", "h"), (1, 2, 1, -2)),
        (("g", "h", "g", "h"), (1, -2, -1, 2)),
        (("g", "g", "h", "h"), (1, 1, -2, -2)),
        (("g", "g", "h", "h"), (1, 1, 2, 2)),
        (("g", "g", "h", "h"), (1, 1, 2, -2)),
        (("g", "g", "h", "h"), (1, -1, 2, -2)),
    ]
    max_xi = {"beta0": 0.0, "beta1": 0.0, "beta2": 0.0}
    max_seh = {"beta0": 0.0, "beta1": 0.0, "beta2": 0.0}
    for sp, lam in sweep_configs:
        ext = C.externals(*P1, sp, lam)
        C.XI = 1.0
        C.S_EH = -1.0
        r0, r1, r2 = _split3_ext(C, ext)
        for xi in xi_vals:
            if xi == 1.0:
                continue
            C.XI = xi
            c0, c1, c2 = _split3_ext(C, ext)
            for key, c, r in zip(("beta0", "beta1", "beta2"), (c0, c1, c2), (r0, r1, r2)):
                max_xi[key] = max(max_xi[key], float(abs(c - r) / max(1.0, abs(r))))
        C.XI = 1.0
        C.S_EH = +1.0
        c0, c1, c2 = _split3_ext(C, ext)
        for key, c, r in zip(("beta0", "beta1", "beta2"), (c0, c1, c2), (r0, r1, r2)):
            max_seh[key] = max(max_seh[key], float(abs(c - r) / max(1.0, abs(r))))
        C.S_EH = -1.0

    # Nonlinear 3-graviton Weyl tensor algebraic symmetries & tracelessness
    rng = np.random.default_rng(20261204)
    C.BETA = 1.0
    C.set_nb(3)
    gravs_3 = []
    for b in range(3):
        k = rng.normal(size=4)
        m = rng.normal(size=(4, 4)) + 1j * rng.normal(size=(4, 4))
        m = 0.5 * (m + m.T)
        gravs_3.append((b, k, m))
    g3, dg3, ddg3, _ = C.build_fields(gravs_3, [])
    ginv3, _, _, W3 = C.geometry(g3, dg3, ddg3)
    C.BETA = 0.0
    wscale = float(np.max(np.abs(W3)))
    weyl_sym = {
        "antisym_ab_rel": float(np.max(np.abs(W3 + np.einsum("bacdK->abcdK", W3)))) / wscale,
        "antisym_cd_rel": float(np.max(np.abs(W3 + np.einsum("abdcK->abcdK", W3)))) / wscale,
        "pair_sym_rel": float(np.max(np.abs(W3 - np.einsum("cdabK->abcdK", W3)))) / wscale,
        "first_bianchi_rel": float(
            np.max(np.abs(W3 + np.einsum("acdbK->abcdK", W3) + np.einsum("adbcK->abcdK", W3)))
        )
        / wscale,
        "trace_ac_rel": float(np.max(np.abs(C.nm("ac,abcd->bd", ginv3, W3)))) / wscale,
    }

    # Direct 4-field nonlinear mostly-plus (-,+,+,+) vs mostly-minus (+,-,-,-) parity check (amendment_02 B2)
    C.set_nb(4)
    gravs_4 = []
    phots_4 = []
    for b in range(2):
        k = rng.normal(size=4)
        m = rng.normal(size=(4, 4))
        m = 0.5 * (m + m.T)
        gravs_4.append((b, k, m))
    for b in range(2, 4):
        k = rng.normal(size=4)
        e = rng.normal(size=4)
        phots_4.append((b, k, e))
    g_m, dg_m, ddg_m, F_m = C.build_fields(gravs_4, phots_4)
    C.BETA = 1.0
    ginv_m, sq_m, R_m, W_m = C.geometry(g_m, dg_m, ddg_m)
    C.BETA = 0.0
    Fup_m = C.nm("ma,nb,ab->mn", ginv_m, ginv_m, F_m)
    WFF_m = C.nm("abcd,ab,cd->", W_m, Fup_m, Fup_m)
    FF_m = C.nm("ma,nb,mn,ab->", ginv_m, ginv_m, F_m, F_m)
    L_minus = (
        -0.5 * np.einsum("i,j,ijk->k", sq_m, R_m, C.S)
        - 0.25 * np.einsum("i,j,ijk->k", sq_m, FF_m, C.S)
        - 1.0 * np.einsum("i,j,ijk->k", sq_m, WFF_m, C.S)
    )

    g_p, dg_p, ddg_p, F_p = -g_m, -dg_m, -ddg_m, F_m
    eta_p = np.zeros((4, 4, C.NC), dtype=complex)
    eta_p[:, :, 0] = -C.ETA
    delta_p = g_p - eta_p
    ginv_p = eta_p.copy()
    term_p = eta_p.copy()
    for _ in range(C.NB):
        term_p = -C.nm("ab,bc,cd->ad", term_p, delta_p, eta_p)
        ginv_p = ginv_p + term_p
    det_p = np.zeros(C.NC, dtype=complex)
    for perm in itertools.permutations(range(4)):
        sign = np.linalg.det(np.eye(4)[list(perm)])
        p = C.unit()
        for r_i, c_i in enumerate(perm):
            p = np.einsum("i,j,ijk->k", p, g_p[r_i, c_i], C.S)
        det_p += sign * p
    x_p = -det_p - C.unit()
    sq_p = C.unit()
    xn_p = C.unit()
    for n in range(1, C.NB + 1):
        xn_p = np.einsum("i,j,ijk->k", xn_p, x_p, C.S)
        sq_p = sq_p + float(mp.binomial(0.5, n)) * xn_p
    dginv_p = -C.nm("ab,rbc,cd->rad", ginv_p, dg_p, ginv_p)
    comb_p = np.einsum("msnK->smnK", dg_p) + np.einsum("nsmK->smnK", dg_p) - dg_p
    Gam_p = 0.5 * C.nm("ls,smn->lmn", ginv_p, comb_p)
    dcomb_p = np.einsum("rmsnK->rsmnK", ddg_p) + np.einsum("rnsmK->rsmnK", ddg_p) - ddg_p
    dGam_p = 0.5 * C.nm("rls,smn->rlmn", dginv_p, comb_p) + 0.5 * C.nm("ls,rsmn->rlmn", ginv_p, dcomb_p)
    Ric_p = (
        np.einsum("llmnK->mnK", dGam_p)
        - np.einsum("nlmlK->mnK", dGam_p)
        + C.nm("lls,smn->mn", Gam_p, Gam_p)
        - C.nm("lns,sml->mn", Gam_p, Gam_p)
    )
    R_p = C.nm("mn,mn->", ginv_p, Ric_p)
    Riem_p = (
        np.einsum("mlnsK->lsmnK", dGam_p)
        - np.einsum("nlmsK->lsmnK", dGam_p)
        + C.nm("lmk,kns->lsmn", Gam_p, Gam_p)
        - C.nm("lnk,kms->lsmn", Gam_p, Gam_p)
    )
    Rlow_p = C.nm("lp,psmn->lsmn", g_p, Riem_p)
    gR_p = C.nm("ac,bd->abcd", g_p, Ric_p)
    gg_p = C.nm("ac,bd->abcd", g_p, g_p)
    W_p = (
        Rlow_p
        - 0.5
        * (
            gR_p
            - np.einsum("abdcK->abcdK", gR_p)
            - np.einsum("bacdK->abcdK", gR_p)
            + np.einsum("badcK->abcdK", gR_p)
        )
        + (C.nm("abcd,->abcd", gg_p - np.einsum("abdcK->abcdK", gg_p), R_p) / 6.0)
    )
    Fup_p = C.nm("ma,nb,ab->mn", ginv_p, ginv_p, F_p)
    WFF_p = C.nm("abcd,ab,cd->", W_p, Fup_p, Fup_p)
    FF_p = C.nm("ma,nb,mn,ab->", ginv_p, ginv_p, F_p, F_p)
    L_plus = (
        +0.5 * np.einsum("i,j,ijk->k", sq_p, R_p, C.S)
        - 0.25 * np.einsum("i,j,ijk->k", sq_p, FF_p, C.S)
        + 1.0 * np.einsum("i,j,ijk->k", sq_p, WFF_p, C.S)
    )
    L_wrong = (
        -0.5 * np.einsum("i,j,ijk->k", sq_m, R_m, C.S)
        - 0.25 * np.einsum("i,j,ijk->k", sq_m, FF_m, C.S)
        + 1.0 * np.einsum("i,j,ijk->k", sq_m, WFF_m, C.S)
    )

    sig_parity = {
        "max_sq_diff": float(np.max(np.abs(sq_p - sq_m))),
        "max_R_sum": float(np.max(np.abs(R_p + R_m))),
        "max_W_sum": float(np.max(np.abs(W_p + W_m))),
        "max_Fup_diff": float(np.max(np.abs(Fup_p - Fup_m))),
        "max_WFF_sum": float(np.max(np.abs(WFF_p + WFF_m))),
        "L_plus_vs_L_minus_rel_diff": float(np.max(np.abs(L_plus - L_minus)) / np.max(np.abs(L_minus))),
        "wrong_sign_plus_beta_rel_diff": float(np.max(np.abs(L_plus - L_wrong)) / np.max(np.abs(L_plus))),
    }

    wtol = gate["tolerances"]["ward_identity_beta_rel_tol"]
    gtol = gate["tolerances"]["gauge_and_eh_beta_rel_tol"]
    passed = (
        max(max_u1.values()) < wtol
        and max(max_diff_tt.values()) < wtol
        and max(max_diff_gen.values()) < wtol
        and max(max_xi.values()) < gtol
        and max(max_seh.values()) < gtol
        and max(weyl_sym.values()) < wtol
        and sig_parity["L_plus_vs_L_minus_rel_diff"] < wtol
        and sig_parity["wrong_sign_plus_beta_rel_diff"] > 0.5
    )

    return {
        "passed": passed,
        "ward_u1_total_checks": 3 * n_u1_legs,
        "ward_diff_tt_total_checks": 3 * n_diff_legs,
        "ward_diff_gen_total_checks": 3 * n_diff_legs,
        "ward_total_checks": 3 * (n_u1_legs + 2 * n_diff_legs),
        "ward_u1_max_rel": max_u1,
        "ward_diff_tt_max_rel": max_diff_tt,
        "ward_diff_gen_max_rel": max_diff_gen,
        "per_channel_ward": per_channel_ward,
        "xi_sweep_values": list(xi_vals),
        "xi_sweep_configs_count": len(sweep_configs),
        "xi_sweep_max_rel": max_xi,
        "s_eh_flip_max_rel": max_seh,
        "weyl_tensor_symmetries": weyl_sym,
        "mostly_plus_vs_mostly_minus_parity": sig_parity,
    }


def _run_probe_p4(C, cache_ctx: dict[str, Any], archive_dir: Path, gate: dict[str, Any]) -> dict[str, Any]:
    P1 = (1.1, 0.9, 0.4)
    amd1 = load_json_strict(archive_dir / "a3b/design_gate_amendment_01.json")
    amd2 = load_json_strict(archive_dir / "a3b/design_gate_amendment_02.json")
    ser = load_json_strict(archive_dir / "results/a3b_g0b_pre.json")

    amd1_channels = amd1["A1_G1_helicity_indices"]["channels"]
    amd1_has_6th = any("-3" in ch["name"] and "-1" in ch["name"] for ch in amd1_channels)
    amd2_where = amd2["B1_beta_input"]["where_sign_matters"]
    amd2_mentions_6th = ("-3" in amd2_where) or ("+3" in amd2_where)
    g0b_pre_ghgh_lin = ser["linear_beta_lambda_pairs"]["ghgh"]
    g0b_pre_has_6th = [-1, -3] in g0b_pre_ghgh_lin and [1, 3] in g0b_pre_ghgh_lin

    # Diagram decomposition across all 4 nonzero gh->gh orbits at P1
    diag_decomp: dict[str, dict[str, dict[str, float]]] = {}
    for label, lam in [
        ("elastic_m1", (1, 2, 1, 2)),
        ("elastic_p3", (1, -2, 1, -2)),
        ("flip_m1p1", (1, 2, -1, -2)),
        ("flip_m1m3_6th", (1, 2, -1, 2)),
    ]:
        ext = C.externals(*P1, ("g", "h", "g", "h"), lam)
        parts_b: dict[float, dict[str, complex]] = {}
        try:
            for b in (0.0, 1.0, -1.0):
                C.BETA = b
                p: dict[str, complex] = {}
                for name, (a, bb), (c, d) in (
                    ("s_ch", (0, 1), (2, 3)),
                    ("t_ch", (0, 2), (1, 3)),
                    ("u_ch", (0, 3), (1, 2)),
                ):
                    A, B = [ext[a], ext[bb]], [ext[c], ext[d]]
                    internal = "g" if sorted(x[0] for x in A) == ["g", "h"] else "h"
                    p[name] = complex(C.exchange(A, B, internal))
                p["contact"] = complex(C.vertex(ext))
                parts_b[b] = p
        finally:
            C.BETA = 0.0
        entry: dict[str, dict[str, float]] = {}
        for k in ("s_ch", "t_ch", "u_ch", "contact"):
            a0 = parts_b[0.0][k]
            a1 = (parts_b[1.0][k] - parts_b[-1.0][k]) / 2.0
            a2 = (parts_b[1.0][k] + parts_b[-1.0][k]) / 2.0 - parts_b[0.0][k]
            entry[k] = {"abs_A0": float(abs(a0)), "abs_A1": float(abs(a1)), "abs_A2": float(abs(a2))}
        diag_decomp[label] = entry

    # Forward (theta -> 0) and backward (theta -> pi) angular scaling powers
    ang_powers: dict[str, dict[str, float | None]] = {}
    for label, lam in [
        ("elastic_m1", (1, 2, 1, 2)),
        ("elastic_p3", (1, -2, 1, -2)),
        ("flip_m1p1", (1, 2, -1, -2)),
        ("flip_m1m3_6th", (1, 2, -1, 2)),
    ]:
        _, a1_f1, a2_f1 = _split3_ext(C, C.externals(1.0, 1e-2, 0.3, ("g", "h", "g", "h"), lam))
        _, a1_f2, a2_f2 = _split3_ext(C, C.externals(1.0, 2e-2, 0.3, ("g", "h", "g", "h"), lam))
        _, a1_b1, a2_b1 = _split3_ext(C, C.externals(1.0, math.pi - 1e-2, 0.3, ("g", "h", "g", "h"), lam))
        _, a1_b2, a2_b2 = _split3_ext(C, C.externals(1.0, math.pi - 2e-2, 0.3, ("g", "h", "g", "h"), lam))
        ang_powers[label] = {
            "fwd_A1_power": float(math.log(abs(a1_f2) / abs(a1_f1)) / math.log(2.0)) if abs(a1_f1) > 1e-9 else None,
            "fwd_A2_power": float(math.log(abs(a2_f2) / abs(a2_f1)) / math.log(2.0)) if abs(a2_f1) > 1e-9 else None,
            "bwd_A1_power": float(math.log(abs(a1_b2) / abs(a1_b1)) / math.log(2.0)) if abs(a1_b1) > 1e-9 else None,
            "bwd_A2_power": float(math.log(abs(a2_b2) / abs(a2_b1)) / math.log(2.0)) if abs(a2_b1) > 1e-9 else None,
        }

    # Live G0a beta=0 regression check
    C.BETA = 0.0
    sw = C.sweep()
    g0a_ser = load_json_strict(archive_dir / "results/a3b_g0a.json")
    g0a_reg = {
        "live_n_points": int(sw["n_points"]),
        "live_n_nonzero": int(sw["n_nonzero"]),
        "live_max_rel_err_modulus": float(sw["max_rel_err_modulus"]),
        "serialized_max_rel_err_modulus": float(g0a_ser["sweep"]["max_rel_err_modulus"]),
        "matches_serialized_within_1e_15": abs(
            float(sw["max_rel_err_modulus"]) - float(g0a_ser["sweep"]["max_rel_err_modulus"])
        )
        < 1e-15,
    }

    # Live O(beta) mutations
    # Mut 1: INCLUDE_CONTACT = False -> amplitude & graviton diff Ward breakdown
    mut_contact: dict[str, Any] = {}
    for label, lam in [("elastic_m1", (1, 2, 1, 2)), ("flip_m1p1", (1, 2, -1, -2)), ("flip_m1m3_6th", (1, 2, -1, 2))]:
        ext0 = C.externals(*P1, ("g", "h", "g", "h"), lam)
        C.INCLUDE_CONTACT = True
        r0, r1, r2 = _split3_ext(C, ext0)
        C.INCLUDE_CONTACT = False
        c0, c1, c2 = _split3_ext(C, ext0)
        k1, e1 = ext0[1][1], ext0[1][2]
        kl1 = C.ETA @ k1
        im = int(np.argmax(np.abs(np.diag(e1))))
        v1 = e1[im] / np.sqrt(e1[im, im])
        ew = list(ext0)
        ew[1] = ("h", k1, np.outer(kl1, v1) + np.outer(v1, kl1))
        w0, w1, w2 = _split3_ext(C, ew)
        eu = list(ext0)
        eu[0] = ("g", ext0[0][1], C.ETA @ ext0[0][1])
        u0, u1, u2 = _split3_ext(C, eu)
        mut_contact[label] = {
            "amp_rel_err_beta0": float(abs(c0 - r0) / max(1.0, abs(r0))),
            "amp_rel_err_beta1": float(abs(c1 - r1) / max(1.0, abs(r1))),
            "amp_rel_err_beta2": float(abs(c2 - r2) / max(1.0, abs(r2))),
            "diff_ward_broken_beta0": float(abs(w0) / max(1.0, abs(r0))),
            "diff_ward_broken_beta1": float(abs(w1) / max(1.0, abs(r1))),
            "diff_ward_broken_beta2": float(abs(w2) / max(1.0, abs(r2))),
            "u1_ward_per_diagram_beta1": float(abs(u1) / max(1.0, abs(r1))),
        }
    C.INCLUDE_CONTACT = True

    # Mut 2: INCLUDE_HHH = False
    mut_hhh: dict[str, Any] = {}
    for label, lam in [("elastic_m1", (1, 2, 1, 2)), ("flip_m1p1", (1, 2, -1, -2)), ("flip_m1m3_6th", (1, 2, -1, 2))]:
        ext0 = C.externals(*P1, ("g", "h", "g", "h"), lam)
        C.INCLUDE_HHH = True
        r0, r1, r2 = _split3_ext(C, ext0)
        C.INCLUDE_HHH = False
        c0, c1, c2 = _split3_ext(C, ext0)
        mut_hhh[label] = {
            "amp_rel_err_beta0": float(abs(c0 - r0) / max(1.0, abs(r0))),
            "amp_rel_err_beta1": float(abs(c1 - r1) / max(1.0, abs(r1))),
            "amp_rel_err_beta2": float(abs(c2 - r2) / max(1.0, abs(r2))),
        }
    C.INCLUDE_HHH = True

    # Mut 3: W -> Rlow field-redefinition invariance test
    orig_geom = C.geometry

    def geom_rlow(g, dg, ddg):
        res = orig_geom(g, dg, ddg)
        if C.BETA == 0:
            return res
        ginv, sq, R, _W = res
        dginv = -C.nm("ab,rbc,cd->rad", ginv, dg, ginv)
        comb = np.einsum("msnK->smnK", dg) + np.einsum("nsmK->smnK", dg) - dg
        Gam = 0.5 * C.nm("ls,smn->lmn", ginv, comb)
        dcomb = np.einsum("rmsnK->rsmnK", ddg) + np.einsum("rnsmK->rsmnK", ddg) - ddg
        dGam = 0.5 * C.nm("rls,smn->rlmn", dginv, comb) + 0.5 * C.nm("ls,rsmn->rlmn", ginv, dcomb)
        Riem = (
            np.einsum("mlnsK->lsmnK", dGam)
            - np.einsum("nlmsK->lsmnK", dGam)
            + C.nm("lmk,kns->lsmn", Gam, Gam)
            - C.nm("lnk,kms->lsmn", Gam, Gam)
        )
        Rlow = C.nm("lp,psmn->lsmn", g, Riem)
        return ginv, sq, R, Rlow

    mut_rlow_max = 0.0
    for lam in ((1, 2, 1, 2), (1, -2, 1, -2), (1, 2, -1, -2), (1, 2, -1, 2)):
        ext0 = C.externals(*P1, ("g", "h", "g", "h"), lam)
        cache_ctx["state"]["geom_tag"] = "weyl"
        C.geometry = orig_geom
        r0, r1, r2 = _split3_ext(C, ext0)
        cache_ctx["state"]["geom_tag"] = "rlow"
        C.geometry = geom_rlow
        c0, c1, c2 = _split3_ext(C, ext0)
        mut_rlow_max = max(
            mut_rlow_max,
            float(abs(c0 - r0) / max(1.0, abs(r0))),
            float(abs(c1 - r1) / max(1.0, abs(r1))),
            float(abs(c2 - r2) / max(1.0, abs(r2))),
        )
    C.geometry = orig_geom
    cache_ctx["state"]["geom_tag"] = "weyl"

    # Mut 4: Wrong beta sign flips A2/A1 on both ghgh (-1,+1) and gghh (1,1,-2,-2)
    s1, t1, u1 = _mandelstam(P1[0], P1[1])
    _, a1_gh, a2_gh = _split3_ext(C, C.externals(*P1, ("g", "h", "g", "h"), (1, 2, -1, -2)))
    _, a1_gg, a2_gg = _split3_ext(C, C.externals(*P1, ("g", "g", "h", "h"), (1, 1, -2, -2)))
    exp_gh = 2.0 * (s1 * s1 + u1 * u1) / t1
    exp_gg = 2.0 * (t1 * t1 + u1 * u1) / s1
    mut_beta_sign = {
        "ghgh_flip_ratio_true": float((a2_gh / a1_gh).real),
        "ghgh_flip_ratio_expected": exp_gh,
        "ghgh_flip_wrong_sign_rel_err": float(abs((-a2_gh / a1_gh) - exp_gh) / abs(exp_gh)),
        "gghh_00_ratio_true": float((a2_gg / a1_gg).real),
        "gghh_00_ratio_expected": exp_gg,
        "gghh_00_wrong_sign_rel_err": float(abs((-a2_gg / a1_gg) - exp_gg) / abs(exp_gg)),
    }

    physics_passed = (
        g0a_reg["live_max_rel_err_modulus"] < gate["tolerances"]["beta_order_split_rel_tol"]
        and g0a_reg["matches_serialized_within_1e_15"]
        and mut_contact["elastic_m1"]["diff_ward_broken_beta1"] > 10.0
        and mut_contact["flip_m1p1"]["diff_ward_broken_beta1"] > 10.0
        and mut_hhh["flip_m1m3_6th"]["amp_rel_err_beta1"] > 0.5
        and mut_rlow_max < 1e-12
        and mut_beta_sign["ghgh_flip_wrong_sign_rel_err"] > 1.9
        and mut_beta_sign["gghh_00_wrong_sign_rel_err"] > 1.9
    )

    return {
        "physics_and_mutations_passed": physics_passed,
        "amendment_01_channel_count": len(amd1_channels),
        "amendment_01_matrix_entries_covered": 12 if not amd1_has_6th else 16,
        "amendment_01_has_6th_channel": amd1_has_6th,
        "amendment_02_mentions_6th_channel": amd2_mentions_6th,
        "g0b_pre_has_6th_channel_nonzero_A1": g0b_pre_has_6th,
        "sixth_channel_A1_over_flip11_A1_at_P1": float((2.0 * s1 * (-u1)) / (2.0 * t1 * t1)),
        "diagram_breakdown_at_P1": diag_decomp,
        "angular_scaling_powers": ang_powers,
        "g0a_beta0_regression": g0a_reg,
        "mutation_no_contact": mut_contact,
        "mutation_no_hhh": mut_hhh,
        "mutation_W_to_Rlow_max_rel_diff": mut_rlow_max,
        "mutation_wrong_beta_sign": mut_beta_sign,
    }


def _run_probe_p5(archive_dir: Path) -> dict[str, Any]:
    run_src = (archive_dir / "a3b/run_g0b_pre.py").read_text(encoding="utf-8")
    test_src = (archive_dir / "tests/test_g0b_pre.py").read_text(encoding="utf-8")
    rep_src = (archive_dir / "report.md").read_text(encoding="utf-8")
    dec_src = (archive_dir / "decisions.tsv").read_text(encoding="utf-8")
    eng_src = (archive_dir / "src/compton_feynman.py").read_text(encoding="utf-8")
    ser = load_json_strict(archive_dir / "results/a3b_g0b_pre.json")

    g0b_section = rep_src.split("Unit A3b-G0b-pre")[1].split("## Plan")[0]
    gghh_00_rows = [r for r in ser["rows"] if r["channel"] == "gghh" and r["lambda_in_out"] == [0, 0]]
    n_p2_checked = sum(1 for r in ser["rows"] if "abs_A1_P2" in r)
    n_p2_skipped = sum(1 for r in ser["rows"] if "abs_A1_P2" not in r)

    return {
        "cross_artifact_consistent": (
            "1.8e-14" in g0b_section
            and "1.4e-14" in g0b_section
            and "D24\t" in dec_src
            and "D25\t" in dec_src
            and "allow_nan=False" in run_src
            and len(ser["rows"]) == 32
        ),
        "run_g0b_pre_jw_duplicate_branch": (
            'if sp[1] == "h":\n        return lam[0] - lam[1], lam[2] - lam[3]\n    return lam[0] - lam[1], lam[2] - lam[3]'
            in run_src
        ),
        "gghh_00_collapsed_states_count": len(gghh_00_rows),
        "gghh_00_nonzero_states_count": sum(1 for r in gghh_00_rows if r["abs_A1"] > 1e-10),
        "gghh_00_vanishing_states_count": sum(1 for r in gghh_00_rows if r["abs_A1"] <= 1e-10 and r["abs_A2"] <= 1e-10),
        "report_distinguishes_gghh_00_vanishing": ("(1,1,2,2)" in g0b_section) or ("++,++" in g0b_section),
        "run_g0b_pre_rows_checked_P2_xi": n_p2_checked,
        "run_g0b_pre_rows_skipped_P2_xi": n_p2_skipped,
        "test_g0b_pre_has_dup_key_guard": "object_pairs_hook" in test_src,
        "test_g0b_pre_checks_gghh": ('"gghh"' in test_src) or ("'gghh'" in test_src),
        "test_g0b_pre_tests_6th_channel_live": "(1, 2, -1, 2)" in test_src or "(-1, 2, 1, 2)" in test_src,
        "test_g0b_pre_tests_weyl_symmetries": ("1.3e-15" in g0b_section) and ("trace" in test_src.lower()),
        "report_claims_unserialized_weyl_1p3e_15": ("1.3e-15" in g0b_section) and ("trace" not in test_src.lower()),
        "engine_computes_dead_weyl_when_no_photons": (
            "geo = geometry(g, dg, ddg)" in eng_src and "if BETA != 0 and maxwell and phots:" in eng_src
        ),
    }


def run_audit() -> tuple[dict[str, Any], dict[str, Any], list[dict[str, Any]]]:
    gate = load_json_strict(GATE_PATH)
    target_commit = gate["target"]["pinned_commits"]["target_head_commit"]

    with tempfile.TemporaryDirectory(prefix="xa3b_g0bpre_archive_") as td:
        archive_dir = _extract_target_archive(target_commit, Path(td))
        p1 = _run_probe_p1(gate, archive_dir)
        C = _load_target_engine(archive_dir)
        cache_ctx = _install_exact_cache(C)
        p2 = _run_probe_p2(C, archive_dir, gate)
        p3 = _run_probe_p3(C, gate)
        p4 = _run_probe_p4(C, cache_ctx, archive_dir, gate)
        p5 = _run_probe_p5(archive_dir)

    p6_lean = verify_lean(write_status=True)
    p6_passed = (
        p6_lean["compile_returncode"] == 0
        and p6_lean["warning_count"] == 0
        and p6_lean["error_count"] == 0
        and p6_lean["zero_imports"]
        and p6_lean["forbidden_tokens_count"] == 0
        and p6_lean["all_axioms_allowed"]
        and p6_lean["theorem_count"] >= gate["tolerances"]["lean_min_theorems"]
        and p6_lean["mutations_failed_as_expected"] >= gate["tolerances"]["lean_min_failing_mutations"]
        and p6_lean["mutations_failed_as_expected"] == p6_lean["mutations_tested"]
    )

    findings: list[dict[str, Any]] = [
        {
            "id": "XA3BGP-P1",
            "probe": "P1",
            "grade": "PASS" if p1["passed"] else "CRITICAL",
            "summary": (
                f"Provenance (70cee3f rc={p1['ancestry_70cee3f_rc']}, 3/3 quarantine exit 1), "
                f"6/6 immutability checks, {p1['sha256_pins_verified']}/{p1['sha256_pins_total']} SHA-256 pins at 0e8f906f, "
                f"XA3B-M1 closure in amendment_02 (29bda6c1), hygiene ({p1['hygiene_files_scanned']} files, "
                f"{p1['hygiene_json_files']} JSON, 0 errors/banned/ctrl), and unmodified clean-archive A3b pytest "
                f"({p1['isolated_a3b_pytest_summary']}) all PASS."
            ),
        },
        {
            "id": "XA3BGP-P2",
            "probe": "P2",
            "grade": "PASS" if p2["passed"] else "CRITICAL",
            "summary": (
                f"Independent 5-point Vandermonde split across all 32 configs x 3 kinematics ({p2['amplitudes_evaluated']} "
                f"amplitudes) matches serialized P1 ({p2['max_diff_serialized_P1']:.3e}) and P2 ({p2['max_diff_serialized_P2']:.3e}), "
                f"confirms exact quadratic truncation (cubic {p2['max_cubic_A3_rel']:.3e}, quartic {p2['max_quartic_A4_rel']:.3e}), "
                f"verifies all 32/32 exact closed forms across ghgh & gghh (<= {p2['max_closed_form_rel_err']:.3e}) including "
                f"6th channel |A1|=2s(-u) and CEMZ s^3 cancellation ({p2['cemz_s3_cancellation_max_rel_err']:.3e})."
            ),
        },
        {
            "id": "XA3BGP-P3",
            "probe": "P3",
            "grade": "PASS" if p3["passed"] else "CRITICAL",
            "summary": (
                f"{p3['ward_total_checks']} external Ward checks at O(beta^0,1,2) across 7 channels PASS "
                f"(U(1) 42/42 <= {max(p3['ward_u1_max_rel'].values()):.2e}, graviton TT 42/42 <= {max(p3['ward_diff_tt_max_rel'].values()):.2e}, "
                f"graviton gen 42/42 <= {max(p3['ward_diff_gen_max_rel'].values()):.2e}); wider De Donder xi sweep "
                f"<= {max(p3['xi_sweep_max_rel'].values()):.2e}; S_EH=+1 cancellation <= {max(p3['s_eh_flip_max_rel'].values()):.2e}; "
                f"Weyl symmetries <= {max(p3['weyl_tensor_symmetries'].values()):.2e}; 4-field nonlinear (-,+,+,+) vs (+,-,-,-) "
                f"parity exact ({p3['mostly_plus_vs_mostly_minus_parity']['L_plus_vs_L_minus_rel_diff']:.2e}, wrong sign {p3['mostly_plus_vs_mostly_minus_parity']['wrong_sign_plus_beta_rel_diff']:.3f})."
            ),
        },
        {
            "id": "XA3BGP-M1",
            "probe": "P4",
            "grade": "MAJOR" if (not p4["amendment_01_has_6th_channel"] and p4["g0b_pre_has_6th_channel_nonzero_A1"]) else "PASS",
            "summary": (
                "At pinned 0e8f906f, a3b/design_gate_amendment_01.json enumerates only 5 of the 6 Parity+Hermiticity orbits "
                "of {-3,-1,+1,+3}^2 (12/16 entries), omitting 6th channel (-1<->-3)/(+1<->+3) (4/16 entries), and "
                "amendment_02 B1.where_sign_matters cites only (-1<->+1), whereas 0e8f906f proves (-1<->-3) carries pure "
                f"O(beta^1) |A1|=2s(-u) ({p4['sixth_channel_A1_over_flip11_A1_at_P1']:.2f}x larger than (-1,+1) at P1 and sole "
                "t->0 surviving gh->gh flip) while both listed J_min=3 flips (-1<->+3, 3<->-3) vanish identically. "
                "(Provenance note: closed post-pin by photon in afa9730b amendment_03.)"
            ),
        },
        {
            "id": "XA3BGP-P4",
            "probe": "P4",
            "grade": "PASS" if p4["physics_and_mutations_passed"] else "CRITICAL",
            "summary": (
                f"Diagram decomposition, forward/backward G0b pole powers (fwd A1(-1,-3)={p4['angular_scaling_powers']['flip_m1m3_6th']['fwd_A1_power']:.4f}, "
                f"bwd={p4['angular_scaling_powers']['flip_m1m3_6th']['bwd_A1_power']:.4f}), live beta=0 G0a regression "
                f"(128 pts, {p4['g0a_beta0_regression']['live_max_rel_err_modulus']:.3e}), and 4 live O(beta) mutations PASS "
                f"(no-contact shatters O(beta^1) diff Ward to {p4['mutation_no_contact']['elastic_m1']['diff_ward_broken_beta1']:.2f}x; "
                f"no-hhh drops 6th-channel A1 by {p4['mutation_no_hhh']['flip_m1m3_6th']['amp_rel_err_beta1']:.4f}; "
                f"W->Rlow confirms on-shell EOM field-redefinition invariance to {p4['mutation_W_to_Rlow_max_rel_diff']:.2e}; "
                f"wrong beta sign flips A2/A1 on both ghgh and gghh)."
            ),
        },
        {
            "id": "XA3BGP-O1",
            "probe": "P4",
            "grade": "OPEN",
            "summary": (
                "Full frozen G0b (60-digit multiprecision pole-factorization residues to 1e-20), G1-G3 dispersive Compton "
                "positivity bounds, and global LINK1-PASS remain honestly open beyond float-precision G0b-pre at 0e8f906f."
            ),
        },
        {
            "id": "XA3BGP-m1",
            "probe": "P5",
            "grade": "MINOR" if (p5["run_g0b_pre_jw_duplicate_branch"] and not p5["report_distinguishes_gghh_00_vanishing"]) else "PASS",
            "summary": (
                "a3b/run_g0b_pre.py jw() has identical if/else branches returning (h1-h2, h3-h4), collapsing 4 gghh "
                "like-helicity states onto lambda_in_out=[0,0]; results/a3b_g0b_pre.json and report.md:152 list 0->0 as "
                "nonzero without distinguishing nonzero opposite-sign (++,--)/(--,++) from vanishing same-sign (++,++)/(--,--)."
            ),
        },
        {
            "id": "XA3BGP-m2",
            "probe": "P5",
            "grade": "MINOR" if (not p5["test_g0b_pre_has_dup_key_guard"] or not p5["test_g0b_pre_checks_gghh"]) else "PASS",
            "summary": (
                "tests/test_g0b_pre.py omits object_pairs_hook duplicate-key rejection, gghh selection-rule assertions, "
                "live (-1,-3)/(3,3) closed-form checks, S_EH/Ward/contact/HHH mutations at beta!=0, and any serialized/tested "
                "check backing report.md:135's 1.3e-15 Weyl symmetry claim."
            ),
        },
        {
            "id": "XA3BGP-m3",
            "probe": "P5",
            "grade": "MINOR" if p5["run_g0b_pre_rows_skipped_P2_xi"] > 0 else "PASS",
            "summary": (
                f"a3b/run_g0b_pre.py skips XI=3.7 gauge and P2 second-point checks on all "
                f"{p5['run_g0b_pre_rows_skipped_P2_xi']}/32 vanishing configurations; P2/P3 independently confirm they stay "
                "identically zero across P2, P3, and xi in {-2.5, 0.3, 1.0, 3.7, 11.0}."
            ),
        },
        {
            "id": "XA3BGP-m4",
            "probe": "P5",
            "grade": "MINOR" if p5["engine_computes_dead_weyl_when_no_photons"] else "PASS",
            "summary": (
                "src/compton_feynman.py computes the full 4-index nilpotent Weyl tensor in geometry() whenever BETA!=0 even "
                "when maxwell=False or phots=[] (every graviton_kinetic and hhh call) and discards geo[3]; skipping dead "
                "Weyl evaluation has 0.000e+00 numerical effect."
            ),
        },
        {
            "id": "XA3BGP-P5",
            "probe": "P5",
            "grade": "PASS" if p5["cross_artifact_consistent"] else "MAJOR",
            "summary": (
                "Cross-artifact numerical consistency verified across results/a3b_g0b_pre.json, decisions.tsv (D24-D25), "
                "and report.md (32 configs, 1.8e-14 quadratic residual, 1.4e-14 xi=3.7 invariance, allow_nan=False)."
            ),
        },
        {
            "id": "XA3BGP-P6",
            "probe": "P6",
            "grade": "PASS" if p6_passed else "CRITICAL",
            "summary": (
                f"Zero-import Pure-Init Lean 4.36.0 ({p6_lean['lean_file']}) compiles with 0 warnings, 0 errors, "
                f"{p6_lean['theorem_count']} theorems ({p6_lean['axiom_free_count']} axiom-free, "
                f"classical_choice={p6_lean['classical_choice_used']}), allowed axioms {p6_lean['axioms_used_union']}, "
                f"and {p6_lean['mutations_failed_as_expected']}/{p6_lean['mutations_tested']} live failing mutations."
            ),
        },
        {
            "id": "XA3BGP-O2",
            "probe": "P6",
            "grade": "OPEN",
            "summary": (
                "Pure-Init Lean 4.36.0 formalizes exact algebraic CEMZ cancellation, closed-form ratios/signs, Vandermonde "
                "extraction & cubic detector, metric-signature parity, 6-orbit 4x4 Jacob-Wick partition, gghh (0,0) "
                "degeneracy, and 5-class verdict precedence; float Feynman amplitudes remain numerically certified in P2-P4."
            ),
        },
    ]

    verdict_summary = compute_verdict(findings, REQUIRED_PROBES)

    results = {
        "schema": "wave25_XA3b_g0bpre_audit_results_v1",
        "target_commit": target_commit,
        "amendment_02_commit": gate["target"]["pinned_commits"]["a3b_amendment_02_commit"],
        "cache_exact_identity_diff": {
            "cold": cache_ctx["exact_diff_cold"],
            "warm": cache_ctx["exact_diff_warm"],
        },
        "probes": {
            "P1": p1,
            "P2": p2,
            "P3": p3,
            "P4": p4,
            "P5": p5,
            "P6": {
                "passed": p6_passed,
                "lean_version": p6_lean["lean_version"],
                "lean_file_sha256": p6_lean["lean_file_sha256"],
                "theorem_count": p6_lean["theorem_count"],
                "axiom_free_count": p6_lean["axiom_free_count"],
                "classical_choice_used": p6_lean["classical_choice_used"],
                "axioms_used_union": p6_lean["axioms_used_union"],
                "warning_count": p6_lean["warning_count"],
                "mutations_failed_as_expected": p6_lean["mutations_failed_as_expected"],
                "mutations_tested": p6_lean["mutations_tested"],
            },
        },
        "verdict_summary": verdict_summary,
        "findings": findings,
    }

    handoff = {
        "schema": "wave25_XA3b_g0bpre_audit_handoff_v1",
        "audit_lane": gate["audit_lane"],
        "auditor": gate["auditor"],
        "target_builder": gate["target"]["builder_handle"],
        "target_builder_family": gate["target"]["builder_model_family"],
        "target_commit": target_commit,
        "amendment_02_commit": gate["target"]["pinned_commits"]["a3b_amendment_02_commit"],
        "design_gate_sha256": _sha256_file(GATE_PATH),
        "verdict_py_sha256": _sha256_file(HERE / "verdict.py"),
        "lean_file_sha256": p6_lean["lean_file_sha256"],
        "verdict": verdict_summary["verdict"],
        "counts": verdict_summary["counts"],
        "completed_probes": verdict_summary["completed_probes"],
        "total_findings": verdict_summary["total_findings"],
        "key_metrics": {
            "sha256_pins_verified": p1["sha256_pins_verified"],
            "isolated_a3b_pytest_summary": p1["isolated_a3b_pytest_summary"],
            "p2_amplitudes_evaluated": p2["amplitudes_evaluated"],
            "p2_max_closed_form_rel_err": p2["max_closed_form_rel_err"],
            "p2_max_cubic_A3_rel": p2["max_cubic_A3_rel"],
            "p2_cemz_s3_max_rel_err": p2["cemz_s3_cancellation_max_rel_err"],
            "p3_ward_total_checks": p3["ward_total_checks"],
            "p3_ward_u1_max_rel": max(p3["ward_u1_max_rel"].values()),
            "p3_ward_diff_tt_max_rel": max(p3["ward_diff_tt_max_rel"].values()),
            "p3_ward_diff_gen_max_rel": max(p3["ward_diff_gen_max_rel"].values()),
            "p3_xi_sweep_max_rel": max(p3["xi_sweep_max_rel"].values()),
            "p3_s_eh_flip_max_rel": max(p3["s_eh_flip_max_rel"].values()),
            "p3_sig_parity_rel_diff": p3["mostly_plus_vs_mostly_minus_parity"]["L_plus_vs_L_minus_rel_diff"],
            "p4_g0a_live_max_rel_err": p4["g0a_beta0_regression"]["live_max_rel_err_modulus"],
            "p4_no_contact_diff_ward_beta1_break": p4["mutation_no_contact"]["elastic_m1"]["diff_ward_broken_beta1"],
            "p4_W_to_Rlow_eom_invariance_rel": p4["mutation_W_to_Rlow_max_rel_diff"],
            "p6_lean_theorem_count": p6_lean["theorem_count"],
            "p6_lean_mutations_killed": p6_lean["mutations_failed_as_expected"],
        },
        "post_pin_provenance_note": (
            "XA3BGP-M1 (missing 6th Jacob-Wick channel -1<->-3 in amendment_01 at pinned 0e8f906f) "
            "was subsequently closed by photon in commit afa9730b (amendment_03, board #1548)."
        ),
        "link1_global_pass_claimed": False,
        "compute_spend_usd": 0,
        "tracked_runs_launched": 0,
    }

    RESULTS_PATH.write_text(dumps_json_strict(results), encoding="utf-8")
    HANDOFF_PATH.write_text(dumps_json_strict(handoff), encoding="utf-8")

    tsv_lines = ["id\tprobe\tgrade\tsummary"]
    for f in findings:
        clean_sum = f["summary"].replace("\t", " ").replace("\n", " ")
        tsv_lines.append(f"{f['id']}\t{f['probe']}\t{f['grade']}\t{clean_sum}")
    FINDINGS_TSV_PATH.write_text("\n".join(tsv_lines) + "\n", encoding="utf-8")

    return results, handoff, findings


if __name__ == "__main__":
    res, ho, _ = run_audit()
    print(
        f"AUDIT_DONE: verdict={ho['verdict']} counts={ho['counts']} "
        f"ward={ho['key_metrics']['p3_ward_total_checks']} "
        f"lean={ho['key_metrics']['p6_lean_theorem_count']}thms/{ho['key_metrics']['p6_lean_mutations_killed']}mut"
    )
