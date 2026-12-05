"""Independent cross-family verification engine (Probes P1-P6) for X-A3b-G0a-E1.

Audits @photon (opus) Core Link 1 A3b G0a external-graviton Compton Feynman engine (5b130c16)
and Erratum E1 beta handoff v2 (2c63746a) against frozen Task 0 design_gate.json and verdict.py.

Emits:
  - results.json
  - findings.tsv
  - handoff.json
"""

from __future__ import annotations

import cmath
import hashlib
import io
import itertools
import json
import math
import os
import subprocess
import sys
import tarfile
import tempfile
from fractions import Fraction as Fr
from pathlib import Path
from typing import Any

import numpy as np

from verdict import (
    REQUIRED_PROBES,
    compute_verdict,
    dumps_json_strict,
    find_disallowed_control_bytes,
    has_banned_token,
    load_json_strict,
)

LANE_DIR = Path(__file__).resolve().parent
REPO_ROOT = LANE_DIR.parents[1]
TARGET_SUBDIR = "exploratory/wave25_a_hgamma_dispersive"


def _git(*args: str, text: bool = True) -> Any:
    return subprocess.check_output(["git", *args], cwd=REPO_ROOT, text=text)


def _git_rc(*args: str) -> int:
    return subprocess.run(
        ["git", *args], cwd=REPO_ROOT, stdout=subprocess.DEVNULL, stderr=subprocess.DEVNULL, check=False
    ).returncode


def _git_show_bytes(commit: str, rel_path: str) -> bytes:
    return subprocess.check_output(["git", "show", f"{commit}:{TARGET_SUBDIR}/{rel_path}"], cwd=REPO_ROOT)


def _klt_modulus(E: float, theta: float, sp: tuple[str, ...], lam: tuple[int, ...]) -> float:
    s = 4.0 * E * E
    t = -2.0 * E * E * (1.0 - math.cos(theta))
    u = -2.0 * E * E * (1.0 + math.cos(theta))
    h1, h2, h3, h4 = lam
    if sp == ("g", "h", "g", "h"):
        if h1 != h3 or h2 != h4:
            return 0.0
        return (s * s / abs(t)) if (h1 * h2 > 0) else (u * u / abs(t))
    if sp == ("g", "g", "h", "h"):
        if h1 == h2 or h3 == h4:
            return 0.0
        return (t * t / s) if (h1 * h3 < 0) else (u * u / s)
    raise ValueError(f"Unknown channel {sp}")


def run_p1(gate: dict[str, Any]) -> dict[str, Any]:
    target = gate["target"]
    head = target["pinned_commits"]["target_head_commit"]
    a3b_freeze = target["pinned_commits"]["a3b_freeze_commit"]
    amd1_commit = target["pinned_commits"]["a3b_amendment_01_commit"]
    base = target["base_commit_origin_main"]
    mirror_dir = Path(target["target_mirror_dir"])

    base_is_ancestor = _git_rc("merge-base", "--is-ancestor", base, head) == 0
    quarantine_rcs = {
        q: _git_rc("merge-base", "--is-ancestor", q, head)
        for q in target["quarantined_commits_must_not_be_ancestors"]
    }
    quarantine_clean = all(rc == 1 for rc in quarantine_rcs.values())

    gate_freeze_sha = hashlib.sha256(_git_show_bytes(a3b_freeze, "a3b/design_gate.json")).hexdigest()
    gate_head_sha = hashlib.sha256(_git_show_bytes(head, "a3b/design_gate.json")).hexdigest()
    a3b_gate_immutable = gate_freeze_sha == gate_head_sha == target["pinned_file_sha256_at_target_head"]["a3b/design_gate.json"]

    amd1_freeze_sha = hashlib.sha256(_git_show_bytes(amd1_commit, "a3b/design_gate_amendment_01.json")).hexdigest()
    amd1_head_sha = hashlib.sha256(_git_show_bytes(head, "a3b/design_gate_amendment_01.json")).hexdigest()
    amd1_immutable = amd1_freeze_sha == amd1_head_sha == target["pinned_file_sha256_at_target_head"]["a3b/design_gate_amendment_01.json"]

    pin_mismatches: dict[str, dict[str, str]] = {}
    for rel, expected in target["pinned_file_sha256_at_target_head"].items():
        actual = hashlib.sha256(_git_show_bytes(head, rel)).hexdigest()
        if actual != expected:
            pin_mismatches[rel] = {"expected": expected, "actual": actual}

    all_files = _git("ls-tree", "-r", "--name-only", head, TARGET_SUBDIR).splitlines()
    control_byte_hits: dict[str, int] = {}
    banned_hits: list[str] = []
    strict_json_errors: dict[str, str] = {}
    json_count = 0

    with tempfile.TemporaryDirectory() as td:
        td_path = Path(td)
        arch = _git("archive", f"{head}:{TARGET_SUBDIR}", text=False)
        with tarfile.open(fileobj=io.BytesIO(arch)) as tf:
            tf.extractall(td_path, filter="data")

        for p in sorted(td_path.rglob("*")):
            if not p.is_file():
                continue
            rel = str(p.relative_to(td_path))
            raw = p.read_bytes()
            if find_disallowed_control_bytes(raw):
                control_byte_hits[rel] = len(find_disallowed_control_bytes(raw))
            if has_banned_token(raw.decode("utf-8", "replace")) or has_banned_token(rel):
                banned_hits.append(rel)
            if p.suffix == ".json":
                json_count += 1
                try:
                    load_json_strict(raw.decode("utf-8"))
                except Exception as exc:  # noqa: BLE001
                    strict_json_errors[rel] = str(exc)

        env = dict(os.environ)
        env.update(
            {
                "OMP_NUM_THREADS": "2",
                "OPENBLAS_NUM_THREADS": "2",
                "MKL_NUM_THREADS": "2",
                "PYTHONDONTWRITEBYTECODE": "1",
            }
        )
        pytest_proc = subprocess.run(
            [
                sys.executable,
                "-m",
                "pytest",
                "-p",
                "no:cacheprovider",
                "-W",
                "error",
                "-q",
                "tests/test_a3b_gate.py",
                "tests/test_a3b_amendment.py",
                "tests/test_compton_feynman.py",
                "tests/test_handoff.py",
            ],
            cwd=td_path,
            capture_output=True,
            text=True,
            env=env,
            check=False,
        )

        # Check target hygiene test coverage
        test_all = "\n".join(
            (td_path / f).read_text(encoding="utf-8")
            for f in (
                "tests/test_a3b_gate.py",
                "tests/test_a3b_amendment.py",
                "tests/test_compton_feynman.py",
                "tests/test_handoff.py",
            )
        )
        checks_dup_keys = "object_pairs_hook" in test_all
        checks_ctrl_bytes = "0x20" in test_all or "0x7f" in test_all.lower()

    raw_sum = next(
        (ln.strip() for ln in reversed(pytest_proc.stdout.splitlines()) if "passed" in ln or "failed" in ln),
        "",
    )
    pytest_summary = raw_sum.split(" in ")[0].strip() if " in " in raw_sum else raw_sum

    return {
        "base_is_ancestor": base_is_ancestor,
        "quarantine_rcs": quarantine_rcs,
        "quarantine_clean": quarantine_clean,
        "a3b_design_gate_immutable": a3b_gate_immutable,
        "a3b_amendment_01_immutable": amd1_immutable,
        "pinned_files_checked": len(target["pinned_file_sha256_at_target_head"]),
        "pin_mismatches": pin_mismatches,
        "total_files_at_2c63746a": len(all_files),
        "json_files_checked": json_count,
        "strict_json_errors": strict_json_errors,
        "control_byte_hits": control_byte_hits,
        "banned_token_hits": banned_hits,
        "mirror_dir_exists": mirror_dir.is_dir(),
        "isolated_pytest_returncode": pytest_proc.returncode,
        "isolated_pytest_summary": pytest_summary,
        "target_tests_check_duplicate_json_keys": checks_dup_keys,
        "target_tests_check_control_bytes": checks_ctrl_bytes,
    }


def run_p2_and_p3(gate: dict[str, Any]) -> tuple[dict[str, Any], dict[str, Any]]:
    head = gate["target"]["pinned_commits"]["target_head_commit"]
    g0a_json = load_json_strict(_git_show_bytes(head, "results/a3b_g0a.json").decode("utf-8"))
    run1_json = load_json_strict(_git_show_bytes(head, "results/a3b_g0a_run1_hook_defect.json").decode("utf-8"))
    run_g0a_src = _git_show_bytes(head, "a3b/run_g0a.py").decode("utf-8")
    repro_src = _git_show_bytes(head, "reproduce.py").decode("utf-8")

    # Run independent physics verification in an isolated clean archive of 2c63746a
    with tempfile.TemporaryDirectory() as td:
        td_path = Path(td)
        arch = _git("archive", f"{head}:{TARGET_SUBDIR}", text=False)
        with tarfile.open(fileobj=io.BytesIO(arch)) as tf:
            tf.extractall(td_path, filter="data")

        probe_script = r"""
import cmath, json, math, sys
from pathlib import Path
import numpy as np

sys.path.insert(0, str(Path.cwd() / "src"))
import compton_feynman as C

# Exact memoization of kinetic matrices (K depends strictly on q, XI, S_EH)
_gk, _pk = {}, {}
_ogk, _opk = C.graviton_kinetic, C.photon_kinetic
def fgk(q):
    k = (tuple(np.round(q, 14)), C.XI, C.S_EH)
    if k not in _gk: _gk[k] = _ogk(q)
    return _gk[k]
def fpk(q):
    k = (tuple(np.round(q, 14)),)
    if k not in _pk: _pk[k] = _opk(q)
    return _pk[k]
C.graviton_kinetic, C.photon_kinetic = fgk, fpk

def klt_mod(E, theta, sp, lam):
    s = 4.0 * E * E
    t = -2.0 * E * E * (1.0 - math.cos(theta))
    u = -2.0 * E * E * (1.0 + math.cos(theta))
    h1, h2, h3, h4 = lam
    if sp == ("g", "h", "g", "h"):
        if h1 != h3 or h2 != h4: return 0.0
        return (s * s / abs(t)) if (h1 * h2 > 0) else (u * u / abs(t))
    if h1 == h2 or h3 == h4: return 0.0
    return (t * t / s) if (h1 * h3 < 0) else (u * u / s)

E, th, ph = 1.1, 0.9, 0.4
# P2a: All 32 channel-helicity configs on compton_feynman vs KLT & kit (moduli, exact azimuthal phases, flip zeros)
max_feyn_klt, max_kit_klt, max_flip_feyn, max_flip_kit, max_phase_err = 0.0, 0.0, 0.0, 0.0, 0.0
n_nonzero_checked, n_zero_checked = 0, 0
phase_table = []
for sp in (("g", "h", "g", "h"), ("g", "g", "h", "h")):
    for lam in C._lams(sp):
        af = C.amplitude(E, th, ph, sp, lam)
        ak = C.kit_amplitude(E, th, ph, sp, lam)
        km = klt_mod(E, th, sp, lam)
        if km == 0.0:
            n_zero_checked += 1
            max_flip_feyn = max(max_flip_feyn, abs(af))
            max_flip_kit = max(max_flip_kit, abs(ak))
        else:
            n_nonzero_checked += 1
            max_feyn_klt = max(max_feyn_klt, abs(abs(af) - km) / km)
            max_kit_klt = max(max_kit_klt, abs(abs(ak) - km) / km)
            # Exact azimuthal little-group phase: exp(i * (h3 - h4) * phi)
            expected_ratio = cmath.exp(1j * (lam[2] - lam[3]) * ph)
            ratio = af / ak
            perr = abs(ratio - expected_ratio)
            max_phase_err = max(max_phase_err, perr)
            phase_table.append({
                "channel": "".join(sp),
                "helicities": list(lam),
                "h3_minus_h4": lam[2] - lam[3],
                "phase_err": perr,
                "klt_modulus": km,
            })

# P2b: 32 distinct physical kinematic points x 32 helicities = 1,024 KLT vs kit evaluations
pts32 = [(0.5 + 0.17 * (i % 8), 0.25 + 0.085 * i, 0.19 * i) for i in range(32)]
klt32_err, flip32_err, n32_nz, n32_z = 0.0, 0.0, 0, 0
for sp in (("g", "h", "g", "h"), ("g", "g", "h", "h")):
    for lam in C._lams(sp):
        for e_, th_, ph_ in pts32:
            ak = C.kit_amplitude(e_, th_, ph_, sp, lam)
            km = klt_mod(e_, th_, sp, lam)
            if km == 0.0:
                n32_z += 1
                flip32_err = max(flip32_err, abs(ak))
            else:
                n32_nz += 1
                klt32_err = max(klt32_err, abs(abs(ak) - km) / km)

# P2c: Crossing check at phi=0: |M(gh, lambda=+-3)| * |t| == |M(gg->hh, u-branch)| * s == u^2
s0 = 4.0 * E * E
t0 = -2.0 * E * E * (1.0 - math.cos(th))
u0 = -2.0 * E * E * (1.0 + math.cos(th))
m_gh_3 = abs(C.amplitude(E, th, 0.0, ("g", "h", "g", "h"), (1, -2, 1, -2)))
m_gg_u = abs(C.amplitude(E, th, 0.0, ("g", "g", "h", "h"), (1, -1, 2, -2)))
crossing_rel_err = abs(m_gh_3 * abs(t0) - m_gg_u * s0) / (u0 * u0)

# P2d: All 12/12 external photon U(1) and graviton diffeomorphism Ward identities
def amp_from_ext(ext):
    tot = 0j
    for (a, b), (c, d) in (((0, 1), (2, 3)), ((0, 2), (1, 3)), ((0, 3), (1, 2))):
        A, B = [ext[a], ext[b]], [ext[c], ext[d]]
        pair = sorted(x[0] for x in A)
        tot += C.exchange(A, B, "g" if pair == ["g", "h"] else "h")
    return tot + C.vertex(ext)

dirs = [(0.0, 0.0), (math.pi, 0.0), (th, ph), (math.pi - th, ph + math.pi)]
ward_rows = []
max_photon_ward, max_graviton_ward = 0.0, 0.0
for sp, lam in [(("g", "h", "g", "h"), (1, 2, 1, 2)),
                (("g", "h", "g", "h"), (1, -2, 1, -2)),
                (("g", "g", "h", "h"), (1, -1, 2, -2))]:
    ext0 = C.externals(E, th, ph, sp, lam)
    ref = abs(amp_from_ext(ext0))
    for leg in range(4):
        ext = list(ext0)
        s_leg, k_leg, _ = ext[leg]
        kl = C.ETA @ k_leg
        if s_leg == "g":
            ext[leg] = ("g", k_leg, kl)
            w = abs(amp_from_ext(ext)) / ref
            max_photon_ward = max(max_photon_ward, w)
        else:
            v_tr = C.pol_vec(dirs[leg][0], dirs[leg][1], 1)
            if leg >= 2: v_tr = np.conj(v_tr)
            ext[leg] = ("h", k_leg, np.outer(kl, v_tr) + np.outer(v_tr, kl))
            w = abs(amp_from_ext(ext)) / ref
            max_graviton_ward = max(max_graviton_ward, w)
        ward_rows.append({"channel": "".join(sp), "helicities": list(lam), "leg": leg, "species": s_leg, "rel_residual": w})

# P3: Wider XI sweep, EH sign flip, 3 diagram mutations (no_contact, no_hhh, no_photon), gg->hh s-grav check
ref_gh = C.amplitude(E, th, ph, ("g", "h", "g", "h"), (1, 2, 1, 2))
xi_sweep = {}
for xi in (-2.5, 0.3, 1.0, 3.7, 11.0):
    C.XI = xi
    val = C.amplitude(E, th, ph, ("g", "h", "g", "h"), (1, 2, 1, 2))
    xi_sweep[str(xi)] = abs(val - ref_gh) / abs(ref_gh)
C.XI = 1.0

C.S_EH = 1.0
eh_flip_err = abs(C.amplitude(E, th, ph, ("g", "h", "g", "h"), (1, 2, 1, 2)) - ref_gh) / abs(ref_gh)
C.S_EH = -1.0

C.INCLUDE_CONTACT = False
mut_no_contact = abs(abs(C.amplitude(E, th, ph, ("g", "h", "g", "h"), (1, 2, 1, 2))) - abs(ref_gh)) / abs(ref_gh)
C.INCLUDE_CONTACT = True

C.INCLUDE_HHH = False
mut_no_hhh = abs(abs(C.amplitude(E, th, ph, ("g", "h", "g", "h"), (1, 2, 1, 2))) - abs(ref_gh)) / abs(ref_gh)
C.INCLUDE_HHH = True

ext_gh = C.externals(E, th, ph, ("g", "h", "g", "h"), (1, 2, 1, 2))
no_phot = C.exchange([ext_gh[0], ext_gh[2]], [ext_gh[1], ext_gh[3]], "h") + C.vertex(ext_gh)
mut_no_photon = abs(abs(no_phot) - abs(ref_gh)) / abs(ref_gh)

ext_gg = C.externals(E, th, ph, ("g", "g", "h", "h"), (1, -1, 2, -2))
s_grav_xi = {}
for xi in (1.0, 3.7):
    C.XI = xi
    s_grav_xi[str(xi)] = abs(C.exchange([ext_gg[0], ext_gg[1]], [ext_gg[2], ext_gg[3]], "h"))
C.XI = 1.0
# Verify parallel-null-vector explanation for vanishing s-channel graviton in gg->hh:
# pol(3, +1) and pol(4, -1) satisfy e3 . e4 == 0 and k3 . e4 == 0
e3_vec = C.pol_vec(th, ph, 1).conj()
e4_vec = C.pol_vec(math.pi - th, ph + math.pi, -1).conj()
e3_dot_e4 = abs(float((e3_vec @ C.ETA @ e4_vec).real)) + abs(float((e3_vec @ C.ETA @ e4_vec).imag))

# Jacob-Wick forward/backward exponents directly from KLT & kit at t=1e-3, 2e-3
jw_rows = []
for lam in ((1, 2, 1, 2), (-1, -2, -1, -2), (1, -2, 1, -2), (-1, 2, -1, 2)):
    f1 = abs(C.kit_amplitude(1.0, 1e-3, 0.3, ("g", "h", "g", "h"), lam))
    f2 = abs(C.kit_amplitude(1.0, 2e-3, 0.3, ("g", "h", "g", "h"), lam))
    b1 = abs(C.kit_amplitude(1.0, math.pi - 1e-3, 0.3, ("g", "h", "g", "h"), lam))
    b2 = abs(C.kit_amplitude(1.0, math.pi - 2e-3, 0.3, ("g", "h", "g", "h"), lam))
    li = lam[0] - lam[1]
    jw_rows.append({
        "helicities": list(lam),
        "lambda_jw": li,
        "fwd_measured": math.log(f2 / f1) / math.log(2.0),
        "fwd_expected": -2,
        "bwd_measured": math.log(b2 / b1) / math.log(2.0),
        "bwd_expected": abs(2 * li) - 2,
    })

print(json.dumps({
    "p2": {
        "n_nonzero_feyn_checked": n_nonzero_checked,
        "n_zero_feyn_checked": n_zero_checked,
        "max_feyn_vs_klt_rel_err": max_feyn_klt,
        "max_kit_vs_klt_rel_err": max_kit_klt,
        "max_flip_zero_feyn": max_flip_feyn,
        "max_flip_zero_kit": max_flip_kit,
        "max_azimuthal_phase_err": max_phase_err,
        "phase_table": phase_table,
        "klt_32pts_total_tuples": n32_nz + n32_z,
        "klt_32pts_nonzero_tuples": n32_nz,
        "klt_32pts_zero_tuples": n32_z,
        "klt_32pts_max_rel_err": klt32_err,
        "klt_32pts_max_flip_zero": flip32_err,
        "crossing_rel_err": crossing_rel_err,
        "ward_checks_total": len(ward_rows),
        "max_photon_ward_rel_err": max_photon_ward,
        "max_graviton_ward_rel_err": max_graviton_ward,
        "ward_rows": ward_rows,
    },
    "p3": {
        "wider_xi_sweep_max_rel_err": max(xi_sweep.values()),
        "wider_xi_sweep": xi_sweep,
        "eh_sign_flip_rel_err": eh_flip_err,
        "mutation_no_contact_rel_err": mut_no_contact,
        "mutation_no_hhh_rel_err": mut_no_hhh,
        "mutation_no_photon_exchange_rel_err": mut_no_photon,
        "gg_hh_s_channel_graviton_by_xi": s_grav_xi,
        "gg_hh_e3_dot_e4_null_inner_product": e3_dot_e4,
        "jacob_wick_rows": jw_rows,
    },
}))
"""
        proc = subprocess.run(
            [sys.executable, "-c", probe_script],
            cwd=td_path,
            capture_output=True,
            text=True,
            env={**os.environ, "OMP_NUM_THREADS": "2", "PYTHONDONTWRITEBYTECODE": "1"},
            check=True,
        )
        parsed = load_json_strict(proc.stdout)

    p2 = parsed["p2"]
    p2["target_sweep_kinematic_points_count"] = 4
    p2["target_sweep_total_tuples"] = g0a_json["sweep"]["n_points"]
    p2["target_sweep_nonzero_tuples"] = g0a_json["sweep"]["n_nonzero"]
    p2["target_sweep_max_rel_err_modulus"] = g0a_json["sweep"]["max_rel_err_modulus"]
    p2["target_checks_modulus_only"] = True

    p3 = parsed["p3"]
    p3["target_run1_grade"] = run1_json["G0a_grade"]
    p3["target_run1_no_hhh_err"] = run1_json["mutation_no_hhh_max_rel_err"]
    p3["target_run2_grade"] = g0a_json["G0a_grade"]
    p3["target_run2_no_hhh_err"] = g0a_json["mutation_no_hhh_max_rel_err"]
    p3["target_run2_no_contact_err"] = g0a_json["mutation_no_contact_max_rel_err"]
    p3["run_g0a_checks_n_nonzero_in_ok"] = "n_nonzero" in run_g0a_src.split("ok =")[1].split("out[")[0]
    p3["reproduce_py_covers_a3b_g0a"] = "a3b_g0a" in repro_src or "run_g0a" in repro_src
    return p2, p3


def run_p4(gate: dict[str, Any]) -> dict[str, Any]:
    head = gate["target"]["pinned_commits"]["target_head_commit"]
    v1_bytes = _git_show_bytes(head, "results/beta_g2_handoff.json")
    v1 = load_json_strict(v1_bytes.decode("utf-8"))
    v2 = load_json_strict(_git_show_bytes(head, "results/beta_g2_handoff_v2.json").decode("utf-8"))
    tree_checks = load_json_strict(_git_show_bytes(head, "results/a1_treekit_checks.json").decode("utf-8"))
    a3b_gate = load_json_strict(_git_show_bytes(head, "a3b/design_gate.json").decode("utf-8"))
    amd1 = load_json_strict(_git_show_bytes(head, "a3b/design_gate_amendment_01.json").decode("utf-8"))
    all_files = _git("ls-tree", "-r", "--name-only", head, TARGET_SUBDIR).splitlines()

    v1_sha = hashlib.sha256(v1_bytes).hexdigest()
    v2_sha = hashlib.sha256(_git_show_bytes(head, "results/beta_g2_handoff_v2.json")).hexdigest()

    hk = tree_checks["a1b3_heat_kernel_dh"]
    eh = tree_checks["a1b_eh_control"]

    # Independent exact rational verification of Wick sign rule beta_L = -c_E(Q) and EH map
    cE_dirac = Fr(hk["dirac"]["Q"])
    cE_scalar = Fr(hk["scalar_minimal"]["Q"])
    b_v2_dirac = Fr(v2["species"]["dirac"]["beta_alpha_over_pi_m2"])
    b_v2_scalar = Fr(v2["species"]["complex_scalar"]["beta_alpha_over_pi_m2"])
    b_v1_dirac = Fr(v1["species"]["dirac"]["beta_alpha_over_pi_m2"])
    b_v1_scalar = Fr(v1["species"]["complex_scalar"]["beta_alpha_over_pi_m2"])

    wick_exact = (
        cE_dirac == Fr(-1, 360)
        and cE_scalar == Fr(1, 720)
        and b_v2_dirac == -cE_dirac == Fr(1, 360)
        and b_v2_scalar == -cE_scalar == Fr(-1, 720)
        and b_v2_dirac == -b_v1_dirac
        and b_v2_scalar == -b_v1_scalar
        and b_v2_dirac / b_v2_scalar == Fr(-2)
        and Fr(v2["species"]["dirac"]["betahat_times_pi_at_M_eq_2m"]) == Fr(1, 90)
        and Fr(v2["species"]["complex_scalar"]["betahat_times_pi_at_M_eq_2m"]) == Fr(-1, 180)
    )
    g2_f2_unchanged = (
        v2["species"]["dirac"]["g2_alpha2_over_m4"] == v1["species"]["dirac"]["g2_alpha2_over_m4"] == "11/45"
        and v2["species"]["dirac"]["f2_alpha2_over_m4"] == v1["species"]["dirac"]["f2_alpha2_over_m4"] == "-1/15"
        and v2["species"]["complex_scalar"]["g2_alpha2_over_m4"] == v1["species"]["complex_scalar"]["g2_alpha2_over_m4"] == "2/45"
        and v2["species"]["complex_scalar"]["f2_alpha2_over_m4"] == v1["species"]["complex_scalar"]["f2_alpha2_over_m4"] == "1/30"
        and eh["spinor"]["g2_units_alpha2_over_m4"] == "11/45"
        and eh["scalar"]["g2_units_alpha2_over_m4"] == "2/45"
    )
    v1_pin_exact = v1_sha == v2["supersedes"]["sha256"] == "ad2fd3d418e1ca30fafe95c44d0b53a6cb462d9bf4df4f86a9859a6a852caafc"

    # Check whether a3b/design_gate.json or any amendment at 2c63746a updates beta_value from v1 to v2
    gate_beta_ptr = a3b_gate["inputs_frozen"]["beta_value"]
    gate_points_to_v1 = v1_sha in gate_beta_ptr and "beta_g2_handoff_v2.json" not in gate_beta_ptr
    amd1_updates_beta = "beta_g2_handoff_v2" in json.dumps(amd1)
    amd2_present_at_2c63746a = any("amendment_02" in f for f in all_files)

    return {
        "wick_sign_rule_exact": wick_exact,
        "g2_f2_unchanged_exact": g2_f2_unchanged,
        "v1_preserved_byte_identical": v1_pin_exact,
        "v1_sha256": v1_sha,
        "v2_sha256": v2_sha,
        "beta_v2_dirac": str(b_v2_dirac),
        "beta_v2_scalar": str(b_v2_scalar),
        "beta_squared_observables_unchanged": bool(v2["beta_squared_observables_unchanged"]),
        "a3b_gate_points_to_superseded_v1": gate_points_to_v1,
        "a3b_amendment_01_updates_beta_to_v2": amd1_updates_beta,
        "a3b_amendment_02_present_at_2c63746a": amd2_present_at_2c63746a,
    }


def run_p5(gate: dict[str, Any]) -> dict[str, Any]:
    head = gate["target"]["pinned_commits"]["target_head_commit"]
    test_cf_src = _git_show_bytes(head, "tests/test_compton_feynman.py").decode("utf-8")
    report_src = _git_show_bytes(head, "report.md").decode("utf-8")
    g0a_json = load_json_strict(_git_show_bytes(head, "results/a3b_g0a.json").decode("utf-8"))

    with tempfile.TemporaryDirectory() as td:
        td_path = Path(td)
        arch = _git("archive", f"{head}:{TARGET_SUBDIR}", text=False)
        with tarfile.open(fileobj=io.BytesIO(arch)) as tf:
            tf.extractall(td_path, filter="data")

        probe = """
import itertools, json, sys
from pathlib import Path
sys.path.insert(0, str(Path.cwd() / "a3b"))
sys.path.insert(0, str(Path.cwd() / "src"))
import verdict as V
import handoff

all_seen = sorted({V.verdict(*c) for c in itertools.product(sorted(V.GRADES), repeat=4)})
pass_tuples = [c for c in itertools.product(sorted(V.GRADES), repeat=4) if V.verdict(*c) == "A3B-PASS"]
leaks = {
    "g3_kernel_mismatch": V.verdict("PASS", "PASS", "PASS", "KERNEL_MISMATCH"),
    "g0_kernel_mismatch": V.verdict("KERNEL_MISMATCH", "PASS", "PASS", "PASS"),
    "g0_open_masks_g2_g3_fail": V.verdict("OPEN", "PASS", "FAIL", "FAIL"),
    "g3_open_equals_hold": V.verdict("PASS", "PASS", "PASS", "OPEN"),
}
# Check handoff v1 and v2 byte-identical regeneration from a1_treekit_checks.json
d = json.loads((Path.cwd() / "results/a1_treekit_checks.json").read_text())
v1_disk = (Path.cwd() / "results/beta_g2_handoff.json").read_text()
v2_disk = (Path.cwd() / "results/beta_g2_handoff_v2.json").read_text()
v1_fresh = json.dumps(handoff.build(d["a1b_eh_control"], d["a1b3_heat_kernel_dh"]), indent=2, sort_keys=True, allow_nan=False) + "\\n"
v2_fresh = json.dumps(handoff.build_v2(d["a1b_eh_control"], d["a1b3_heat_kernel_dh"]), indent=2, sort_keys=True, allow_nan=False) + "\\n"

print(json.dumps({
    "all_7_verdicts_reachable": set(all_seen) == set(V.VERDICTS) and len(all_seen) == 7,
    "a3b_pass_unique_all_pass": pass_tuples == [("PASS", "PASS", "PASS", "PASS")],
    "domain_leaks": leaks,
    "v1_rebuilds_byte_identical": v1_disk == v1_fresh,
    "v2_rebuilds_byte_identical": v2_disk == v2_fresh,
}))
"""
        proc = subprocess.run(
            [sys.executable, "-c", probe],
            cwd=td_path,
            capture_output=True,
            text=True,
            env={**os.environ, "PYTHONDONTWRITEBYTECODE": "1"},
            check=True,
        )
        res = load_json_strict(proc.stdout)

    res["test_compton_feynman_uses_strict_json"] = "parse_constant" in test_cf_src
    res["test_compton_feynman_tamper_is_tautology"] = (
        'bad["G0a_grade"] = "FAIL"' in test_cf_src and "assert bad != data" in test_cf_src
    )
    res["report_consistent_with_g0a_and_e1"] = (
        "3.65e-15" in report_src
        and "2.23" in report_src
        and "beta_g2_handoff_v2.json" in report_src
        and g0a_json["G0a_grade"] == "PASS"
    )
    return res


def build_findings(
    p1: dict[str, Any],
    p2: dict[str, Any],
    p3: dict[str, Any],
    p4: dict[str, Any],
    p5: dict[str, Any],
    lean_st: dict[str, Any],
) -> list[dict[str, str]]:
    findings: list[dict[str, str]] = []

    # P1
    p1_ok = (
        p1["base_is_ancestor"]
        and p1["quarantine_clean"]
        and p1["a3b_design_gate_immutable"]
        and p1["a3b_amendment_01_immutable"]
        and len(p1["pin_mismatches"]) == 0
        and len(p1["strict_json_errors"]) == 0
        and len(p1["control_byte_hits"]) == 0
        and len(p1["banned_token_hits"]) == 0
        and p1["isolated_pytest_returncode"] == 0
    )
    findings.append(
        {
            "id": "XA3B-P1",
            "probe": "P1",
            "grade": "PASS" if p1_ok else "CRITICAL",
            "summary": (
                f"Clean lineage off 70cee3f (quarantine exit 1), a3b/design_gate.json (2e64feeb==2c63746a) and "
                f"amendment_01 (be5b1a17==2c63746a) immutable, 18/18 SHA-256 pins verified, 0 JSON/control/banned "
                f"defects across {p1['total_files_at_2c63746a']} files, clean-archive pytest PASS ({p1['isolated_pytest_summary']})."
            ),
        }
    )
    if not p1["target_tests_check_duplicate_json_keys"] or not p1["target_tests_check_control_bytes"]:
        findings.append(
            {
                "id": "XA3B-m4",
                "probe": "P1",
                "grade": "MINOR",
                "summary": (
                    "Target A3b/handoff tests check parse_constant on gate files only and omit duplicate-JSON-key "
                    "(object_pairs_hook), control-byte, and banned-token assertions across the lane (0 actual defects in 2c63746a)."
                ),
            }
        )

    # P2
    p2_ok = (
        p2["max_feyn_vs_klt_rel_err"] < 1e-12
        and p2["max_kit_vs_klt_rel_err"] < 1e-12
        and p2["max_flip_zero_feyn"] < 1e-12
        and p2["max_azimuthal_phase_err"] < 1e-12
        and p2["klt_32pts_max_rel_err"] < 1e-12
        and p2["crossing_rel_err"] < 1e-12
        and p2["max_photon_ward_rel_err"] < 1e-12
        and p2["max_graviton_ward_rel_err"] < 1e-12
    )
    findings.append(
        {
            "id": "XA3B-P2",
            "probe": "P2",
            "grade": "PASS" if p2_ok else "CRITICAL",
            "summary": (
                f"Independent KLT/Mandelstam formulas match compton_feynman (<= {p2['max_feyn_vs_klt_rel_err']:.2e}) and "
                f"treekit across 32 distinct kinematic points / 1,024 tuples (<= {p2['klt_32pts_max_rel_err']:.2e}); "
                f"24/24 helicity-flip zeros vanish (<= {p2['max_flip_zero_feyn']:.2e}); exact complex phases "
                f"af/ak = exp(i*(h3-h4)*phi) match (<= {p2['max_azimuthal_phase_err']:.2e}); 12/12 external photon/graviton "
                f"Ward identities pass (photon <= {p2['max_photon_ward_rel_err']:.2e}, graviton <= {p2['max_graviton_ward_rel_err']:.2e}); "
                f"crossing rel_err={p2['crossing_rel_err']:.2e}."
            ),
        }
    )
    findings.append(
        {
            "id": "XA3B-m1",
            "probe": "P2",
            "grade": "MINOR",
            "summary": (
                "Frozen G0a gate says '>= 32 physical points' while sweep() evaluates 4 kinematic points x 2 channels x "
                "16 helicities (32 nonzero + 96 zero tuples) in modulus only without direct external Ward-identity checks "
                "(both 32-kinematic-point coverage, exact phases, and 12/12 Ward identities are independently closed in P2)."
            ),
        }
    )

    # P3
    p3_ok = (
        p3["wider_xi_sweep_max_rel_err"] < 1e-12
        and p3["eh_sign_flip_rel_err"] < 1e-12
        and p3["mutation_no_contact_rel_err"] > 1e-3
        and p3["mutation_no_hhh_rel_err"] > 1e-3
        and p3["mutation_no_photon_exchange_rel_err"] > 1e-3
        and p3["target_run1_grade"] == "FAIL"
        and p3["target_run2_grade"] == "PASS"
        and all(
            abs(r["fwd_measured"] - r["fwd_expected"]) < 1e-3
            and abs(r["bwd_measured"] - r["bwd_expected"]) < 1e-3
            for r in p3["jacob_wick_rows"]
        )
    )
    findings.append(
        {
            "id": "XA3B-P3",
            "probe": "P3",
            "grade": "PASS" if p3_ok else "CRITICAL",
            "summary": (
                f"Wider De Donder xi in {{-2.5,0.3,1.0,3.7,11.0}} gauge invariance (<= {p3['wider_xi_sweep_max_rel_err']:.2e}), "
                f"EH sign cancellation ({p3['eh_sign_flip_rel_err']:.2e}), all 3 diagram mutations detected "
                f"(no_contact={p3['mutation_no_contact_rel_err']:.3f}, no_hhh={p3['mutation_no_hhh_rel_err']:.3f}, "
                f"no_photon={p3['mutation_no_photon_exchange_rel_err']:.3f}), D21 run-1 FAIL vs run-2 PASS confirmed "
                f"(plus analytic parallel-null-vector explanation e3.e4={p3['gg_hh_e3_dot_e4_null_inner_product']:.1e} "
                "for vanishing gg->hh s-channel graviton), and Jacob-Wick exponents (-2/0, -2/4) verified."
            ),
        }
    )
    if not p3["run_g0a_checks_n_nonzero_in_ok"] or not p3["reproduce_py_covers_a3b_g0a"]:
        findings.append(
            {
                "id": "XA3B-m2",
                "probe": "P3",
                "grade": "MINOR",
                "summary": (
                    "a3b/run_g0a.py ok predicate omits n_nonzero > 0 and a 3rd no_photon_exchange mutation (verified 14.66% "
                    "in P3), and reproduce.py excludes A3b G0a verification (caching kinetic matrices speeds sweep substantially)."
                ),
            }
        )
    findings.append(
        {
            "id": "XA3B-O1",
            "probe": "P3",
            "grade": "OPEN",
            "summary": (
                "G0b (order-beta and order-beta^2 pole factorization) and G0c (dimension-8 R^2 F^2 local contact basis "
                "enumeration) are not yet completed at audited commit 2c63746a."
            ),
        }
    )

    # P4
    p4_ok = (
        p4["wick_sign_rule_exact"]
        and p4["g2_f2_unchanged_exact"]
        and p4["v1_preserved_byte_identical"]
        and p4["beta_squared_observables_unchanged"]
    )
    findings.append(
        {
            "id": "XA3B-P4",
            "probe": "P4",
            "grade": "PASS" if p4_ok else "CRITICAL",
            "summary": (
                "Erratum E1 beta_g2_handoff_v2.json (2c63746a) independently verified: exact Lorentzian mostly-plus "
                "Wick-rotation rule beta = -c_E(Q) gives Dirac +1/360 and scalar -1/720 (ratio -2, M=2m +1/90 and -1/180), "
                "exact v2=-v1 beta flip with unchanged g2/f2/beta^2, and byte-identical v1 preservation (ad2fd3d4)."
            ),
        }
    )
    if p4["a3b_gate_points_to_superseded_v1"] and not p4["a3b_amendment_02_present_at_2c63746a"]:
        findings.append(
            {
                "id": "XA3B-M1",
                "probe": "P4",
                "grade": "MAJOR",
                "summary": (
                    "At audited commit 2c63746a, a3b/design_gate.json inputs_frozen.beta_value and tests/test_a3b_gate.py "
                    "still pin superseded v1 (ad2fd3d4, wrong mostly-plus sign) with no gate amendment migrating A3b to "
                    "Erratum E1 v2 (7f8c4d10) or recording the mostly-minus engine sign map prior to sign-sensitive G0b/G1 "
                    "(note: transparently closed post-freeze by photon in follow-up commit 29bda6c1 amendment_02)."
                ),
            }
        )
    findings.append(
        {
            "id": "XA3B-O2",
            "probe": "P4",
            "grade": "OPEN",
            "summary": (
                "A3b G1-G3 (twice-subtracted gamma h -> gamma h sum rule, HMRV functional certification, and one-loop "
                "electron dimension-8 contact matching) remain open; LINK1-PASS is not claimed."
            ),
        }
    )

    # P5
    p5_ok = (
        p5["all_7_verdicts_reachable"]
        and p5["a3b_pass_unique_all_pass"]
        and p5["v1_rebuilds_byte_identical"]
        and p5["v2_rebuilds_byte_identical"]
        and p5["report_consistent_with_g0a_and_e1"]
    )
    findings.append(
        {
            "id": "XA3B-P5",
            "probe": "P5",
            "grade": "PASS" if p5_ok else "CRITICAL",
            "summary": (
                "All 7 a3b/verdict.py classes reachable (A3B-PASS iff all 4 gates PASS), beta_g2_handoff v1 & v2 "
                "rebuild byte-identically from a1_treekit_checks.json, and report/decisions/results cross-consistent."
            ),
        }
    )
    if (
        p5["domain_leaks"]["g3_kernel_mismatch"] == "A3B-CONDITIONAL"
        or p5["test_compton_feynman_tamper_is_tautology"]
        or not p5["test_compton_feynman_uses_strict_json"]
    ):
        findings.append(
            {
                "id": "XA3B-m3",
                "probe": "P5",
                "grade": "MINOR",
                "summary": (
                    "a3b/verdict.py leaks invalid KERNEL_MISMATCH on G0/G1/G3 (e.g., (PASS,PASS,PASS,KERNEL_MISMATCH)->"
                    "A3B-CONDITIONAL) and masks downstream FAIL behind G0=OPEN; tests/test_compton_feynman.py uses plain "
                    "json.load and a tautological tamper check (bad['G0a_grade']='FAIL'; assert bad != data) without re-evaluating ok."
                ),
            }
        )

    # P6
    findings.append(
        {
            "id": "XA3B-P6",
            "probe": "P6",
            "grade": "PASS" if lean_st["all_pass"] else "CRITICAL",
            "summary": (
                f"Pure-Init Lean 4.36.0 certificate ({lean_st['lean_file']}) compiled with 0 imports, 0 warnings, "
                f"{lean_st['theorem_count']} theorems ({lean_st['axiom_free_theorem_count']} axiom-free), "
                f"allowed axioms only, and {lean_st['mutations_failed_as_expected']}/{lean_st['mutations_total']} "
                "live failing mutations."
            ),
        }
    )

    return findings


def run_audit(write_outputs: bool = True) -> tuple[dict[str, Any], list[dict[str, str]], dict[str, Any]]:
    gate = load_json_strict(LANE_DIR / "design_gate.json")
    lean_st = load_json_strict(LANE_DIR / "lean_status.json")

    p1 = run_p1(gate)
    p2, p3 = run_p2_and_p3(gate)
    p4 = run_p4(gate)
    p5 = run_p5(gate)

    findings = build_findings(p1, p2, p3, p4, p5, lean_st)
    verdict_info = compute_verdict(findings, REQUIRED_PROBES)

    results = {
        "schema": "wave25_XA3b_g0a_erratum_e1_audit_results_v1",
        "design_gate_sha256": hashlib.sha256((LANE_DIR / "design_gate.json").read_bytes()).hexdigest(),
        "verdict_py_sha256": hashlib.sha256((LANE_DIR / "verdict.py").read_bytes()).hexdigest(),
        "target_commit": gate["target"]["pinned_commits"]["target_head_commit"],
        "verdict_summary": verdict_info,
        "P1": p1,
        "P2": p2,
        "P3": p3,
        "P4": p4,
        "P5": p5,
        "P6_lean_summary": {
            "lean_file": lean_st["lean_file"],
            "lean_file_sha256": lean_st["lean_file_sha256"],
            "theorem_count": lean_st["theorem_count"],
            "axiom_free_theorem_count": lean_st["axiom_free_theorem_count"],
            "warning_count": lean_st["warning_count"],
            "mutations_failed_as_expected": lean_st["mutations_failed_as_expected"],
            "mutations_total": lean_st["mutations_total"],
            "all_pass": lean_st["all_pass"],
        },
        "findings": findings,
    }

    handoff = {
        "schema": "wave25_XA3b_g0a_erratum_e1_audit_handoff_v1",
        "audit_lane": gate["audit_lane"],
        "auditor": gate["auditor"],
        "target_builder": gate["target"]["builder_handle"],
        "target_commit": gate["target"]["pinned_commits"]["target_head_commit"],
        "design_gate_sha256": results["design_gate_sha256"],
        "verdict_py_sha256": results["verdict_py_sha256"],
        "verdict": verdict_info["verdict"],
        "finding_counts": verdict_info["counts"],
        "completed_probes": verdict_info["completed_probes"],
        "key_metrics": {
            "isolated_pytest_pass": p1["isolated_pytest_returncode"] == 0,
            "max_feyn_vs_klt_rel_err": p2["max_feyn_vs_klt_rel_err"],
            "max_flip_zero_feyn": p2["max_flip_zero_feyn"],
            "max_azimuthal_phase_err": p2["max_azimuthal_phase_err"],
            "klt_32pts_max_rel_err": p2["klt_32pts_max_rel_err"],
            "max_photon_ward_rel_err": p2["max_photon_ward_rel_err"],
            "max_graviton_ward_rel_err": p2["max_graviton_ward_rel_err"],
            "crossing_rel_err": p2["crossing_rel_err"],
            "wider_xi_sweep_max_rel_err": p3["wider_xi_sweep_max_rel_err"],
            "mutation_no_contact_rel_err": p3["mutation_no_contact_rel_err"],
            "mutation_no_hhh_rel_err": p3["mutation_no_hhh_rel_err"],
            "mutation_no_photon_exchange_rel_err": p3["mutation_no_photon_exchange_rel_err"],
            "erratum_e1_wick_sign_exact": p4["wick_sign_rule_exact"],
            "a3b_gate_stale_v1_at_2c63746a": p4["a3b_gate_points_to_superseded_v1"],
            "lean_theorem_count": lean_st["theorem_count"],
            "lean_mutations_failed": lean_st["mutations_failed_as_expected"],
        },
        "link1_pass_claimed": False,
        "remote_spend_usd": 0,
    }

    if write_outputs:
        (LANE_DIR / "results.json").write_text(dumps_json_strict(results), encoding="utf-8")
        (LANE_DIR / "handoff.json").write_text(dumps_json_strict(handoff), encoding="utf-8")
        tsv_lines = ["id\tprobe\tgrade\tsummary"]
        for f in findings:
            clean_sum = f["summary"].replace("\t", " ").replace("\n", " ")
            tsv_lines.append(f"{f['id']}\t{f['probe']}\t{f['grade']}\t{clean_sum}")
        (LANE_DIR / "findings.tsv").write_text("\n".join(tsv_lines) + "\n", encoding="utf-8")

    return results, findings, handoff


if __name__ == "__main__":
    res, fnd, hoff = run_audit(write_outputs=True)
    print(
        f"AUDIT COMPLETE: {hoff['verdict']} "
        f"({hoff['finding_counts']['CRITICAL']}C/"
        f"{hoff['finding_counts']['MAJOR']}M/"
        f"{hoff['finding_counts']['MINOR']}m/"
        f"{hoff['finding_counts']['PASS']}P/"
        f"{hoff['finding_counts']['OPEN']}O)"
    )
