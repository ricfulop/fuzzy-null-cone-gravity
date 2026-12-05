"""Independent cross-lab audit of Link 2 D4 (spin-2 quadrupole observable)."""

from __future__ import annotations

import hashlib
import importlib.util
import json
import os
import subprocess
import sys
import tempfile
from fractions import Fraction
from itertools import product
from pathlib import Path

import numpy as np
import scipy.linalg
import sympy as sp

from audit_d5 import (
    BANNED_TOKEN,
    MIRROR_ROOT,
    REPO_ROOT,
    _dir_tree_hashes,
    _extract_target_to_temp,
    _git_tree_hashes,
    _is_ancestor,
    _load_module_from_file,
    _run_git,
    _scan_control_bytes_and_banned,
)
from verdict import GATE_PATH, strict_loads


def independent_quadrupole_expm(matrices: np.ndarray, momentum: float) -> np.ndarray:
    """Independent implementation using scipy.linalg.expm (not eigh)."""
    arr = np.asarray(matrices, dtype=np.complex128)
    n = arr.shape[1]
    r2 = float(np.real(np.sum(np.einsum("mij,mji->m", arr, arr))) / n)
    x = arr / np.sqrt(r2)
    u = scipy.linalg.expm(1j * float(momentum) * x[3])
    w = np.zeros((3, 3), dtype=np.complex128)
    for a in range(3):
        for b in range(3):
            w[a, b] = np.trace(u @ (x[a] @ x[b] + x[b] @ x[a])) / (2.0 * n)
    return w - (np.trace(w) / 3.0) * np.eye(3, dtype=np.complex128)


def independent_connected(
    quads: list[np.ndarray],
    probs: list[float],
    phases: list[complex] | None = None,
) -> complex:
    p = np.asarray(probs, dtype=np.float64)
    ph = np.ones_like(p, dtype=np.complex128) if phases is None else np.asarray(phases, dtype=np.complex128)
    w = p * ph
    z = np.sum(w)
    m_sum = 0.0 + 0.0j
    u_plus = np.zeros((3, 3), dtype=np.complex128)
    u_minus = np.zeros((3, 3), dtype=np.complex128)
    for wi, q in zip(w, quads):
        qm = q.conj().T
        m_sum += wi * np.trace(qm @ q)
        u_plus += wi * q
        u_minus += wi * qm
    return complex(m_sum / z - np.trace(u_minus @ u_plus) / (z * z))


def independent_exact_symbolic_controls() -> dict[str, object]:
    """Exact rational/symbolic derivation of all D4 controls from first principles."""
    # 1. Exact S^9 fourth moments via Gamma formula: E[n_0^(2a) n_1^(2b) n_2^(2c)]
    d = 10
    e_n4 = sp.Rational(3, d * (d + 2))
    e_n2n2 = sp.Rational(1, d * (d + 2))
    # Verify against Gamma formula
    e_n4_gamma = (
        sp.gamma(sp.Rational(d, 2))
        * sp.gamma(sp.Rational(5, 2))
        / (sp.sqrt(sp.pi) * sp.gamma(sp.Rational(d, 2) + 2))
    )
    e_n2n2_gamma = (
        sp.gamma(sp.Rational(d, 2))
        * sp.gamma(sp.Rational(3, 2)) ** 2
        / (sp.pi * sp.gamma(sp.Rational(d, 2) + 2))
    )
    assert e_n4 == e_n4_gamma and e_n2n2 == e_n2n2_gamma

    # Verify 18-point quadrature exactness on 3-coordinate subspace
    quad_n2 = [sp.Rational(0)] * 3
    quad_n4 = [sp.Rational(0)] * 3
    quad_n2n2 = sp.Rational(0)
    quad_mean_q = [[sp.Rational(0)] * 3 for _ in range(3)]
    quad_frob2 = sp.Rational(0)
    pts: list[tuple[sp.Rational, tuple[sp.Expr, ...]]] = []
    for k in range(10):
        vec = tuple(sp.Integer(1) if i == k else sp.Integer(0) for i in range(10))
        pts.append((sp.Rational(1, 60), vec))
    for signs in product((-1, 1), repeat=3):
        vec = tuple(sp.Integer(s) / sp.sqrt(10) for s in signs) + (sp.Integer(1) / sp.sqrt(10),) * 7
        pts.append((sp.Rational(5, 48), vec))

    assert sum(wt for wt, _ in pts) == 1
    for wt, v in pts:
        assert sp.simplify(sum(c * c for c in v)) == 1
        v3 = v[:3]
        v3_norm2 = sp.simplify(sum(c * c for c in v3))
        for a in range(3):
            quad_n2[a] += wt * v3[a] ** 2
            quad_n4[a] += wt * v3[a] ** 4
        quad_n2n2 += wt * v3[0] ** 2 * v3[1] ** 2
        qmat = [
            [sp.simplify(v3[a] * v3[b] - (v3_norm2 / 3 if a == b else 0)) for b in range(3)]
            for a in range(3)
        ]
        for a in range(3):
            for b in range(3):
                quad_mean_q[a][b] = sp.simplify(quad_mean_q[a][b] + wt * qmat[a][b])
                quad_frob2 = sp.simplify(quad_frob2 + wt * qmat[a][b] ** 2)

    assert all(sp.simplify(x - sp.Rational(1, 10)) == 0 for x in quad_n2)
    assert all(sp.simplify(x - e_n4) == 0 for x in quad_n4)
    assert sp.simplify(quad_n2n2 - e_n2n2) == 0
    assert all(quad_mean_q[a][b] == 0 for a in range(3) for b in range(3))
    c0_exact = sp.simplify(quad_frob2)
    assert c0_exact == sp.Rational(1, 12)

    # Also note non-isotropy on coordinates 3..9 (documented scope of quadrature)
    quad_n3n4 = sp.simplify(sum(wt * v[3] * v[4] for wt, v in pts))

    # 2. Commuting SU(4) pair exact symbolic calculation
    n_col = 4
    dir_vec = [sp.Rational(3, 5), 0, 0, sp.Rational(4, 5)] + [0] * 6
    assert sum(c * c for c in dir_vec) == 1
    spec_a = [sp.Integer(-5), sp.Integer(0), sp.Integer(0), sp.Integer(5)]
    spec_b = [sp.Integer(-4), sp.Integer(-3), sp.Integer(3), sp.Integer(4)]
    assert sum(spec_a) == 0 and sum(spec_b) == 0
    r2_a = sum(lam**2 for lam in spec_a) / sp.Integer(n_col)
    r2_b = sum(lam**2 for lam in spec_b) / sp.Integer(n_col)
    assert r2_a == r2_b == sp.Rational(25, 2)

    # At p = 0: Q_a(0) = Q_b(0) = diag(2/3, -1/3, -1/3) * (3/5)^2
    shape_sq = sp.Rational(2, 3) * sp.Rational(3, 5) ** 4
    assert shape_sq == sp.Rational(54, 625)

    # At p* = 5*pi*sqrt(25/2)/8: phase for eigenvalue lam of D is exp(i * p* * (4/5) * lam / sqrt(25/2)) = exp(i*pi*lam/2)
    p_star = sp.Rational(5, 8) * sp.pi * sp.sqrt(r2_a)
    phase_factor = sp.simplify(p_star * dir_vec[3] / sp.sqrt(r2_a))
    assert phase_factor == sp.pi / 2

    def spectral_coeff(spec: list[sp.Integer]) -> sp.Expr:
        return sp.simplify(
            sum(sp.exp(sp.I * phase_factor * lam) * (lam**2) for lam in spec)
            / (sp.Integer(n_col) * r2_a)
        )

    sa = spectral_coeff(spec_a)
    sb = spectral_coeff(spec_b)
    assert sa == 0
    assert sb == sp.Rational(16, 25)
    qb_sq = sp.simplify(shape_sq * sb**2)
    c_pair = sp.simplify(qb_sq / 4)
    assert qb_sq == sp.Rational(13824, 390625)
    assert c_pair == sp.Rational(3456, 390625)

    # 3. Exact Gaussian-rational verification of board #65 two-block pooling fixture
    # H = diag(1/2, -1/2, 0), block 1: (w=1, Q+=0, Q-=0), block 2: (w=i, Q+=iH, Q-=-iH)
    h_mat = sp.diag(sp.Rational(1, 2), sp.Rational(-1, 2), sp.Integer(0))
    d_sum = sp.Integer(1) + sp.I
    u_plus = sp.Integer(1) * sp.zeros(3) + sp.I * (sp.I * h_mat)
    u_minus = sp.Integer(1) * sp.zeros(3) + sp.I * (-sp.I * h_mat)
    m_sum = sp.Integer(1) * 0 + sp.I * ((-sp.I * h_mat) * (sp.I * h_mat)).trace()
    assert u_plus == -h_mat and u_minus == h_mat and m_sum == sp.I * sp.Rational(1, 2)
    c_pooled = sp.simplify(m_sum / d_sum - (u_minus * u_plus).trace() / (d_sum**2))
    # Erroneous conjugation: replace <Q-> = u_minus/d_sum with (<Q+>)^\dagger = (u_plus/d_sum)^\dagger
    q_plus_mean = u_plus / d_sum
    c_wrong_conj = sp.simplify(m_sum / d_sum - (q_plus_mean.H * q_plus_mean).trace())
    assert c_pooled == sp.Rational(1, 4)
    assert c_wrong_conj == sp.I * sp.Rational(1, 4)

    return {
        "e_n4": str(e_n4),
        "e_n2n2": str(e_n2n2),
        "quad_n3n4_outside_plane": str(quad_n3n4),
        "isotropic_zero_momentum_connected": str(c0_exact),
        "paired_R2": str(r2_a),
        "paired_zero_momentum_squared": str(shape_sq),
        "paired_zero_momentum_equality_residual": "0",
        "paired_a_spectral_coeff": str(sa),
        "paired_b_spectral_coeff": str(sb),
        "paired_a_finite_momentum_squared": "0",
        "paired_b_finite_momentum_squared": str(qb_sq),
        "paired_finite_momentum_connected": str(c_pair),
        "two_block_pooled": str(c_pooled),
        "two_block_wrong_conj": str(c_wrong_conj),
        "factor_of_3_check_b_sq": int(Fraction(str(qb_sq)) / Fraction("4608/390625")),
        "factor_of_3_check_conn": int(Fraction(str(c_pair)) / Fraction("1152/390625")),
    }


def _random_traceless_hermitian(rng: np.random.Generator, n: int) -> np.ndarray:
    a = rng.normal(size=(n, n)) + 1j * rng.normal(size=(n, n))
    h = 0.5 * (a + a.conj().T)
    h -= (np.trace(h) / n) * np.eye(n)
    return h


def run_noncommuting_sharpness_suite(
    seed: int,
    n_values: list[int],
    samples_per_n: int,
    tol: float,
) -> dict[str, object]:
    """Verify Hermiticity, tracelessness, gauge invariance, CS bound, and sharpened 2/3 bound."""
    rng = np.random.default_rng(seed)
    total = 0
    max_trace_err = 0.0
    max_sym_err = 0.0
    max_conj_err = 0.0
    max_gauge_err = 0.0
    max_expm_eigh_diff = 0.0
    cs_violations = 0
    orig_bound_violations = 0
    sharp_23_violations = 0
    max_q_frob2 = 0.0
    max_q_ratio_to_t = 0.0
    complex_bound_violations = 0
    complex_sharp_violations = 0
    max_c_over_sharp = 0.0

    for n in n_values:
        for idx in range(samples_per_n):
            total += 1
            mats = np.stack([_random_traceless_hermitian(rng, n) for _ in range(10)], axis=0)
            # Include skewed configurations concentrating norm into axes 0..2 to stress the 2/3 ceiling
            if idx % 5 == 0:
                mats[3:] *= 1e-3
                mats[1:3] *= 1e-2
            elif idx % 5 == 1:
                mats[4:] *= 1e-4
                mats[3] *= 0.05
            p = float(rng.uniform(-10.0, 10.0))
            q_expm = independent_quadrupole_expm(mats, p)
            q_neg = independent_quadrupole_expm(mats, -p)

            # Check algebraic properties
            max_trace_err = max(max_trace_err, float(abs(np.trace(q_expm))))
            max_sym_err = max(max_sym_err, float(np.linalg.norm(q_expm - q_expm.T)))
            max_conj_err = max(max_conj_err, float(np.linalg.norm(q_neg - q_expm.conj().T)))

            # Random SU(N) gauge transformation
            g = rng.normal(size=(n, n)) + 1j * rng.normal(size=(n, n))
            u, _ = np.linalg.qr(g)
            mats_g = np.einsum("ij,mjk,lk->mil", u, mats, u.conj())
            q_gauge = independent_quadrupole_expm(mats_g, p)
            max_gauge_err = max(max_gauge_err, float(np.linalg.norm(q_gauge - q_expm)))

            # Check W_{ab} <= sqrt(t_a t_b) and ||Q||_F^2 <= (2/3) (sum t_a)^2 <= 2/3
            r2 = float(np.real(np.sum(np.einsum("mij,mji->m", mats, mats))) / n)
            x = mats / np.sqrt(r2)
            t_vec = [float(np.real(np.trace(x[a] @ x[a])) / n) for a in range(3)]
            u3 = scipy.linalg.expm(1j * p * x[3])
            for a in range(3):
                for b in range(3):
                    wab = abs(np.trace(u3 @ (x[a] @ x[b] + x[b] @ x[a])) / (2.0 * n))
                    if wab > np.sqrt(t_vec[a] * t_vec[b]) + 1e-12:
                        cs_violations += 1

            frob2 = float(np.real(np.vdot(q_expm, q_expm)))
            t_sum = sum(t_vec)
            max_q_frob2 = max(max_q_frob2, frob2)
            if t_sum > 1e-12:
                max_q_ratio_to_t = max(max_q_ratio_to_t, frob2 / (t_sum * t_sum))
            if frob2 > 1.0 + 1e-12:
                orig_bound_violations += 1
            if frob2 > (2.0 / 3.0) * (t_sum * t_sum) + 1e-12:
                sharp_23_violations += 1

    # Verify exact equality ||Q(p)||_F^2 = 2/3 attained on X_0-only for any real p
    x0_only = np.zeros((10, 4, 4), dtype=np.complex128)
    x0_only[0] = np.diag([1.0, -1.0, 1.0, -1.0])
    equality_residuals = {}
    for p_test in (0.0, 1.37, -7.25):
        q_eq = independent_quadrupole_expm(x0_only, p_test)
        equality_residuals[str(p_test)] = float(abs(np.real(np.vdot(q_eq, q_eq)) - 2.0 / 3.0))

    # Test complex-weight bound |C| <= (2/3)(1/|z| + 1/|z|^2) <= 1/|z| + 1/|z|^2 on 200 ensembles
    for _ in range(200):
        m_cnt = int(rng.integers(2, 8))
        qs = []
        for _ in range(m_cnt):
            mats = np.stack([_random_traceless_hermitian(rng, 3) for _ in range(10)], axis=0)
            if rng.random() < 0.5:
                mats[1:] *= 1e-3
            qs.append(independent_quadrupole_expm(mats, float(rng.uniform(-5.0, 5.0))))
        probs = rng.dirichlet(np.ones(m_cnt))
        angles = rng.uniform(-np.pi, np.pi, size=m_cnt)
        phases = np.exp(1j * angles)
        z = abs(np.sum(probs * phases))
        if z < 1e-4:
            continue
        c_val = abs(independent_connected(qs, probs.tolist(), phases.tolist()))
        orig_cap = 1.0 / z + 1.0 / (z * z)
        sharp_cap = (2.0 / 3.0) * orig_cap
        max_c_over_sharp = max(max_c_over_sharp, c_val / sharp_cap)
        if c_val > orig_cap + 1e-10:
            complex_bound_violations += 1
        if c_val > sharp_cap + 1e-10:
            complex_sharp_violations += 1

    return {
        "total_noncommuting_samples": total,
        "max_trace_err": max_trace_err,
        "max_sym_err": max_sym_err,
        "max_conj_err": max_conj_err,
        "max_gauge_err": max_gauge_err,
        "cs_violations": cs_violations,
        "orig_bound_1_violations": orig_bound_violations,
        "sharpened_2_3_violations": sharp_23_violations,
        "max_observed_q_frob2": max_q_frob2,
        "max_observed_q_frob2_over_t_sum_sq": max_q_ratio_to_t,
        "exact_2_3_equality_residuals": equality_residuals,
        "complex_orig_bound_violations": complex_bound_violations,
        "complex_sharp_2_3_violations": complex_sharp_violations,
        "max_observed_c_over_sharp_cap": max_c_over_sharp,
        "all_invariants_within_tol": (
            max(max_trace_err, max_sym_err, max_conj_err, max_gauge_err) <= tol
            and max(equality_residuals.values()) <= tol
            and cs_violations == 0
            and orig_bound_violations == 0
            and sharp_23_violations == 0
            and complex_bound_violations == 0
            and complex_sharp_violations == 0
        ),
    }


def run_d4_audit() -> dict[str, object]:
    gate = strict_loads(GATE_PATH.read_bytes())
    target = gate["targets"]["D4"]
    stress = gate["stress_test_parameters"]

    freeze_sha = target["freeze_commit"]
    corr_sha = target["correction_commit"]
    final_sha = target["final_commit"]
    repo_folder = target["repo_folder"]
    mirror_dir = MIRROR_ROOT / target["mirror_slug"]

    # --- P1: Provenance, Freeze, Post-Look Correction & Hygiene ---
    base_ok = (
        _is_ancestor(gate["base_commit"], freeze_sha)
        and _is_ancestor(freeze_sha, corr_sha)
        and _is_ancestor(corr_sha, final_sha)
    )
    quarantine_clean = all(
        (not _is_ancestor(q, freeze_sha))
        and (not _is_ancestor(q, corr_sha))
        and (not _is_ancestor(q, final_sha))
        for q in gate["quarantined_commits_excluded"]
    )
    gate_freeze_bytes = subprocess.check_output(
        ["git", "show", f"{freeze_sha}:{repo_folder}/design_gate.json"], cwd=REPO_ROOT
    )
    gate_corr_bytes = subprocess.check_output(
        ["git", "show", f"{corr_sha}:{repo_folder}/design_gate.json"], cwd=REPO_ROOT
    )
    gate_final_bytes = subprocess.check_output(
        ["git", "show", f"{final_sha}:{repo_folder}/design_gate.json"], cwd=REPO_ROOT
    )
    gate_freeze_sha256 = hashlib.sha256(gate_freeze_bytes).hexdigest()
    gate_final_sha256 = hashlib.sha256(gate_final_bytes).hexdigest()
    corr_to_final_unchanged = gate_corr_bytes == gate_final_bytes

    gate_freeze_obj = strict_loads(gate_freeze_bytes)
    gate_corr_obj = strict_loads(gate_corr_bytes)
    # Verify ONLY the two expected rational fractions changed between freeze and correction
    diff_keys = []
    for k in set(gate_freeze_obj.keys()) | set(gate_corr_obj.keys()):
        if gate_freeze_obj.get(k) != gate_corr_obj.get(k):
            diff_keys.append(k)
    expected_diff_keys = []
    for k in set(gate_freeze_obj["expected"].keys()) | set(gate_corr_obj["expected"].keys()):
        if gate_freeze_obj["expected"].get(k) != gate_corr_obj["expected"].get(k):
            expected_diff_keys.append(k)
    post_look_isolated = (
        diff_keys == ["expected"]
        and sorted(expected_diff_keys)
        == ["paired_b_finite_momentum_squared", "paired_finite_momentum_connected"]
        and gate_freeze_obj["expected"]["paired_b_finite_momentum_squared"]
        == target["claimed_post_look_original"]["paired_b_finite_momentum_squared"]
        and gate_freeze_obj["expected"]["paired_finite_momentum_connected"]
        == target["claimed_post_look_original"]["paired_finite_momentum_connected"]
    )

    first_eval = strict_loads((mirror_dir / "first_evaluation.json").read_bytes())
    first_eval_preserved = (
        first_eval["design_gate_sha256"] == gate_freeze_sha256
        and first_eval["synthetic_verdict"] == "SYNTHETIC-HOLD"
    )

    git_hashes = _git_tree_hashes(final_sha, repo_folder)
    mirror_hashes = _dir_tree_hashes(mirror_dir)
    mirror_identical = git_hashes == mirror_hashes

    commit_msgs = [
        _run_git("show", "-s", "--format=%B", sha).stdout
        for sha in (freeze_sha, corr_sha, final_sha)
    ]
    commit_msg_banned = any(BANNED_TOKEN in m.casefold() for m in commit_msgs)
    scan = _scan_control_bytes_and_banned(mirror_dir)

    for jf in sorted(mirror_dir.glob("*.json")):
        strict_loads(jf.read_bytes())
    decisions_lines = (mirror_dir / "decisions.tsv").read_text(encoding="utf-8").splitlines()
    decisions_unique = len(decisions_lines) == len(set(decisions_lines))
    report_text = (mirror_dir / "report.md").read_text(encoding="utf-8")
    honest_limits_ok = "## Honest Open Limits\n" in report_text
    latex_typo_present = "$|C|leq 1/epsilon+1/epsilon^2$" in report_text

    env = dict(os.environ)
    env.update(
        {
            "OMP_NUM_THREADS": "2",
            "OPENBLAS_NUM_THREADS": "2",
            "MKL_NUM_THREADS": "2",
            "TORCH_NUM_THREADS": "2",
            "ELAN_OFFLINE": "1",
            "PYTHONDONTWRITEBYTECODE": "1",
        }
    )

    with tempfile.TemporaryDirectory(prefix="audit_d4_") as tmp:
        extracted = _extract_target_to_temp(final_sha, repo_folder, Path(tmp))
        repro_proc = subprocess.run(
            [sys.executable, "-B", "reproduce.py"],
            cwd=extracted,
            env=env,
            capture_output=True,
            text=True,
            check=False,
        )
        pytest_proc = subprocess.run(
            [sys.executable, "-B", "-m", "pytest", "-p", "no:cacheprovider", "-W", "error", "-q"],
            cwd=extracted,
            env=env,
            capture_output=True,
            text=True,
            check=False,
        )
        target_mod = _load_module_from_file("d4_target_reproduce", extracted / "reproduce.py")
        measured_target = target_mod.measure_controls()

        # Independent numerical replay via expm
        axis_dirs = list(np.eye(10))
        cube_dirs = [
            np.asarray(signs + (1,) * 7, dtype=float) / np.sqrt(10.0)
            for signs in product((-1, 1), repeat=3)
        ]
        iso_qs = [
            independent_quadrupole_expm(
                np.asarray(d)[:, None, None] * np.diag([-1.0, 1.0]), 0.0
            )
            for d in axis_dirs + cube_dirs
        ]
        p_star = 5.0 * np.pi * np.sqrt(25.0 / 2.0) / 8.0
        d_pair = np.asarray([3.0 / 5.0, 0.0, 0.0, 4.0 / 5.0] + [0.0] * 6)
        cfg_a = d_pair[:, None, None] * np.diag([-5.0, 0.0, 0.0, 5.0])
        cfg_b = d_pair[:, None, None] * np.diag([-4.0, -3.0, 3.0, 4.0])
        qa0 = independent_quadrupole_expm(cfg_a, 0.0)
        qb0 = independent_quadrupole_expm(cfg_b, 0.0)
        qap = independent_quadrupole_expm(cfg_a, p_star)
        qbp = independent_quadrupole_expm(cfg_b, p_star)
        measured_ind = {
            "isotropic_zero_momentum_connected": independent_connected(
                iso_qs, [1.0 / 60.0] * 10 + [5.0 / 48.0] * 8
            ),
            "paired_zero_momentum_squared": complex(np.vdot(qa0, qa0)),
            "paired_zero_momentum_equality_residual": float(np.linalg.norm(qa0 - qb0)),
            "paired_a_finite_momentum_squared": complex(np.vdot(qap, qap)),
            "paired_b_finite_momentum_squared": complex(np.vdot(qbp, qbp)),
            "paired_finite_momentum_connected": independent_connected([qap, qbp], [0.5, 0.5]),
        }

        # Check board #65 fixture against target_mod.connected
        h_np = np.diag([0.5, -0.5, 0.0]).astype(np.complex128)
        target_two_block = complex(
            target_mod.connected([np.zeros((3, 3)), 1j * h_np], [0.5, 0.5], [1.0, 1j])
        )
        ind_two_block = independent_connected([np.zeros((3, 3)), 1j * h_np], [0.5, 0.5], [1.0, 1j])

        # Adversarial input checks on target_mod
        valid_mats = np.zeros((10, 2, 2), dtype=np.complex128)
        valid_mats[0] = np.diag([1.0, -1.0])
        adversarial_checks = {}
        # Non-Hermitian
        bad_nh = valid_mats.copy()
        bad_nh[0] = np.array([[1.0, 1.0], [0.0, -1.0]])
        for label, fn in (
            ("non_hermitian", lambda: target_mod.quadrupole(bad_nh, 0.0)),
            ("non_traceless", lambda: target_mod.quadrupole(valid_mats + np.eye(2), 0.0)),
            ("zero_extent", lambda: target_mod.quadrupole(np.zeros((10, 2, 2)), 0.0)),
            ("nan_momentum", lambda: target_mod.quadrupole(valid_mats, float("nan"))),
            ("complex_momentum", lambda: target_mod.quadrupole(valid_mats, 1j)),
            ("phase_cancellation", lambda: target_mod.connected([np.zeros((3, 3))] * 2, [0.5, 0.5], [1.0, -1.0])),
            ("bad_prob_sum", lambda: target_mod.connected([np.zeros((3, 3))] * 2, [0.5, 0.6], [1.0, 1.0])),
            ("non_unit_phase", lambda: target_mod.connected([np.zeros((3, 3))] * 2, [0.5, 0.5], [1.0, 2.0])),
        ):
            try:
                fn()
                adversarial_checks[label] = "ESCAPED"
            except ValueError:
                adversarial_checks[label] = "REJECTED"

        # Check bool momentum edge case (minor Python typing quirk)
        try:
            target_mod.quadrupole(valid_mats, True)
            bool_momentum_accepted = True
        except (ValueError, TypeError):
            bool_momentum_accepted = False

    exact_controls = independent_exact_symbolic_controls()
    tol = float(stress["d4_matrix_tolerance"])
    control_diffs = {}
    max_control_diff = 0.0
    max_ind_vs_exact = 0.0
    for k, exact_str in target["claimed_controls"].items():
        assert exact_controls[k] == exact_str
        exact_f = float(Fraction(exact_str))
        diff_tgt_ind = float(abs(measured_target[k] - measured_ind[k]))
        diff_ind_exact = float(abs(measured_ind[k] - exact_f))
        diff_tgt_exact = float(abs(measured_target[k] - exact_f))
        max_control_diff = max(max_control_diff, diff_tgt_ind, diff_tgt_exact)
        max_ind_vs_exact = max(max_ind_vs_exact, diff_ind_exact)
        control_diffs[k] = {
            "exact": exact_str,
            "diff_target_vs_expm": diff_tgt_ind,
            "diff_expm_vs_exact": diff_ind_exact,
        }

    two_block_diff = float(abs(target_two_block - 0.25)) + float(abs(ind_two_block - 0.25))

    sharpness = run_noncommuting_sharpness_suite(
        seed=stress["d4_noncommuting_seed"],
        n_values=stress["d4_noncommuting_N_values"],
        samples_per_n=stress["d4_noncommuting_samples_per_N"],
        tol=tol,
    )

    # Strictly grade-driven evaluation
    p1_core_ok = (
        base_ok
        and quarantine_clean
        and corr_to_final_unchanged
        and post_look_isolated
        and first_eval_preserved
        and mirror_identical
        and (not commit_msg_banned)
        and (not scan["control_byte_hits"])
        and (not scan["banned_token_hits"])
        and decisions_unique
        and honest_limits_ok
        and repro_proc.returncode == 0
        and pytest_proc.returncode == 0
    )
    if not p1_core_ok:
        p1_grade = "CRITICAL_FAIL"
    elif latex_typo_present:
        p1_grade = "PASS_WITH_MINOR"
    else:
        p1_grade = "PASS"

    p2_ok = (
        max_control_diff <= tol
        and max_ind_vs_exact <= tol
        and two_block_diff <= tol
        and exact_controls["factor_of_3_check_b_sq"] == 3
        and exact_controls["factor_of_3_check_conn"] == 3
    )
    p2_grade = "PASS" if p2_ok else "CRITICAL_FAIL"

    escaped_adv = [k for k, v in adversarial_checks.items() if v != "REJECTED"]
    if (not sharpness["all_invariants_within_tol"]) or escaped_adv:
        p3_grade = "MAJOR_DEFECT"
    elif bool_momentum_accepted:
        p3_grade = "PASS_WITH_MINOR"
    else:
        p3_grade = "PASS"

    minor_notes: list[str] = []
    if latex_typo_present:
        minor_notes.append(
            "D4-M1 (MINOR): report.md line 10 contains missing LaTeX backslashes '$|C|leq 1/epsilon+1/epsilon^2$'."
        )
    if bool_momentum_accepted:
        minor_notes.append(
            "D4-M2 (MINOR): quadrupole(matrices, True) accepts Python bool as momentum because np.isrealobj(True) is True."
        )

    return {
        "target": "D4",
        "freeze_commit": freeze_sha,
        "correction_commit": corr_sha,
        "final_commit": final_sha,
        "freeze_design_gate_sha256": gate_freeze_sha256,
        "final_design_gate_sha256": gate_final_sha256,
        "grades": {
            "D4_P1_provenance_freeze_correction_hygiene": p1_grade,
            "D4_P2_independent_exact_controls_and_pooling": p2_grade,
            "D4_P3_noncommuting_bound_sharpness_and_adversarial": p3_grade,
        },
        "P1": {
            "base_and_commit_chain_ok": base_ok,
            "quarantine_clean": quarantine_clean,
            "post_look_diff_isolated_to_two_predictions": post_look_isolated,
            "correction_to_final_gate_unchanged": corr_to_final_unchanged,
            "first_evaluation_hold_preserved": first_eval_preserved,
            "mirror_byte_identical": mirror_identical,
            "file_count": len(git_hashes),
            "commit_msg_banned_token": commit_msg_banned,
            "control_byte_hits": scan["control_byte_hits"],
            "banned_token_hits": scan["banned_token_hits"],
            "decisions_unique": decisions_unique,
            "honest_open_limits_present": honest_limits_ok,
            "report_latex_typo_present": latex_typo_present,
            "reproduce_exit": repro_proc.returncode,
            "pytest_exit": pytest_proc.returncode,
            "pytest_summary": pytest_proc.stdout.strip().splitlines()[-1] if pytest_proc.stdout.strip() else "",
        },
        "P2": {
            "exact_symbolic_controls": exact_controls,
            "control_comparison": control_diffs,
            "max_control_diff": max_control_diff,
            "two_block_fixture_diff": two_block_diff,
        },
        "P3": {
            "noncommuting_sharpness": sharpness,
            "adversarial_checks": adversarial_checks,
            "escaped_adversarial": escaped_adv,
            "bool_momentum_accepted": bool_momentum_accepted,
            "minor_notes": minor_notes,
        },
    }


if __name__ == "__main__":
    print(json.dumps(run_d4_audit(), indent=2, allow_nan=False))
