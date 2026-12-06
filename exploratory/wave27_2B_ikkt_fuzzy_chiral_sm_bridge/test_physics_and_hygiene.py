"""Comprehensive physics, algebra, Lean, figure, and hygiene test suite for W27-2B."""

from __future__ import annotations

import hashlib
import json
import math
import re
from pathlib import Path

import numpy as np
from PIL import Image
import pytest

from bosonic_hessian import (
    build_c11_chiral_higgs,
    build_g2_7rep_solution,
    eom_szs,
    eval_V_szs,
    hessian_szs,
    offdiag_bosonic_hessian_ym_cs,
    pure_ikkt_eom_and_identity,
    _cs_tensor,
)
from dirac_and_gauge import (
    analyze_gauge_anomalies_and_hypercharge,
    ant_squashed_blocks,
    build_szs_higher_rep_mirror_higgs,
    build_szs_mirror_ew_stack,
    offdiag_dirac_dense,
    verify_finite_n_chiral_index,
)
from fuzzy_algebras import (
    clifford_6d,
    commutator,
    complex_to_hermitian_6,
    hermitian_6_to_complex,
    su2_generators,
    su2_radius,
    su3_root_generators,
)
from reproduce import FROZEN_SHA256, check_figures, check_hygiene, check_strict_json

HERE = Path(__file__).resolve().parent


@pytest.fixture(scope="session", autouse=True)
def cleanup_pycache():
    yield
    for pyc in HERE.rglob("*.pyc"):
        pyc.unlink()
    for pdir in sorted(HERE.rglob("__pycache__"), reverse=True):
        if pdir.is_dir():
            pdir.rmdir()


def test_su2_su3_and_clifford_identities() -> None:
    for k in (2, 3, 4, 5):
        L1, L2, L3 = su2_generators(k)
        assert np.allclose(commutator(L1, L2), 1j * L3)
        assert np.allclose(commutator(L2, L3), 1j * L1)
        assert np.allclose(commutator(L3, L1), 1j * L2)
        assert np.allclose(L1 @ L1 + L2 @ L2 + L3 @ L3, 0.25 * (k * k - 1) * np.eye(k))

    for pq in ((1, 0), (0, 1), (2, 0), (3, 0), (4, 0), (1, 1)):
        g = su3_root_generators(*pq)
        T1p, T2p, T3p = g["T1p"], g["T2p"], g["T3p"]
        T1m, T2m, T3m = g["T1m"], g["T2m"], g["T3m"]
        H1, H2, H3 = g["H1"], g["H2"], g["H3"]
        assert np.allclose(commutator(T1p, T2p), T3m)
        assert np.allclose(commutator(T2p, T3p), T1m)
        assert np.allclose(commutator(T3p, T1p), T2m)
        assert np.allclose(commutator(T1p, T1m), H1)
        assert np.allclose(commutator(T2p, T2m), H2)
        assert np.allclose(commutator(T3p, T3m), H3)
        assert np.allclose(H1 + H2 + H3, 0.0)
        phis = complex_to_hermitian_6(T1p, T2p, T3p)
        for phi in phis:
            assert np.allclose(phi, phi.conj().T)
        r1, r2, r3 = hermitian_6_to_complex(phis)
        assert np.allclose(r1, T1p) and np.allclose(r2, T2p) and np.allclose(r3, T3p)

    deltas, dchi = clifford_6d()
    for a in range(6):
        assert np.allclose(deltas[a], deltas[a].conj().T)
        assert np.allclose(dchi @ deltas[a] + deltas[a] @ dchi, 0.0)
        for b in range(6):
            assert np.allclose(
                deltas[a] @ deltas[b] + deltas[b] @ deltas[a],
                2.0 * (1.0 if a == b else 0.0) * np.eye(8),
            )
    assert np.allclose(dchi @ dchi, np.eye(8))
    assert abs(np.trace(dchi)) < 1e-14


def test_pure_ikkt_algebraic_nogo_identity() -> None:
    for k in (2, 3, 4, 5):
        L1, L2, L3 = su2_generators(k)
        Z = np.zeros((k, k), dtype=np.complex128)
        chk = pure_ikkt_eom_and_identity([L1, L2, L3, Z, Z, Z])
        expected_c = 0.5 * k * (k * k - 1)
        assert abs(chk["trace_lhs"] - expected_c) < 1e-12
        assert abs(chk["commutator_sq_rhs"] - expected_c) < 1e-12
        assert chk["identity_err"] < 1e-12
        assert chk["normalized_eom_residual"] > 1e-3


def test_finite_n_chiral_index_and_ant_3gen_modes() -> None:
    Y1, Y2 = ant_squashed_blocks(4)
    D = offdiag_dirac_dense(Y1, Y2)
    idx = verify_finite_n_chiral_index(D, 4, 16)
    assert idx["anticomm_err"] < 1e-13
    assert abs(idx["trace_chi"]) < 1e-13
    assert idx["pm_pair_split"] if "pm_pair_split" in idx else idx["pm_pairing_err"] < 1e-13
    assert idx["exact_index"] == 0
    ev = np.sort(np.abs(np.linalg.eigvalsh(D)))
    # 3 near-zero modes separated below 1st KK mode
    assert ev[0] < ev[2] < ev[4] < ev[6]
    assert ev[6] / ev[4] > 1.9


def test_abn_and_csz_physical_bosonic_tachyons_with_fd_check() -> None:
    f1 = _cs_tensor([(0, 1, 2)])
    L1, L2, L3 = su2_generators(3)
    r = su2_radius(3)
    I3 = np.eye(3, dtype=np.complex128)
    Z = np.zeros((3, 3), dtype=np.complex128)
    res_abn = offdiag_bosonic_hessian_ym_cs(
        [L1, L2, L3 + r * I3, Z, Z, Z], [L1, L2, L3, Z, Z, Z], f1
    )
    analytic = min(r * r - 2.0 * r * (j + 1) + j * (j + 1) for j in range(3))
    assert res_abn["eom_rel_residual"] < 1e-13
    assert abs(res_abn["min_eig_phys"] - analytic) < 1e-12
    assert res_abn["fd_abs_err"] < 1e-5
    assert res_abn["min_eig_phys"] < -1.6

    f_csz = _cs_tensor([(0, 1, 2), (2, 3, 4), (4, 5, 0)])
    res_csz = offdiag_bosonic_hessian_ym_cs(
        [L1, L2, L3 + r * I3, Z, Z, Z], [Z, Z, L1, L2, L3 + r * I3, Z], f_csz
    )
    assert res_csz["eom_rel_residual"] < 1e-13
    assert res_csz["min_eig_phys"] < -0.85
    assert res_csz["n_neg_phys"] == 4
    assert res_csz["fd_abs_err"] < 1e-5


def test_szs_mirror_scaling_c11_tachyons_and_g2_collapse() -> None:
    # 1. Exact Steinacker 1504.05703 mirror eigenvalues (4, -4, 2, 2, -2, -2)
    deltas, _ = clifford_6d()
    Xp = build_szs_mirror_ew_stack(r=10.0, phi=(0, 0, 0), tphi=(0.1, 0.1, 0.1))
    phis = complex_to_hermitian_6(*Xp)
    D = sum(np.kron(deltas[a], phis[a]) for a in range(6))
    w = sorted(np.linalg.eigvalsh(D), key=abs)
    assert np.allclose(w[:6], 0.0, atol=1e-10)
    mir_scaled = sorted([x / (0.1 / math.sqrt(2.0)) for x in w[6:12]])
    assert np.allclose(mir_scaled, [-4.0, -2.0, -2.0, 2.0, 2.0, 4.0], atol=1e-6)

    # 2. Exact scaling law m_mirror_min / m_W = sqrt(d_L / 6)
    for N, d_exp in ((1, 3), (2, 6), (3, 10)):
        Xp_lr, d = build_szs_higher_rep_mirror_higgs(N, r=10.0, tphi=0.1)
        assert d == d_exp
        phis_lr = complex_to_hermitian_6(*Xp_lr)
        D_lr = sum(np.kron(deltas[a], phis_lr[a]) for a in range(6))
        ev_lr = np.sort(np.abs(np.linalg.eigvalsh(D_lr)))
        assert abs(ev_lr[6] - 0.2 / math.sqrt(2.0)) < 1e-8
        mW = 0.2 * math.sqrt(3.0 / d)
        assert abs((ev_lr[6] / mW) - math.sqrt(d / 6.0)) < 1e-8

    # 3. C[(1,1)] + chiral rank-2 Higgs: 7 tachyons at -0.335489 at M=0, lifted at M*
    _, Y11 = build_c11_chiral_higgs()
    phis11 = complex_to_hermitian_6(*Y11)
    assert sum(np.linalg.norm(e) for e in eom_szs(phis11, M=0.0)) < 1e-12
    ev11 = np.linalg.eigvalsh(hessian_szs(phis11, M=0.0, gauge_fixed=True))
    assert int(np.sum(ev11 < -1e-8)) == 7
    assert abs(ev11[0] - (-0.3354894377)) < 1e-5

    Mstar = math.sqrt(2.0) / 3.0
    ev11_m = np.linalg.eigvalsh(
        hessian_szs([(2.0 / 3.0) * p for p in phis11], M=Mstar, gauge_fixed=True)
    )
    assert int(np.sum(ev11_m < -1e-8)) == 0
    assert abs(eval_V_szs([(2.0 / 3.0) * p for p in phis11], M=Mstar)) < 1e-12

    # 4. On-shell G_2 Higgs collapses 84 zero modes to 14 and is tachyonic at M=0
    Yp_g2 = build_g2_7rep_solution()
    phis_g2 = complex_to_hermitian_6(*Yp_g2)
    assert sum(np.linalg.norm(e) for e in eom_szs(phis_g2, M=0.0)) < 1e-12
    ev_g2 = np.linalg.eigvalsh(hessian_szs(phis_g2, M=0.0, gauge_fixed=True))
    assert int(np.sum(ev_g2 < -1e-8)) == 22
    assert abs(ev_g2[0] - (-0.5)) < 1e-10
    D_g2 = offdiag_dirac_dense(phis_g2, phis_g2)
    assert int(np.sum(np.abs(np.linalg.eigvalsh(D_g2)) < 1e-10)) == 14


def test_gauge_anomalies_and_hypercharge_normalization() -> None:
    gdata = analyze_gauge_anomalies_and_hypercharge()
    assert gdata["sm_unbroken_commutant_dim_check"] == 16
    assert gdata["anomalies"]["Y"]["anomaly_free_chiral"] is True
    assert gdata["anomalies"]["B_minus_L"]["anomaly_free_chiral"] is True
    assert gdata["anomalies"]["U1_trace"]["anomaly_free_chiral"] is True
    assert gdata["anomalies"]["B"]["anomaly_free_chiral"] is False
    assert abs(gdata["anomalies"]["B"]["A_SU2sq_U1_3gen"] - 1.5) < 1e-12
    assert gdata["anomalies"]["Q_L_minus_Q_R"]["anomaly_free_chiral"] is False
    assert abs(gdata["hypercharge_kY_table"]["csz_5brane_equal_vol"]["k_Y"] - 5.0 / 3.0) < 1e-12
    assert abs(gdata["hypercharge_kY_table"]["csz_4brane_equal_vol"]["k_Y"] - 7.0 / 6.0) < 1e-12


def test_saved_results_lean_figures_frozen_hashes_and_hygiene() -> None:
    # Frozen Task-0 files remain byte-identical
    for fname, expected_sha in FROZEN_SHA256.items():
        actual = hashlib.sha256((HERE / fname).read_bytes()).hexdigest()
        assert actual == expected_sha, f"Frozen Task-0 file {fname} changed!"

    # Strict RFC-8259 JSON outputs
    res = check_strict_json(HERE / "results.json")
    assert res["fabricated_proxy_spectrum_used"] is False
    assert res["verdict_evaluation"]["verdict"] == "IKKT_MATTER_OBSTRUCTED_TACHYON_OR_MIRRORS"

    lean_json = check_strict_json(HERE / "lean_verification.json")
    assert lean_json["external_imports"] == 0
    assert lean_json["theorems"] == lean_json["axiom_free_theorems"] == 13
    assert lean_json["warnings"] == 0
    assert lean_json["sorry"] == 0
    assert lean_json["classical_choice"] == 0
    assert lean_json["native_decide"] == 0
    assert lean_json["live_mutations_count"] == 8
    assert lean_json["all_mutations_failed"] is True

    # Figures (300-dpi PNG + 100% Arial-only PDF) and strict hygiene
    check_figures()
    check_hygiene()
