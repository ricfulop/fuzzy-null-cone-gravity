"""Independent zero-local-import AST-verified cross-checker for Wave 36 Track W36-A.

HARD INVARIANT: Imports ONLY Python stdlib + third-party numeric libraries (numpy, scipy).
Zero imports from any repository/track module (self-audited via `ast.parse`).

Uses independent numerical methods (`scipy.integrate.dblquad`, `scipy.optimize.minimize_scalar`,
exact `fractions.Fraction` Gaussian elimination, direct Jacobi theta q-series) to verify
published results across Pillars 1, 2, 3, and 4.

Writes `results/crosscheck_independent.json` (strict RFC-8259 JSON, zero home-path leaks).
"""

from __future__ import annotations

import ast
from fractions import Fraction
import hashlib
import json
import math
from pathlib import Path
from typing import Any

import numpy as np
from scipy import integrate, optimize

LANE_DIR = Path(__file__).resolve().parent
REPO_ROOT = LANE_DIR.parent.parent
RESULTS_DIR = LANE_DIR / "results"
OUT_PATH = RESULTS_DIR / "crosscheck_independent.json"

ALLOWED_TOP_LEVEL_IMPORTS = {
    "__future__",
    "ast",
    "fractions",
    "hashlib",
    "json",
    "math",
    "pathlib",
    "typing",
    "numpy",
    "scipy",
}


def _audit_own_ast_zero_local_imports() -> dict[str, Any]:
    tree = ast.parse(Path(__file__).read_text(encoding="utf-8"))
    found: set[str] = set()
    for node in ast.walk(tree):
        if isinstance(node, ast.Import):
            for alias in node.names:
                found.add(alias.name.split(".")[0])
        elif isinstance(node, ast.ImportFrom):
            if node.level != 0:
                raise RuntimeError("Relative import forbidden in crosscheck_independent.py")
            if node.module:
                found.add(node.module.split(".")[0])
    disallowed = sorted(found - ALLOWED_TOP_LEVEL_IMPORTS)
    assert len(disallowed) == 0, f"Disallowed/local imports detected: {disallowed}"
    return {
        "imported_top_level_modules": sorted(found),
        "disallowed_or_local_imports": disallowed,
        "zero_local_imports_ast_verified": True,
    }


def _exact_det_fraction(mat: list[list[int]]) -> Fraction:
    n = len(mat)
    a = [[Fraction(x) for x in row] for row in mat]
    det = Fraction(1)
    for i in range(n):
        piv = next((r for r in range(i, n) if a[r][i] != 0), None)
        if piv is None:
            return Fraction(0)
        if piv != i:
            a[i], a[piv] = a[piv], a[i]
            det = -det
        det *= a[i][i]
        for r in range(i + 1, n):
            fac = a[r][i] / a[i][i]
            for c in range(i, n):
                a[r][c] -= fac * a[i][c]
    return det


def _theta_direct(a: int, b: int, tau: complex, m_max: int = 12) -> complex:
    """Independent direct series evaluation of theta[a; b](0 | tau) without mpmath."""
    tot = 0.0j
    for m in range(-m_max, m_max + 1):
        x = m - 0.5 * a
        tot += np.exp(1j * math.pi * tau * (x * x) - 1j * math.pi * x * b)
    return complex(tot)


def _eta_direct(tau: complex, n_max: int = 45) -> complex:
    q = np.exp(2j * math.pi * tau)
    prod = 1.0 + 0.0j
    qn = q
    for _ in range(n_max):
        prod *= (1.0 - qn)
        qn *= q
    return complex(np.exp(1j * math.pi * tau / 12.0) * prod)


def _crosscheck_pillar1(p1: dict[str, Any]) -> dict[str, Any]:
    # 1. Independent scipy.integrate.dblquad of BTV 2406.00185 4D, 6D, 8D q-expansions
    def dblquad_q_series(terms: list[tuple[float, float, float]], d: int) -> float:
        def integrand_cap(t2: float, t1: float) -> float:
            z = 0.0
            for c, pq, pqb in terms:
                z += c * math.exp(-2 * math.pi * (pq + pqb) * t2) * math.cos(2 * math.pi * (pq - pqb) * t1)
            return z / (2.0 * (t2 ** (1.0 + d / 2.0)))

        cap_val, _ = integrate.dblquad(
            integrand_cap,
            -0.5,
            0.5,
            lambda t1: math.sqrt(1.0 - t1 * t1),
            lambda _t1: 1.0,
            epsabs=1e-9,
            epsrel=1e-9,
        )

        def integrand_strip(t2: float) -> float:
            z = 0.0
            for c, pq, pqb in terms:
                if abs(pq - pqb) < 1e-12:
                    z += c * math.exp(-4 * math.pi * pq * t2)
            return z / (2.0 * (t2 ** (1.0 + d / 2.0)))

        strip_val, _ = integrate.quad(integrand_strip, 1.0, np.inf, epsabs=1e-9, epsrel=1e-9)
        return -(cap_val + strip_val) / ((2.0 * math.pi) ** d)

    terms_4d = [
        (2, -1, 0), (30, -1, 1), (-10, 0, 0), (150, 0, 1), (-158, 1, 0), (330, 1, 1),
        (2 * (-215), 0, 0), (2 * 4125, 0.2, 0.2), (2 * (-33250), 0.4, 0.4), (2 * 126375, 0.6, 0.6),
        (2 * (-2150), 0, 1), (2 * (-239175), 1, 0), (2 * (-2391750), 1, 1),
        (2 * 90, 0, 0), (2 * (-8000), 0.4, 0.4), (2 * (-30125), 0.6, 0.6), (2 * 19250, 0.8, -0.2),
        (2 * 115500, 0.8, 0.8), (2 * 675, 0, 1), (2 * 113650, 1, 0), (2 * 852375, 1, 1),
    ]
    terms_6d = [
        (4, -1, 0), (20, -1, 1), (-4, 0, 0), (-4, 1, 0), (-20, 0, 1), (-20, 1, 1),
        (4 * (-125), 0, 0), (4 * (-625), 0.2, 0.2), (4 * 142500, 0.8, 0.8), (4 * (-625), 0, 1),
        (4 * 23750, 0.8, -0.2), (4 * (-63125), 1, 0), (4 * (-315625), 1, 1),
    ]
    terms_8d = [
        (6, -1, 0), (54, -1, 1), (-18, 0, 0), (-162, 0, 1),
        (2 * (-729), 0, 0), (2 * 13122, 2 / 3, -1 / 3), (2 * 183708, 2 / 3, 2 / 3),
        (2 * (-6561), 0, 1), (2 * (-183708), 1, 0), (2 * (-1653370), 1, 1),
    ]
    om4_ind = dblquad_q_series(terms_4d, 4)
    om6_ind = dblquad_q_series(terms_6d, 6)
    om8_ind = dblquad_q_series(terms_8d, 8)
    btv_p1 = p1["class_1b_rigid_heterotic_islands"]["BTV_2406_00185_quasicrystal_Z5"]["one_loop_cc_EqB5_B8_B11"]
    rel_4 = abs(om4_ind - btv_p1["Omega_4D_recomputed"]) / btv_p1["Omega_4D_recomputed"]
    rel_6 = abs(om6_ind - btv_p1["Omega_6D_recomputed"]) / btv_p1["Omega_6D_recomputed"]
    rel_8 = abs(om8_ind - btv_p1["Omega_8D_recomputed"]) / btv_p1["Omega_8D_recomputed"]
    assert rel_4 < 1e-4 and rel_6 < 1e-5 and rel_8 < 1e-10

    # 2. Exact Fraction determinant of G_L (Eq. A14) & exact |b|^2 = 2/5
    g_l_int = [
        [2, -1, 0, 0, 0, 0, 0, 0],
        [-1, 2, -1, 0, 0, 0, 0, 0],
        [0, -1, 2, -1, 0, 0, -1, 0],
        [0, 0, -1, 2, -1, 0, 0, 0],
        [0, 0, 0, -1, 2, -1, 0, 0],
        [0, 0, 0, 0, -1, 2, 0, 0],
        [0, 0, -1, 0, 0, 0, 2, 1],
        [0, 0, 0, 0, 0, 0, 1, 6],
    ]
    det_gl_exact = _exact_det_fraction(g_l_int)
    b_frac = [Fraction(x, 5) for x in [1, 2, -2, 1, -1, 2, -2, 2]]
    b_norm2_exact = sum(b_frac[i] * Fraction(g_l_int[i][j]) * b_frac[j] for i in range(8) for j in range(8))
    b_norm2_mod2 = b_norm2_exact - 2 * (b_norm2_exact.numerator // (2 * b_norm2_exact.denominator))
    assert det_gl_exact == Fraction(5, 1) and b_norm2_exact == Fraction(12, 5) and b_norm2_mod2 == Fraction(2, 5)

    # 3. Independent evaluation of AFLP 2407.09597 discrete-torsion orbit Lambda[1,0;0,1] and Z_6d S-invariance
    #    at a COMPLETELY DIFFERENT modular point tau_alt = 0.37 + 1.43j!
    tau_alt = complex(0.37, 1.43)
    et_alt = _eta_direct(tau_alt)
    etb_alt = et_alt.conjugate()
    lam_dt_alt = 0.0j
    for gam in (0, 1):
        for delt in (0, 1):
            l_p = (
                _theta_direct(gam, delt + 1, tau_alt) ** 2
                * _theta_direct(gam + 1, delt, tau_alt) ** 2
                * _theta_direct(gam - 1, delt - 1, tau_alt) ** 2
            )
            r_p = (
                _theta_direct(gam + 1, delt, tau_alt).conjugate()
                * _theta_direct(gam, delt + 1, tau_alt).conjugate()
                * _theta_direct(gam - 1, delt - 1, tau_alt).conjugate()
                * (_theta_direct(gam, delt, tau_alt).conjugate() ** 3)
            )
            lam_dt_alt += l_p * r_p
    lam_dt_alt *= 0.5 / ((et_alt**6) * (etb_alt**6))
    assert abs(lam_dt_alt) < 1e-13

    # 4. Independent Delta(27) Heisenberg group commuting-pair count via 3x3 upper-triangular matrices over F_3
    #    Delta(27) = { [[1, a, c], [0, 1, b], [0, 0, 1]] : a,b,c in F_3 }
    mats = [
        np.array([[1, a, c], [0, 1, b], [0, 0, 1]], dtype=int)
        for a in range(3) for b in range(3) for c in range(3)
    ]
    comm_cnt = sum(1 for x in mats for y in mats if np.array_equal((x @ y) % 3, (y @ x) % 3))
    assert comm_cnt == p1["class_1a_typeII_pointwise_v1zero"]["Z3xZ3_unshifted_vs_Delta27_2602_07113"]["delta27_commuting_pairs"] == 297

    return {
        "btv_4d_dblquad_rel_diff": rel_4,
        "btv_6d_dblquad_rel_diff": rel_6,
        "btv_8d_dblquad_rel_diff": rel_8,
        "det_G_L_exact_fraction": str(det_gl_exact),
        "glue_b_norm2_exact_fraction": str(b_norm2_exact),
        "aflp_discrete_torsion_alt_tau_abs": abs(lam_dt_alt),
        "delta27_heisenberg_commuting_pairs_exact": comm_cnt,
        "all_pillar1_checks_passed": True,
    }


def _crosscheck_pillar2(p2: dict[str, Any]) -> dict[str, Any]:
    # 1. Independent DKV check over (k1, k2) in {1..30}^2 in exact Fraction
    valid_with_u1 = []
    valid_no_u1 = []
    for k1 in range(1, 31):
        c1 = Fraction(4, 1) + Fraction(8 * k1, k1 + 3)
        h3 = Fraction(4, 3 * (k1 + 3))
        for k2 in range(1, 31):
            c2 = Fraction(3, 2) + Fraction(3 * k2, k2 + 2)
            h2 = Fraction(3, 4 * (k2 + 2))
            if c1 + c2 + Fraction(3, 2) <= 9:
                valid_with_u1.append((k1, k2))
            if c1 + c2 <= 9:
                valid_no_u1.append((k1, k2, str(h3 + h2), h3 + h2 > Fraction(1, 2)))
    assert valid_with_u1 == []
    assert [(x[0], x[1]) for x in valid_no_u1] == [(1, 1), (1, 2)]
    assert all(x[3] for x in valid_no_u1)

    # 2. Independent scipy.integrate.dblquad of universal 4D proto-graviton +2 q^{-1}
    proto_raw, _ = integrate.dblquad(
        lambda t2, t1: 2.0 * math.exp(2 * math.pi * t2) * math.cos(2 * math.pi * t1) / (2.0 * (t2 ** 3)),
        -0.5,
        0.5,
        lambda t1: math.sqrt(1.0 - t1 * t1),
        lambda _t1: 1.0,
        epsabs=1e-10,
        epsrel=1e-10,
    )
    proto_om = -proto_raw / ((2.0 * math.pi) ** 4)
    p2_proto = p2["rigid_v1_floor"]["universal_4D_proto_graviton_Omega_alpha_prime_m2"]
    proto_rel_diff = abs(proto_om - p2_proto) / p2_proto
    assert proto_rel_diff < 1e-6

    # 3. Independent Kac partition count for E8 and E7 order 5 via generating-function polynomial product
    def count_partitions(weights: list[int], target: int) -> int:
        dp = [0] * (target + 1)
        dp[0] = 1
        for w in weights:
            for s in range(w, target + 1):
                dp[s] += dp[s - w]
        return dp[target]

    c_e8 = count_partitions([1, 2, 3, 4, 5, 6, 4, 2, 3], 5)
    c_e7 = count_partitions([1, 2, 3, 4, 3, 2, 1, 2], 5)
    assert c_e8 == p2["repair_r2_z5_shift_scan"]["exhaustive_Z5_Kac_automorphisms_E8"]
    assert c_e7 == p2["repair_r2_z5_shift_scan"]["exhaustive_Z5_Kac_automorphisms_E7"]
    assert c_e8 * c_e7 == p2["repair_r2_z5_shift_scan"]["total_Z5_shift_pairs_E8xE7"]

    return {
        "dkv_pairs_with_u1_le_9": len(valid_with_u1),
        "dkv_pairs_without_u1_le_9": valid_no_u1,
        "proto_graviton_dblquad_Omega": proto_om,
        "proto_graviton_rel_diff": proto_rel_diff,
        "kac_dp_counts_E8_E7_product": [c_e8, c_e7, c_e8 * c_e7],
        "all_pillar2_checks_passed": True,
    }


def _crosscheck_pillar3(p3: dict[str, Any]) -> dict[str, Any]:
    # 1. Independent scipy.optimize.minimize_scalar verification of 3-loop Dine-Seiberg metastable dS
    #    at 10 interior points of eta in (32/9, 4)
    r2_obs, r3_obs = [], []
    for eta in np.linspace(3.57, 3.99, 10):
        v2 = -math.sqrt(float(eta))
        # Local minimum sits between x_max and 2.0
        res = optimize.minimize_scalar(
            lambda x: (x**2) * (1.0 + v2 * x + x**2),
            bounds=(0.6, 1.5),
            method="bounded",
            options={"xatol": 1e-12},
        )
        assert res.success and res.fun > 0.0
        x_min = float(res.x)
        r2 = abs(v2) * x_min
        r3 = x_min * x_min
        assert (4.0 / 3.0) < r2 < 2.0 and 0.5 < r3 < 1.0
        r2_obs.append(r2)
        r3_obs.append(r3)

    # 2. Exact Fraction beta functions of 2406.00185 Table I
    b_so10 = Fraction(11, 3) * 8 - Fraction(2, 3) * 23 - Fraction(1, 3) * 15
    b_su5 = Fraction(11, 3) * 5 - Fraction(2, 3) * 20 - Fraction(1, 3) * Fraction(21, 2)
    b_su3 = Fraction(11, 3) * 3 - Fraction(2, 3) * 48 - Fraction(1, 3) * Fraction(75, 2)
    b_su2 = Fraction(11, 3) * 2 - Fraction(2, 3) * 33 - Fraction(1, 3) * Fraction(33, 2)
    assert (b_so10, b_su5, b_su3, b_su2) == (Fraction(9, 1), Fraction(3, 2), Fraction(-67, 2), Fraction(-121, 6))
    p3_b = p3["nonperturbative_and_btv_confining"]["btv_2406_00185_beta_functions"]
    assert abs(float(b_so10) - p3_b["b0_SO10"]) < 1e-12
    assert abs(float(b_su5) - p3_b["b0_SU5"]) < 1e-12
    assert abs(float(b_su3) - p3_b["b0_SU3"]) < 1e-12
    assert abs(float(b_su2) - p3_b["b0_SU2"]) < 1e-12

    # 3. Independent fifth-force Yukawa range for 2512.20570 Table 3 eigenvalue 2.1e-6 eV^2
    hbar_c_eV_um = 0.1973269804
    m_eV = math.sqrt(2.1e-6)
    lam_um = hbar_c_eV_um / m_eV
    p3_lam = p3["twoloop_and_dark_dimension_vise"]["dps_2512_20570_table3_audit"]["intermediate_modulus_2p1e6_range_um"]
    assert abs(lam_um - p3_lam) / p3_lam < 1e-6 and lam_um > 38.6

    return {
        "scipy_3loop_ds_r2_range": [min(r2_obs), max(r2_obs)],
        "scipy_3loop_ds_r3_range": [min(r3_obs), max(r3_obs)],
        "btv_beta_exact_fractions": {
            "SO(10)": str(b_so10),
            "SU(5)": str(b_su5),
            "SU(3)": str(b_su3),
            "SU(2)": str(b_su2),
        },
        "dps_fifth_force_range_um": lam_um,
        "all_pillar3_checks_passed": True,
    }


def _crosscheck_pillar4(gate: dict[str, Any], p4: dict[str, Any]) -> dict[str, Any]:
    checked = {}
    for key, spec in gate["pinned_wave25_link1_files"].items():
        path = REPO_ROOT / spec["path"]
        digest = hashlib.sha256(path.read_bytes()).hexdigest()
        assert digest == spec["sha256"], f"Disk SHA-256 mismatch on {key}"
        assert digest == p4["verified_files"][key]["sha256"], f"P4 SHA-256 mismatch on {key}"
        checked[key] = digest
    assert len(checked) == 5
    return {
        "verified_5_of_5_disk_sha256": True,
        "digests": checked,
    }


def main() -> None:
    ast_audit = _audit_own_ast_zero_local_imports()
    gate = json.loads((LANE_DIR / "design_gate.json").read_text(encoding="utf-8"))
    p1 = json.loads((RESULTS_DIR / "pillar1_partition_functions.json").read_text(encoding="utf-8"))
    p2 = json.loads((RESULTS_DIR / "pillar2_trilemma_and_repairs.json").read_text(encoding="utf-8"))
    p3 = json.loads((RESULTS_DIR / "pillar3_dilaton_twoloop_swampland.json").read_text(encoding="utf-8"))
    p4 = json.loads((RESULTS_DIR / "pillar4_link1_floor.json").read_text(encoding="utf-8"))

    payload = {
        "ast_import_audit": ast_audit,
        "pillar1_crosscheck": _crosscheck_pillar1(p1),
        "pillar2_crosscheck": _crosscheck_pillar2(p2),
        "pillar3_crosscheck": _crosscheck_pillar3(p3),
        "pillar4_crosscheck": _crosscheck_pillar4(gate, p4),
        "all_crosschecks_passed": True,
    }
    OUT_PATH.write_text(json.dumps(payload, indent=2, sort_keys=True, allow_nan=False) + "\n", encoding="utf-8")
    print(
        f"Crosscheck OK: zero_local_imports={ast_audit['zero_local_imports_ast_verified']}, "
        f"BTV_4D_rel_diff={payload['pillar1_crosscheck']['btv_4d_dblquad_rel_diff']:.2e}, "
        f"proto_rel_diff={payload['pillar2_crosscheck']['proto_graviton_rel_diff']:.2e}, "
        f"Link1=5/5 SHA-256 matched"
    )


if __name__ == "__main__":
    main()
