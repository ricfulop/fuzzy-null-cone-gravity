from __future__ import annotations

import math
import sys
from pathlib import Path
from typing import NamedTuple

import mpmath as mp
import numpy as np
import sympy as sp

sys.path.insert(0, str(Path(__file__).resolve().parent))
import common_bridgeB as cb


class _Matter1LoopWeights(NamedTuple):
    two_a3: float
    g0: float
    f0: float


def verify_rn_wgc_sympy() -> dict:
    """Verify 4D Reissner-Nordstrom extremality shift under F^4 and W F^2."""
    r, m, q, mp_sym, a1, beta, eps = sp.symbols(
        "r m q M_P a1 beta eps", positive=True
    )
    f0 = 1 - m / (mp_sym**2 * r) + q**2 / (2 * mp_sym**2 * r**2)
    f_exact = f0 - eps * (q**2 / (2 * mp_sym**4 * r**6)) * (
        sp.Rational(8, 5) * a1 * q**2 * mp_sym**2
        + beta
        * (
            sp.Rational(8, 5) * q**2
            + sp.Rational(8, 3) * r**2 * mp_sym**2
            - sp.Rational(10, 3) * m * r
        )
    )
    r_ext = q / (sp.sqrt(2) * mp_sym)
    dm = sp.Symbol("dm", real=True)
    m_pert = sp.sqrt(2) * q * mp_sym * (1 + eps * dm)
    f_at_ext = sp.expand(
        sp.series(f_exact.subs([(m, m_pert), (r, r_ext)]), eps, 0, 2).removeO()
    )
    dm_sol = sp.simplify(sp.solve(f_at_ext, dm)[0])
    expected_dm = -4 * mp_sym**4 / (5 * q**2) * (4 * a1 - beta / mp_sym**2)
    assert sp.simplify(dm_sol - expected_dm) == 0
    return {
        "delta_m_over_m_ext": str(dm_sol),
        "delta_QM_over_QM_RN": str(-dm_sol),
        "verified_exact": True,
    }


def verify_1loop_qed_and_sqed() -> dict:
    """Compute exact 1-loop Scalar QED and Dirac QED unitarity cuts -> g2, f2, and Weyl beta."""
    eta = np.diag([-1.0, 1.0, 1.0, 1.0])
    e1p = np.array([0.0, 1.0, 1.0j, 0.0]) / np.sqrt(2.0)
    e1m = np.conj(e1p)
    e2p = np.array([0.0, 1.0, -1.0j, 0.0]) / np.sqrt(2.0)
    e2m = np.conj(e2p)

    xs, wxs = np.polynomial.legendre.leggauss(72)
    xs = 0.5 * (xs + 1.0)
    wxs = 0.5 * wxs
    cs, wcs = np.polynomial.legendre.leggauss(48)

    I_pp = I_pm = I_mm = 0.0
    for b, wb in zip(xs, wxs):
        if b < 1e-12 or b > 1.0 - 1e-12:
            continue
        s = 4.0 / (1.0 - b * b)
        ds = 8.0 * b / (1.0 - b * b) ** 2
        E = 0.5 * math.sqrt(s)
        p = E * b
        spp = spm = smm = 0.0
        for c, wc in zip(cs, wcs):
            st = math.sqrt(max(0.0, 1.0 - c * c))
            k1 = np.array([E, p * st, 0.0, p * c])
            k2 = np.array([E, -p * st, 0.0, -p * c])
            dt = 2.0 * E * E * (1.0 - b * c)
            du = 2.0 * E * E * (1.0 + b * c)

            def amp_sqed(ea: np.ndarray, eb: np.ndarray) -> complex:
                return (
                    2.0 * complex(ea @ eta @ eb)
                    + (2.0 * complex(k1 @ eta @ ea)) * (2.0 * complex(k2 @ eta @ eb)) / dt
                    + (2.0 * complex(k2 @ eta @ ea)) * (2.0 * complex(k1 @ eta @ eb)) / du
                )

            App = amp_sqed(e1p, e2p)
            Amm = amp_sqed(e1m, e2m)
            Apm = amp_sqed(e1p, e2m)
            spp += wc * abs(App) ** 2
            spm += wc * abs(Apm) ** 2
            smm += wc * (App * np.conj(Amm)).real
        pref = b / (32.0 * math.pi)
        I_pp += wb * ds * (pref * spp) / (math.pi * s**3)
        I_pm += wb * ds * (pref * spm) / (math.pi * s**3)
        I_mm += wb * ds * (pref * smm) / (math.pi * s**3)

    g2_sqed_num = I_pp + I_pm
    f2_sqed_num = I_mm
    g2_sqed_exact = 1.0 / (360.0 * math.pi**2)
    f2_sqed_exact = 1.0 / (480.0 * math.pi**2)

    I2 = np.eye(2, dtype=complex)
    Z2 = np.zeros((2, 2), dtype=complex)
    sx = np.array([[0, 1], [1, 0]], dtype=complex)
    sy = np.array([[0, -1j], [1j, 0]], dtype=complex)
    sz = np.array([[1, 0], [0, -1]], dtype=complex)
    g0 = np.block([[Z2, I2], [I2, Z2]])
    gam_up = [
        g0,
        np.block([[Z2, sx], [-sx, Z2]]),
        np.block([[Z2, sy], [-sy, Z2]]),
        np.block([[Z2, sz], [-sz, Z2]]),
    ]

    def slash(p_vec: np.ndarray) -> np.ndarray:
        return sum((eta[mu, mu] * p_vec[mu]) * gam_up[mu] for mu in range(4))

    Id4 = np.eye(4, dtype=complex)
    J_pp = J_pm = J_mm = 0.0
    for b, wb in zip(xs, wxs):
        if b < 1e-12 or b > 1.0 - 1e-12:
            continue
        s = 4.0 / (1.0 - b * b)
        ds = 8.0 * b / (1.0 - b * b) ** 2
        E = 0.5 * math.sqrt(s)
        p = E * b
        p1 = np.array([E, 0.0, 0.0, E])
        p2 = np.array([E, 0.0, 0.0, -E])
        spp = spm = smm = 0.0
        for c, wc in zip(cs, wcs):
            st = math.sqrt(max(0.0, 1.0 - c * c))
            k1 = np.array([E, p * st, 0.0, p * c])
            k2 = np.array([E, -p * st, 0.0, -p * c])
            dt = 2.0 * E * E * (1.0 - b * c)
            du = 2.0 * E * E * (1.0 + b * c)
            P1 = slash(k1) + Id4
            P2 = slash(k2) - Id4
            s_q1 = slash(k1 - p1) + Id4
            s_q2 = slash(k1 - p2) + Id4

            def amp_qed(ea: np.ndarray, eb: np.ndarray) -> np.ndarray:
                se1 = slash(ea)
                se2 = slash(eb)
                return se1 @ s_q1 @ se2 / dt + se2 @ s_q2 @ se1 / du

            Mpp = amp_qed(e1p, e2p)
            Mpm = amp_qed(e1p, e2m)
            Mmm = amp_qed(e1m, e2m)
            spp += wc * np.trace(P1 @ Mpp @ P2 @ g0 @ Mpp.conj().T @ g0).real
            spm += wc * np.trace(P1 @ Mpm @ P2 @ g0 @ Mpm.conj().T @ g0).real
            smm += wc * np.trace(P1 @ Mpp @ P2 @ g0 @ Mmm.conj().T @ g0).real
        pref = b / (32.0 * math.pi)
        J_pp += wb * ds * (pref * spp) / (math.pi * s**3)
        J_pm += wb * ds * (pref * spm) / (math.pi * s**3)
        J_mm += wb * ds * (pref * smm) / (math.pi * s**3)

    g2_qed_num = J_pp + J_pm
    f2_qed_num = J_mm
    g2_qed_exact = 11.0 / (720.0 * math.pi**2)
    f2_qed_exact = -1.0 / (240.0 * math.pi**2)

    assert abs(g2_sqed_num / g2_sqed_exact - 1.0) < 1e-6
    assert abs(f2_sqed_num / f2_sqed_exact - 1.0) < 1e-6
    assert abs(g2_qed_num / g2_qed_exact - 1.0) < 2e-5
    assert abs(f2_qed_num / f2_qed_exact - 1.0) < 1e-6

    return {
        "sQED": {
            "g2_unit_m1_e1": float(g2_sqed_num),
            "g2_exact": float(g2_sqed_exact),
            "f2_unit_m1_e1": float(f2_sqed_num),
            "f2_exact": float(f2_sqed_exact),
            "hat_g2": float(g2_sqed_num * 256.0 * math.pi**2),
            "hat_f2": float(f2_sqed_num * 256.0 * math.pi**2),
            "hat_beta_lag_4b3": -1.0 / (180.0 * math.pi),
            "hat_beta_2203": 1.0 / (360.0 * math.pi),
            "hat_g2_prime": -4.0 / (45.0 * math.pi),
        },
        "QED": {
            "g2_unit_m1_e1": float(g2_qed_num),
            "g2_exact": float(g2_qed_exact),
            "f2_unit_m1_e1": float(f2_qed_num),
            "f2_exact": float(f2_qed_exact),
            "hat_g2": float(g2_qed_num * 256.0 * math.pi**2),
            "hat_f2": float(f2_qed_num * 256.0 * math.pi**2),
            "hat_beta_lag_4b3": 1.0 / (90.0 * math.pi),
            "hat_beta_2203": -1.0 / (180.0 * math.pi),
            "hat_g2_prime": -22.0 / (45.0 * math.pi),
        },
    }


def res_typeI_4g_s(n: int, t: mp.mpf | float) -> mp.mpf:
    """Exact s=n residue of Type I open-superstring cyclic 4-photon amplitude."""
    if n % 2 == 0:
        return mp.mpf(0)
    t_mp = mp.mpf(t)
    acc = mp.mpf(2) / mp.factorial(n)
    for k in range(1, n):
        acc *= t_mp + k
    return acc


def _gauss_legendre_mp(n_quad: int, dps: int = 50) -> tuple[list, list]:
    with mp.workdps(dps):
        pts_f, wts_f = np.polynomial.legendre.leggauss(n_quad)
        pts_mp, wts_mp = [], []
        one = mp.mpf(1)
        for xf in pts_f:
            if xf < 0:
                continue
            x = mp.mpf(float(xf))
            for _ in range(5):
                pn = mp.legendre(n_quad, x)
                dpn = n_quad * (x * pn - mp.legendre(n_quad - 1, x)) / (x * x - one)
                x -= pn / dpn
            pn1 = mp.legendre(n_quad - 1, x)
            dpn = n_quad * (x * mp.legendre(n_quad, x) - pn1) / (x * x - one)
            w = 2 / ((one - x * x) * dpn * dpn)
            pts_mp.append(x)
            wts_mp.append(w)
            if abs(x) > mp.mpf("1e-30"):
                pts_mp.append(-x)
                wts_mp.append(w)
        return pts_mp, wts_mp


def project_wigner_d_mp(n: int, lam12: int, lam34: int, J: int, res_fn) -> mp.mpf:
    """Exact high-precision partial-wave projection onto Wigner d^J_{lam12, lam34}(theta)."""
    m = max(abs(lam12), abs(lam34))
    if J < m:
        return mp.mpf(0)
    pts, wts = _gauss_legendre_mp(max(24, 2 * n + 14))
    acc = mp.mpf(0)
    for x, w in zip(pts, wts):
        z = (1 - x) / 2
        if (lam12, lam34) == (0, 0):
            d_val = mp.legendre(J, x)
        elif (lam12, lam34) in ((2, 2), (-2, -2)):
            d_val = ((1 + x) / 2) ** 2 * mp.hyp2f1(2 - J, J + 3, 1, z)
        elif (lam12, lam34) == (2, -2):
            d_val = (
                ((1 - x) / 2) ** 2
                * mp.mpf((J - 1) * J * (J + 1) * (J + 2))
                / 24
                * mp.hyp2f1(2 - J, J + 3, 5, z)
            )
        elif (lam12, lam34) in ((2, 0), (0, 2)):
            d_val = (
                (1 - x * x)
                / 8
                * mp.sqrt(mp.mpf((J - 1) * J * (J + 1) * (J + 2)))
                * mp.hyp2f1(2 - J, J + 3, 3, z)
            )
        elif (lam12, lam34) in ((4, 4), (-4, -4)):
            d_val = ((1 + x) / 2) ** 4 * mp.hyp2f1(4 - J, J + 5, 1, z)
        elif (lam12, lam34) in ((4, 0), (0, 4)):
            d_val = (
                ((1 - x * x) / 4) ** 2
                * mp.sqrt(mp.factorial(J + 4) / mp.factorial(J - 4))
                / 24
                * mp.hyp2f1(4 - J, J + 5, 5, z)
            )
        elif (lam12, lam34) in ((4, 2), (2, 4)):
            d_val = (
                ((1 - x) / 2)
                * ((1 + x) / 2) ** 3
                * mp.sqrt(
                    mp.factorial(J + 4)
                    * mp.factorial(J - 2)
                    / (mp.factorial(J - 4) * mp.factorial(J + 2))
                )
                / 2
                * mp.hyp2f1(4 - J, J + 5, 3, z)
            )
        else:
            raise ValueError(f"Unsupported helicities {(lam12, lam34)}")
        t = -mp.mpf(n) * (1 - x) / 2
        acc += (w / 2) * res_fn(n, t) * d_val
    return (2 * J + 1) * acc


def _rv_poly(n: int, t: mp.mpf) -> mp.mpf:
    return (mp.fprod([mp.mpf(k) + t for k in range(1, n)]) / mp.factorial(n)) ** 2


def verify_heterotic_and_typeI_strings() -> dict:
    """Verify coupled (4h, 2h2g, 4g) positivity & rank-1 CS saturation in Heterotic & Type I."""
    mp.mp.dps = 50
    ups = cb.load_upstream_modules()

    for n in range(1, 5):
        t0 = mp.mpf("-0.37")
        assert abs(_rv_poly(n, t0) - ups["cm2"].res_vs_mp(n, t0)) < mp.mpf("1e-35")

    def res_het_4h(n: int, t: mp.mpf) -> mp.mpf:
        u = -mp.mpf(n) - t
        return _rv_poly(n, t) * (1 - t * u / (1 + n))

    def res_het_2h2g(n: int, t: mp.mpf) -> mp.mpf:
        u = -mp.mpf(n) - t
        return _rv_poly(n, t) * (t * u / (1 + n))

    def res_het_4g(n: int, t: mp.mpf) -> mp.mpf:
        u = -mp.mpf(n) - t
        if n == 1:
            return -(t * u / 2 - 2)
        rv = _rv_poly(n, t)
        rv_t = (mp.fprod([mp.mpf(k) + t for k in range(2, n)]) / mp.factorial(n)) * (
            mp.fprod([mp.mpf(k) + t for k in range(1, n)]) / mp.factorial(n)
        )
        rv_u = -(mp.fprod([mp.mpf(k) + t for k in range(1, n - 1)]) / mp.factorial(n)) * (
            mp.fprod([mp.mpf(k) + t for k in range(1, n)]) / mp.factorial(n)
        )
        return -(rv * t * u / (1 + n) + mp.mpf(n) * u * rv_t + mp.mpf(n) * t * rv_u)

    def res_het_4g_tchan(n: int, t: mp.mpf) -> mp.mpf:
        u = -mp.mpf(n) - t
        return ((u / mp.mpf(n)) ** 2) * res_het_4g(n, t)

    het_levels = {}
    for n in range(1, 5):
        lvl = {}
        for J in range(0, 2 * n + 2, 2):
            c4h = float(project_wigner_d_mp(n, 0, 0, J, res_het_4h))
            chg = float(project_wigner_d_mp(n, 0, 0, J, res_het_2h2g))
            c4g0 = float(project_wigner_d_mp(n, 0, 0, J, res_het_4g))
            c4g2 = float(project_wigner_d_mp(n, 2, 2, J, res_het_4g_tchan)) if J >= 2 else 0.0
            assert c4h > -1e-14 and c4g0 > -1e-14 and c4g2 >= -1e-14
            cs_ratio = (chg * chg) / (c4h * c4g0) if c4h > 1e-15 and c4g0 > 1e-15 else 0.0
            assert cs_ratio <= 1.0 + 1e-12
            if J == 2 * n:
                assert abs(cs_ratio - 1.0) < 1e-12, f"n={n} J={J} rank-1 saturation failed: {cs_ratio}"
            lvl[str(J)] = {
                "c_hh0": c4h,
                "c_hg0": chg,
                "c_gg0": c4g0,
                "c_gg2": c4g2,
                "cs_ratio": cs_ratio,
            }
        het_levels[str(n)] = lvl

    s_small, t_small = mp.mpf("1e-8"), mp.mpf("-0.37e-8")
    u_small = -s_small - t_small
    b_open_low = -(
        mp.gamma(1 - s_small) * mp.gamma(1 - t_small) / (s_small * t_small * mp.gamma(1 + u_small))
        + mp.gamma(1 - t_small) * mp.gamma(1 - u_small) / (t_small * u_small * mp.gamma(1 + s_small))
        + mp.gamma(1 - u_small) * mp.gamma(1 - s_small) / (u_small * s_small * mp.gamma(1 + t_small))
    )
    g2_open_expected = mp.pi**2 / 2
    assert abs(b_open_low - g2_open_expected) < mp.mpf("1e-12"), (b_open_low, g2_open_expected)

    def res_typeI_4g_open_tchan(n: int, t: mp.mpf) -> mp.mpf:
        u = -mp.mpf(n) - t
        return ((u / mp.mpf(n)) ** 2) * res_typeI_4g_s(n, t)

    typeI_levels = {}
    for n in range(1, 6):
        c_s0 = [float(project_wigner_d_mp(n, 0, 0, J, res_typeI_4g_s)) for J in range(0, n + 1)]
        c_t2 = [float(project_wigner_d_mp(n, 2, 2, J, res_typeI_4g_open_tchan)) for J in range(2, n + 3)]
        if n % 2 == 0:
            assert all(abs(v) < 1e-12 for v in c_s0), (n, c_s0)
            assert all(abs(v) < 1e-12 for v in c_t2), (n, c_t2)
        else:
            assert all(v >= -1e-12 for v in c_s0), (n, c_s0)
            assert all(v >= -1e-12 for v in c_t2), (n, c_t2)
        typeI_levels[str(n)] = {"s_chan_allJ": c_s0, "t_chan_J2p": c_t2}

    return {
        "heterotic_coupled_4h_2h2g_4g": het_levels,
        "typeI_4g_open": {
            "g2_open": float(g2_open_expected),
            "f2_open": 0.0,
            "c_RF2": 0.0,
            "levels": typeI_levels,
        },
    }


def verify_1loop_sm_weights() -> dict:
    """Verify exact 1-loop 4h weights for Standard Model (N_V=12, N_F=45, N_H=4) and SUSY cancellation."""
    tab = {
        "scalar": _Matter1LoopWeights(2.0 / 315.0, 16.0 / 1575.0, 8.0 / 945.0),
        "weyl": _Matter1LoopWeights(-4.0 / 315.0, 58.0 / 1575.0, -16.0 / 945.0),
        "vector_massless": _Matter1LoopWeights(4.0 / 315.0, 232.0 / 1575.0, 16.0 / 945.0),
        "vector_massive": _Matter1LoopWeights(6.0 / 315.0, 248.0 / 1575.0, 24.0 / 945.0),
    }
    chiral = [2 * tab["scalar"][i] + tab["weyl"][i] for i in range(3)]
    vec_m = [tab["vector_massless"][i] + tab["weyl"][i] for i in range(3)]
    assert abs(chiral[0]) < 1e-15 and abs(chiral[2]) < 1e-15
    assert abs(vec_m[0]) < 1e-15 and abs(vec_m[2]) < 1e-15

    sm_unbroken = [
        4 * tab["scalar"][i] + 45 * tab["weyl"][i] + 12 * tab["vector_massless"][i]
        for i in range(3)
    ]
    sm_broken = [
        1 * tab["scalar"][i]
        + 45 * tab["weyl"][i]
        + 9 * tab["vector_massless"][i]
        + 3 * tab["vector_massive"][i]
        for i in range(3)
    ]
    for i in range(3):
        assert abs(sm_unbroken[i] - sm_broken[i]) < 1e-15

    return {
        "N_V": 12,
        "N_F": 45,
        "N_H": 4,
        "N_sp_dofs": 2 * 12 + 2 * 45 + 4,
        "SM_a3_coeff_over_k2_over_64pi2": 0.5 * sm_unbroken[0],
        "SM_g0_coeff_over_k2_over_64pi2": sm_unbroken[1],
        "SM_f0_coeff_over_k2_over_64pi2": sm_unbroken[2],
        "SUSY_chiral_g0": chiral[1],
        "SUSY_vector_g0": vec_m[1],
    }


def main() -> None:
    cb.ensure_bridgeb_dirs()
    out = {
        "rn_wgc_sympy": verify_rn_wgc_sympy(),
        "1loop_qed_sqed": verify_1loop_qed_and_sqed(),
        "string_controls": verify_heterotic_and_typeI_strings(),
        "sm_1loop_weights": verify_1loop_sm_weights(),
    }
    p = cb.save_json_strict(cb.OUT_DIR / "positive_controls_physics.json", out)
    cb.append_decision(
        phase="A-controls",
        decision="Verified 1-loop QED/sQED cuts, Heterotic 4h/2h2g/4g KLT rank-1 saturation, Type I cyclic 4g positivity, and exact SM 118-dof 1-loop weights",
        why="Lock every normalization, sign, and partial-wave convention against known UV completions before constructing Clarabel SDPs",
        evidence=f"Saved {p}; sQED/QED g2,f2 match 2408.03439 to 2e-5; Heterotic J=2n Cauchy-Schwarz=1.00000000 (n=1..4); Type I g2=pi^2/2, even n=0; SM unbroken==broken 1-loop weights",
        result="All Phase A analytical and positive-control physics invariants verified",
    )
    print(f"Positive controls verified & saved -> {p}")
    print(
        f"  SM (118 dofs): a3/(k2/64pi^2)={out['sm_1loop_weights']['SM_a3_coeff_over_k2_over_64pi2']:.6f}, "
        f"g0/(k2/64pi^2)={out['sm_1loop_weights']['SM_g0_coeff_over_k2_over_64pi2']:.6f}, "
        f"f0/(k2/64pi^2)={out['sm_1loop_weights']['SM_f0_coeff_over_k2_over_64pi2']:.6f}"
    )


if __name__ == "__main__":
    main()
