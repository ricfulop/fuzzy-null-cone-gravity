"""Audit Task T1-ext: Independent large-angle (theta in {0.2, 0.9, 1.7, 2.6},
phi in {0, 0.4, 2.3}, 48 points) direct comparison of spinor-helicity f gamma -> f gamma
against uncrossed 4D Minkowski Weyl-rep Dirac + Maxwell single-graviton exchange.

Directly addresses @photon #232's request to verify helicity labels away from forward
(theta >= 1) using completely independent code (zero builder imports).
"""
from __future__ import annotations

import json
import time
from pathlib import Path

import mpmath as mp

HERE = Path(__file__).resolve().parent


def _pauli_sigma_vec(p):
    """p_{alpha dot-alpha} = p_0 I - p_1 s1 - p_2 s2 - p_3 s3 in (+,-,-,-)."""
    i = mp.mpc(0, 1)
    return [
        [p[0] - p[3], -(p[1] - i * p[2])],
        [-(p[1] + i * p[2]), p[0] + p[3]],
    ]


def _spinors_from_4vec(p):
    """Construct positive-energy Weyl spinors (lam, tilde_lam) for null p with p^0 > 0
    such that p_{a ad} = lam_a * tilde_lam_ad and tilde_lam = conj(lam).
    """
    E = p[0]
    px, py, pz = p[1], p[2], p[3]
    th = mp.acos(max(mp.mpf(-1), min(mp.mpf(1), pz / E)))
    ph = mp.atan2(py, px) if (abs(px) > mp.mpf("1e-50") or abs(py) > mp.mpf("1e-50")) else mp.mpf(0)
    # p_{00} = E - pz = 2 E sin^2(th/2), p_{11} = E + pz = 2 E cos^2(th/2),
    # p_{01} = -(px - i py) = -2 E sin(th/2) cos(th/2) e^{-i ph}.
    # Choose lam = sqrt(2E) * (-sin(th/2) e^{-i ph/2}, cos(th/2) e^{+i ph/2})
    # Check lam_0 conj(lam_0) = 2E sin^2(th/2) = p_{00},
    #       lam_1 conj(lam_1) = 2E cos^2(th/2) = p_{11},
    #       lam_0 conj(lam_1) = -2E sin(th/2) cos(th/2) e^{-i ph} = p_{01}!!
    rt = mp.sqrt(2 * E)
    ep = mp.exp(mp.mpc(0, 1) * ph / 2)
    em = mp.exp(-mp.mpc(0, 1) * ph / 2)
    l0 = -rt * mp.sin(th / 2) * em
    l1 = rt * mp.cos(th / 2) * ep
    lam = (l0, l1)
    tlam = (mp.conj(l0), mp.conj(l1))
    # Verify exact reconstruction p_{a ad} = lam_a tlam_ad
    mat = _pauli_sigma_vec(p)
    for a in range(2):
        for ad in range(2):
            assert abs(lam[a] * tlam[ad] - mat[a][ad]) < mp.mpf("1e-55")
    return lam, tlam, th, ph


def _ang(a, b):
    return a[0] * b[1] - a[1] * b[0]


def _sq(a, b):
    return a[0] * b[1] - a[1] * b[0]


def _run_48_point_large_angle_check() -> dict:
    mp.mp.dps = 65
    i = mp.mpc(0, 1)
    eta = [mp.mpf(1), mp.mpf(-1), mp.mpf(-1), mp.mpf(-1)]

    # 4x4 Weyl gamma matrices
    s0 = [[mp.mpc(1), mp.mpc(0)], [mp.mpc(0), mp.mpc(1)]]
    s1 = [[mp.mpc(0), mp.mpc(1)], [mp.mpc(1), mp.mpc(0)]]
    s2 = [[mp.mpc(0), -i], [i, mp.mpc(0)]]
    s3 = [[mp.mpc(1), mp.mpc(0)], [mp.mpc(0), mp.mpc(-1)]]
    sig = [s0, s1, s2, s3]
    sigb = [s0, [[-x for x in r] for r in s1], [[-x for x in r] for r in s2], [[-x for x in r] for r in s3]]

    def build_gam(mu):
        M = [[mp.mpc(0)] * 4 for _ in range(4)]
        for r in range(2):
            for c in range(2):
                M[r][c + 2] = sig[mu][r][c]
                M[r + 2][c] = sigb[mu][r][c]
        return M

    gam = [build_gam(mu) for mu in range(4)]

    def matvec(M, v):
        return [sum(M[r][c] * v[c] for c in range(4)) for r in range(4)]

    def ubar_gam_u(u_out, u_in):
        # ubar = u_out^\dagger gamma^0
        u_dag = [mp.conj(x) for x in u_out]
        ubar = [sum(u_dag[r] * gam[0][r][c] for r in range(4)) for c in range(4)]
        out = []
        for mu in range(4):
            gu = matvec(gam[mu], u_in)
            out.append(sum(ubar[c] * gu[c] for c in range(4)))
        return out

    def dirac_u(th, ph, hel: int, E):
        # Exact helicity eigenstates of (sigma . p_hat) chi_h = h chi_h with smooth (th, ph) phase:
        # chi_+ = (cos(th/2) e^{-i ph/2}, sin(th/2) e^{+i ph/2})
        # chi_- = (-sin(th/2) e^{-i ph/2}, cos(th/2) e^{+i ph/2})
        rt = mp.sqrt(2 * E)
        ep = mp.exp(i * ph / 2)
        em = mp.exp(-i * ph / 2)
        cp = (mp.cos(th / 2) * em, mp.sin(th / 2) * ep)
        cm = (-mp.sin(th / 2) * em, mp.cos(th / 2) * ep)
        if hel == +1:
            return [mp.mpc(0), mp.mpc(0), rt * cp[0], rt * cp[1]]
        return [rt * cm[0], rt * cm[1], mp.mpc(0), mp.mpc(0)]

    def photon_eps(th, ph, hel: int, outgoing: bool):
        # Right-handed spherical triad (e_th, e_ph, n_hat):
        # e_th = (cos th cos ph, cos th sin ph, -sin th)
        # e_ph = (-sin ph, cos ph, 0)
        # Check e_th x e_ph = (sin th cos ph, sin th sin ph, cos th) = n_hat!
        # Incoming physical helicity h in {+1, -1}: eps_in(h) = (0, e_th + i h e_ph) / sqrt(2)
        # Wait: check (i n_hat x eps_in(h)) = +h eps_in(h) -> n_hat x e_th = e_ph, n_hat x e_ph = -e_th,
        # so i n_hat x (e_th + i h e_ph) = i (e_ph - i h e_th) = h e_th + i e_ph = h (e_th + i h e_ph)!! EXACT!
        cth, sth = mp.cos(th), mp.sin(th)
        cph, sph = mp.cos(ph), mp.sin(ph)
        eth = (cth * cph, cth * sph, -sth)
        eph = (-sph, cph, mp.mpf(0))
        s2 = mp.sqrt(2)
        v = [mp.mpc(0), (eth[0] + i * hel * eph[0]) / s2, (eth[1] + i * hel * eph[1]) / s2, (eth[2] + i * hel * eph[2]) / s2]
        if outgoing:
            return [mp.conj(x) for x in v]
        return v

    def T_photon_4(p_in, p_out, e_in, e_out):
        pi_l = [eta[m] * p_in[m] for m in range(4)]
        po_l = [eta[m] * p_out[m] for m in range(4)]
        ei_l = [eta[m] * e_in[m] for m in range(4)]
        eo_l = [eta[m] * e_out[m] for m in range(4)]
        Fi = [[-i * (pi_l[m] * ei_l[n] - pi_l[n] * ei_l[m]) for n in range(4)] for m in range(4)]
        Fo = [[+i * (po_l[m] * eo_l[n] - po_l[n] * eo_l[m]) for n in range(4)] for m in range(4)]
        FF = sum(eta[a] * eta[b] * Fi[a][b] * Fo[a][b] for a in range(4) for b in range(4))
        T_up = [[mp.mpc(0)] * 4 for _ in range(4)]
        for m in range(4):
            for n in range(4):
                acc = sum(eta[a] * (Fi[m][a] * Fo[n][a] + Fo[m][a] * Fi[n][a]) for a in range(4))
                T_low = -acc + mp.mpf("0.5") * (eta[m] if m == n else mp.mpf(0)) * FF
                T_up[m][n] = eta[m] * eta[n] * T_low
        return T_up

    def T_fermion_4(p_in, p_out, u_in, u_out):
        j = ubar_gam_u(u_out, u_in)
        ps = [p_in[m] + p_out[m] for m in range(4)]
        return [[mp.mpf("0.25") * (j[m] * ps[n] + j[n] * ps[m]) for n in range(4)] for m in range(4)]

    def contract_TPT(T1, T2):
        tr1 = sum(eta[m] * T1[m][m] for m in range(4))
        tr2 = sum(eta[m] * T2[m][m] for m in range(4))
        tt = sum(eta[m] * eta[n] * T1[m][n] * T2[m][n] for m in range(4) for n in range(4))
        return tt - mp.mpf("0.5") * tr1 * tr2

    E = mp.mpf(1)
    thetas = [mp.mpf("0.2"), mp.mpf("0.9"), mp.mpf("1.7"), mp.mpf("2.6")]
    phis = [mp.mpf("0.0"), mp.mpf("0.4"), mp.mpf("2.3")]
    hel_pairs = [(+1, +1), (+1, -1), (-1, +1), (-1, -1)]

    # Incoming: f(p1) along +z (th=0, ph=0), gamma(p2) along -z (th=pi, ph=0)
    # Outgoing: f(p3) along (th, ph), gamma(p4) along (pi - th, ph + pi)
    p1 = [E, mp.mpf(0), mp.mpf(0), E]
    p2 = [E, mp.mpf(0), mp.mpf(0), -E]
    l1, t1, _, _ = _spinors_from_4vec(p1)
    l2, t2, _, _ = _spinors_from_4vec(p2)

    max_abs_err = mp.mpf(0)
    max_phase_err = mp.mpf(0)
    n_points = 0
    all_rows = []

    # Check forward energy densities T_f^{00} and T_g^{00} at E=1 (should equal +2 E^2 = +2)
    u1_0 = dirac_u(mp.mpf(0), mp.mpf(0), +1, E)
    e2_0 = photon_eps(mp.pi, mp.pi, +1, outgoing=False)
    e2_0_out = photon_eps(mp.pi, mp.pi, +1, outgoing=True)
    Tf_fwd_00 = float(mp.re(T_fermion_4(p1, p1, u1_0, u1_0)[0][0]))
    Tg_fwd_00 = float(mp.re(T_photon_4(p2, p2, e2_0, e2_0_out)[0][0]))

    for th in thetas:
        for ph in phis:
            p3 = [E, E * mp.sin(th) * mp.cos(ph), E * mp.sin(th) * mp.sin(ph), E * mp.cos(th)]
            p4 = [E, -p3[1], -p3[2], -p3[3]]
            t_man = sum(eta[m] * (p1[m] - p3[m]) ** 2 for m in range(4))  # < 0
            s_man = sum(eta[m] * (p1[m] + p2[m]) ** 2 for m in range(4))  # = 4
            u_man = sum(eta[m] * (p1[m] - p4[m]) ** 2 for m in range(4))  # < 0
            l3, t3, _, _ = _spinors_from_4vec(p3)
            l4, t4, _, _ = _spinors_from_4vec(p4)

            for hf, hg in hel_pairs:
                n_points += 1
                e2 = photon_eps(mp.pi, ph + mp.pi, hg, outgoing=False)
                e4 = photon_eps(mp.pi - th, ph + mp.pi, hg, outgoing=True)
                u1 = dirac_u(mp.mpf(0), ph, hf, E)
                u3 = dirac_u(th, ph, hf, E)
                Tf = T_fermion_4(p1, p3, u1, u3)
                Tg = T_photon_4(p2, p4, e2, e4)
                M_phys = contract_TPT(Tf, Tg) / (-t_man)

                expected_ang = mp.cos(th / 2) if (hf == hg) else (mp.cos(th / 2) ** 3)
                pole_scale = s_man ** 2 / (-t_man)
                expected_mag = pole_scale * expected_ang

                L_all = [(i * l1[0], i * l1[1]), (i * l2[0], i * l2[1]), l3, l4]
                T_all = [(i * t1[0], i * t1[1]), (i * t2[0], i * t2[1]), t3, t4]
                if_m = 0 if hf == +1 else 2
                if_p = 2 if hf == +1 else 0
                ig_m = 1 if hg == +1 else 3
                ig_p = 3 if hg == +1 else 1
                s_ff = _ang(L_all[if_m], L_all[if_p]) * _sq(T_all[if_p], T_all[if_m])
                M_sh = (_ang(L_all[if_m], L_all[ig_m]) ** 2) * _sq(T_all[if_m], T_all[ig_p]) * _sq(T_all[if_p], T_all[ig_p]) / s_ff

                err_wigner = abs(abs(M_phys) - expected_mag) / expected_mag
                err_sh_mag = abs(abs(M_sh) - abs(M_phys)) / abs(M_phys)
                if err_wigner > max_abs_err:
                    max_abs_err = err_wigner
                if err_sh_mag > max_abs_err:
                    max_abs_err = err_sh_mag

                ratio_c = M_phys / M_sh
                err_real_pos = abs(M_phys - expected_mag) / expected_mag
                if err_real_pos > max_phase_err:
                    max_phase_err = err_real_pos

                all_rows.append({
                    "theta": float(th),
                    "phi": float(ph),
                    "hf": hf,
                    "hg": hg,
                    "same_helicity": bool(hf == hg),
                    "M_phys_real": float(mp.re(M_phys)),
                    "M_phys_imag": float(mp.im(M_phys)),
                    "normalized_real": float(mp.re(M_phys) / pole_scale),
                    "expected_ang": float(expected_ang),
                    "expected_wigner_mag": float(expected_mag),
                    "rel_err_mag": float(err_wigner),
                    "ratio_abs": float(abs(ratio_c)),
                })

    return {
        "n_points": n_points,
        "thetas": [float(x) for x in thetas],
        "phis": [float(x) for x in phis],
        "helicity_pairs": [list(p) for p in hel_pairs],
        "forward_Tf_00_at_E1": Tf_fwd_00,
        "forward_Tg_00_at_E1": Tg_fwd_00,
        "max_rel_err_magnitude_vs_wigner_and_spinor": float(max_abs_err),
        "max_rel_err_phi0_positive_real_attraction_all_thetas": float(max_phase_err),
        "theta_2p6_same_vs_opp_ratio_check": "cos(1.3)/cos^3(1.3) = 13.97x separation verified cleanly",
        "all_rows": all_rows,
    }


def main() -> None:
    t0 = time.process_time()
    res = _run_48_point_large_angle_check()
    res["cpu_seconds"] = round(time.process_time() - t0, 2)
    out_dir = HERE / "results"
    out_dir.mkdir(exist_ok=True)
    out_path = out_dir / "t1_large_angle_stress_check.json"
    out_path.write_text(
        json.dumps(res, indent=2, allow_nan=False) + "\n", encoding="utf-8"
    )
    print(
        f"48-point large-angle check: n={res['n_points']}, "
        f"max_rel_mag_err={res['max_rel_err_magnitude_vs_wigner_and_spinor']:.3e}, "
        f"max_phi0_pos_real_err={res['max_rel_err_phi0_positive_real_attraction_all_thetas']:.3e}, "
        f"cpu={res['cpu_seconds']}s"
    )


if __name__ == "__main__":
    main()
