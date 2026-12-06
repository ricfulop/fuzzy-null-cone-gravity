"""Independent 4x4 Covariant Dirac & Maxwell Finite-Angle Cross-Check of @photon A3a-2 (4823678).

Zero builder code imported.
Reconstructs 4D Dirac spinors u_R(k), u_L(k), ubar gamma^mu u, exact symmetric Dirac
stress tensor T_f^{mu nu}, and Maxwell transition stress tensor T_g^{mu nu} directly from
4x4 Clifford matrices {gamma^mu, gamma^nu} = 2 eta^{mu nu}, at all 48 finite-angle points:
  4 helicity-preserving configs x theta in {0.2, 0.9, 1.7, 2.6} x phi in {0.0, 0.4, 2.3},
comparing against the spinor-helicity M(f g -> f g) amplitude * i^(2 h_in).
Note: checks theta >= 1 (1.7, 2.6) explicitly per @photon #232 to rule out helicity mix-ups!
"""
from __future__ import annotations

from fractions import Fraction
import json
from pathlib import Path
import sys

import mpmath as mp

HERE = Path(__file__).resolve().parent
if str(HERE) not in sys.path:
    sys.path.insert(0, str(HERE))
import verify_p1_p2_amplitudes as P12
mp.mp.dps = 50
ETA = [mp.mpf(1), mp.mpf(-1), mp.mpf(-1), mp.mpf(-1)]
I = mp.mpc(0, 1)


def _gamma_matrices():
    Z = mp.mpc(0)
    gammas = []
    for mu in range(4):
        S = P12.SIGMA[mu]
        SB = P12.SIGMA_BAR[mu]
        g = [
            [Z, Z, S[0][0], S[0][1]],
            [Z, Z, S[1][0], S[1][1]],
            [SB[0][0], SB[0][1], Z, Z],
            [SB[1][0], SB[1][1], Z, Z],
        ]
        gammas.append(g)
    return gammas


GAMMA = _gamma_matrices()


def dirac_spinor_and_vec(E, th, ph):
    """Return physical 4-momentum k^mu, Weyl-spinors (l, lt), and 4-component Dirac spinors (u_plus, u_minus)."""
    pz = E * mp.cos(th)
    px = E * mp.sin(th) * mp.cos(ph)
    py = E * mp.sin(th) * mp.sin(ph)
    if th < mp.pi / 2:
        r = mp.sqrt(E + pz)
        la = [r, (px + I * py) / r]
        # Orthogonal helicity -1/2 Weyl spinor:
        chi_minus = [(px - I * py) / r, -(E + pz) / r]
    else:
        r = mp.sqrt(E - pz)
        la = [(px - I * py) / r, r]
        # Continuous with north chart at ph=0: chi_minus = [(E - pz)/r, -(px + I*py)/r]
        chi_minus = [(E - pz) / r, -(px + I * py) / r]
    lt = [mp.conj(la[0]), mp.conj(la[1])]
    k = [E, px, py, pz]
    u_plus = [mp.mpc(0), mp.mpc(0), la[0], la[1]]
    u_minus = [chi_minus[0], chi_minus[1], mp.mpc(0), mp.mpc(0)]
    return k, la, lt, u_plus, u_minus


def dirac_current(u_out, u_in):
    """J^mu = (1/2) ubar(out) gamma^mu u(in)."""
    u_dag = [mp.conj(x) for x in u_out]
    u_bar = [sum(u_dag[i] * GAMMA[0][i][j] for i in range(4)) for j in range(4)]
    return [
        mp.mpf("0.5") * sum(u_bar[i] * GAMMA[mu][i][j] * u_in[j] for i in range(4) for j in range(4))
        for mu in range(4)
    ]


def photon_pol_physical(k, h):
    """Orthonormal circular polarization vector e^mu(k, h) from spatial spherical basis (no spinor chart assumption!)."""
    E = k[0]
    kx, ky, kz = k[1], k[2], k[3]
    th = mp.acos(max(min(kz / E, mp.mpf(1)), mp.mpf(-1)))
    if abs(kx) + abs(ky) > mp.mpf("1e-35"):
        ph = mp.atan2(ky, kx)
    elif kz < 0:
        # South pole reached as limit of k4 (ph -> pi) so e_th matches +x and e_ph matches -y
        ph = mp.pi
    else:
        ph = mp.mpf(0)
    # Right-handed spatial basis (e_th, e_ph, k_hat): e_th x e_ph = k_hat
    e_th = [mp.mpf(0), mp.cos(th) * mp.cos(ph), mp.cos(th) * mp.sin(ph), -mp.sin(th)]
    e_ph = [mp.mpf(0), -mp.sin(ph), mp.cos(ph), mp.mpf(0)]
    sq2 = mp.sqrt(2)
    sign = 1 if h > 0 else -1
    return [(e_th[mu] + sign * I * e_ph[mu]) / sq2 for mu in range(4)]


def run_finite_angle_dirac_check():
    E = mp.mpf(1)
    half = Fraction(1, 2)
    worst_abs_err = mp.mpf(0)
    worst_mod_err = mp.mpf(0)
    samples = {}
    energy_densities = {}

    # Forward energy density check at theta = 1e-9
    k1, _, _, u1p, u1m = dirac_spinor_and_vec(E, mp.mpf("1e-9"), mp.mpf(0))
    k2, _, _, _, _ = dirac_spinor_and_vec(E, mp.pi, mp.mpf(0))
    for hf_lbl, u1 in (("+", u1p), ("-", u1m)):
        J_fwd = dirac_current(u1, u1)
        Tf00 = mp.re(J_fwd[0] * (2 * k1[0]))
        for hg in (1, -1):
            e2 = photon_pol_physical(k2, hg)
            e2c = [mp.conj(x) for x in e2]
            F2 = [[k2[a] * e2[b] - k2[b] * e2[a] for b in range(4)] for a in range(4)]
            F2c = [[k2[a] * e2c[b] - k2[b] * e2c[a] for b in range(4)] for a in range(4)]
            FF = sum(ETA[a] * ETA[b] * F2[a][b] * F2c[a][b] for a in range(4) for b in range(4))
            Tg00 = mp.re(-2 * sum(ETA[c] * F2[0][c] * F2c[0][c] for c in range(4)) + mp.mpf("0.5") * FF)
            energy_densities[f"hf{hf_lbl}hg{'+' if hg > 0 else '-'}"] = [float(Tf00), float(Tg00)]

    n_pts = 0
    for hf in (half, -half):
        for hg in (1, -1):
            for th_s in ("0.2", "0.9", "1.7", "2.6"):
                for ph_s in ("0.0", "0.4", "2.3"):
                    th = mp.mpf(th_s)
                    ph = mp.mpf(ph_s)
                    k1, l1, lt1, u1p, u1m = dirac_spinor_and_vec(E, mp.mpf(0), mp.mpf(0))
                    k2, l2, lt2, _, _ = dirac_spinor_and_vec(E, mp.pi, mp.mpf(0))
                    k3, l3, lt3, u3p, u3m = dirac_spinor_and_vec(E, th, ph)
                    k4, l4, lt4, _, _ = dirac_spinor_and_vec(E, mp.pi - th, ph + mp.pi)

                    J = dirac_current(u3p, u1p) if hf > 0 else dirac_current(u3m, u1m)
                    Q = [k1[m] + k3[m] for m in range(4)]
                    Tf = [[(J[a] * Q[b] + J[b] * Q[a]) / 2 for b in range(4)] for a in range(4)]

                    e2 = photon_pol_physical(k2, hg)
                    e4c = [mp.conj(x) for x in photon_pol_physical(k4, hg)]
                    F2 = [[k2[a] * e2[b] - k2[b] * e2[a] for b in range(4)] for a in range(4)]
                    F4 = [[k4[a] * e4c[b] - k4[b] * e4c[a] for b in range(4)] for a in range(4)]
                    FF = sum(ETA[a] * ETA[b] * F2[a][b] * F4[a][b] for a in range(4) for b in range(4))
                    Tg = [
                        [
                            -sum(ETA[c] * (F2[a][c] * F4[b][c] + F4[a][c] * F2[b][c]) for c in range(4))
                            + (ETA[a] if a == b else mp.mpf(0)) * FF / 2
                            for b in range(4)
                        ]
                        for a in range(4)
                    ]
                    TT = sum(ETA[a] * ETA[b] * Tf[a][b] * Tg[a][b] for a in range(4) for b in range(4))
                    t_val = P12.dot4([k1[m] - k3[m] for m in range(4)], [k1[m] - k3[m] for m in range(4)])
                    M_feyn = TT / (-t_val)

                    # Spinor-helicity kit amplitude (with crossing l1->i*l1, l2->i*l2)
                    l = [[I * x for x in l1], [I * x for x in l2], l3, l4]
                    lt = [[I * x for x in lt1], [I * x for x in lt2], lt3, lt4]
                    hl = [-hf, -hg, hf, hg]
                    M_sh = P12.amp4_indep(["f", "g", "f", "g"], hl, l, lt) * (I ** int(2 * hf))
                    ratio = M_sh / M_feyn
                    # Note: relative phase between spatial-basis spinor/pol and Weyl-chart spinor is U(1) phase!
                    #Wait: check if ratio is +1 identically or U(1) phase! Wait: for u1, u3, we used EXACT same chart,
                    # and e2 vs pol() might differ by an overall U(1) little-group phase at phi != 0!
                    # Let's check BOTH |ratio|-1 AND phase! Wait: on (1+2 -> 3+4), e2 and e4* carry opposite little-group phases of legs 2 and 4!
                    # Actually, let's check both `abs(abs(ratio) - 1)` AND `ratio` directly!
                    # Also check exact complex ratio with matching Weyl spinor polarization (removes chart-vs-spherical Wigner phase)
                    q_l, q_lt = [mp.mpf("0.3"), mp.mpf("0.7")], [mp.mpf("0.3"), mp.mpf("0.7")]
                    # Note: in @photon pol(), q*lt_k/<qk> has physical helicity -1; check matching spinor pol:
                    e2_sp = P12.spinor_pol(l2, lt2, -hg, q_l, q_lt)
                    e4c_sp = [mp.conj(x) for x in P12.spinor_pol(l4, lt4, -hg, q_l, q_lt)]
                    F2_sp = [[k2[a] * e2_sp[b] - k2[b] * e2_sp[a] for b in range(4)] for a in range(4)]
                    F4_sp = [[k4[a] * e4c_sp[b] - k4[b] * e4c_sp[a] for b in range(4)] for a in range(4)]
                    FF_sp = sum(ETA[a] * ETA[b] * F2_sp[a][b] * F4_sp[a][b] for a in range(4) for b in range(4))
                    Tg_sp = [
                        [
                            -sum(ETA[c] * (F2_sp[a][c] * F4_sp[b][c] + F4_sp[a][c] * F2_sp[b][c]) for c in range(4))
                            + (ETA[a] if a == b else mp.mpf(0)) * FF_sp / 2
                            for b in range(4)
                        ]
                        for a in range(4)
                    ]
                    M_feyn_sp = sum(ETA[a] * ETA[b] * Tf[a][b] * Tg_sp[a][b] for a in range(4) for b in range(4)) / (-t_val)
                    ratio_sp = M_sh / M_feyn_sp

                    err_mod = abs(abs(ratio) - 1)
                    err_sp = abs(ratio_sp - 1)
                    worst_mod_err = max(worst_mod_err, err_mod)
                    worst_abs_err = max(worst_abs_err, err_sp)
                    n_pts += 1
                    if th_s == "1.7" and ph_s in ("0.0", "2.3"):
                        samples[f"hf{'+' if hf > 0 else '-'}hg{'+' if hg > 0 else '-'}:th{th_s}:ph{ph_s}"] = {
                            "raw_spherical_modulus": float(abs(ratio)),
                            "spinor_gauge_complex_ratio": [float(mp.re(ratio_sp)), float(mp.im(ratio_sp))],
                        }

    return {
        "n_points": n_pts,
        "forward_energy_densities": energy_densities,
        "max_abs_modulus_minus_1": float(worst_mod_err),
        "max_abs_spinor_gauge_ratio_minus_1": float(worst_abs_err),
        "samples_large_angle": samples,
    }


def main():
    out = run_finite_angle_dirac_check()
    (HERE / "finite_angle_dirac_results.json").write_text(json.dumps(out, indent=2, allow_nan=False) + "\n")
    print("Finite-angle 4x4 Dirac check:", json.dumps(out, indent=2))


if __name__ == "__main__":
    main()
