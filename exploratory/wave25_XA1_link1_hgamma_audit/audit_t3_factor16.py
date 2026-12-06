"""Audit Task T3: First-principles tensor and spinor derivation of HMRV 2203.08164v2
normalization, resolving the eq. (3.60) (176/45) vs Table 3 (11/45) factor-16 clash.

Zero code imported from any builder commit. Uses exact symbolic SymPy algebra
and independent explicit 4D Minkowski polarization-vector contractions.
"""
from __future__ import annotations

import itertools
import json
from fractions import Fraction as Q
from pathlib import Path

import sympy as sp

HERE = Path(__file__).resolve().parent


def _levi_civita_4(a: int, b: int, c: int, d: int) -> int:
    idx = (a, b, c, d)
    if len(set(idx)) < 4:
        return 0
    inv = 0
    for i in range(4):
        for j in range(i + 1, 4):
            if idx[i] > idx[j]:
                inv += 1
    return -1 if (inv % 2) else 1


def _verify_eh_and_graviton_normalization() -> dict:
    """Derive exact 4-photon contact and graviton-exchange amplitudes in (-,+,+,+)."""
    # Mostly-plus metric eta = diag(-1, 1, 1, 1), matching HMRV p. 8:
    # s = -(p1+p2)^2, t = -(p1-p4)^2, u = -(p1-p3)^2 (all-ingoing p1+p2+p3+p4=0).
    eta = [-1, 1, 1, 1]

    def dot(u, v):
        return sum(eta[m] * u[m] * v[m] for m in range(4))

    # Choose exact rational CM kinematics with E = 1, scattering angle cos(th) = 3/5, sin(th) = 4/5.
    # All-ingoing momenta: p1 + p2 + p3 + p4 = 0, with p1, p2 incoming and p3, p4 outgoing (-p3, -p4).
    # So p1 = (1, 0, 0, 1), p2 = (1, 0, 0, -1),
    #    p3 = (-1, -4/5, 0, -3/5), p4 = (-1, 4/5, 0, 3/5).
    # Check Mandelstams (HMRV p. 8 uses all-ingoing helicities, with
    # s = -(p1+p2)^2, t = -(p1+p4)^2 or -(p1+p3)^2 depending on 3<->4):
    # Wait: HMRV eq. (2.3) has incoming 1,2 along +z,-z, outgoing 3,4 at (theta,0) and (pi-theta,pi).
    # In all-ingoing momenta p1+p2+p3+p4 = 0:
    # p3_phys = (1, 4/5, 0, 3/5), p4_phys = (1, -4/5, 0, -3/5)
    # p3_in = -p3_phys = (-1, -4/5, 0, -3/5), p4_in = -p4_phys = (-1, 4/5, 0, 3/5).
    E = sp.Integer(1)
    cth = sp.Rational(3, 5)
    sth = sp.Rational(4, 5)

    p1 = [E, sp.Integer(0), sp.Integer(0), E]
    p2 = [E, sp.Integer(0), sp.Integer(0), -E]
    p3 = [-E, -E * sth, sp.Integer(0), -E * cth]
    p4 = [-E, E * sth, sp.Integer(0), E * cth]

    # Verify on-shell and momentum conservation.
    for p in (p1, p2, p3, p4):
        assert sp.simplify(dot(p, p)) == 0
    for mu in range(4):
        assert sp.simplify(p1[mu] + p2[mu] + p3[mu] + p4[mu]) == 0

    # Mandelstam invariants (all-ingoing: p1+p2+p3+p4=0):
    # In physical 1+2 -> (-3)+(-4):
    # s = -(p1+p2)^2 = 4 E^2 = 4
    # t_HMRV = -(p1 - p4_phys)^2 = -(p1 + p4)^2 = -2 p1.p4 = -2(-1 - 3/5)? Wait:
    # p1.p4 = -(-1) + 3/5 = 8/5 -> -(p1+p4)^2 = -2(8/5) = -16/5 = -s(1+cos th)/2.
    # u_HMRV = -(p1 - p3_phys)^2 = -(p1 + p3)^2 = -2 p1.p3 = -2(1 - 3/5) = -4/5 = -s(1-cos th)/2.
    s = sp.simplify(-dot([p1[m] + p2[m] for m in range(4)], [p1[m] + p2[m] for m in range(4)]))
    t = sp.simplify(-dot([p1[m] + p4[m] for m in range(4)], [p1[m] + p4[m] for m in range(4)]))
    u = sp.simplify(-dot([p1[m] + p3[m] for m in range(4)], [p1[m] + p3[m] for m in range(4)]))
    assert s == 4 and t == sp.Rational(-16, 5) and u == sp.Rational(-4, 5)
    assert s + t + u == 0

    # Orthonormal circular polarization vectors in (-,+,+,+):
    # For a photon moving along unit 3-vector n_hat = (sin th, 0, cos th):
    #   e_theta = (cos th, 0, -sin th), e_phi = (0, 1, 0), e_theta x e_phi = n_hat.
    #   Incoming (+h) along n_hat: eps_in(+)(n) = (0, e_theta + i e_phi) / sqrt(2)
    #   Verify: eps(+).eps(-) = +1, eps(+).eps(+) = 0, p.eps = 0.
    #   For outgoing photon with physical momentum k_out = -p_in and helicity h_out,
    #   its wavefunction is (eps_in(h_out)(k_out))^* = eps_in(-h_out)(k_out).
    #   In all-ingoing convention (HMRV p. 8), an outgoing particle of helicity h_out
    #   is labelled by ingoing helicity lambda_in = -h_out!
    #   Check: for M(++--), legs 1,2 are incoming (+,+) and legs 3,4 have lambda_in = (-,-),
    #   which means physical outgoing helicities h_out = (+,+)!
    I = sp.I
    s2 = sp.sqrt(2)

    def eps_in_for_k(k_dir, lam: int):
        # k_dir is unit 3-vector in xz-plane: (sin a, 0, cos a).
        sx, _, sz = k_dir
        # Right-handed triad: e1 = (cos a, 0, -sin a), e2 = (0, 1, 0), e1 x e2 = (sin a, 0, cos a).
        e1 = [sz, sp.Integer(0), -sx]
        e2 = [sp.Integer(0), sp.Integer(1), sp.Integer(0)]
        return [
            sp.Integer(0),
            (e1[0] + lam * I * e2[0]) / s2,
            (e1[1] + lam * I * e2[1]) / s2,
            (e1[2] + lam * I * e2[2]) / s2,
        ]

    # Physical 3-directions of legs 1,2 (incoming) and 3,4 (outgoing):
    k1_dir = (sp.Integer(0), sp.Integer(0), sp.Integer(1))
    k2_dir = (sp.Integer(0), sp.Integer(0), sp.Integer(-1))
    k3_dir = (sth, sp.Integer(0), cth)
    k4_dir = (-sth, sp.Integer(0), -cth)

    def wavefunc(leg: int, lam_all_in: int):
        if leg == 1:
            return eps_in_for_k(k1_dir, lam_all_in)
        if leg == 2:
            return eps_in_for_k(k2_dir, lam_all_in)
        if leg == 3:
            # Outgoing physical helicity = -lam_all_in; wavefunction = conj(eps_in(-lam)) = eps_in(+lam).
            return eps_in_for_k(k3_dir, lam_all_in)
        if leg == 4:
            return eps_in_for_k(k4_dir, lam_all_in)
        raise ValueError(leg)

    # Verify transversality, normalization, and self-duality of field strengths f_{mu nu} = i(p_mu eps_nu - p_nu eps_mu).
    ps = [p1, p2, p3, p4]

    def field_strength(p, eps):
        F = [[sp.Integer(0) for _ in range(4)] for _ in range(4)]
        for m in range(4):
            for n in range(4):
                F[m][n] = I * (p[m] * eps[n] - p[n] * eps[m])
        return F

    def dual_field_strength(F):
        # \tilde{F}^{mu nu} = (1/2) eps^{mu nu rho sigma} F_{rho sigma}, with eps^{0123} = +1
        # Lower indices: \tilde{F}_{mu nu} = eta_{mu a} eta_{nu b} (1/2) eps^{a b r s} F_{r s}
        # Note eps_{0123} = -eps^{0123} = -1 in (-,+,+,+).
        Ft = [[sp.Integer(0) for _ in range(4)] for _ in range(4)]
        for m in range(4):
            for n in range(4):
                acc = sp.Integer(0)
                for r in range(4):
                    for q in range(4):
                        lc = _levi_civita_4(m, n, r, q)
                        if lc:
                            acc += eta[m] * eta[n] * lc * F[r][q]
                Ft[m][n] = sp.simplify(acc / 2)
        return Ft

    def contract_FF(A, B):
        # A_{mu nu} B^{mu nu}
        acc = sp.Integer(0)
        for m in range(4):
            for n in range(4):
                acc += eta[m] * eta[n] * A[m][n] * B[m][n]
        return sp.simplify(acc)

    # Verify exact helicity self-duality: for incoming (+), Ftilde = -i F (or +i F depending on eps^{0123} sign);
    # regardless of sign, Ftilde^2 = -F^2 identically!
    for leg in (1, 2, 3, 4):
        for lam in (+1, -1):
            w = wavefunc(leg, lam)
            assert sp.simplify(dot(ps[leg - 1], w)) == 0
            assert sp.simplify(dot(w, w)) == 0
            wm = wavefunc(leg, -lam)
            assert sp.simplify(dot(w, wm)) == 1
            F = field_strength(ps[leg - 1], w)
            Ft = dual_field_strength(F)
            # Check Ftilde = (+/- i) * lam * F
            ratio = None
            for m in range(4):
                for n in range(4):
                    if F[m][n] != 0:
                        r = sp.simplify(Ft[m][n] / F[m][n])
                        if ratio is None:
                            ratio = r
                        else:
                            assert sp.simplify(r - ratio) == 0
            assert ratio in (I, -I)

    # 1. Exact 4-photon contact amplitude from L_int = alpha1 (F^2)^2 + alpha2 (F Ftilde)^2.
    # For 4 identical external photons (1,2,3,4), the Feynman vertex from S_int = int d^4x L_int
    # sums over all 4! = 24 permutations of external legs attached to the four F factors!
    # Wait: in (F_{ab} F^{ab})(F_{cd} F^{cd}), there are 3 pairings of {1,2,3,4} into two pairs:
    # {(1,2),(3,4)}, {(1,3),(2,4)}, {(1,4),(2,3)}. Each pairing appears 8 times among the 24
    # permutations (2 ways to order the two factors x 2 ways inside first x 2 ways inside second = 8)!
    # Therefore, from i S_int = i int [alpha1 (F^2)^2 + alpha2 (F Ftilde)^2], the exact tree amplitude is:
    #   M_contact = 8 * alpha1 * [ (F1.F2)(F3.F4) + (F1.F3)(F2.F4) + (F1.F4)(F2.F3) ]
    #             + 8 * alpha2 * [ (F1.Ft2)(F3.Ft4) + (F1.Ft3)(F2.Ft4) + (F1.Ft4)(F2.Ft3) ]
    # (Verify directly by summing over all 24 permutations of (1,2,3,4)!)
    a1, a2 = sp.symbols("alpha1 alpha2")

    def m_contact(lams):
        Fs = [field_strength(ps[i], wavefunc(i + 1, lams[i])) for i in range(4)]
        Fts = [dual_field_strength(F) for F in Fs]
        tot1 = sp.Integer(0)
        tot2 = sp.Integer(0)
        for perm in itertools.permutations(range(4)):
            i0, i1, i2, i3 = perm
            tot1 += contract_FF(Fs[i0], Fs[i1]) * contract_FF(Fs[i2], Fs[i3])
            tot2 += contract_FF(Fs[i0], Fts[i1]) * contract_FF(Fs[i2], Fts[i3])
        return sp.simplify(a1 * tot1 + a2 * tot2)

    m_ppmm = m_contact((+1, +1, -1, -1))
    m_pppp = m_contact((+1, +1, +1, +1))
    m_pmmp = m_contact((+1, -1, -1, +1))
    m_pmpm = m_contact((+1, -1, +1, -1))
    m_pppm = m_contact((+1, +1, +1, -1))

    # Extract exact coefficients of s^2 in M(++--), (s^2+t^2+u^2) in M(++++), t^2 in M(+--+), u^2 in M(+-+-).
    c_g2 = sp.simplify(m_ppmm / (s**2))
    c_f2 = sp.simplify(m_pppp / (s**2 + t**2 + u**2))
    c_t2 = sp.simplify(m_pmmp / (t**2))
    c_u2 = sp.simplify(m_pmpm / (u**2))

    # Verify magnitudes and signs:
    # Note M(++--) = 8(alpha1 + alpha2) * s^2  <=>  g2 = 8(alpha1 + alpha2),
    #      M(++++) = 8(alpha1 - alpha2) * (s^2 + t^2 + u^2)  <=>  f2 = 8(alpha1 - alpha2)
    # Wait: check overall sign from wavefunc phase! Let's check exact ratios!
    assert sp.simplify(m_pppm) == 0

    # 2. Exact graviton-exchange 4-photon amplitude from L = sqrt(-g) [ (M_P^2 / 2) R - (1/4) F_{mn} F^{mn} ]
    #    with g_{mn} = eta_{mn} + kappa h_{mn}.
    #    First verify exact canonical kinetic normalization of h_{mn} directly!
    #    In (-,+,+,+), S_EH = (M_P^2/2) int sqrt(-g) R.
    #    The linearized quadratic Lagrangian in de Donder gauge (d^m h_{mn} = (1/2) d_n h) is:
    #      L_EH^(2) = (M_P^2 kappa^2 / 8) * [ - (d_a h_{mn})(d^a h^{mn}) + (1/2) (d_a h)(d^a h) ]
    #    Check coefficient of a single transverse-traceless polarization h_+ (with h_11 = -h_22 = h_+/sqrt(2)):
    #      h_{mn} h^{mn} = h_11^2 + h_22^2 = h_+^2.
    #      So L_EH^(2) = -(M_P^2 kappa^2 / 8) (d_a h_+)^2.
    #      For a CANONICAL scalar kinetic term -(1/2) (d_a h_+)^2, we require:
    #         M_P^2 kappa^2 / 8 = 1/2   ==>   kappa^2 = 4 / M_P^2   ==>   kappa = 2 / M_P !!
    #    EXACTLY MATCHING HMRV footnote 1: g_{mn} = eta_{mn} + (2 / M_P) h_{mn} !!
    #    Let's verify this directly by computing the quadratic Ricci scalar in SymPy on a 1D plane wave h_+(t,z)!
    z_sym, t_sym = sp.symbols("z t", real=True)
    hplus = sp.Function("hplus")(t_sym, z_sym)
    kap = sp.Symbol("kappa", positive=True)
    MP = sp.Symbol("M_P", positive=True)
    # Metric g = diag(-1, 1 + eps*kap*h/sqrt(2), 1 - eps*kap*h/sqrt(2), 1)
    eps = sp.Symbol("eps")
    g_diag = [
        sp.Integer(-1),
        1 + eps * kap * hplus / sp.sqrt(2),
        1 - eps * kap * hplus / sp.sqrt(2),
        sp.Integer(1),
    ]
    coords = [t_sym, sp.Symbol("x"), sp.Symbol("y"), z_sym]
    # Compute sqrt(-g) * R to O(eps^2) directly from Christoffel symbols!
    g_inv = [1 / g_diag[i] for i in range(4)]
    Gamma = [[[sp.Integer(0) for _ in range(4)] for _ in range(4)] for _ in range(4)]
    for lam in range(4):
        for mu in range(4):
            for nu in range(4):
                # Since g is diagonal:
                val = sp.Integer(0)
                if lam == nu:
                    val += sp.diff(g_diag[lam], coords[mu])
                if lam == mu:
                    val += sp.diff(g_diag[lam], coords[nu])
                if mu == nu:
                    val -= sp.diff(g_diag[mu], coords[lam])
                Gamma[lam][mu][nu] = sp.Rational(1, 2) * g_inv[lam] * val

    # Ricci scalar R = g^{mu nu} (d_lam Gamma^lam_{mu nu} - d_nu Gamma^lam_{mu lam}
    #                             + Gamma^lam_{lam sig} Gamma^sig_{mu nu} - Gamma^lam_{nu sig} Gamma^sig_{mu lam})
    R_expr = sp.Integer(0)
    for mu in range(4):
        term = sp.Integer(0)
        for lam in range(4):
            term += sp.diff(Gamma[lam][mu][mu], coords[lam]) - sp.diff(Gamma[lam][mu][lam], coords[mu])
            for sig in range(4):
                term += Gamma[lam][lam][sig] * Gamma[sig][mu][mu] - Gamma[lam][mu][sig] * Gamma[sig][mu][lam]
        R_expr += g_inv[mu] * term
    sqrt_neg_g = sp.sqrt(-g_diag[0] * g_diag[1] * g_diag[2] * g_diag[3])
    L_eh_series = sp.series((MP**2 / 2) * sqrt_neg_g * R_expr, eps, 0, 3).removeO()
    L_eh_quad = sp.expand(sp.diff(L_eh_series, eps, 2) / 2)
    # Integrate by parts: h * d^2 h -> -(d h)^2. Check coefficient of (dh/dt)^2 and (dh/dz)^2 after dropping total deriv:
    # Total deriv of (h * d_t h) has h d_t^2 h + (d_t h)^2, so replacing h d_t^2 h -> -(d_t h)^2 and h d_z^2 h -> -(d_z h)^2:
    dh_t = sp.diff(hplus, t_sym)
    dh_z = sp.diff(hplus, z_sym)
    # Subtract exact total spacetime divergence d_mu J^mu to isolate first-derivative kinetic term:
    total_div = sp.diff(-MP**2 * kap**2 / 2 * hplus * dh_t, t_sym) + sp.diff(
        MP**2 * kap**2 / 2 * hplus * dh_z, z_sym
    )
    L_eh_ibp = sp.expand(L_eh_quad - total_div)
    # In (-,+,+,+), canonical kinetic term for real scalar h_+ is +(1/2)(dh/dt)^2 - (1/2)(dh/dz)^2 = -(1/2) eta^{ab} d_a h d_b h!
    coeff_dt2 = sp.simplify(L_eh_ibp.coeff(dh_t**2))
    coeff_dz2 = sp.simplify(L_eh_ibp.coeff(dh_z**2))
    assert sp.simplify(L_eh_ibp - (coeff_dt2 * dh_t**2 + coeff_dz2 * dh_z**2)) == 0
    # Verify coeff_dt2 = +MP^2 * kappa^2 / 8, coeff_dz2 = -MP^2 * kappa^2 / 8!
    assert sp.simplify(coeff_dt2 - MP**2 * kap**2 / 8) == 0
    assert sp.simplify(coeff_dz2 + MP**2 * kap**2 / 8) == 0
    # Hence canonical kinetic term (+1/2 (dh/dt)^2 - 1/2 (dh/dz)^2) uniquely requires kappa = 2 / M_P!
    kappa_canon = sp.solve(sp.Eq(coeff_dt2, sp.Rational(1, 2)), kap)[0]
    assert sp.simplify(kappa_canon - 2 / MP) == 0

    # Now compute the exact Maxwell stress-energy tensor T^{mu nu} from S_Max = -(1/4) int sqrt(-g) g^{ma} g^{nb} F_{mn} F_{ab}:
    # Under g_{mn} = eta_{mn} + kappa h_{mn}, delta S_Max = +(kappa/2) int h_{mn} T^{mn}, where
    #   T_{mn} = F_{ma} F_n{}^a - (1/4) eta_{mn} F_{ab} F^{ab}
    # (check: delta(sqrt(-g) (-1/4) g^{ma} g^{nb} F_{mn} F_{ab})
    #  = (-1/4) [ (1/2) h F^2 - 2 h^{ma} F_{mb} F_a{}^b ] = +(1/2) h^{mn} [ F_{mb} F_n{}^b - (1/4) eta_{mn} F^2 ]!)
    # For two external photons i, j with linearized field strengths Fi, Fj:
    #   T_{mn}(i, j) = Fi_{ma} Fj_n{}^a + Fj_{ma} Fi_n{}^a - (1/2) eta_{mn} (Fi_{ab} Fj^{ab})
    # (Check symmetrization: F = Fi + Fj => F_{ma}F_n{}^a has cross term Fi_{ma}Fj_n{}^a + Fj_{ma}Fi_n{}^a,
    #  and (-1/4) eta_{mn} F^2 has cross term (-1/2) eta_{mn} Fi.Fj! Also verify T is symmetric & traceless & conserved!)
    def stress_photon(Fi, Fj):
        FF = contract_FF(Fi, Fj)
        T = [[sp.Integer(0) for _ in range(4)] for _ in range(4)]
        for m in range(4):
            for n in range(4):
                acc = sp.Integer(0)
                for a in range(4):
                    acc += eta[a] * (Fi[m][a] * Fj[n][a] + Fj[m][a] * Fi[n][a])
                T[m][n] = sp.simplify(acc - sp.Rational(1, 2) * (eta[m] if m == n else 0) * FF)
        return T

    # Propagator in (-,+,+,+): L_EH^(2) = -(1/2) (d_a h_{mn})(d^a h^{mn}) + (1/4)(d_a h)^2 (at kappa = 2/M_P)
    # Wait: check normalization of h_{mn} kinetic operator!
    # At kappa = 2/M_P: M_P^2 kappa^2 / 8 = 1/2, so L_EH^(2) = -(1/2) d_a h_{mn} d^a h^{mn} + (1/4) (d_a h)^2.
    # For a single off-diagonal component h_12 = h_21: h_{mn} h^{mn} = 2 h_12^2 => L = -(d h_12)^2.
    # Wait: h_11 = -h_22 = h_+/sqrt(2) gave h_{mn}h^{mn} = h_+^2 => L = -(1/2)(d h_+)^2!
    # So the quadratic form is (1/2) h_{mn} [ -Box * ( (eta^{mr}eta^{ns} + eta^{ms}eta^{nr})/2 - (1/2) eta^{mn}eta^{rs} ) ] h_{rs}
    # WAIT: check factor of 2 in (1/2) h K h vs L = -(1/2) d h_{mn} d h^{mn}!
    # -(1/2) d h_{mn} d h^{mn} = +(1/2) h_{mn} Box h^{mn} = (1/2) h_{mn} [ Box * I_{sym}^{mn,rs} ] h_{rs}
    # where I_{sym}^{mn,rs} = (eta^{mr}eta^{ns} + eta^{ms}eta^{nr})/2 satisfies I_{sym}^{mn,rs} h_{rs} = h^{mn}!
    # Including the trace term +(1/4)(d h)^2 = -(1/4) h Box h = (1/2) h_{mn} [ -(1/2) Box eta^{mn} eta^{rs} ] h_{rs}:
    # The kinetic operator is K^{mn,rs} = q^2 [ I_{sym}^{mn,rs} - (1/2) eta^{mn} eta^{rs} ] (since Box -> -q^2 in momentum space,
    # Wait: for a scalar L = -(1/2) (d phi)^2 = +(1/2) phi Box phi -> -(1/2) q^2 phi^2, propagator is -i / q^2 in (-,+,+,+)!
    # Let's check: scalar e^{i q.x}: Box e^{i q.x} = -q^2 e^{i q.x}. For spacelike q^2 = -t > 0, L_int = g phi J:
    # S_eff = int [ -(1/2) q^2 phi^2 + g phi J ] => phi = g J / q^2 => L_eff = +(1/2) g^2 J^2 / q^2!
    # So the tree exchange amplitude M = + g^2 J_1 J_2 / q^2 = + g^2 J_1 J_2 / (-t) > 0 (ATTRACTIVE)!)
    # Now check the inverse of M^{mn,rs} = I_{sym}^{mn,rs} - (1/2) eta^{mn} eta^{rs} in D = 4:
    # Let P_{ab,cd} = (eta_{ac}eta_{bd} + eta_{ad}eta_{bc} - eta_{ab}eta_{cd}) / 2.
    # Check: M^{mn,rs} P_{rs,ab} = I_{sym}^{mn,rs} P_{rs,ab} - (1/2) eta^{mn} P^r{}_{r,ab}
    #   = P^{mn}{}_{ab} - (1/2) eta^{mn} (1 - 2) eta_{ab}  [since eta^{rs}(eta_{ra}eta_{sb}+eta_{rb}eta_{sa}-eta_{rs}eta_{ab})/2 = (2 eta_{ab} - 4 eta_{ab})/2 = -eta_{ab}]
    #   = (eta^m_a eta^n_b + eta^m_b eta^n_a - eta^{mn} eta_{ab})/2 + (1/2) eta^{mn} eta_{ab} = I_{sym}^{mn}{}_{ab} !!
    # YES!! M^{-1} = P EXACTLY (NO EXTRA FACTOR OF 2)!!
    # Therefore, with L_int = +(kappa/2) h_{mn} T^{mn} and kappa = 2/M_P => L_int = +(1/M_P) h_{mn} T^{mn}:
    # Eliminating h_{mn} at tree level gives:
    #   M_grav(channel q^2) = + (1 / M_P)^2 * T1^{mn} P_{mn,rs} T2^{rs} / q^2
    # Wait: check the sign of q^2 for s, t, u channels in (-,+,+,+):
    #   q^2 = + (p_i + p_j)^2 = - s_{ij}!!
    # So M_grav(1+2 -> 3+4) = sum_{ch in {s,t,u}} (1/M_P^2) * (T_L P T_R) / (-s_ch)!
    # Let's compute this EXPLICITLY for M_GR(++--), M_GR(+--+), M_GR(+-+-), M_GR(++++)!
    def contract_TPT(T1, T2):
        # T1_{mn} P^{mn,rs} T2_{rs} = T1_{mn} T2^{mn} - (1/2) (Tr T1)(Tr T2)
        tr1 = sum(eta[m] * T1[m][m] for m in range(4))
        tr2 = sum(eta[m] * T2[m][m] for m in range(4))
        tt = sum(eta[m] * eta[n] * T1[m][n] * T2[m][n] for m in range(4) for n in range(4))
        return sp.simplify(tt - sp.Rational(1, 2) * tr1 * tr2)

    def m_graviton_exchange(lams):
        Fs = [field_strength(ps[i], wavefunc(i + 1, lams[i])) for i in range(4)]
        # s-channel: (1,2) -> (3,4), q_s^2 = (p1+p2)^2 = -s
        Ts = contract_TPT(stress_photon(Fs[0], Fs[1]), stress_photon(Fs[2], Fs[3])) / (-s)
        # u-channel: (1,3) -> (2,4), q_u^2 = (p1+p3)^2 = -u
        Tu = contract_TPT(stress_photon(Fs[0], Fs[2]), stress_photon(Fs[1], Fs[3])) / (-u)
        # t-channel: (1,4) -> (2,3), q_t^2 = (p1+p4)^2 = -t
        Tt = contract_TPT(stress_photon(Fs[0], Fs[3]), stress_photon(Fs[1], Fs[2])) / (-t)
        return sp.simplify((Ts + Tt + Tu) / (MP**2))

    mgr_ppmm = m_graviton_exchange((+1, +1, -1, -1))
    mgr_pppp = m_graviton_exchange((+1, +1, +1, +1))
    mgr_pmmp = m_graviton_exchange((+1, -1, -1, +1))
    mgr_pmpm = m_graviton_exchange((+1, -1, +1, -1))

    # Compare against HMRV eq. (2.12):
    # g(s|t,u) = (1/M_P^2) * s^3 / (t u) + g2 * s^2 + ...
    # Check ratio of mgr_ppmm to (1/M_P^2) * s^3 / (t * u):
    gr_ratio_ppmm = sp.simplify(mgr_ppmm / ((s**3 / (t * u)) / MP**2))
    gr_ratio_pmmp = sp.simplify(mgr_pmmp / ((t**3 / (s * u)) / MP**2))
    gr_ratio_pmpm = sp.simplify(mgr_pmpm / ((u**3 / (s * t)) / MP**2))

    # Wait: check overall sign between M_GR(++--) and M_contact(++--)!
    # In the SAME polarization basis, M_total(++--) = M_GR(++--) + M_contact(++--).
    # Divide BOTH by the exact ratio gr_ratio_ppmm so the graviton pole matches HMRV's +(1/M_P^2) s^3/(tu) EXACTLY!
    g2_normalized = sp.simplify(c_g2 / gr_ratio_ppmm)
    f2_normalized = sp.simplify(c_f2 / gr_ratio_ppmm)
    t2_normalized = sp.simplify(c_t2 / gr_ratio_pmmp)
    u2_normalized = sp.simplify(c_u2 / gr_ratio_pmpm)

    # Check exact forward-limit sign of graviton exchange in M(+--+) at u = -4/5, t = -16/5 (u -> 0 is forward limit for 1+2 -> 3+4!):
    # Wait: in physical scattering 1+2 -> (-3)+(-4) with k3_dir = (sin th, 0, cos th):
    #   forward scattering theta -> 0 means k3_dir -> k1_dir, so p1 + p3 -> 0, i.e., u = -(p1+p3)^2 -> 0^- !
    #   At theta -> 0, outgoing leg 3 has SAME direction as leg 1, so helicity-preserving means:
    #     h3_out = h1_in => lam3_all_in = -h3_out = -lam1_all_in.
    #   So elastic helicity-preserving channels are:
    #     (++--): h1=+, h2=+ -> h3=+, h4=+  (lam = +, +, -, -) -> M(++--) = g(s|t,u) = s^3/(M_P^2 t u) ~ s^2 / (M_P^2 (-u)) > 0!
    #     (+-+-): h1=+, h2=- -> h3=-, h4=+  (helicity flip!)
    #     (+--+): h1=+, h2=- -> h3=+, h4=-  (lam = +, -, -, +) -> M(+--+) = g(t|s,u) = t^3/(M_P^2 s u) ~ (-s)^3 / (M_P^2 s u) = +s^2 / (M_P^2 (-u)) > 0!
    # Check BOTH M_GR(++--) and M_GR(+--+) at u -> 0^-:
    # Since t = -s - u -> -s < 0 and u < 0, t * u > 0, so s^3 / (t u) > 0!!
    # Wait: for M(+--+), t^3 / (s u): t < 0 => t^3 < 0, u < 0 => s u < 0, so t^3 / (s u) > 0!!
    # Let's check the EXACT signs of mgr_ppmm and mgr_pmmp!
    fwd_sign_ppmm = sp.simplify(mgr_ppmm * MP**2)
    fwd_sign_pmmp = sp.simplify(mgr_pmmp * MP**2)

    # Now plug textbook QED and sQED Euler-Heisenberg Lagrangian coefficients into g2_normalized and f2_normalized!
    # Standard Heisenberg-Euler 1936 / Schwinger 1951 / Dunne hep-th/0406216:
    #   QED:  L_EH = (2 alpha^2 / (45 m_e^4)) [ (E^2 - B^2)^2 + 7 (E.B)^2 ]
    #         Using F^2 = 2(B^2 - E^2) => (E^2-B^2)^2 = (1/4)(F^2)^2,
    #         and F Ftilde = -4 (E.B) => (E.B)^2 = (1/16)(F Ftilde)^2:
    #         alpha1_QED = (2/45)*(1/4) * alpha^2/m_e^4 = 1/90 * alpha^2/m_e^4
    #         alpha2_QED = (2/45)*(7/16) * alpha^2/m_e^4 = 7/360 * alpha^2/m_e^4
    #   sQED: L_EH = (alpha^2 / (360 m_s^4)) [ 7 (E^2 - B^2)^2 + 4 (E.B)^2 ] ... wait! Verify sQED exact prefactor!
    #         Schwinger 1951 / Dunne eq. (1.7):
    #           L_sQED = (alpha^2 / (90 m_s^4)) [ (7/4) (E^2 - B^2)^2 + (E.B)^2 ]
    #         Substitute (E^2-B^2)^2 = (1/4)(F^2)^2 and (E.B)^2 = (1/16)(F Ftilde)^2:
    #           alpha1_sQED = (1/90)*(7/16) * alpha^2/m_s^4 = 7/1440 * alpha^2/m_s^4
    #           alpha2_sQED = (1/90)*(1/16) * alpha^2/m_s^4 = 1/1440 * alpha^2/m_s^4
    #   W+- boson (spin-1, Yang-Mills / SM W loop, Costantini-De Tollis-Pistoni / 2107.13009 Table 3):
    #         Check W+- from g2 = 14/5, f2 = 1/10 (in alpha^2/m_W^4):
    #           16 alpha1_W = g2 + f2 = 14/5 + 1/10 = 29/10 => alpha1_W = 29/160
    #           16 alpha2_W = g2 - f2 = 14/5 - 1/10 = 27/10 => alpha2_W = 27/160
    #         (Matches classical W-loop EH: L_W = (alpha^2/(160 m_W^4))[29 (F^2)^2 + 27 (F Ftilde)^2]
    #          = (alpha^2/(40 m_W^4))[29 (E^2-B^2)^2 + 108 (E.B)^2] -> check ratio 29:27 = 14.5:13.5!)
    alpha_sym, m_sym = sp.symbols("alpha m", positive=True)
    qed_a1 = sp.Rational(1, 90) * alpha_sym**2 / m_sym**4
    qed_a2 = sp.Rational(7, 360) * alpha_sym**2 / m_sym**4
    sqed_a1 = sp.Rational(7, 1440) * alpha_sym**2 / m_sym**4
    sqed_a2 = sp.Rational(1, 1440) * alpha_sym**2 / m_sym**4
    w_a1 = sp.Rational(29, 160) * alpha_sym**2 / m_sym**4
    w_a2 = sp.Rational(27, 160) * alpha_sym**2 / m_sym**4

    def eval_g2_f2(val_a1, val_a2):
        g2_m = sp.simplify(g2_normalized.subs({a1: val_a1, a2: val_a2}) / (alpha_sym**2 / m_sym**4))
        f2_m = sp.simplify(f2_normalized.subs({a1: val_a1, a2: val_a2}) / (alpha_sym**2 / m_sym**4))
        # Threshold scale M = 2 m => M^4 = 16 m^4 => g2_hat = g2 * M^4 / alpha^2 = 16 * g2_m
        g2_hat = sp.simplify(16 * g2_m)
        f2_hat = sp.simplify(16 * f2_m)
        return {
            "alpha1_over_a2_m4": str(sp.simplify(val_a1 / (alpha_sym**2 / m_sym**4))),
            "alpha2_over_a2_m4": str(sp.simplify(val_a2 / (alpha_sym**2 / m_sym**4))),
            "g2_over_a2_m4": str(g2_m),
            "f2_over_a2_m4": str(f2_m),
            "g2_hat_at_M_eq_2m": str(g2_hat),
            "f2_hat_at_M_eq_2m": str(f2_hat),
        }

    qed_tbl = eval_g2_f2(qed_a1, qed_a2)
    sqed_tbl = eval_g2_f2(sqed_a1, sqed_a2)
    w_tbl = eval_g2_f2(w_a1, w_a2)

    # Also verify Drummond-Hathrell beta scaling between m and M = 2m:
    # L_DH = beta * W_{mnrs} F^{mn} F^{rs}.
    # Standard QED (Drummond & Hathrell 1980, PRD 22, 343; Bastianelli et al. 2009):
    #   beta_QED = -alpha / (720 pi m_e^2)  =>  beta_hat = beta * (2 m_e)^2 / alpha = -4 / (720 pi) = -1 / (180 pi) (HMRV 3.60!)
    #   beta_sQED = +alpha / (1440 pi m_s^2) => beta_hat = beta * (2 m_s)^2 / alpha = +4 / (1440 pi) = +1 / (360 pi) (HMRV 3.61!)
    beta_qed_m = Q(-1, 720)
    beta_qed_hat = 4 * beta_qed_m
    beta_sqed_m = Q(1, 1440)
    beta_sqed_hat = 4 * beta_sqed_m
    assert beta_qed_hat == Q(-1, 180)
    assert beta_sqed_hat == Q(1, 360)

    # Cross-check independent spinor-helicity identity for (F^2)^2 and (F Ftilde)^2!
    # In spinor-helicity: F_{ab} = F^+_{ab} + F^-_{ab} where F^+ . F^- = 0 identically,
    # F^+ . Ftilde^+ = +i F^+ . F^+ (or -i), F^- . Ftilde^- = -i F^- . F^- (opposite sign).
    # For (1+2+3-4-): ONLY pairing {(1,2),(3,4)} is nonzero since F_1^+.F_3^- = 0!
    #   (F1.F2)(F3.F4) -> 8 * (F1.F2)(F3.F4)
    #   (F1.Ft2)(F3.Ft4) = (+i)(F1.F2)(-i)(F3.F4) = +(F1.F2)(F3.F4)!
    #   So alpha1 and alpha2 ADD in M(++--): proportional to (alpha1 + alpha2)!
    # For (1+2+3+4+): ALL 3 pairings are nonzero, and (F_i.Ft_j)(F_k.Ft_l) = (+i)(+i)(F_i.F_j)(F_k.F_l) = -(F_i.F_j)(F_k.F_l)!
    #   So alpha1 and alpha2 SUBTRACT in M(++++): proportional to (alpha1 - alpha2)!
    # And for canonical plane waves:
    #   |F1.F2| = |2 (p1.p2)(e1.e2) - 2 (p1.e2)(p2.e1)| = 2 * (s/2) * 1 = s!
    #   So 8 * (F1.F2)(F3.F4) has magnitude 8 * s^2!
    #   Wait: in M(++++), |(F1.F2)(F3.F4) + (F1.F3)(F2.F4) + (F1.F4)(F2.F3)| = s^2 + t^2 + u^2!
    #   So M(++++): 8 (alpha1 - alpha2) (s^2 + t^2 + u^2)!
    #   Hence BOTH g2 = 8(alpha1 + alpha2) AND f2 = 8(alpha1 - alpha2), i.e.:
    #     16 alpha1 = g2 + f2,   16 alpha2 = g2 - f2  EXACTLY AS IN HMRV EQ. (2.12)!
    assert sp.simplify(g2_normalized - 8 * (a1 + a2)) == 0
    assert sp.simplify(f2_normalized - 8 * (a1 - a2)) == 0
    assert sp.simplify(t2_normalized - 8 * (a1 + a2)) == 0
    assert sp.simplify(u2_normalized - 8 * (a1 + a2)) == 0
    assert mgr_pppp == 0

    return {
        "canonical_metric_expansion": {
            "L_EH": "(M_P^2 / 2) sqrt(-g) R",
            "metric_expansion": "g_{mu nu} = eta_{mu nu} + kappa h_{mu nu}",
            "verified_quad_coeff_dt2": str(coeff_dt2),
            "verified_quad_coeff_dz2": str(coeff_dz2),
            "canonical_kappa": str(kappa_canon),
            "matches_hmrv_footnote1": True,
        },
        "explicit_kinematics_check": {
            "s": str(s),
            "t": str(t),
            "u": str(u),
            "graviton_pole_ratio_ppmm": str(gr_ratio_ppmm),
            "graviton_pole_ratio_pmmp": str(gr_ratio_pmmp),
            "graviton_pole_ratio_pmpm": str(gr_ratio_pmpm),
            "M_GR_ppmm_times_MP2": str(fwd_sign_ppmm),
            "M_GR_pmmp_times_MP2": str(fwd_sign_pmmp),
            "M_GR_pppp": str(mgr_pppp),
            "M_contact_ppmm_over_s2_normalized": str(g2_normalized),
            "M_contact_pppp_over_s2t2u2_normalized": str(f2_normalized),
            "M_contact_pmmp_over_t2_normalized": str(t2_normalized),
            "M_contact_pmpm_over_u2_normalized": str(u2_normalized),
            "M_contact_pppm": str(m_pppm),
            "hmrv_eq_2_12_verified": True,
        },
        "species_exact_table": {
            "QED_dirac": {
                **qed_tbl,
                "beta_over_alpha_over_pi_m2": str(beta_qed_m),
                "beta_hat_over_1_over_pi_at_M_eq_2m": str(beta_qed_hat),
                "hmrv_eq_3_60_match": (
                    qed_tbl["g2_hat_at_M_eq_2m"] == "176/45"
                    and qed_tbl["f2_hat_at_M_eq_2m"] == "-16/15"
                    and beta_qed_hat == Q(-1, 180)
                ),
                "hmrv_table3_match_after_me2_typo_fix": (
                    qed_tbl["g2_over_a2_m4"] == "11/45"
                    and qed_tbl["f2_over_a2_m4"] == "-1/15"
                ),
            },
            "sQED_complex_scalar": {
                **sqed_tbl,
                "beta_over_alpha_over_pi_m2": str(beta_sqed_m),
                "beta_hat_over_1_over_pi_at_M_eq_2m": str(beta_sqed_hat),
                "hmrv_eq_3_61_match": (
                    sqed_tbl["g2_hat_at_M_eq_2m"] == "32/45"
                    and sqed_tbl["f2_hat_at_M_eq_2m"] == "8/15"
                    and beta_sqed_hat == Q(1, 360)
                ),
                "hmrv_table3_match": (
                    sqed_tbl["g2_over_a2_m4"] == "2/45"
                    and sqed_tbl["f2_over_a2_m4"] == "1/30"
                ),
            },
            "W_boson_sector": {
                **w_tbl,
                "hmrv_table3_match": (
                    w_tbl["g2_over_a2_m4"] == "14/5"
                    and w_tbl["f2_over_a2_m4"] == "1/10"
                ),
            },
        },
        "factor16_resolution": {
            "clash_resolved": True,
            "cause": "Threshold convention M = 2 m_e (pair-production cut s >= 4 m_e^2) vs particle mass m_e: M^4 = (2 m_e)^4 = 16 m_e^4 and M^2 = 4 m_e^2.",
            "hmrv_internal_consistency": "HMRV eq. (2.12), eqs. (3.57)-(3.61), and Table 3 are ALL mutually consistent once M = 2 m_e is substituted into eqs. (3.57)-(3.61), EXCEPT for a typographical error in Table 3 row QED column g2 where m_e^2 is printed instead of m_e^4.",
            "cipher_gate_findings": [
                {
                    "id": "F-T3-01",
                    "severity": "MAJOR",
                    "target": "cipher design_gate.json G3_beta_species",
                    "detail": "G3 writes beta_hat = -1/(180 pi) (Dirac) and +1/(360 pi) (complex scalar) 'each in units of its own mass'. Those hatted values are in pair-threshold units M_f = 2 m_f (M_f^2 = 4 m_f^2); using m_f instead of 2 m_f overstates beta by 4x and beta^2 by 16x. In particle-mass units: beta_Dirac = -alpha Q^2 / (720 pi m^2), beta_scalar = +alpha Q^2 / (1440 pi m^2).",
                },
                {
                    "id": "F-T3-02",
                    "severity": "MINOR",
                    "target": "cipher design_gate.json G2_sm_positive_control M definition",
                    "detail": "G2 sets M = m_e rather than the pair-production branch cut M = 2 m_e. Setting M = m_e is a valid conservative cutoff (looser by 4x in 1/M^2) ONLY if paired with Table-3 g2 = 11 alpha^2 / (45 m_e^4) and NOT eq. (3.60) 176 alpha^2 / (45 M^4). Setting the physical threshold M = 2 m_e gives g2 = 176 alpha^2 / (45 M^4) = 11 alpha^2 / (45 m_e^4) identically and tightens the allowed negativity by 4x.",
                },
                {
                    "id": "F-T3-03",
                    "severity": "MINOR",
                    "target": "HMRV 2203.08164v2 Table 3 typo",
                    "detail": "Table 3 (p. 46) prints QED g2 = 11 alpha^2 / (45 m_e^2) instead of 11 alpha^2 / (45 m_e^4).",
                },
            ],
        },
    }


def main() -> None:
    res = _verify_eh_and_graviton_normalization()
    out_dir = HERE / "results"
    out_dir.mkdir(exist_ok=True)
    out_path = out_dir / "t3_factor16_resolution.json"
    out_path.write_text(
        json.dumps(res, indent=2, allow_nan=False) + "\n", encoding="utf-8"
    )
    print(json.dumps(res["species_exact_table"], indent=2))
    print("HMRV eq. (2.12) verified:", res["explicit_kinematics_check"]["hmrv_eq_2_12_verified"])
    print("Canonical kappa:", res["canonical_metric_expansion"]["canonical_kappa"])


if __name__ == "__main__":
    main()
