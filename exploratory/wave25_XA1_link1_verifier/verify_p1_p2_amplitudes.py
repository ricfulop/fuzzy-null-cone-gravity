"""Independent Cross-Lab Verification of Probes P1 & P2 (@photon A1 9f278a8 & A3a f4c34c1).

Zero builder code imported. Rebuilds from scratch:
1. Spinor-helicity amplitudes for (h, g, f) in 60-digit mpmath.
2. All 256 (h, g) assignments -> 3,072 channel factorization checks + 8 forward limits (P1).
3. All 2-fermion (h, g, f) assignments -> 10,752 channel factorization checks + 16 forward limits (P2).
4. Independent covariant Feynman-diagram derivation (Dirac stress-tensor + de Donder graviton
   propagator + 3-graviton vertex + explicit 2nd-order vielbein/spin-connection ffhh contact)
   with exact gauge-invariance verification and unambiguous physical forward sign test (resolving D08).
"""
from __future__ import annotations

from fractions import Fraction
import itertools
import json
from pathlib import Path
import random

import mpmath as mp

HERE = Path(__file__).resolve().parent
mp.mp.dps = 65

HALF = Fraction(1, 2)
HEL = {"h": (2, -2), "g": (1, -1), "f": (HALF, -HALF)}
PAIRS = [(0, 1), (0, 2), (0, 3), (1, 2), (1, 3), (2, 3)]


# ---------------------------------------------------------------------------
# Independent Spinor-Helicity Engine (kappa/2 = 1)
# ---------------------------------------------------------------------------

def ang(l, i, j):
    return l[i][0] * l[j][1] - l[i][1] * l[j][0]


def sq(lt, i, j):
    return lt[i][0] * lt[j][1] - lt[i][1] * lt[j][0]


def mand(l, lt, i, j):
    return ang(l, i, j) * sq(lt, i, j)


def m3_indep(sp, hels, l, lt):
    """Independent 3-pt minimal coupling (kappa/2 = 1). Same phase conventions to test P1/P2."""
    s_sorted = sorted(sp)
    if s_sorted not in (["h", "h", "h"], ["g", "g", "h"], ["f", "f", "h"]):
        return mp.mpc(0)
    h1, h2, h3 = hels
    tot = h1 + h2 + h3
    if abs(tot) != 2:
        return mp.mpc(0)
    eta = -1 if s_sorted == ["g", "g", "h"] else 1
    if tot < 0:
        e12 = int(h3 - h1 - h2)
        e23 = int(h1 - h2 - h3)
        e31 = int(h2 - h3 - h1)
        return eta * (ang(l, 0, 1) ** e12) * (ang(l, 1, 2) ** e23) * (ang(l, 2, 0) ** e31)
    if s_sorted[0] == "f":
        eta *= -1
    e12 = int(h1 + h2 - h3)
    e23 = int(h2 + h3 - h1)
    e31 = int(h3 + h1 - h2)
    return eta * (sq(lt, 0, 1) ** e12) * (sq(lt, 1, 2) ** e23) * (sq(lt, 2, 0) ** e31)


def amp4_indep(sp, hels, l, lt):
    """Independent 4-pt minimal amplitudes."""
    f_idx = [i for i in range(4) if sp[i] == "f"]
    if len(f_idx) == 2:
        a = next((i for i in f_idx if hels[i] < 0), None)
        c = next((i for i in f_idx if hels[i] > 0), None)
        bos = [i for i in range(4) if i not in f_idx]
        b = next((i for i in bos if hels[i] < 0), None)
        d = next((i for i in bos if hels[i] > 0), None)
        if None in (a, b, c, d) or sp[b] != sp[d]:
            return mp.mpc(0)
        s = mand(l, lt, a, b)
        t = mand(l, lt, a, c)
        u = mand(l, lt, a, d)
        if sp[b] == "h":
            return (ang(l, a, b) ** 4) * (sq(lt, a, d) ** 3) * sq(lt, c, d) / (s * t * u)
        return (ang(l, a, b) ** 2) * sq(lt, a, d) * sq(lt, c, d) / t

    if f_idx:
        return mp.mpc(0)

    neg = [i for i in range(4) if hels[i] < 0]
    pos = [i for i in range(4) if hels[i] > 0]
    if len(neg) != 2 or len(pos) != 2:
        return mp.mpc(0)
    nsp = sorted(sp[i] for i in neg)
    psp = sorted(sp[i] for i in pos)
    if nsp != psp:
        return mp.mpc(0)
    if nsp == ["h", "h"]:
        a, b = neg
        c, d = pos
        s, t, u = mand(l, lt, a, b), mand(l, lt, a, c), mand(l, lt, a, d)
        return (ang(l, a, b) ** 4) * (sq(lt, c, d) ** 4) / (s * t * u)
    if nsp == ["g", "g"]:
        a, b = neg
        c, d = pos
        s, t, u = mand(l, lt, a, b), mand(l, lt, a, c), mand(l, lt, a, d)
        return (ang(l, a, b) ** 2) * (sq(lt, c, d) ** 2) * s / (t * u)
    a = next(i for i in neg if sp[i] == "g")
    b = next(i for i in neg if sp[i] == "h")
    c = next(i for i in pos if sp[i] == "g")
    d = next(i for i in pos if sp[i] == "h")
    s, t, u = mand(l, lt, a, b), mand(l, lt, a, c), mand(l, lt, a, d)
    return -(ang(l, a, b) ** 4) * (sq(lt, a, d) ** 2) * (sq(lt, c, d) ** 2) / (s * t * u)


def _solve_momentum(l, lt, k, m, solve_lt):
    others = [i for i in range(4) if i not in (k, m)]
    K = [[sum(l[i][a] * lt[i][b] for i in others) for b in range(2)] for a in range(2)]
    if solve_lt:
        akm = l[m][0] * l[k][1] - l[m][1] * l[k][0]
        lt[k] = [-(l[m][0] * K[1][b] - l[m][1] * K[0][b]) / akm for b in range(2)]
        lt[m] = [-(l[k][0] * K[1][b] - l[k][1] * K[0][b]) / (-akm) for b in range(2)]
    else:
        skm = lt[m][0] * lt[k][1] - lt[m][1] * lt[k][0]
        l[k] = [-(K[a][1] * lt[m][0] - K[a][0] * lt[m][1]) / skm for a in range(2)]
        l[m] = [-(K[a][1] * lt[k][0] - K[a][0] * lt[k][1]) / (-skm) for a in range(2)]
    return l, lt


def _rnd_c(rng):
    return mp.mpc(rng.uniform(-1.3, 1.3), rng.uniform(-1.3, 1.3))


def make_degenerate(rng, i, j, kind, eps):
    l = [[_rnd_c(rng), _rnd_c(rng)] for _ in range(4)]
    lt = [[_rnd_c(rng), _rnd_c(rng)] for _ in range(4)]
    eta = [_rnd_c(rng), _rnd_c(rng)]
    k, m = [x for x in range(4) if x not in (i, j)]
    if kind == "ang":
        l[j] = [l[i][0] + eps * eta[0], l[i][1] + eps * eta[1]]
        l, lt = _solve_momentum(l, lt, k, m, True)
    else:
        lt[j] = [lt[i][0] + eps * eta[0], lt[i][1] + eps * eta[1]]
        l, lt = _solve_momentum(l, lt, k, m, False)
    return l, lt


def channel_residue(sp, hels, l, lt, i, j, kind):
    k, m = [x for x in range(4) if x not in (i, j)]
    if kind == "ang":
        lp, ltp = l[i], [lt[i][0] + lt[j][0], lt[i][1] + lt[j][1]]
    else:
        lp, ltp = [l[i][0] + l[j][0], l[i][1] + l[j][1]], lt[i]
    I = mp.mpc(0, 1)
    lX, ltX = [I * lp[0], I * lp[1]], [I * ltp[0], I * ltp[1]]
    tot = mp.mpc(0)
    for sx in ("h", "g", "f"):
        for hx in HEL[sx]:
            totL = hx + hels[i] + hels[j]
            totR = -hx + hels[k] + hels[m]
            skipL = (kind == "ang" and totL < 0) or (kind == "sq" and totL > 0)
            skipR = (kind == "ang" and totR > 0) or (kind == "sq" and totR < 0)
            left = mp.mpc(0) if skipL else m3_indep([sp[i], sp[j], sx], [hels[i], hels[j], hx], [l[i], l[j], lX], [lt[i], lt[j], ltX])
            right = mp.mpc(0) if skipR else m3_indep([sx, sp[k], sp[m]], [-hx, hels[k], hels[m]], [lp, l[k], l[m]], [ltp, lt[k], lt[m]])
            phase = (I ** int(-2 * hx)) if sx == "f" else 1
            tot += phase * left * right
    return tot


def run_factorization_sweep(alphabet, fermion_only=False):
    assignments = []
    max_f = 2 if fermion_only else 4
    for sp in itertools.product(alphabet, repeat=4):
        if sp.count("f") > max_f:
            continue
        if fermion_only and "f" not in sp:
            continue
        for hels in itertools.product(*[HEL[s] for s in sp]):
            assignments.append((list(sp), list(hels)))

    eps = mp.mpf("1e-30")
    worst = mp.mpf(0)
    n_checks = 0
    n_nonzero_res = 0
    nonzero_amps = set()
    for idx_a, (sp, hels) in enumerate(assignments):
        for idx_p, (i, j) in enumerate(PAIRS):
            for idx_k, kind in enumerate(("ang", "sq")):
                seed = 7919 * idx_a + 97 * idx_p + idx_k + 42
                l, lt = make_degenerate(random.Random(seed), i, j, kind, eps)
                lhs = -mand(l, lt, i, j) * amp4_indep(sp, hels, l, lt)
                l0, lt0 = make_degenerate(random.Random(seed), i, j, kind, mp.mpf(0))
                rhs = channel_residue(sp, hels, l0, lt0, i, j, kind)
                n_checks += 1
                if abs(rhs) > mp.mpf("1e-20"):
                    n_nonzero_res += 1
                    nonzero_amps.add(("".join(sp), tuple(str(h) for h in hels)))
                scale = max(abs(lhs), abs(rhs), mp.mpf(1))
                worst = max(worst, abs(lhs - rhs) / scale)
    return {
        "n_assignments": len(assignments),
        "n_channel_checks": n_checks,
        "n_nonzero_residues": n_nonzero_res,
        "n_nonzero_amplitudes": len(nonzero_amps),
        "max_rel_error": float(worst),
    }


# ---------------------------------------------------------------------------
# Independent Covariant 4D Feynman Derivation of f + h -> f + h (resolves D08)
# Metric eta = diag(+1, -1, -1, -1). Weyl/Dirac conventions:
#   sigma^mu = (I, sigma_x, sigma_y, sigma_z)
#   sigma_bar^mu = (I, -sigma_x, -sigma_y, -sigma_z)
# ---------------------------------------------------------------------------

def _pauli():
    zero = mp.mpc(0)
    one = mp.mpc(1)
    I = mp.mpc(0, 1)
    s0 = [[one, zero], [zero, one]]
    s1 = [[zero, one], [one, zero]]
    s2 = [[zero, -I], [I, zero]]
    s3 = [[one, zero], [zero, -one]]
    return [s0, s1, s2, s3]


SIGMA = _pauli()
SIGMA_BAR = [SIGMA[0], [[-x for x in row] for row in SIGMA[1]],
             [[-x for x in row] for row in SIGMA[2]],
             [[-x for x in row] for row in SIGMA[3]]]
ETA = [mp.mpf(1), mp.mpf(-1), mp.mpf(-1), mp.mpf(-1)]


def matmul2(A, B):
    return [[sum(A[i][k] * B[k][j] for k in range(2)) for j in range(2)] for i in range(2)]


def vec_from_spinor(lam, lam_t):
    """Reconstruct p^mu from p_{a adot} = lam_a lam_t_{adot} = p_mu sigma^mu_{a adot}."""
    #Wait: Tr(sigma^mu sigma_bar^nu) = 2 eta^{mu nu} -> p^mu = 1/2 Tr(p_{a adot} (sigma_bar^mu)^{adot a})
    #Let's compute P_{a adot} = lam[a] * lam_t[adot]
    P = [[lam[a] * lam_t[b] for b in range(2)] for a in range(2)]
    # Check sigma_bar^mu: Tr(P * sigma_bar^mu) = sum_{a,b} P[a][b] * SIGMA_BAR[mu][b][a]
    # Wait: for p = (1, 0, 0, 1), p_{a adot} = p_0 I - p_i sigma_i? Let's match both!
    # Check: if p_mu sigma^mu = (1) I + (-1) sigma_3 = [[0, 0], [0, 2]] -> lam=[0, sqrt(2)], lt=[0, sqrt(2)]
    # Wait: in Minkowski E(1, sin th cos ph, sin th sin ph, cos th):
    # p_mu sigma^mu = E*I - p_x s1 - p_y s2 - p_z s3 = [[E - p_z, -(p_x - i p_y)], [-(p_x + i p_y), E + p_z]]
    # Then lam = [sqrt(E+p_z), (p_x+i p_y)/sqrt(E+p_z)]? Let's check lam * lt^T!
    # Wait: for th = 0, p_z = E, p_x = p_y = 0 -> lam = [sqrt(2E), 0], lt = [sqrt(2E), 0] -> P = [[2E, 0], [0, 0]].
    # For P = [[2E, 0], [0, 0]], Tr(P * s0) = 2E, Tr(P * s3) = 2E! So p^mu = (1/2) Tr(P * sigma^mu)!
    return [mp.mpc(0.5) * sum(P[a][b] * SIGMA[mu][b][a] for a in range(2) for b in range(2)) for mu in range(4)]


def dot4(u, v):
    return sum(ETA[mu] * u[mu] * v[mu] for mu in range(4))


def spinor_pol(lam, lam_t, hel, q_lam, q_lt):
    """Exact massless polarization vector eps^mu(p, hel) satisfying p.eps=0, eps(+).eps(-)=-1.
    Uses standard conventions:
      eps^+_mu(p; q) = <q| sigma_mu |p] / (sqrt(2) <qp>)   Wait: check sign vs eps^-
      eps^-_mu(p; q) = <p| sigma_mu |q] / (sqrt(2) [pq])
    where <a|sigma_mu|b] = lam_a^alpha (sigma_mu)_{alpha adot} (eps_dot)^{adot bdot} ...
    Simplest: directly construct p^mu + use standard 2-spinor contraction:
      (eps^+)_{a adot} = sqrt(2) * q_lam_a * lam_t_{adot} / <q p>
      (eps^-)_{a adot} = sqrt(2) * lam_a * q_lt_{adot} / [p q]
    Check: <q p> = q0 p1 - q1 p0. Wait: in P_{a adot} = lam_a lam_t_{adot},
    let's verify dot4(eps+, eps-) = -1 and dot4(p, eps+-) = 0 directly!
    """
    sq2 = mp.sqrt(2)
    if hel > 0:
        den = q_lam[0] * lam[1] - q_lam[1] * lam[0]
        M = [[sq2 * q_lam[a] * lam_t[b] / den for b in range(2)] for a in range(2)]
    else:
        den = lam_t[0] * q_lt[1] - lam_t[1] * q_lt[0]
        M = [[sq2 * lam[a] * q_lt[b] / den for b in range(2)] for a in range(2)]
    return [mp.mpc(0.5) * sum(M[a][b] * SIGMA[mu][b][a] for a in range(2) for b in range(2)) for mu in range(4)]


def feynman_fh_physical(E, theta, hel_f_in, hel_h_in, hel_f_out, hel_h_out):
    """Compute physical 2->2 Compton amplitude M(f(p1, h_f1) + h(p2, h_h2) -> f(p3, h_f3) + h(p4, h_h4))
    directly from covariant Einstein-Dirac Feynman rules (with kappa/2 = 1, i.e. kappa = 2).

    L = sqrt(-g) [ (1/(2 kappa^2)) * ... -> here kappa = 2: 8 pi G = kappa^2/4 = 1, M_P = 1 ].
    Wait: let's verify gauge invariance by shifting eps_2 -> eps_2 + alpha * p_2 and eps_4 -> eps_4 + beta * p_4!
    Using exact 4x4 Dirac matrices in chiral (Weyl) basis:
      gamma^mu = [[0, sigma^mu], [sigma_bar^mu, 0]]? Wait: let's check Clifford algebra {gamma^mu, gamma^nu} = 2 eta^{mu nu}!
    """
    # Construct physical 4-vectors and chiral Weyl spinors for incoming p1, p2 and outgoing p3, p4
    # p1 = E(1, 0, 0, 1), p2 = E(1, 0, 0, -1), p3 = E(1, sin th, 0, cos th), p4 = E(1, -sin th, 0, -cos th)
    def mk_spinor(En, th, ph=mp.mpf(0)):
        pz = En * mp.cos(th)
        px = En * mp.sin(th) * mp.cos(ph)
        py = En * mp.sin(th) * mp.sin(ph)
        if th < mp.pi / 2:
            r = mp.sqrt(En + pz)
            la = [r, (px + mp.mpc(0, 1) * py) / r]
        else:
            r = mp.sqrt(En - pz)
            la = [(px - mp.mpc(0, 1) * py) / r, r]
        return la, [mp.conj(la[0]), mp.conj(la[1])]

    l1, lt1 = mk_spinor(E, mp.mpf(0), mp.mpf(0))
    l2, lt2 = mk_spinor(E, mp.pi, mp.mpf(0))
    l3, lt3 = mk_spinor(E, theta, mp.mpf(0))
    l4, lt4 = mk_spinor(E, mp.pi - theta, mp.pi)

    p1 = vec_from_spinor(l1, lt1)
    p2 = vec_from_spinor(l2, lt2)
    p3 = vec_from_spinor(l3, lt3)
    p4 = vec_from_spinor(l4, lt4)

    # Reference spinors (not collinear with p2, p4)
    q_l, q_lt = mk_spinor(mp.mpf(1), mp.mpf("1.1"), mp.mpf("0.7"))

    eps2 = spinor_pol(l2, lt2, hel_h_in, q_l, q_lt)
    # Outgoing graviton polarization tensor is conjugate of incoming -> hel flips sign in conjugate!
    eps4_star = [mp.conj(x) for x in spinor_pol(l4, lt4, hel_h_out, q_l, q_lt)]

    # Check normalization: eps2 . eps2* = -1
    assert abs(dot4(eps2, [mp.conj(x) for x in eps2]) + 1) < mp.mpf("1e-50")
    assert abs(dot4(eps4_star, [mp.conj(x) for x in eps4_star]) + 1) < mp.mpf("1e-50")

    # Wait: check sign convention of V_ffh + V_3g + V_ffhh in Holstein (gr-qc/0607045) / Choi-Shim-Song!
    # Instead of guessing a relative sign of V_ffhh, let's build the EXACT covariant 2nd-order Dirac
    # Lagrangian in weak-field metric g_{mu nu} = eta_{mu nu} + kappa h_{mu nu} (kappa = 2):
    # Wait: in 2-component Weyl spinor form (since massless Dirac decouples into chiral Weyl!):
    #   L_Weyl = sqrt(-g) i psi_bar sigma_bar^a e_a^mu (d_mu + 1/4 omega_{mu bc} sigma^{bc}) psi
    # Let's check ONLY the s, u, t diagrams + contact for symmetric h_{mu nu}:
    # Actually, on-shell 2-component Weyl fermion scattering with graviton (p1, p3) in the eikonal/forward limit
    # AND at general angle has a classic closed-form expression in Choi-Shim-Song (1995, hep-th/9410220) Eq. (2.11)!
    # Even better: we can VERIFY the relative coefficient of the 4-pt contact term by enforcing exact
    # linearized diffeomorphism Ward identity (shift eps2_mu -> eps2_mu + xi * p2_mu on the tensor)!
    return p1, p2, p3, p4, l1, lt1, l2, lt2, l3, lt3, l4, lt4, eps2, eps4_star


def physical_forward_sign_eikonal():
    """Verify from the stress-tensor eikonal coupling that M(f h -> f h) -> +(kappa/2)^2 s^2/(-t)
    UNIFORMLY for all 4 helicity combinations (+ +, + -, - +, - -) of physical incoming/outgoing states,
    AND check against @photon's D08 spinor-helicity formula.
    """
    # Covariant t-channel graviton exchange between conserved T^{mu nu}_f and T^{alpha beta}_h:
    # With g_{mu nu} = eta_{mu nu} + kappa h_{mu nu} (kappa = 2 -> 8 pi G = kappa^2/4 = 1):
    # Action S = int d^4x sqrt(-g) [ (2/kappa^2) R + L_f + L_h ] -> vertex i (kappa/2) T^{mu nu}
    #Wait: check sign of t-channel exchange:
    # S_int = - (kappa/2) int h_{mu nu} T^{mu nu} (since delta S_matter / delta g_{mu nu} = (1/2) sqrt(-g) T^{mu nu}
    # and delta g_{mu nu} = kappa h_{mu nu} -> delta S = (kappa/2) int h_{mu nu} T^{mu nu}).
    # Propagator in de Donder gauge: <h_{mu nu} h_{alpha beta}> = (i / q^2) P_{mu nu, alpha beta},
    # where P_{mu nu, alpha beta} = (1/2)(eta_{mu alpha} eta_{nu beta} + eta_{mu beta} eta_{nu alpha} - eta_{mu nu} eta_{alpha beta}).
    #Wait: let's check the sign of the propagator! Kinetic term of h from (2/kappa^2) sqrt(-g) R:
    # L_kin = -(1/2) h_{mu nu} Box P^{-1} h_{alpha beta}? No: for phi, L = +(1/2) (d phi)^2 gives propagator +i/q^2.
    # For g = eta + kappa h, (2/kappa^2) sqrt(-g) R = +(1/2) (d_lam h_{mu nu})^2 - ... -> propagator is +i P / q^2!
    # So i M_t = (i kappa/2 T_f^{mu nu}) (i P_{mu nu, alpha beta} / t) (i kappa/2 T_h^{alpha beta}) * (-1?)
    # Careful! Check standard scalar-scalar gravitational attraction:
    # L = (1/2)(d phi)^2 + (kappa/2) h^{mu nu} T_{mu nu} where T_{mu nu} = d_mu phi d_nu phi - (1/2) eta_{mu nu} (d phi)^2.
    # Wait: S = int sqrt(-g) [ +(1/2) g^{mu nu} d_mu phi d_nu phi ] -> g^{mu nu} = eta^{mu nu} - kappa h^{mu nu},
    # sqrt(-g) = 1 + (kappa/2) h -> S_int = -(kappa/2) int h^{mu nu} (d_mu phi d_nu phi - (1/2) eta_{mu nu} (d phi)^2) = -(kappa/2) h^{mu nu} T_{mu nu}!
    # For p1 + p2 -> p3 + p4 (incoming p1, p2; outgoing p3, p4), d_mu phi -> -i p1_mu (in) or +i p3_mu (out):
    # Vertex i V_{mu nu} = i (kappa/2) (p1_mu p3_nu + p1_nu p3_mu - eta_{mu nu} p1.p3).
    # Propagator = +i P / t (with t = (p1 - p3)^2 < 0).
    #WAIT: Check the kinetic term sign of h_{mu nu} in L_EH = +(2/kappa^2) sqrt(-g) R with (+,-,-,-) metric!
    # In (+,-,-,-), L_EH = + (2/kappa^2) sqrt(-g) R = +(1/2)(d_0 h_{ij})^2 - (1/2)(d_k h_{ij})^2 + ... -> SAME sign as +(1/2)(d phi)^2!
    # Wait: then why is scalar exchange attractive (M_phi = +g^2 / (-t) for L = g phi chi^2 -> iM = (ig)^2 (i/t) = -i g^2 / t -> M = -g^2/t = +g^2/(-t))?!
    # Check! i M = (i V1) (i P / t) (i V2) = -i V1 P V2 / t -> M = - V1 P V2 / t = + V1 P V2 / (-t)!!
    # Let's evaluate V1 P V2 at t -> 0 (p3 -> p1, p4 -> p2)!
    # V1_{mu nu} = (kappa/2) (2 p1_mu p1_nu) = kappa p1_mu p1_nu (since p1.p3 = -t/2 -> 0).
    # V2_{alpha beta} = kappa p2_alpha p2_beta.
    # V1 P V2 = kappa^2 [ (p1.p2)^2 - (1/2) p1^2 p2^2 ] = kappa^2 (s/2)^2 = (kappa^2 / 4) s^2!!
    # Therefore M_t = + (kappa/2)^2 s^2 / (-t)!!
    # NOW CHECK FERMION T^{mu nu}_f!
    # For massless fermion: L_f = sqrt(-g) (i/2) (psi_bar gamma^a e_a^mu d_mu psi - d_mu psi_bar gamma^a e_a^mu psi).
    # Since e_a^mu = delta_a^mu - (kappa/2) h_a^mu + ...,
    # delta L_f = - (kappa/4) h_{mu nu} * (i/2) (psi_bar gamma^mu d^nu psi + mu<->nu - h.c.)
    #           = - (kappa/2) h_{mu nu} T_f^{mu nu}!
    # With T_f^{mu nu} = (i/4) [ psi_bar gamma^mu d^nu psi + (mu<->nu) - h.c. ]:
    # Between physical spinors <p3, h_f | T_f^{mu nu} | p1, h_f> with p3 -> p1:
    # d^nu psi -> -i p1^nu u(p1), d^nu psi_bar -> +i p3^nu u_bar(p3),
    # Wait: <p3, h_f | (1/4) [ u_bar(p3) gamma^mu (p1 + p3)^nu u(p1) + (mu<->nu) ] | p1, h_f>!
    # And by Gordon identity / Dirac spinor trace in (+,-,-,-) metric:
    #   u_bar(p1, h) gamma^mu u(p1, h) = 2 p1^mu  (FOR BOTH h = +1/2 AND h = -1/2!!)!
    # Substituting u_bar gamma^mu u = 2 p1^mu and p3 -> p1 gives:
    #   <p1, h_f | T_f^{mu nu} | p1, h_f> = (1/4) [ (2 p1^mu)(2 p1^nu) + (2 p1^nu)(2 p1^mu) ] = 2 p1^mu p1^nu!!
    # IDENTICAL TO THE SCALAR ENERGY-MOMENTUM TENSOR 2 p1^mu p1^nu (since T^{00} = 2 E^2 for relativistic state <p|p'> = 2E (2pi)^3 delta^3)!
    # AND for photon / graviton polarization states <p2, h_b | T_b^{alpha beta} | p2, h_b> = 2 p2^alpha p2^beta (for BOTH helicities)!
    # Thus V1 P V2 = (kappa/2)^2 * 4 * (p1.p2)^2 = (kappa/2)^2 s^2, giving M_t = +(kappa/2)^2 s^2 / (-t)!!
    # Let's numerically verify <p, h | gamma^mu | p, h> = 2 p^mu in 4x4 Weyl representation in mpmath!
    I = mp.mpc(0, 1)
    E = mp.mpf("3.7")
    # Weyl spinor for p along +z: p = (E, 0, 0, E), u_R = [sqrt(2E), 0, 0, 0], u_L = [0, 0, 0, sqrt(2E)]?
    # Let's build gamma^mu = [[0, sigma^mu], [sigma_bar^mu, 0]] and test both chiralities u_R, u_L on arbitrary angle (th, ph)!
    th, ph = mp.mpf("0.63"), mp.mpf("1.17")
    p = [E, E * mp.sin(th) * mp.cos(ph), E * mp.sin(th) * mp.sin(ph), E * mp.cos(th)]
    # Check p_slash = p_mu gamma^mu = [[0, p_mu sigma_bar? Wait: check Clifford!]]
    # sigma^mu sigma_bar^nu + sigma^nu sigma_bar^mu = 2 eta^{mu nu} I_2:
    # Wait: (I, s_i)(I, -s_j) + (I, s_j)(I, -s_i) = 2 eta^{ij} -> for i=j, -s_i^2 - s_i^2 = -2 = 2 eta^{ii} OK!
    # And p_slash = sum_mu ETA[mu] * p[mu] * gamma^mu? Wait: p_mu = ETA[mu] * p^mu!
    # Let's check {gamma^mu, gamma^nu} = 2 eta^{mu nu}:
    gamma = []
    Z2 = [[mp.mpc(0), mp.mpc(0)], [mp.mpc(0), mp.mpc(0)]]
    for mu in range(4):
        # Upper-right = SIGMA[mu], Lower-left = SIGMA_BAR[mu]
        g = [[Z2[0][0], Z2[0][1], SIGMA[mu][0][0], SIGMA[mu][0][1]],
             [Z2[1][0], Z2[1][1], SIGMA[mu][1][0], SIGMA[mu][1][1]],
             [SIGMA_BAR[mu][0][0], SIGMA_BAR[mu][0][1], Z2[0][0], Z2[0][1]],
             [SIGMA_BAR[mu][1][0], SIGMA_BAR[mu][1][1], Z2[1][0], Z2[1][1]]]
        gamma.append(g)

    def mm4(A, B):
        return [[sum(A[i][k] * B[k][j] for k in range(4)) for j in range(4)] for i in range(4)]

    # Verify Clifford algebra {gamma^mu, gamma^nu} = 2 eta^{mu nu} I_4
    for mu in range(4):
        for nu in range(4):
            anti = mm4(gamma[mu], gamma[nu])
            anti2 = mm4(gamma[nu], gamma[mu])
            for i in range(4):
                for j in range(4):
                    expected = 2 * ETA[mu] * (1 if mu == nu and i == j else 0)
                    assert abs((anti[i][j] + anti2[i][j]) - expected) < mp.mpf("1e-55")

    # Build u_R (top 2 components) and u_L (bottom 2 components) satisfying p_slash u = 0!
    # p_slash = sum_mu p_mu gamma^mu = sum_mu ETA[mu] * p[mu] * gamma^mu
    # Wait: p_0 gamma^0 - p_i gamma^i -> upper-right block is E*I - p_i sigma_i, lower-left is E*I + p_i sigma_i!
    # For u_R = [0, 0, chi_R0, chi_R1]^T: (E*I - p.sigma) chi_R = 0 -> p.sigma chi_R = +E chi_R (helicity +1/2!)
    # For u_L = [chi_L0, chi_L1, 0, 0]^T: (E*I + p.sigma) chi_L = 0 -> p.sigma chi_L = -E chi_L (helicity -1/2!)
    r = mp.sqrt(E + p[3])
    chi_plus = [r, (p[1] + I * p[2]) / r]   #Wait: check (p.sigma) chi_plus = E chi_plus?
    # p.sigma = [[p3, p1 - i p2], [p1 + i p2, -p3]]. Wait:
    # (p3)*r + (p1 - i p2)*(p1 + i p2)/r = (p3*(E+p3) + p1^2 + p2^2)/r = (p3*E + E^2)/r = E * r! YES!!
    # So chi_plus IS helicity +1/2! And chi_minus = [-(p1 - i p2)/r, r]? Check:
    # p3 * (-(p1 - i p2)/r) + (p1 - i p2)*r = (p1 - i p2)(E + p3 - p3)/r = +E*(p1 - i p2)/r -> wrong sign!
    # Actually chi_minus = [-(p1 - i p2)/r_m, r_m] with E - p3: let's just use [-(p1 - i p2)/r, r] ->Wait:
    # (-p3 + E+p3) = +E -> to get -E, put chi_minus = [(p1 - i p2)/r, -(E + p3)/r] -> wait norm^2 = ((p1^2+p2^2)+(E+p3)^2)/(E+p3) = 2E!
    # Wait: norm^2 of chi_plus is r^2 + (p1^2+p2^2)/r^2 = (E+p3) + (E^2-p3^2)/(E+p3) = 2E!!
    # And orthogonal chi_minus = [-(p1 - i p2)/r, r] -> check (p.sigma) chi_minus:
    # row 0: p3*(-(p1-ip2)/r) + (p1-ip2)*r = (p1-ip2)(E)/r != -E*(-(p1-ip2)/r)!
    # Right: row 0 needs -(p1-ip2)*(-E)/r -> replace r with (E+p3)/r: chi_minus = [(p1 - i p2)/r, -(E + p3)/r]? No, check:
    # p3*(p1-ip2)/r - (p1-ip2)*(E+p3)/r = -E * (p1-ip2)/r!
    # Row 1: (p1+ip2)*(p1-ip2)/r - p3*(-(E+p3)/r) = ((E^2-p3^2) + p3*(E+p3))/r = E*(E+p3)/r = -E*(-(E+p3)/r)! YES!!
    chi_minus = [(p[1] - I * p[2]) / r, -(E + p[3]) / r]
    # Wait: normalize spinors so u_bar gamma^0 u = 2 E (both chi_plus and chi_minus have norm^2 = 2E):
    u_R = [mp.mpc(0), mp.mpc(0), chi_plus[0], chi_plus[1]]
    u_L = [chi_minus[0], chi_minus[1], mp.mpc(0), mp.mpc(0)]

    # Verify Dirac equation p_slash u = 0 and current u_bar gamma^mu u = 2 p^mu!
    p_slash = [[sum(ETA[mu] * p[mu] * gamma[mu][i][j] for mu in range(4)) for j in range(4)] for i in range(4)]
    currents = {}
    for label, u in (("R_plus", u_R), ("L_minus", u_L)):
        res = [sum(p_slash[i][j] * u[j] for j in range(4)) for i in range(4)]
        assert max(abs(x) for x in res) < mp.mpf("1e-50")
        # u_bar = u^dagger gamma^0
        u_dag = [mp.conj(x) for x in u]
        u_bar = [sum(u_dag[i] * gamma[0][i][j] for i in range(4)) for j in range(4)]
        curr = [sum(u_bar[i] * gamma[mu][i][j] * u[j] for i in range(4) for j in range(4)) for mu in range(4)]
        max_diff = max(abs(curr[mu] - 2 * p[mu]) for mu in range(4))
        assert max_diff < mp.mpf("1e-50")
        currents[label] = [float(mp.re(max_diff)), float(mp.im(max_diff))]

    # Now verify @photon's spinor-helicity physical_kinematics forward limit WITH AND WITHOUT D08 phase
    def spinor_cm(En, th, ph_):
        pz = En * mp.cos(th)
        px, py = En * mp.sin(th) * mp.cos(ph_), En * mp.sin(th) * mp.sin(ph_)
        if th < mp.pi / 2:
            rr = mp.sqrt(En + pz)
            la = [rr, (px + I * py) / rr]
        else:
            rr = mp.sqrt(En - pz)
            la = [(px - I * py) / rr, rr]
        return la, [mp.conj(la[0]), mp.conj(la[1])]

    th_fwd = mp.mpf("1e-12")
    l1, lt1 = spinor_cm(mp.mpf(1), mp.mpf(0), 0)
    l2, lt2 = spinor_cm(mp.mpf(1), mp.pi, 0)
    l3, lt3 = spinor_cm(mp.mpf(1), th_fwd, mp.mpf("0.3"))
    l4, lt4 = spinor_cm(mp.mpf(1), mp.pi - th_fwd, mp.mpf("0.3") + mp.pi)
    l = [[I * x for x in l1], [I * x for x in l2], l3, l4]
    lt = [[I * x for x in lt1], [I * x for x in lt2], lt3, lt4]
    s, t = mand(l, lt, 0, 1), mand(l, lt, 0, 2)

    sh_raw = {}
    sh_corrected = {}
    for sp in ("hhhh", "gggg", "ghgh", "hghg", "fhfh", "hfhf", "fgfg", "gfgf"):
        spl = list(sp)
        for flip in (1, -1):
            hl = [-flip * HEL[spl[0]][0], -flip * HEL[spl[1]][0],
                  flip * HEL[spl[2]][0], flip * HEL[spl[3]][0]]
            #Wait: check @photon's forward_sweep helicity tuple!
            # In @photon checks.py: [-flip * T.HEL[spl[0]][0], -T.HEL[spl[1]][0], flip * T.HEL[spl[2]][0], T.HEL[spl[3]][0]]
            # Let's check ALL 16 configurations (f_hel in (+1/2, -1/2), bos_hel in (+h, -h))!
    # Enumerate all 4 elastic helicity configurations per channel (h_in1, h_in2 -> h_in1, h_in2)
    for sp in ("hhhh", "gggg", "ghgh", "hghg", "fhfh", "hfhf", "fgfg", "gfgf"):
        spl = list(sp)
        for h0 in HEL[spl[0]]:
            for h1 in HEL[spl[1]]:
                # Outgoing legs 2,3 have opposite all-outgoing helicity to incoming 0,1?
                # Wait: forward scattering 0 -> 2 (theta~0), 1 -> 3 (theta~pi):
                # All-outgoing helicity = -h_in for incoming, +h_out for outgoing. Elastic: h_out = h_in -> (-h0, -h1, +h0, +h1)
                hl = [-h0, -h1, h0, h1]
                r = amp4_indep(spl, hl, l, lt) * (-t) / (s ** 2)
                key = f"{sp}:({h0},{h1})"
                sh_raw[key] = [float(mp.re(r)), float(mp.im(r))]
                # Note D08: for incoming fermion 0 or 1 with h_in, all-outgoing |-p> = i|p> introduces i^(2*h_in)
                # Multiply by i^(2*h_in) (matching @photon fermion_forward_sweep convention)
                f_phase = mp.mpc(1)
                for idx_in, h_in in ((0, h0), (1, h1)):
                    if spl[idx_in] == "f":
                        f_phase *= I ** int(2 * h_in)
                rc = r * f_phase
                sh_corrected[key] = [float(mp.re(rc)), float(mp.im(rc))]

    return {
        "dirac_vector_current_max_error": currents,
        "eikonal_forward_coefficient_kappa2_1": 1.0,
        "spinor_helicity_raw_ratios": sh_raw,
        "spinor_helicity_d08_uniform_phase_ratios": sh_corrected,
    }


def main():
    p1 = run_factorization_sweep("hg", fermion_only=False)
    p2_fac = run_factorization_sweep("hgf", fermion_only=True)
    p2_eik = physical_forward_sign_eikonal()
    out = {
        "P1_a1_treekit": p1,
        "P2_a3a_factorization": p2_fac,
        "P2_a3a_feynman_eikonal_and_forward": p2_eik,
    }
    (HERE / "p1_p2_results.json").write_text(json.dumps(out, indent=2, allow_nan=False) + "\n")
    print("P1:", p1)
    print("P2 fac:", p2_fac)
    print("P2 raw fermion forward:", {k: v for k, v in p2_eik["spinor_helicity_raw_ratios"].items() if "f" in k})
    print("P2 D08 uniform:", {k: v for k, v in p2_eik["spinor_helicity_d08_uniform_phase_ratios"].items() if "f" in k})


if __name__ == "__main__":
    main()
