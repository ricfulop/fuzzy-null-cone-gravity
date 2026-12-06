"""Unit A3a-2: first-principles check of the fermion phase convention D08.

Neutral massless Dirac fermion + photon via single graviton exchange, computed from stress
tensors with PHYSICAL (uncrossed) wavefunctions:
    M_Feyn = (kappa/2)^2 [T_f . T_g] / (-t),   (kappa/2 = 1; both T traceless on shell)
    T_f^{mu nu} = (1/2)(J^mu Q^nu + J^nu Q^mu),  J = (1/2) ubar(k3) gamma u(k1),  Q = k1 + k3
    T_g^{mu nu} = -(F2^{mu a} F4*^nu_a + F4*^{mu a} F2^nu_a) + (1/2) eta^{mu nu} F2.F4*
                  (Maxwell T = -F^{mu a}F^nu_a + 1/4 eta F^2, T^00 = (E^2+B^2)/2 > 0, mostly-minus;
                   transition bilinear of two photon states; checked T_g^00 > 0 forward)
The overall sign is the attractive one (static limit: positive M, i.e. V < 0).  In the forward
limit T_f -> 2 k1 k1 and T_g -> 2 k2 k2, so M_Feyn -> s^2/(-t) for every helicity.

The test: M_kit * i^(2 h_in) / M_Feyn must equal 1 at every scattering angle and azimuth, for
all four helicity-preserving configurations.  This promotes D08 from a forward-limit
convention to a statement about the full amplitude.
"""
from __future__ import annotations

import mpmath as mp

import treekit as T

ETA = [1, -1, -1, -1]
TG_SIGN = 1  # mutation hook: -1 reproduces the wrong-sign stress tensor


def vec(lam, lamt):
    """Four-vector n^mu with n^0 1 + n^i sigma^i = lam lamt^T (same map as p = lambda lambdatilde)."""
    N = [[lam[a] * lamt[b] for b in range(2)] for a in range(2)]
    return [(N[0][0] + N[1][1]) / 2, (N[0][1] + N[1][0]) / 2,
            mp.mpc(0, 1) * (N[0][1] - N[1][0]) / 2, (N[0][0] - N[1][1]) / 2]


def dot(a, b):
    return sum(ETA[m] * a[m] * b[m] for m in range(4))


def pol(lam_k, lamt_k, h, ref=(mp.mpf("0.3"), mp.mpf("0.7"))):
    """Photon polarisation of physical helicity h (spinor construction, reference q real).

    With p = lambda lambdatilde in the chart of treekit.physical_kinematics, the structure
    q lambdatilde_k / <q k> carries physical helicity -1 (e.g. e_x + i e_y along -z), so the
    physical helicity-h vector uses the h < 0 branch below for h > 0 and vice versa.
    """
    q, qt = list(ref), list(ref)
    r2 = mp.sqrt(2)
    if h < 0:
        aq = q[0] * lam_k[1] - q[1] * lam_k[0]
        return [r2 * c / aq for c in vec(q, lamt_k)]
    sq = lamt_k[0] * qt[1] - lamt_k[1] * qt[0]
    return [r2 * c / sq for c in vec(lam_k, qt)]


def fs(k, e):
    """F^{mu nu} up to the overall plane-wave phase (cancels in the bilinear T_g up to sign)."""
    return [[k[a] * e[b] - k[b] * e[a] for b in range(4)] for a in range(4)]


def feyn(theta, phi, h_f, h_g):
    """Physical helicity-preserving f(k1,h_f) g(k2,h_g) -> f(k3,h_f) g(k4,h_g), CM energy 1 per leg."""
    l, lt = T.physical_kinematics(mp.mpf(1), theta, phi)
    I = mp.mpc(0, 1)
    phys = [[c / I for c in l[0]], [c / I for c in l[1]], l[2], l[3]]  # undo crossing on legs 1,2
    physt = [[c / I for c in lt[0]], [c / I for c in lt[1]], lt[2], lt[3]]
    k = [vec(phys[i], physt[i]) for i in range(4)]
    # fermion current: h_f = +1/2 uses lambda(in) lambdatilde(out); h_f = -1/2 the mirror
    J = vec(phys[0], physt[2]) if h_f > 0 else vec(phys[2], physt[0])
    Q = [k[0][m] + k[2][m] for m in range(4)]
    Tf = [[(J[a] * Q[b] + J[b] * Q[a]) / 2 for b in range(4)] for a in range(4)]
    e2 = pol(phys[1], physt[1], h_g)
    e4c = [mp.conj(c) for c in pol(phys[3], physt[3], h_g)]
    F2, F4 = fs(k[1], e2), fs(k[3], e4c)

    def low(M):
        return [[ETA[a] * ETA[b] * M[a][b] for b in range(4)] for a in range(4)]
    F4l, F2l = low(F4), low(F2)
    FF = sum(F2[a][b] * F4l[a][b] for a in range(4) for b in range(4))
    Tg = [[TG_SIGN * (-sum(F2[a][c] * ETA[c] * F4[b][c] + F4[a][c] * ETA[c] * F2[b][c] for c in range(4))
                      + (ETA[a] if a == b else 0) * FF / 2) for b in range(4)] for a in range(4)]
    TT = sum(ETA[a] * ETA[b] * Tf[a][b] * Tg[a][b] for a in range(4) for b in range(4))
    t = dot([k[0][m] - k[2][m] for m in range(4)], [k[0][m] - k[2][m] for m in range(4)])
    M_f = TT / (-t)
    feyn.last_energy_densities = (Tf[0][0], Tg[0][0])
    # kit amplitude, all outgoing labels = (-h_in, -h_in, +h_out, +h_out)
    hl = [-h_f, -h_g, h_f, h_g]
    M_k = T.amp4(["f", "g", "f", "g"], hl, l, lt) * I ** int(2 * h_f)
    return M_k, M_f


def forward_energy_densities(theta="1e-8"):
    """T_f^00 and T_g^00 near the forward limit (must both be +2 E^2 = +2)."""
    mp.mp.dps = 40
    out = {}
    for hf in (T.HALF, -T.HALF):
        for hg in (1, -1):
            feyn(mp.mpf(theta), mp.mpf(0), hf, hg)
            tf, tg = feyn.last_energy_densities
            out[f"hf{'+' if hf > 0 else '-'}hg{'+' if hg > 0 else '-'}"] = [float(mp.re(tf)), float(mp.re(tg))]
    return out


def sweep():
    mp.mp.dps = 40
    half = T.HALF
    worst, worst_mod, n = mp.mpf(0), mp.mpf(0), 0
    ratios = {}
    for hf in (half, -half):
        for hg in (1, -1):
            for th in ("0.2", "0.9", "1.7", "2.6"):
                for ph in ("0.0", "0.4", "2.3"):
                    mk, mf = feyn(mp.mpf(th), mp.mpf(ph), hf, hg)
                    r = mk / mf
                    n += 1
                    worst = max(worst, abs(r - 1))
                    worst_mod = max(worst_mod, abs(abs(r) - 1))
                    ratios[f"hf{'+' if hf > 0 else '-'}hg{'+' if hg > 0 else '-'}:th{th}:ph{ph}"] = [
                        float(mp.re(r)), float(mp.im(r))]
    return {"n_points": n, "max_abs_ratio_minus_1": float(worst),
            "max_abs_modulus_minus_1": float(worst_mod)}, ratios
