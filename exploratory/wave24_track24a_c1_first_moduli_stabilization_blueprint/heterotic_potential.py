"""Task 2: explicit 4D N = 1 potentials for the heterotic targets H1 (22B) and H2 (BHOP).

Conventions (Cicoli-de Alwis-Westphal arXiv:1304.1809, Eqs. 2.1-2.4, 3.43, A.4-A.5):
  K = -ln(2 s) - ln V(t),  V = (1/6) kappa_ijk t^i t^j t^k,  t = Re T (curve volumes in l_s^2, l_s = 2 pi sqrt(a')),
  s = Re S = e^(-2 phi) V / (4 pi)  =>  g_s^2 = V / (4 pi s),  alpha_GUT^-1 = 4 pi Re f_vis,
  W = W0 + A exp(-lam (S - beta.T/2)) + sum_i B_i exp(-2 pi T_i),  lam = 8 pi^2 / C2(G_hid),
  m_3/2 = e^(K/2) |W| M_P = |W| / sqrt(2 s V) M_P (the complex-structure factor ||Omega||^2 set to 1, stated).
The complex-structure F-terms are assumed solved (flux / fractional Chern-Simons) and enter only through W0.

Exact topology (Fractions): tetraquadric P1^4[2,2,2,2] (CICY 7862) Euler number and c2.J_i, the 22B
Bianchi margins c2(TX) - c2(V) on the four Mori generators, and the BHOP cover pairings with the hidden
L + L^-1 and the five-brane class.
"""
from __future__ import annotations

import itertools
import math
from fractions import Fraction

import mpmath as mp
import numpy as np

ZETA3 = 1.2020569031595942
MP_GEV = 2.435e18
LAM_E8 = 8 * math.pi**2 / 30
LAM_E7 = 8 * math.pi**2 / 18

# ---------------------------------------------------------------- exact topology


def _mul(p, q, nvar, maxdeg):
    """Product of square-free polynomials in J_1..J_n with J_i^2 = 0 (dict frozenset -> Fraction)."""
    out = {}
    for a, x in p.items():
        for b, y in q.items():
            if a & b or len(a) + len(b) > maxdeg:
                continue
            k = a | b
            out[k] = out.get(k, Fraction(0)) + x * y
    return out


def tetraquadric_topology():
    """P1^4[2,2,2,2]: c(TX) = prod_i (1+J_i)^2 / (1 + 2H), H = sum J_i; integrals over X are
    integrals over P1^4 of (.) * 2H with J_1 J_2 J_3 J_4 = 1."""
    n = 4
    one = {frozenset(): Fraction(1)}
    J = [{frozenset([i]): Fraction(1)} for i in range(n)]
    H = {frozenset([i]): Fraction(1) for i in range(n)}
    num = one
    for i in range(n):
        f = {frozenset(): Fraction(1), frozenset([i]): Fraction(1)}
        num = _mul(_mul(num, f, n, n), f, n, n)
    inv = one
    term = one
    for _ in range(4):
        term = _mul(term, {k: -2 * v for k, v in H.items()}, n, n)
        for k, v in term.items():
            inv[k] = inv.get(k, Fraction(0)) + v
    c = _mul(num, inv, n, n)
    c2 = {k: v for k, v in c.items() if len(k) == 2}
    c3 = {k: v for k, v in c.items() if len(k) == 3}
    twoH = {k: 2 * v for k, v in H.items()}
    top = frozenset(range(n))

    def integrate(p):
        return _mul(p, twoH, n, n).get(top, Fraction(0))

    chi = integrate(c3)
    c2J = [integrate(_mul(c2, J[i], n, n)) for i in range(n)]
    kappa = {}
    for a, b, cc in itertools.combinations_with_replacement(range(n), 3):
        v = integrate(_mul(_mul(J[a], J[b], n, n), J[cc], n, n))
        if v:
            kappa[(a, b, cc)] = v
    order = 4  # free Z2 x Z2
    h11 = 4  # favorable: all four ambient classes, invariant under the 22B action
    chi_q = chi / order
    h21_q = h11 - chi_q / 2
    return {"chi_cover": int(chi), "c2_dot_J_cover": [int(x) for x in c2J],
            "kappa_cover": {str(k): int(v) for k, v in kappa.items()},
            "quotient_order": order, "chi_quotient": int(chi_q), "h11_quotient": h11, "h21_quotient": int(h21_q)}


# 22B C2-PASS line-bundle models: cover pairings c2(V).J_i (22B handoff_22b.json, candidates.*.c2V;
# file sha256 recorded in sources.tsv).  Effective five-brane class iff every pairing of c2(TX) - c2(V)
# with the Mori generators C^i (dual to the nef J_i of the favorable P1^4 ambient) is >= 0.
C2V_22B = {
    "bcl_v0": (24, 8, 20, 12), "m1": (20, 0, 20, 8), "m2": (24, 12, 20, 8), "m4": (6, -6, 14, 14),
    "m5": (8, -4, 12, 16), "m7": (14, 10, 10, 10), "m8": (18, 6, 18, 18),
}


# 22B line-bundle sums V = sum_a L_a on the cover (22B candidates_frozen.json, aglp_models and bcl.v0; that file's
# sha256 at the 22B branch is recorded in sources.tsv).  Only the C2-PASS models are listed.
LINE_BUNDLES_22B = {
    "bcl_v0": [(-1, 0, 0, 1), (-1, -3, 2, 2), (0, 1, -1, 0), (1, 1, 0, -2), (1, 1, -1, -1)],
    "m1": [(1, -3, 0, 2), (0, 1, 0, -1), (0, 1, 0, -1), (0, 0, -1, 1), (-1, 1, 1, -1)],
    "m2": [(1, -1, -1, 1), (1, -2, 0, 1), (0, 0, -1, 1), (-1, 2, 2, -3), (-1, 1, 0, 0)],
    "m4": [(1, 0, -2, -1), (1, -2, 1, 2), (0, 0, 1, -1), (-1, 1, 0, 0), (-1, 1, 0, 0)],
    "m5": [(1, 0, -2, -1), (1, -2, 2, 1), (0, 0, 1, -1), (-1, 1, 0, 0), (-1, 1, -1, 1)],
    "m7": [(1, 0, -2, 1), (1, -2, 1, 0), (0, 1, 1, -2), (-1, 1, 0, 0), (-1, 0, 0, 1)],
    "m8": [(1, 0, -1, 0), (1, -3, 2, 0), (0, 1, 0, -1), (0, 1, 0, -1), (-2, 1, -1, 2)],
}


def slopes_symmetric_ray_22b():
    """Tree-level slopes mu(L_a) = kappa_ijk k^i t^j t^k on the symmetric ray t_i = t (cover kappa: 2 for
    distinct i, j, k), in units of t^2: mu = 12 sum_i k_i (exact integers).  A line-bundle sum is polystable
    where every mu(L_a) = 0, so the symmetric stabilized point lies in its tree-level D-flat, polystable locus
    iff every entry vanishes.  One-loop FI corrections (order g_s^2) are not computed."""
    kap = tetraquadric_topology()["kappa_cover"]
    out = {}
    for name, bundles in LINE_BUNDLES_22B.items():
        mus = []
        for k in bundles:
            mu = 0
            for key, v in kap.items():
                i, j, l = (int(c) for c in key.strip("()").split(","))
                # kappa stored once per unordered triple of distinct indices: sum the 6 orderings
                mu += v * 2 * (k[i] + k[j] + k[l])
            mus.append(mu)
        out[name] = {"c1_zero": [sum(col) for col in zip(*bundles)] == [0, 0, 0, 0], "mu_over_t2": mus,
                     "symmetric_ray_polystable_tree": all(m == 0 for m in mus)}
    return out


def bianchi_22b():
    top = tetraquadric_topology()
    c2T = top["c2_dot_J_cover"]
    out = {}
    for name, c2v in C2V_22B.items():
        w = [a - b for a, b in zip(c2T, c2v)]
        out[name] = {"fivebrane_cover_pairings": w, "margin": min(w)}
    return out


# BHOP (Braun-He-Ovrut-Pantev) Schoen cover: nonzero triple intersections of (tau1, tau2, phi)
BHOP_TRIPLES = {(0, 0, 1): 3, (0, 1, 1): 3, (0, 1, 2): 9}


def _triple(x, y, z):
    return sum(x[i] * y[j] * z[k] * BHOP_TRIPLES.get(tuple(sorted((i, j, k))), 0)
               for i, j, k in itertools.product(range(3), repeat=3))


def bhop_topology():
    """Cover pairings with (tau1, tau2, phi): c2(TX) = 12 tau1^2 + 12 tau2^2, visible
    c2(V) = tau1^2 + 4 tau2^2 + 4 tau1 tau2 (BHOP), hidden L + L^-1 with c1(L) = tau1 + 2 tau2 + 3 phi
    (c2 = -c1(L)^2), five-brane W = c2(TX) - c2(V) - c2(V_hid); quotient pairings = cover / 9."""
    basis = [(1, 0, 0), (0, 1, 0), (0, 0, 1)]
    t1, t2 = (1, 0, 0), (0, 1, 0)

    def pair(cls, d):
        return sum(n * _triple(a, b, d) for n, a, b in cls)

    c2T = [(12, t1, t1), (12, t2, t2)]
    c2V = [(1, t1, t1), (4, t2, t2), (4, t1, t2)]
    L = (1, 2, 3)
    c2H = [(-1, L, L)]
    pT = [pair(c2T, d) for d in basis]
    pV = [pair(c2V, d) for d in basis]
    pH = [pair(c2H, d) for d in basis]
    W = [a - b - c for a, b, c in zip(pT, pV, pH)]
    Wq = [Fraction(x, 9) for x in W]
    kappa_q = {str(k): str(Fraction(v, 9)) for k, v in BHOP_TRIPLES.items()}
    return {"c2T_cover": pT, "c2V_cover": pV, "c2Vhid_cover": pH, "fivebrane_cover": W,
            "fivebrane_quotient": [str(x) for x in Wq], "margin": float(min(Wq)),
            "fivebrane_integral": all(x.denominator == 1 for x in Wq),
            "kappa_quotient": kappa_q, "chi": 0, "h11": 3, "h21": 3}


def kappa_tensor(model):
    if model == "22B":
        K = np.zeros((4, 4, 4))
        for i, j, k in itertools.permutations(range(4), 3):
            K[i, j, k] = 2.0 / 4.0  # cover kappa_ijk = 2 (distinct), quotient by |Gamma| = 4
        return K
    if model == "BHOP":
        K = np.zeros((3, 3, 3))
        for key, v in BHOP_TRIPLES.items():
            for p in set(itertools.permutations(key)):
                K[p] = v / 9.0
        return K
    raise ValueError(model)


# ---------------------------------------------------------------- N = 1 supergravity potential


class HetEFT:
    """Fields z = (S, T_1..T_n) complex.  mpmath throughout (dps set by the caller)."""

    def __init__(self, kappa, W0, A, lam, beta, B, mu=2 * math.pi):
        self.k = kappa
        self.n = kappa.shape[0]
        self.W0, self.A, self.lam = mp.mpf(W0), mp.mpf(A), mp.mpf(lam)
        self.beta = [mp.mpf(x) for x in beta]
        self.B = [mp.mpf(x) for x in B]
        self.mu = mp.mpf(mu)

    def vol(self, t):
        n, k = self.n, self.k
        V = mp.mpf(0)
        Vi = [mp.mpf(0)] * n
        Vij = mp.matrix(n, n)
        for i in range(n):
            for j in range(n):
                for l in range(n):
                    c = k[i, j, l]
                    if c:
                        V += c * t[i] * t[j] * t[l] / 6
                        Vi[i] += c * t[j] * t[l] / 2
                        Vij[i, j] += c * t[l]
        return V, Vi, Vij

    def parts(self, z):
        S, T = z[0], z[1:]
        s = mp.re(S)
        t = [mp.re(x) for x in T]
        V, Vi, Vij = self.vol(t)
        n = self.n
        # K and derivatives (holomorphic index; K depends on real parts only)
        K = -mp.log(2 * s) - mp.log(V)
        KI = [-1 / (2 * s)] + [-Vi[i] / (2 * V) for i in range(n)]
        G = mp.matrix(n + 1, n + 1)
        G[0, 0] = 1 / (4 * s**2)
        for i in range(n):
            for j in range(n):
                G[i + 1, j + 1] = (-Vij[i, j] / V + Vi[i] * Vi[j] / V**2) / 4
        E = self.A * mp.exp(-self.lam * (S - sum(b * x for b, x in zip(self.beta, T)) / 2))
        Wi = [self.B[i] * mp.exp(-self.mu * T[i]) for i in range(n)]
        W = self.W0 + E + sum(Wi)
        dW = [-self.lam * E] + [self.lam * self.beta[i] / 2 * E - self.mu * Wi[i] for i in range(n)]
        DW = [dW[a] + KI[a] * W for a in range(n + 1)]
        return {"K": K, "G": G, "W": W, "DW": DW, "V": V, "s": s, "t": t, "E": E}

    def potential(self, z):
        p = self.parts(z)
        Gi = p["G"] ** -1
        n1 = self.n + 1
        F = mp.mpf(0)
        for a in range(n1):
            for b in range(n1):
                F += Gi[a, b] * p["DW"][a] * mp.conj(p["DW"][b])
        return mp.re(mp.exp(p["K"]) * (F - 3 * abs(p["W"]) ** 2))

    def susy_solve(self, s0, t0):
        n = self.n

        def eqs(*x):
            z = [mp.mpc(x[0], 0)] + [mp.mpc(v, 0) for v in x[1:]]
            return [mp.re(d) for d in self.parts(z)["DW"]]

        sol = mp.findroot(eqs, [mp.mpf(s0)] + [mp.mpf(v) for v in t0], tol=mp.mpf(10) ** (-mp.mp.dps + 8),
                          maxsteps=200)
        x = [sol[i] for i in range(n + 1)]
        return [mp.mpc(v, 0) for v in x]

    def hessian(self, z, rel=mp.mpf("1e-7")):
        """Real Hessian of V in (Re S, Re T_i, Im S, Im T_i), finite differences at high precision."""
        n1 = self.n + 1
        x0 = [mp.re(v) for v in z] + [mp.im(v) for v in z]
        hs = [rel * max(abs(v), 1) for v in x0]

        def f(x):
            return self.potential([mp.mpc(x[a], x[a + n1]) for a in range(n1)])

        m = 2 * n1
        H = mp.matrix(m, m)
        f0 = f(x0)
        for a in range(m):
            for b in range(a, m):
                if a == b:
                    xp, xm = list(x0), list(x0)
                    xp[a] += hs[a]
                    xm[a] -= hs[a]
                    H[a, a] = (f(xp) - 2 * f0 + f(xm)) / hs[a] ** 2
                else:
                    acc = mp.mpf(0)
                    for sa, sb in ((1, 1), (1, -1), (-1, 1), (-1, -1)):
                        xx = list(x0)
                        xx[a] += sa * hs[a]
                        xx[b] += sb * hs[b]
                        acc += sa * sb * f(xx)
                    H[a, b] = H[b, a] = acc / (4 * hs[a] * hs[b])
        return H, f0


def vacuum_record(eft, z, chi, hidden_c2):
    """Control data at a vacuum z of eft."""
    p = eft.parts(z)
    s, t, V = p["s"], p["t"], p["V"]
    H, V0 = eft.hessian(z)
    ev = sorted(float(x) for x in mp.eigsy(H)[0])
    absV0 = abs(float(V0))
    W = complex(p["W"])
    m32 = abs(W) / math.sqrt(2 * float(s) * float(V))
    g_s = math.sqrt(float(V) / (4 * math.pi * float(s)))
    tmin = min(float(x) for x in t)
    xi = ZETA3 * abs(chi) / (2 * (2 * math.pi) ** 3)
    beta_t = sum(float(b) * float(x) for b, x in zip(eft.beta, t)) / 2
    Wwi = max((abs(float(b)) * math.exp(-2 * math.pi * float(x)) for b, x in zip(eft.B, t)), default=0.0)
    return {
        "s": float(s), "t": [float(x) for x in t], "V_str": float(V), "g_s": g_s, "t_min": tmin,
        "alpha_GUT_inv_tree": 4 * math.pi * float(s),
        "Re_f_vis": float(s) + beta_t, "Re_f_hid": float(s) - beta_t,
        "loop_ratio_threshold": abs(beta_t) / float(s),
        "W": abs(W), "V0": float(V0), "m32_over_MP": m32, "m32_GeV": m32 * MP_GEV,
        "eps_alpha_prime_xi": xi / (2 * float(V)),
        "eps_two_instanton": (Wwi / abs(W)) * math.exp(-2 * math.pi * tmin) if Wwi else 0.0,
        "hess_min_over_absV0": ev[0] / absV0 if absV0 else None,
        "hess_eigs_over_absV0": [x / absV0 for x in ev] if absV0 else None,
        "n_zero_modes": int(sum(1 for x in ev if abs(x) < 1e-12 * max(abs(y) for y in ev))),
        "susy_residual": max(abs(complex(d)) for d in p["DW"]),
        "hidden_c2_note": hidden_c2,
    }


def thresholds_only_nogo(model="22B", s=2.0, t_scale=1.2, lam=LAM_E8, A=1.0, dps=30):
    """CdAW Eq. 3.44-3.46 reproduced: with B = 0 the SUSY conditions force beta_i = -2 s V_i / V, i.e.
    Re f_hid(1-loop) = 3 s and Re f_vis = -2 s.  We build the vacuum, verify D W = 0 and evaluate both."""
    mp.mp.dps = dps
    k = kappa_tensor(model)
    n = k.shape[0]
    t = [t_scale] * n
    V = sum(k[i, j, l] * t[i] * t[j] * t[l] for i in range(n) for j in range(n) for l in range(n)) / 6
    Vi = [sum(k[i, j, l] * t[j] * t[l] for j in range(n) for l in range(n)) / 2 for i in range(n)]
    beta = [-2 * s * x / V for x in Vi]
    E = A * math.exp(-lam * (s - sum(b * x for b, x in zip(beta, t)) / 2))
    W0 = -(2 * lam * s + 1) * E
    eft = HetEFT(k, W0, A, lam, beta, [0.0] * n)
    z = [mp.mpc(s, 0)] + [mp.mpc(x, 0) for x in t]
    p = eft.parts(z)
    rec = vacuum_record(eft, z, chi=-32 if model == "22B" else 0, hidden_c2="trivial hidden bundle")
    rec.update({"W0": W0, "beta": beta, "susy_residual_built": max(abs(complex(d)) for d in p["DW"]),
                "Re_f_hid_1loop_over_tree": -sum(b * x for b, x in zip(beta, t)) / 2 / s})
    return rec


def wsi_branch(model, W0, A, lam, B, s0=2.5, t0=1.0, dps=30):
    """SUSY AdS vacuum with one worldsheet-instanton term per Mori generator (assumed B_i = B), no threshold."""
    mp.mp.dps = dps
    k = kappa_tensor(model)
    n = k.shape[0]
    eft = HetEFT(k, W0, A, lam, [0.0] * n, [B] * n)
    try:
        z = eft.susy_solve(s0, [t0] * n)
    except (ValueError, ZeroDivisionError):
        return None
    # reject the spurious roots at the runaway (every F-term -> 0 as s, t -> infinity)
    if not all(mp.mpf("0.05") < mp.re(x) < 50 for x in z):
        return None
    p = eft.parts(z)
    if max(abs(d) for d in p["DW"]) > mp.mpf(10) ** (-dps // 2) * abs(p["W"]):
        return None
    return vacuum_record(eft, z, chi=-32 if model == "22B" else 0, hidden_c2="see bianchi")


def grid(model, lam, W0s=(-0.1, -0.05, -0.01, -0.005), As=(0.1, 1.0, 10.0), Bs=(0.1, 1.0, 12.0)):
    rows = []
    for W0, A, B in itertools.product(W0s, As, Bs):
        r = wsi_branch(model, W0, A, lam, B)
        if r is None:
            rows.append({"W0": W0, "A": A, "B": B, "found": False})
            continue
        r.update({"W0": W0, "A": A, "B": B, "found": True})
        rows.append(r)
    return rows


def nonsusy_search(model="22B", lam=LAM_E8, beta0s=(-0.1, -0.02, 0.02, 0.1), W0s=(-0.1, -0.01), A=1.0, seed=7):
    """Thresholds only (B = 0): numerical search for any local minimum of V (SUSY or not) in the region
    s in [0.3, 30], t_i in [0.3, 30] with Re f_vis > 0 and Re f_hid > 0.  Fields restricted to the symmetric
    ray t_i = t (the slope-zero ray of the 22B split locus) and axions at their extremal values; a candidate is
    then checked with the full Hessian.  Returns the list of interior local minima found (expected empty)."""
    from scipy.optimize import minimize

    mp.mp.dps = 20
    k = kappa_tensor(model)
    n = k.shape[0]
    rng = np.random.default_rng(seed)
    found = []
    tried = 0
    for b0, W0 in itertools.product(beta0s, W0s):
        eft = HetEFT(k, W0, A, lam, [b0] * n, [0.0] * n)

        def f(x):
            if not (math.log(0.1) < x[0] < math.log(100) and math.log(0.1) < x[1] < math.log(100)):
                return 1e30
            s, t = math.exp(x[0]), math.exp(x[1])
            return float(eft.potential([mp.mpc(s, 0)] + [mp.mpc(t, 0)] * n)) * 1e6

        for _ in range(4):
            tried += 1
            x0 = [rng.uniform(math.log(0.5), math.log(10)), rng.uniform(math.log(0.5), math.log(10))]
            res = minimize(f, x0, method="Nelder-Mead", options={"xatol": 1e-6, "fatol": 1e-12, "maxiter": 400})
            s, t = math.exp(res.x[0]), math.exp(res.x[1])
            interior = 0.3 < s < 30 and 0.3 < t < 30 and res.fun < 1e29
            fvis = s + b0 * n * t / 2
            if interior and fvis > 0 and res.success:
                z = [mp.mpc(s, 0)] + [mp.mpc(t, 0)] * n
                H, _ = eft.hessian(z)
                ev = [float(x) for x in mp.eigsy(H)[0]]
                if min(ev) > 0:
                    found.append({"beta0": b0, "W0": W0, "s": s, "t": t, "min_eig": min(ev)})
    return {"n_starts": tried, "minima": found}


def run(dps=30):
    out = {"tetraquadric": tetraquadric_topology(), "bianchi_22B": bianchi_22b(), "bhop": bhop_topology(),
           "slopes_symmetric_ray_22B": slopes_symmetric_ray_22b()}
    out["thresholds_only_22B"] = thresholds_only_nogo("22B", dps=dps)
    out["thresholds_only_BHOP"] = thresholds_only_nogo("BHOP", lam=LAM_E7, dps=dps)
    out["wsi_grid_22B"] = grid("22B", LAM_E8)
    out["wsi_grid_BHOP"] = grid("BHOP", LAM_E7)
    out["nonsusy_search_22B"] = nonsusy_search("22B")
    return out


if __name__ == "__main__":
    import json
    import time
    from pathlib import Path

    t0 = time.process_time()
    res = run()
    res["cpu_seconds"] = round(time.process_time() - t0, 1)
    p = Path(__file__).resolve().parent / "results" / "heterotic.json"
    p.write_text(json.dumps(res, indent=1, allow_nan=False) + "\n")
    print("heterotic cpu", res["cpu_seconds"])
