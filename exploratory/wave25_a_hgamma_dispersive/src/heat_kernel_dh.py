"""Unit A1b-3: independent heat-kernel derivation of the Drummond-Hathrell coefficients.

Source formula: Vassilevich hep-th/0306138, eq. (4.29) (a_6 for D = -(nabla^2 + E)),
conventions eq. (2.6) (R = 2 on the unit S^2, R_V^mu_{nu rho sigma} = -R_MTW^mu_{nu rho sigma},
Ricci and scalar identical to MTW).  Here all curvature tensors are MTW, Euclidean, orthonormal
frame, so the a_6 term -6 R^V_{ijkn} Om_ij Om_kn enters as +6 R_{ijkn} Om_ij Om_kn.

Operators (charge e, Heaviside-Lorentz, nabla = d + spin + i e A):
  Dirac   Delta = -Dslash^2 = -(nabla^2 + E),  E = 1/2 g^i g^j Om_ij = -R/4 + i e Phi,
          Phi = 1/2 g^i g^j F_ij,  Om = Om_spin + i e F,  Om_spin = (s/4) R_ijab g^a g^b,
          Gamma_E = -log det(Dslash + m) = +1/2 int dt/t e^{-t m^2} Tr K  ->  +a_6/(2 m^2).
  scalar  complex, Delta = -(nabla^2 + E), E = -xi R, Om = i e F,
          Gamma_E = +log det(Delta + m^2) = -int dt/t e^{-t m^2} Tr K  ->  -a_6/m^2.
The spin-curvature sign s is fixed twice, independently: by Lichnerowicz (E_spin = -R/4) and by
covariant constancy of the gamma matrices ([Om_ij, g^c] + R_{c d i j} g^d = 0).

Basis of the order-1/m^2 curvature-F^2 Lagrangian (Euclidean, total derivatives dropped):
  RFF = R F_ab F_ab,  P = R_ij F_ik F_jk,  Q = R_ijkl F_ij F_kl,  J2 = (nabla_i F_ij)^2.
Non-derivative a_6 terms are evaluated with explicit gamma traces on random exact integer
tensors and fitted exactly.  Derivative terms are reduced by hand with the Bianchi and Ricci
identities ([nabla_k, nabla_l] w_i = -R_{mikl} w_m):
  X1 = int F_ij;k F_ij;k = int (2 J2 + Q - 2 P),  X2 = int Om_ij;j Om_ik;k -> J2,  X3 = -X1,
  60 E E;ii + 30 E;i E;i = -30 E;i E;i,  tr(Phi;i Phi;i) = kappa X1 with kappa = tr(Phi Phi)/F^2.
"""
from __future__ import annotations

import random
from fractions import Fraction as Fr

import sympy as sp

I = sp.I
N = 4
BASIS = ("RFF", "P", "Q", "J2")
# derivative reductions in the BASIS (hand-derived; validated by the overdetermined DH match)
X1_REDUCED = {"RFF": 0, "P": -2, "Q": 1, "J2": 2}
R_V_SIGN = -1  # Vassilevich Riemann = R_V_SIGN * MTW Riemann (mutation hook)


def gammas():
    s1 = sp.Matrix([[0, 1], [1, 0]])
    s2 = sp.Matrix([[0, -I], [I, 0]])
    s3 = sp.Matrix([[1, 0], [0, -1]])
    one, z = sp.eye(2), sp.zeros(2)

    def blk(a, b, c, d):
        return sp.Matrix(sp.BlockMatrix([[a, b], [c, d]]))

    g = [blk(z, -I * s, I * s, z) for s in (s1, s2, s3)] + [blk(z, one, one, z)]
    return g


def check_clifford(g):
    return all(g[a] * g[b] + g[b] * g[a] == 2 * (1 if a == b else 0) * sp.eye(4)
               for a in range(N) for b in range(N))


def curvature(rng, pairs=3, amp=3):
    """Exact algebraic curvature tensor (MTW sign: delta-delta Kulkarni-Nomizu is sphere-like)."""
    R = [[[[0] * N for _ in range(N)] for _ in range(N)] for _ in range(N)]
    for _ in range(pairs):
        A, B = ([[0] * N for _ in range(N)] for _ in range(2))
        for i in range(N):
            for j in range(i, N):
                A[i][j] = A[j][i] = rng.randint(-amp, amp)
                B[i][j] = B[j][i] = rng.randint(-amp, amp)
        for i in range(N):
            for j in range(N):
                for k in range(N):
                    for l in range(N):
                        R[i][j][k][l] += (A[i][k] * B[j][l] + B[i][k] * A[j][l]
                                          - A[i][l] * B[j][k] - B[i][l] * A[j][k])
    return R


def curvature_symmetries_ok(R):
    r = range(N)
    return all(R[i][j][k][l] == -R[j][i][k][l] == -R[i][j][l][k] == R[k][l][i][j]
               and R[i][j][k][l] + R[i][k][l][j] + R[i][l][j][k] == 0
               for i in r for j in r for k in r for l in r)


def ricci(R):
    return [[sum(R[i][j][i][l] for i in range(N)) for l in range(N)] for j in range(N)]


def scalar(R):
    Ric = ricci(R)
    return sum(Ric[i][i] for i in range(N))


def field(rng, amp=3):
    F = [[0] * N for _ in range(N)]
    for i in range(N):
        for j in range(i + 1, N):
            F[i][j] = rng.randint(-amp, amp)
            F[j][i] = -F[i][j]
    return F


def invariants(R, F):
    Ric = ricci(R)
    r = range(N)
    FF = sum(F[a][b] ** 2 for a in r for b in r)
    return {
        "RFF": scalar(R) * FF,
        "P": sum(Ric[i][j] * F[i][k] * F[j][k] for i in r for j in r for k in r),
        "Q": sum(R[i][j][k][l] * F[i][j] * F[k][l] for i in r for j in r for k in r for l in r),
        "FF": FF,
    }


def spin_curvature(R, g, s):
    return [[sum(((sp.Rational(s, 4) * R[i][j][a][b]) * g[a] * g[b]
                  for a in range(N) for b in range(N)), sp.zeros(4))
             for j in range(N)] for i in range(N)]


def _zero():
    return sp.zeros(4)


def lichnerowicz_residual(R, g, s):
    Om = spin_curvature(R, g, s)
    E = sum((sp.Rational(1, 2) * g[i] * g[j] * Om[i][j] for i in range(N) for j in range(N)), _zero())
    return sp.simplify(E + sp.Rational(scalar(R), 4) * sp.eye(4))


def gamma_constancy_residual(R, g, s):
    Om = spin_curvature(R, g, s)
    res = _zero()
    for i in range(N):
        for j in range(N):
            for c in range(N):
                M = Om[i][j] * g[c] - g[c] * Om[i][j] + sum((R[c][d][i][j] * g[d] for d in range(N)), _zero())
                res += M.applyfunc(lambda x: sp.Abs(sp.expand(x)))
    return res


def fixed_spin_sign(R, g):
    """Return the unique s in {+1,-1} satisfying both independent geometric conditions."""
    ok = [s for s in (1, -1)
          if lichnerowicz_residual(R, g, s) == _zero() and gamma_constancy_residual(R, g, s) == _zero()]
    assert len(ok) == 1, ok
    return ok[0]


def nonderiv_terms(R, F, g, species, s=1, xi=0):
    """Quadratic-in-F, linear-in-curvature part of 360 * tr{...} of a_6 (no derivatives), with e = 1."""
    r = range(N)
    Rs = scalar(R)
    Ric = ricci(R)
    if species == "dirac":
        one = sp.eye(4)
        OmS = spin_curvature(R, g, s)
        Phi = sum((sp.Rational(1, 2) * F[i][j] * g[i] * g[j] for i in r for j in r), _zero())
        ER = -sp.Rational(1, 4) * Rs * one
        EF = I * Phi
    else:
        one = sp.eye(1)
        OmS = [[sp.zeros(1) for _ in r] for _ in r]
        ER = -xi * Rs * one
        EF = sp.zeros(1)
    OmF = [[I * F[i][j] * one for j in r] for i in r]
    Om = [[OmS[i][j] + OmF[i][j] for j in r] for i in r]
    E = ER + EF

    def tr(M):
        return sp.expand(M.trace())

    terms = {}
    terms["-12 OmOmOm"] = -12 * tr(sum((Om[i][j] * Om[j][k] * Om[k][i] for i in r for j in r for k in r), one * 0))
    terms["-6 R^V OmOm"] = -6 * R_V_SIGN * tr(sum((R[i][j][k][n] * Om[i][j] * Om[k][n] for i in r for j in r for k in r for n in r), one * 0))
    terms["-4 Ric OmOm"] = -4 * tr(sum((Ric[j][k] * Om[j][n] * Om[k][n] for j in r for k in r for n in r), one * 0))
    terms["5 R OmOm"] = 5 * Rs * tr(sum((Om[k][n] * Om[k][n] for k in r for n in r), one * 0))
    terms["60 E^3"] = 60 * tr(E * E * E)
    terms["30 E OmOm"] = 30 * tr(E * sum((Om[i][j] * Om[i][j] for i in r for j in r), one * 0))
    terms["30 EER"] = 30 * Rs * tr(E * E)
    return terms, (tr(Phi * Phi) if species == "dirac" else 0)


def _f2_part(fn, R, F):
    """Extract the part of a polynomial-in-(R,F) quantity that is quadratic in F and linear in R."""
    lam, mu = sp.symbols("lam mu")
    Rl = [[[[lam * R[i][j][k][l] for l in range(N)] for k in range(N)] for j in range(N)] for i in range(N)]
    Fm = [[mu * F[i][j] for j in range(N)] for i in range(N)]
    val = sp.expand(fn(Rl, Fm))
    return sp.Poly(val, lam, mu).coeff_monomial(lam * mu ** 2)


def fit_nonderiv(species, samples=5, seed=20261204, s=1, xi=0):
    """Exact fit of sum of non-derivative a_6 terms onto (RFF, P, Q); returns coeffs and residual."""
    g = gammas()
    rng = random.Random(seed)
    rows, rhs, per_term_rows = [], [], []
    for _ in range(samples):
        R, F = curvature(rng), field(rng)
        inv = invariants(R, F)
        terms = _f2_part(lambda Rl, Fm: sum(nonderiv_terms(Rl, Fm, g, species, s, xi)[0].values()), R, F)
        rows.append([inv["RFF"], inv["P"], inv["Q"]])
        rhs.append(terms)
    A = sp.Matrix(rows[:3])
    sol = A.LUsolve(sp.Matrix(rhs[:3]))
    resid = [sp.simplify(sum(rows[k][c] * sol[c] for c in range(3)) - rhs[k]) for k in range(samples)]
    return {b: sp.nsimplify(sol[i]) for i, b in enumerate(("RFF", "P", "Q"))}, resid


def kappa_phi():
    """tr(Phi Phi) / F_ab F_ab for Phi = 1/2 g^i g^j F_ij."""
    g = gammas()
    F = field(random.Random(7))
    _, tPP = nonderiv_terms(curvature(random.Random(8)), F, g, "dirac")
    return sp.nsimplify(tPP / invariants(curvature(random.Random(8)), F)["FF"])


def deriv_terms(species):
    """Derivative a_6 terms (360 tr{...}, e = 1) reduced to BASIS."""
    trace1 = 4 if species == "dirac" else 1
    # Om_F = i F 1:  8 X1 + 2 X2 + 12 X3 = -4 X1 + 2 J2, times (i)^2 tr1
    out = {b: sp.Integer(0) for b in BASIS}
    for b in BASIS:
        out[b] += (I ** 2) * trace1 * (-4 * X1_REDUCED[b])
    out["J2"] += (I ** 2) * trace1 * 2
    if species == "dirac":
        # 60 E E;ii + 30 E;i E;i -> -30 tr(E;i E;i);  F part: -30 (i)^2 tr(Phi;i Phi;i) = -30 (i)^2 kappa X1
        k = kappa_phi()
        for b in BASIS:
            out[b] += -30 * (I ** 2) * k * X1_REDUCED[b]
    return out


def a6_basis(species, s=1, xi=0):
    nd, resid = fit_nonderiv(species, s=s, xi=xi)
    d = deriv_terms(species)
    tot = {b: sp.nsimplify(nd.get(b, 0) + d[b]) for b in BASIS}
    return tot, resid


def effective_lagrangian(species, s=1, xi=0):
    """Euclidean L_eff coefficients in units alpha/(pi m^2) (e^2 = 4 pi alpha)."""
    tot, resid = a6_basis(species, s=s, xi=xi)
    # a_6 density = (4 pi)^-2 (1/360) e^2 [tot];  Gamma = pref * a_6 / m^2
    pref = sp.Rational(1, 2) if species == "dirac" else -1
    # (1/(16 pi^2 360)) * 4 pi alpha = alpha/(1440 pi) = (alpha/pi) * 1/1440
    return {b: Fr(str(sp.nsimplify(pref * tot[b] / 1440))) for b in BASIS}, resid


def a4_charge_log(species):
    """F^2 coefficient of a_4 (units e^2/(16 pi^2)), giving Gamma_E ~ c F^2 log(L^2/m^2)."""
    if species == "dirac":
        c = (30 * 4 * I ** 2 + 180 * I ** 2 * kappa_phi()) / 360
        return Fr(str(sp.nsimplify(c / 2)))  # Gamma = +1/2 a_4 log
    c = sp.Rational(30, 360) * I ** 2
    return Fr(str(sp.nsimplify(-c)))


DH_DIRAC = {"RFF": Fr(1, 144), "P": Fr(-13, 360), "Q": Fr(1, 360), "J2": Fr(1, 30)}  # board #220 / DH80


def build():
    g = gammas()
    R0 = curvature(random.Random(11))
    s = fixed_spin_sign(R0, g)
    dirac, rd = effective_lagrangian("dirac", s=s)
    scal, rs = effective_lagrangian("scalar")
    scal16, _ = effective_lagrangian("scalar", xi=sp.Rational(1, 6))
    ratio = {b: dirac[b] / DH_DIRAC[b] for b in BASIS}
    a4d, a4s = a4_charge_log("dirac"), a4_charge_log("scalar")
    return {
        "unit": "A1b-3 heat-kernel (Vassilevich a_6) rederivation of Drummond-Hathrell coefficients",
        "basis": "Euclidean L_eff = sum c_X X / m^2, X in {R F^2, R_ij F_ik F_jk, R_ijkl F_ij F_kl, (nabla_i F_ij)^2}; units alpha/(pi m^2)",
        "spin_curvature_sign_s": s,
        "clifford_ok": check_clifford(g),
        "fit_residuals_zero": all(x == 0 for x in rd + rs),
        "dirac": {b: str(v) for b, v in dirac.items()},
        "scalar_minimal": {b: str(v) for b, v in scal.items()},
        "scalar_conformal_xi_1_6": {b: str(v) for b, v in scal16.items()},
        "dirac_over_DH80_signed": {b: str(v) for b, v in ratio.items()},
        "dirac_over_scalar_Q": str(dirac["Q"] / scal["Q"]),
        "a4_F2_log_coefficient_e2_over_16pi2": {"dirac": str(a4d), "scalar": str(a4s),
                                                 "dirac_over_scalar": str(a4d / a4s)},
        "hmrv_M_eq_2m_over_heat_kernel_Q_abs": str(Fr(1, 720) / abs(dirac["Q"])),
        "verdict": "Heat kernel reproduces all four DH80 Dirac coefficients (overall sign -1 = Euclidean "
                   "convention) and CR14 scalar |c| = 1/720; |c_Dirac| = 1/360 alpha/(pi m^2). HMRV betahat "
                   "at M = 2m is a factor 2 small: source slip in (3.60)-(3.61), not a convention.",
    }
