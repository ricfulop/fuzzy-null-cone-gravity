"""X-A4b-M1 P5a: fix every sign convention from an explicit metric, with no reference to the target.

Works directly from Vassilevich hep-th/0306138: Christoffel (2.5), Riemann (2.6), Ricci R_mn = R^s_mns,
spin connection (2.9), bundle curvature (2.10). On a random diagonal 4D metric g = diag(exp 2 f_a), with
f_a quadratic and f_a(0) = 0, everything at x = 0 is an exact rational. The exponentials are replaced by
their Taylor polynomials through second order (exp(2f) -> 1 + 2f + 2f^2 etc.), which is exact for every
quantity evaluated at x = 0 (curvatures need at most two derivatives of g and one of the vielbein). Finds:
  s     : vector-bundle curvature Omega^{kl}_{ij} = s * R^k_{l ij} (flat indices)
  c_sp  : spinor curvature Omega_ij = c_sp * gamma_a gamma_b R_{abij}, with the spinor connection fixed by
          grad(gamma) = 0
  Lichnerowicz: (1/2) gamma_i gamma_j Omega_ij = -R/4 (so E_spinor = -R/4 + (1/2) gamma gamma Omega_F)
  T_ab  : Lorentz generators with Omega_grav = -(1/2) T_ab R_abij in both representations; the same
          commutation relations. The uniform rule E = T_ab Omega_ab is the g = 2 rule used for E_F: with
          Omega_F = F (abelian), it gives (1/2) gamma gamma F (spinor) and 2 F_kl (vector), the g = 2 terms. For
          gravity it gives -R/4 for spinors but -2 Ric for vectors, not -Ric. The vector E_grav = -Ric therefore
          comes from the Weitzenboeck derivation of the W operator (decision D05), not from this rule.
          (Docstring corrected after @basalt #1419.)
Also checks R = 2 on the unit S^2 as a convention sanity check.
"""
import json
import random

import sympy as sp

N = 4
X = sp.symbols("x0:4")


def christoffel(g, ginv, xs):
    n = len(xs)
    # Gamma[s][n][m] = Gamma_{nm}^s (2.5)
    return [[[sum(ginv[s, r] * sp.Rational(1, 2) * (sp.diff(g[n_, r], xs[m]) + sp.diff(g[m, r], xs[n_])
                                                   - sp.diff(g[m, n_], xs[r])) for r in range(n))
              for m in range(n)] for n_ in range(n)] for s in range(n)]


def riemann(G, xs):
    n = len(xs)
    # R[m][n][r][s] = R^m_{n r s} = d_s G^m_{nr} - d_r G^m_{ns} + G^l_{nr} G^m_{ls} - G^l_{ns} G^m_{lr} (2.6)
    return [[[[sp.diff(G[m][n_][r], xs[s]) - sp.diff(G[m][n_][s], xs[r])
               + sum(G[l][n_][r] * G[m][l][s] - G[l][n_][s] * G[m][l][r] for l in range(n))
               for s in range(n)] for r in range(n)] for n_ in range(n)] for m in range(n)]


def sphere_check():
    th, ph = sp.symbols("th ph")
    g = sp.diag(1, sp.sin(th) ** 2)
    G = christoffel(g, g.inv(), (th, ph))
    R = riemann(G, (th, ph))
    ric = [[sum(R[s][m][n][s] for s in range(2)) for n in range(2)] for m in range(2)]
    return sp.simplify(sum(g.inv()[m, n] * ric[m][n] for m in range(2) for n in range(2)))


def gammas():
    I2, Z2 = sp.eye(2), sp.zeros(2)
    s1, s2, s3 = sp.Matrix([[0, 1], [1, 0]]), sp.Matrix([[0, -sp.I], [sp.I, 0]]), sp.Matrix([[1, 0], [0, -1]])
    blk = lambda a, b, c, d: sp.Matrix(sp.BlockMatrix([[a, b], [c, d]]))
    gm = [blk(Z2, -sp.I * s, sp.I * s, Z2) for s in (s1, s2, s3)] + [blk(Z2, I2, I2, Z2)]
    for a in range(4):
        for b in range(4):
            assert gm[a] * gm[b] + gm[b] * gm[a] == 2 * sp.KroneckerDelta(a, b) * sp.eye(4)
    return gm


def run(seed=250451):
    rng = random.Random(seed)
    out = {"sphere_S2_R": str(sphere_check())}
    f = []
    for a in range(N):
        lin = sum(sp.Rational(rng.randint(-5, 5), rng.randint(2, 7)) * X[i] for i in range(N))
        quad = sum(sp.Rational(rng.randint(-5, 5), rng.randint(2, 7)) * X[i] * X[j]
                   for i in range(N) for j in range(i, N))
        f.append(lin + quad)
    tay = lambda c, fa: sp.expand(1 + c * fa + c * c * fa * fa / 2)
    g = sp.diag(*[tay(2, fa) for fa in f])
    ginv = sp.diag(*[tay(-2, fa) for fa in f])
    at0 = {x: 0 for x in X}
    G = christoffel(g, ginv, X)
    G0 = [[[G[s][n][m].subs(at0) for m in range(N)] for n in range(N)] for s in range(N)]
    dG0 = [[[[sp.diff(G[s][n][m], X[r]).subs(at0) for r in range(N)] for m in range(N)] for n in range(N)]
           for s in range(N)]
    # R^m_{n r s} at 0 (2.6)
    Rf = [[[[dG0[m][n_][r][s] - dG0[m][n_][s][r]
             + sum(G0[l][n_][r] * G0[m][l][s] - G0[l][n_][s] * G0[m][l][r] for l in range(N))
             for s in range(N)] for r in range(N)] for n_ in range(N)] for m in range(N)]
    # diagonal vielbein e^k_mu = exp(f_k) delta, e^mu_j = exp(-f_j) delta; values and derivatives at 0
    df = [[sp.diff(f[k], X[m]).subs(at0) for m in range(N)] for k in range(N)]
    ddf = [[[sp.diff(f[k], X[m], X[r]).subs(at0) for r in range(N)] for m in range(N)] for k in range(N)]
    # spin connection (2.9): sigma^{kl}_mu = e^nu_l Gamma^rho_{mu nu} e^k_rho - e^nu_l d_mu e^k_nu
    #   = exp(f_k - f_l) Gamma^k_{mu l} - delta_kl d_mu f_k
    d = sp.KroneckerDelta
    sig0 = [sp.Matrix(N, N, lambda k, l: G0[k][mu][l] - d(k, l) * df[k][mu]) for mu in range(N)]
    dsig0 = [[sp.Matrix(N, N, lambda k, l: (df[k][r] - df[l][r]) * G0[k][mu][l] + dG0[k][mu][l][r]
                        - d(k, l) * ddf[k][mu][r]) for r in range(N)] for mu in range(N)]  # d_r sigma_mu
    Om_vec = [[dsig0[n][m] - dsig0[m][n] + sig0[m] * sig0[n] - sig0[n] * sig0[m] for n in range(N)]
              for m in range(N)]
    ratios = set()
    for k in range(N):
        for l in range(N):
            for i in range(N):
                for j in range(N):
                    if Rf[k][l][i][j] != 0:
                        ratios.add(Om_vec[i][j][k, l] / Rf[k][l][i][j])
                    else:
                        assert Om_vec[i][j][k, l] == 0
    assert len(ratios) == 1
    s = ratios.pop()
    out["vector_Omega_equals_s_R_s"] = str(s)
    ric = [[sum(Rf[a][m][n][a] for a in range(N)) for n in range(N)] for m in range(N)]
    Rs = sum(ric[a][a] for a in range(N))
    out["sample_R_scalar"] = str(Rs)
    gm = gammas()
    gg = [[gm[a] * gm[b] for b in range(N)] for a in range(N)]
    # spinor connection omega_mu = c0 sigma^{ab}_mu gamma_a gamma_b; c0 from [omega, gamma_j] + sigma^{jk} gamma_k = 0
    c0 = sp.Symbol("c0")
    eqs = []
    for mu in range(N):
        om = c0 * sum((sig0[mu][a, b] * gg[a][b] for a in range(N) for b in range(N)), sp.zeros(4))
        for j in range(N):
            M = om * gm[j] - gm[j] * om + sum((sig0[mu][j, k] * gm[k] for k in range(N)), sp.zeros(4))
            eqs += [sp.expand(x) for x in M if sp.expand(x) != 0]
    c0v = sp.solve(eqs, c0)[c0]
    out["spinor_connection_coefficient"] = str(c0v)
    om0 = [c0v * sum((sig0[mu][a, b] * gg[a][b] for a in range(N) for b in range(N)), sp.zeros(4)) for mu in range(N)]
    dom0 = [[c0v * sum((dsig0[mu][r][a, b] * gg[a][b] for a in range(N) for b in range(N)), sp.zeros(4))
             for r in range(N)] for mu in range(N)]
    Om_sp = [[dom0[n][m] - dom0[m][n] + om0[m] * om0[n] - om0[n] * om0[m] for n in range(N)] for m in range(N)]
    cs = sp.Symbol("cs")
    eqs = []
    for i in range(N):
        for j in range(N):
            M = Om_sp[i][j] - cs * sum((gg[a][b] * Rf[a][b][i][j] for a in range(N) for b in range(N)), sp.zeros(4))
            eqs += [sp.expand(x) for x in M if sp.expand(x) != 0]
    c_sp = sp.solve(eqs, cs)[cs]
    out["spinor_Omega_equals_c_gamma_gamma_R_c"] = str(c_sp)
    lich = sp.expand(sp.Rational(1, 2) * sum((gg[i][j] * Om_sp[i][j] for i in range(N) for j in range(N)),
                                             sp.zeros(4)))
    out["lichnerowicz_half_gg_Omega_equals_minus_R_over_4"] = lich == -Rs / 4 * sp.eye(4)
    T_sp = [[(-c_sp * (gg[a][b] - gg[b][a])) for b in range(N)] for a in range(N)]
    T_v = [[sp.Matrix(N, N, lambda k, l: -s * (sp.KroneckerDelta(k, a) * sp.KroneckerDelta(l, b)
                                               - sp.KroneckerDelta(k, b) * sp.KroneckerDelta(l, a)))
            for b in range(N)] for a in range(N)]
    for T, Om in ((T_sp, Om_sp), (T_v, Om_vec)):
        for i in range(N):
            for j in range(N):
                rhs = -sp.Rational(1, 2) * sum((T[a][b] * Rf[a][b][i][j] for a in range(N) for b in range(N)),
                                               sp.zeros(4))
                assert sp.expand(Om[i][j] - rhs) == sp.zeros(4)
    out["Omega_grav_equals_minus_half_T_R_both"] = True

    def struct(T):
        sgn = set()
        for a, b, c, d in ((0, 1, 1, 2), (0, 2, 2, 3), (1, 3, 0, 1), (0, 1, 2, 3), (1, 2, 1, 3), (2, 3, 0, 3)):
            lhs = T[a][b] * T[c][d] - T[c][d] * T[a][b]
            rhs = (sp.KroneckerDelta(b, c) * T[a][d] - sp.KroneckerDelta(a, c) * T[b][d]
                   - sp.KroneckerDelta(b, d) * T[a][c] + sp.KroneckerDelta(a, d) * T[b][c])
            if rhs != sp.zeros(4):
                k = {sp.nsimplify(x / y) for x, y in zip(lhs, rhs) if y != 0}
                assert len(k) == 1 and all(sp.expand(x - next(iter(k)) * y) == 0 for x, y in zip(lhs, rhs))
                sgn |= k
            else:
                assert lhs == sp.zeros(4)
        assert len(sgn) == 1
        return sgn.pop()
    out["lorentz_algebra_sign_spinor"] = str(struct(T_sp))
    out["lorentz_algebra_sign_vector"] = str(struct(T_v))
    E_sp = sp.expand(sum((T_sp[a][b] * Om_sp[a][b] for a in range(N) for b in range(N)), sp.zeros(4)))
    E_v = sp.expand(sum((T_v[a][b] * Om_vec[a][b] for a in range(N) for b in range(N)), sp.zeros(4)))
    out["uniform_rule_E_grav_spinor_is_minus_R_over_4"] = E_sp == -Rs / 4 * sp.eye(4)
    out["uniform_rule_E_grav_vector_is_minus_Ric"] = E_v == -sp.Matrix(ric)
    out["uniform_rule_E_grav_vector_is_minus_2_Ric"] = E_v == -2 * sp.Matrix(ric)
    rng = random.Random(11)
    F = sp.Matrix(N, N, lambda a, b: 0)
    for a in range(N):
        for b in range(a + 1, N):
            F[a, b] = sp.Rational(rng.randint(-9, 9), rng.randint(1, 7))
            F[b, a] = -F[a, b]
    EF_sp = sp.expand(sum((T_sp[a][b] * F[a, b] for a in range(N) for b in range(N)), sp.zeros(4)))
    EF_v = sp.expand(sum((T_v[a][b] * F[a, b] for a in range(N) for b in range(N)), sp.zeros(4)))
    half_ggF = sp.expand(sp.Rational(1, 2) * sum((gg[a][b] * F[a, b] for a in range(N) for b in range(N)), sp.zeros(4)))
    out["uniform_rule_E_F_spinor_is_half_gamma_gamma_F"] = EF_sp == half_ggF
    out["uniform_rule_E_F_vector_is_2F"] = EF_v == 2 * F
    out["tr_T_ab_zero"] = all(T_sp[a][b].trace() == 0 and T_v[a][b].trace() == 0 for a in range(N) for b in range(N))
    return out


if __name__ == "__main__":
    print(json.dumps(run(), indent=1, allow_nan=False))
