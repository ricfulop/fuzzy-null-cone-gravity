"""X-A4b-M1 P5b: independent a6 (Vassilevich hep-th/0306138 Eq. 4.29) engine for the O(e^2) curvature-F^2 terms.

Written from scratch; it never imports or runs the target. Conventions are those derived in
p5_conventions.py from an explicit metric: vector-bundle curvature Omega = s R with s = -1, spinor
Omega_grav = -(1/4) gamma_a gamma_b R_abij, Lichnerowicz E = -R/4 + (1/2) gamma gamma Omega_F.

Fields (Euclidean, D = -(nabla^2 + E), connection -ieA so Omega_F = -ie F):
  complex scalar (xi): E = -xi R
  Dirac:               E = -R/4 + (1/2) gamma_a gamma_b Omega_F,ab,  Omega = Omega_F + Omega_grav
  W (R_xi = 1):        E_rn = -Ric_rn - 2ie F_rn. This comes from 1/2|D_m W_n - D_n W_m|^2 + |D.W|^2 after one
                       integration by parts: [D_m, D_n] W_m = Ric_ln W_l + ie F_nm W_m (the -nabla^2 + Ric
                       Weitzenboeck form fixes the sign), and the g = 2 magnetic term doubles the F part.
  Goldstone: complex scalar with xi_H. Ghosts: two complex minimal scalars, weight -1 each.
O(e^2) part of 360 a6 integrand, after integration by parts with Bianchi:
  algebraic: -12 Om^3 - 6 R_ijkn Om_ij Om_kn - 4 R_jk Om_jn Om_kn + 5 R Om^2 + 60 E^3 + 30 E Om^2 + 30 R E^2
  derivative: 8 Om_ij;k^2 + 2 Om_ij;j Om_ik;k + 12 Om_ij;kk Om_ij + 60 E E;ii + 30 E;i E;i
            -> (4 dim - 30 c_E) X - 2 dim Y, with tr(E_F^2) = c_E e^2 F_ab F_ab,
  X = int F_ij;k F_ij;k = 2 Y + 2 int F_ij [nabla_k, nabla_i] F_jk, Y = int (div F)^2.
Effective Lagrangian (Euclidean = 'standard' Lorentzian sign of the target, see report) in alpha/(pi m^2):
complex boson -tot/1440, Dirac +tot/2880 (e^2 = 4 pi alpha, Gamma = -int ds/s e^{-m^2 s} Tr K).
"""
import json
import os
import random
from fractions import Fraction as Fr

import sympy as sp

HERE = os.path.dirname(os.path.abspath(__file__))
import sys  # noqa: E402
sys.path.insert(0, HERE)
import strict_json  # noqa: E402
N = 4
d = sp.KroneckerDelta


def conventions():
    c = strict_json.load_path(HERE, "p5_conventions_results.json")
    assert c["sphere_S2_R"] == "2" and c["lichnerowicz_half_gg_Omega_equals_minus_R_over_4"]
    return sp.Integer(c["vector_Omega_equals_s_R_s"]), sp.Rational(c["spinor_Omega_equals_c_gamma_gamma_R_c"])


def gammas():
    I2, Z2 = sp.eye(2), sp.zeros(2)
    s1, s2, s3 = sp.Matrix([[0, 1], [1, 0]]), sp.Matrix([[0, -sp.I], [sp.I, 0]]), sp.Matrix([[1, 0], [0, -1]])
    blk = lambda a, b, c, dd: sp.Matrix(sp.BlockMatrix([[a, b], [c, dd]]))
    return [blk(Z2, -sp.I * s, sp.I * s, Z2) for s in (s1, s2, s3)] + [blk(Z2, I2, I2, Z2)]


def sample(rng):
    """Generic algebraic curvature (Vassilevich sign, R_ijji > 0 on spheres) and random antisymmetric F."""
    R = [[[[sp.Integer(0)] * N for _ in range(N)] for _ in range(N)] for _ in range(N)]
    for _ in range(3):
        A = sp.Matrix(N, N, lambda i, j: 0)
        for i in range(N):
            for j in range(i, N):
                A[i, j] = A[j, i] = sp.Rational(rng.randint(-6, 6), rng.randint(1, 5))
        eps = rng.choice((1, -1))
        for a in range(N):
            for b in range(N):
                for c in range(N):
                    for e_ in range(N):
                        R[a][b][c][e_] += eps * (A[a, e_] * A[b, c] - A[a, c] * A[b, e_])
    for a in range(N):
        for b in range(N):
            for c in range(N):
                for e_ in range(N):
                    assert R[a][b][c][e_] == -R[b][a][c][e_] == -R[a][b][e_][c] == R[c][e_][a][b]
                    assert R[a][b][c][e_] + R[a][c][e_][b] + R[a][e_][b][c] == 0
    F = sp.zeros(N)
    for i in range(N):
        for j in range(i + 1, N):
            F[i, j] = sp.Rational(rng.randint(-6, 6), rng.randint(1, 4))
            F[j, i] = -F[i, j]
    return R, F


def invariants(R, F):
    ric = [[sum(R[a][m][n][a] for a in range(N)) for n in range(N)] for m in range(N)]
    Rs = sum(ric[a][a] for a in range(N))
    FF = sum(F[i, j] ** 2 for i in range(N) for j in range(N))
    RicFF = sum(ric[j][k] * F[j, n] * F[k, n] for j in range(N) for k in range(N) for n in range(N))
    RiemV = sum(R[i][j][k][l] * F[i, j] * F[k, l] for i in range(N) for j in range(N) for k in range(N) for l in range(N))
    return ric, Rs, {"RF2": Rs * FF, "RicFF": RicFF, "RiemFF_std": -RiemV}


def field_data(name, R, F, ric, Rs, s, c_sp, e, xi, flip=1):
    if name in ("scalar", "ghost"):
        xv = xi if name == "scalar" else 0
        E = sp.Matrix([[-xv * Rs]])
        Om = [[sp.Matrix([[-sp.I * e * F[i, j]]]) for j in range(N)] for i in range(N)]
        EF = sp.Matrix([[0]])
        return 1, E, Om, EF
    if name == "dirac":
        gm = gammas()
        EF = sum((sp.Rational(1, 2) * gm[a] * gm[b] * (-sp.I * e * F[a, b]) for a in range(N) for b in range(N)),
                 sp.zeros(4))
        E = -Rs / 4 * sp.eye(4) + EF
        Om = [[-sp.I * e * F[i, j] * sp.eye(4)
               + c_sp * sum((gm[a] * gm[b] * R[a][b][i][j] for a in range(N) for b in range(N)), sp.zeros(4))
               for j in range(N)] for i in range(N)]
        return 4, E, Om, EF
    if name == "vector":
        EF = sp.Matrix(N, N, lambda r, n: -2 * flip * sp.I * e * F[r, n])
        E = -sp.Matrix(ric) + EF
        Om = [[sp.Matrix(N, N, lambda r, n: s * R[r][n][i][j]) - sp.I * e * F[i, j] * sp.eye(N) for j in range(N)]
              for i in range(N)]
        return 4, E, Om, EF
    raise ValueError(name)


def tot_e2(name, R, F, s, c_sp, e, xi, flip=1):
    ric, Rs, inv = invariants(R, F)
    dim, E, Om, EF = field_data(name, R, F, ric, Rs, s, c_sp, e, xi, flip)
    tr = lambda M: M.trace()
    O3 = sum((tr(Om[i][j] * Om[j][k] * Om[k][i]) for i in range(N) for j in range(N) for k in range(N)), 0)
    ROO = sum((R[i][j][k][n] * tr(Om[i][j] * Om[k][n]) for i in range(N) for j in range(N) for k in range(N)
               for n in range(N) if R[i][j][k][n] != 0), 0)
    RicOO = sum((ric[j][k] * tr(Om[j][n] * Om[k][n]) for j in range(N) for k in range(N) for n in range(N)), 0)
    Om2 = sum((Om[i][j] * Om[i][j] for i in range(N) for j in range(N)), sp.zeros(dim))
    alg = (-12 * O3 - 6 * ROO - 4 * RicOO + 5 * Rs * tr(Om2) + 60 * tr(E * E * E) + 30 * tr(E * Om2)
           + 30 * Rs * tr(E * E))
    alg2 = sp.expand(sp.expand(alg).coeff(e, 2))
    FF = sum(F[i, j] ** 2 for i in range(N) for j in range(N))
    cE = sp.nsimplify(sp.expand(tr(EF * EF)).coeff(e, 2) / FF) if FF != 0 else 0
    # [nabla_k, nabla_i] F_jk = Om^{ja}_{ki} F_ak + Om^{ka}_{ki} F_ja with Om^{ja}_{ki} = s R_jaki
    K = sum(F[i, j] * (s * R[j][a][k][i] * F[a, k] + s * R[k][a][k][i] * F[j, a])
            for i in range(N) for j in range(N) for k in range(N) for a in range(N))
    curv_part = sp.expand(alg2 + (4 * dim - 30 * cE) * 2 * K)
    y_coeff = (4 * dim - 30 * cE) * 2 - 2 * dim
    return inv, curv_part, y_coeff, cE


def fit(name, samples, s, c_sp, e, xi, flip=1):
    A, B, C = sp.symbols("A B C")
    eqs, ys, ces = [], set(), set()
    for R, F in samples:
        inv, cp, yc, ce = tot_e2(name, R, F, s, c_sp, e, xi, flip)
        eqs.append(sp.expand(cp - (A * inv["RF2"] + B * inv["RicFF"] + C * inv["RiemFF_std"])))
        ys.add(yc)
        ces.add(ce)
    sol = sp.solve(eqs[:3], [A, B, C], dict=True)[0]
    assert all(sp.expand(q.subs(sol)) == 0 for q in eqs), name
    assert len(ys) == 1 and len(ces) == 1
    return (sp.expand(sol[A]), sol[B], sol[C], ys.pop()), ces.pop()


def run(seed=250452, nsamp=6, flip_vector_EF=1, s_override=None):
    """flip_vector_EF=-1 (g = 2 sign reversed) and s_override (vector Omega sign) are mutation controls."""
    s, c_sp = conventions()
    if s_override is not None:
        s = sp.Integer(s_override)
    rng = random.Random(seed)
    samples = [sample(rng) for _ in range(nsamp)]
    e, xi = sp.symbols("e xi")
    raw, cE = {}, {}
    for name in ("scalar", "ghost", "dirac", "vector"):
        raw[name], cE[name] = fit(name, samples, s, c_sp, e, xi, flip_vector_EF if name == "vector" else 1)
    keys = ("RF2", "RicFF", "RiemFF", "divF2")

    def lag(tot, w):
        return {k: str(sp.expand(w * v)) for k, v in zip(keys, tot)}
    w_tot = tuple(sp.expand(raw["vector"][i] + raw["scalar"][i] - 2 * raw["ghost"][i]) for i in range(4))
    w_tot = tuple(sp.expand(v.subs(xi, sp.Symbol("xi_H"))) for v in w_tot)
    out = {
        "conventions": {"s": str(s), "c_spinor": str(c_sp)},
        "c_E": {k: str(v) for k, v in cE.items()},
        "raw_360_a6_e2_coefficients": {k: [str(x) for x in v] for k, v in raw.items()},
        "L_alpha_over_pi_m2": {
            "complex_scalar_xi": lag(raw["scalar"], sp.Rational(-1, 1440)),
            "dirac": lag(raw["dirac"], sp.Rational(1, 2880)),
            "w_boson_Rxi1": lag(w_tot, sp.Rational(-1, 1440)),
        },
    }
    claimed_w = {"RF2": "-3/32 - xi_H/48", "RicFF": "41/120", "RiemFF": "1/240", "divF2": "37/240"}
    claimed_dirac = {"RF2": "-1/144", "RicFF": "13/360", "RiemFF": "-1/360", "divF2": "-1/30"}
    got_w = out["L_alpha_over_pi_m2"]["w_boson_Rxi1"]
    out["w_matches_claim"] = {k: sp.simplify(sp.sympify(got_w[k]) - sp.sympify(v)) == 0 for k, v in claimed_w.items()}
    got_d = out["L_alpha_over_pi_m2"]["dirac"]
    out["dirac_matches_drummond_hathrell"] = {k: sp.sympify(got_d[k]) == sp.sympify(v) for k, v in claimed_dirac.items()}
    sc = out["L_alpha_over_pi_m2"]["complex_scalar_xi"]
    beta = [sp.sympify(sc["RiemFF"]), sp.sympify(got_d["RiemFF"]) / 2, sp.sympify(got_w["RiemFF"])]
    out["weyl_beta_spin_rule"] = [str(b) for b in beta]
    out["susy_weyl_N1_N2_N4_zero"] = [beta[0] + beta[1], beta[2] + beta[0] + 4 * beta[1],
                                      beta[2] + 5 * beta[0] + 8 * beta[1]] == [0, 0, 0]
    out["xi_H_only_in_RF2"] = all(sp.diff(sp.sympify(got_w[k]), sp.Symbol("xi_H")) == 0
                                  for k in ("RicFF", "RiemFF", "divF2"))
    out["n_random_samples"] = nsamp
    return out


if __name__ == "__main__":
    print(json.dumps(run(), indent=1, allow_nan=False))
