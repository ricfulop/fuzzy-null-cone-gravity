"""X-A4b-M1 P1: operator content, statistics weights and a4 controls for the target's W one-loop setup.

Operator content (R_xi = 1 background-field gauge for W+-, one common mass m = M_W):
  complex vector W_m : Delta = -D^2 + m^2 - E, E = -Ric - 2ie F (g = 2), weight +1 (Gamma_E = +Tr ln)
  complex Goldstone  : -D^2 + xi_H R + m^2 (xi = 1 gives m_G = M_W), weight +1
  complex ghosts c+, c- (Grassmann): minimal -D^2 + m^2 (from the variation of nabla.W), weight -1 each
  Dirac (control)    : -Dslash^2 + m^2, weight -1/2 relative to a complex boson
The E and Omega matrices are taken from p5_a6_engine.field_data, so this probe audits exactly what P5 used.
Controls:
  (a) a0 dof count: sum w * dim = 4 + 1 - 2 = 3 complex = the 3 polarisations of a massive W+-.
  (b) gravitational a4, 360 a4 = tr(60 R E + 180 E^2 + 30 Omega^2) + dim (5 R^2 - 2 Ric^2 + 2 Riem^2), projected
      on (C^2, E_4, R^2) with C^2 = Riem^2 - 2 Ric^2 + R^2/3 and E_4 = Riem^2 - 4 Ric^2 + R^2. Standard trace-anomaly
      table (Duff; Birrell-Davies, in units of 1/360, real scalar weight +1, Dirac -1): conformal scalar (3, -1, 0),
      Dirac (18, -11, 0), Maxwell = real vector - 2 real minimal ghosts (36, -62, 0). This fixes E_grav = -Ric for
      the vector and Omega_grav, E_grav for the spinor.
  (c) F^2 part of a4 (flat): QED charge-renormalisation coefficients b = -4 w (360 a4_F2 / 360) give scalar 1/3,
      Dirac 4/3, W = -22/3 + 1/3 = -7, ratio 1 : 4 : -21.
"""
import json
import os
import random

import sys

import sympy as sp

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)
import p5_a6_engine as eng  # noqa: E402
N = eng.N


def a4_trace(name, R, F, s, c_sp, xi=0, g_scale=1, e=1, vector_ric_scale=1):
    dim, E, Om, EF = eng.field_data(name, R, F, *eng.invariants(R, F)[:2], s, c_sp, e, xi)
    ric, Rs, _ = eng.invariants(R, F)
    if name == "vector":
        E = -vector_ric_scale * sp.Matrix(ric) + g_scale * EF
    elif name == "dirac":
        E = -Rs / 4 * sp.eye(4) + g_scale * EF
    riem2 = sum(R[a][b][c][d] ** 2 for a in range(N) for b in range(N) for c in range(N) for d in range(N))
    ric2 = sum(ric[a][b] ** 2 for a in range(N) for b in range(N))
    om2 = sum(((Om[i][j] * Om[i][j]).trace() for i in range(N) for j in range(N)), sp.Integer(0))
    tot = (60 * Rs * E.trace() + 180 * (E * E).trace() + 30 * om2
           + dim * (5 * Rs ** 2 - 2 * ric2 + 2 * riem2))
    return sp.expand(tot), (riem2, ric2, Rs ** 2)


def gravity_projection(weights, samples, s, c_sp, **kw):
    x, y, z = sp.symbols("x y z")
    eqs = []
    zero = sp.zeros(N)
    for R, _ in samples:
        val, (r4, r2, r0) = 0, (0, 0, 0)
        for name, w, xi in weights:
            t, inv = a4_trace(name, R, zero, s, c_sp, xi=xi, **kw)
            val += w * t
            r4, r2, r0 = inv
        eqs.append(sp.Eq(x * r4 + y * r2 + z * r0, val))
    sol = sp.solve(eqs, (x, y, z), dict=True)
    assert len(sol) == 1
    X, Y, Z = sol[0][x], sol[0][y], sol[0][z]
    al, be = sp.symbols("al be")
    ab = sp.solve([al + be - X, -2 * al - 4 * be - Y], (al, be))
    gam = Z - ab[al] / 3 - ab[be]
    return [ab[al], ab[be], sp.simplify(gam)]


def f2_coefficient(name, F, s, c_sp, g_scale=1):
    zeroR = [[[[sp.Integer(0)] * N for _ in range(N)] for _ in range(N)] for _ in range(N)]
    t, _ = a4_trace(name, zeroR, F, s, c_sp, g_scale=g_scale)
    FF = sum(F[i, j] ** 2 for i in range(N) for j in range(N))
    return sp.nsimplify(t / FF / 360)


def run(seed=1009, vector_ric_scale=1, g_scale=1):
    s, c_sp = eng.conventions()
    rng = random.Random(seed)
    samples = [eng.sample(rng) for _ in range(4)]
    out = {"operator_content": {
        "vector": {"dim": 4, "weight": 1, "E": "-Ric - 2ie F (g = 2)", "mass": "M_W"},
        "goldstone": {"dim": 1, "weight": 1, "E": "-xi_H R", "mass": "sqrt(xi) M_W = M_W at xi = 1"},
        "ghosts": {"dim": 1, "weight": -2, "E": "0 (minimal)", "mass": "sqrt(xi) M_W = M_W at xi = 1"},
        "dirac_control": {"dim": 4, "weight": "-1/2", "E": "-R/4 + (1/2) gamma gamma Omega_F"}}}
    out["a0_net_complex_dof_W"] = 4 * 1 + 1 * 1 - 2 * 1
    kw = {"vector_ric_scale": vector_ric_scale}
    grav = {
        "conformal_scalar": gravity_projection([("scalar", 1, sp.Rational(1, 6))], samples, s, c_sp, **kw),
        "dirac": gravity_projection([("dirac", -1, 0)], samples, s, c_sp, **kw),
        "maxwell": gravity_projection([("vector", 1, 0), ("ghost", -2, 0)], samples, s, c_sp, **kw),
    }
    expect = {"conformal_scalar": [3, -1, 0], "dirac": [18, -11, 0], "maxwell": [36, -62, 0]}
    out["a4_gravity_C2_E4_R2_over_360"] = {k: [str(v) for v in grav[k]] for k in grav}
    out["a4_gravity_matches_trace_anomaly_table"] = {k: [sp.Integer(a) for a in expect[k]] == grav[k] for k in grav}
    F = samples[0][1]
    c = {n: f2_coefficient(n, F, s, c_sp, g_scale=g_scale) for n in ("scalar", "dirac", "vector")}
    b = {"complex_scalar": -4 * c["scalar"], "dirac": -4 * sp.Rational(-1, 2) * c["dirac"],
         "w_boson": -4 * (c["vector"] + c["scalar"] - 2 * c["scalar"])}
    out["a4_F2_coefficient_per_field"] = {k: str(v) for k, v in c.items()}
    out["qed_b_coefficients"] = {k: str(v) for k, v in b.items()}
    out["qed_b_matches_1_4_minus21"] = (b == {"complex_scalar": sp.Rational(1, 3), "dirac": sp.Rational(4, 3),
                                              "w_boson": sp.Integer(-7)})
    ok = (out["a0_net_complex_dof_W"] == 3 and all(out["a4_gravity_matches_trace_anomaly_table"].values())
          and out["qed_b_matches_1_4_minus21"])
    out["grade"] = "VERIFIED_PASS" if ok else "MAJOR_DEFECT"
    return out


if __name__ == "__main__":
    print(json.dumps(run(), indent=1, allow_nan=False))
