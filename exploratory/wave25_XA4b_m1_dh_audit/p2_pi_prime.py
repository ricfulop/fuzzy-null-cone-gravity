"""X-A4b-M1 P2: independent flat-space one-loop Pi'(0) for spin 0, 1/2 and the W (R_xi = 1 background gauge).

Route, independent of the target's Feynman-parameter integrands and of the P5 heat-kernel engine:
second-order expansion of the Euclidean one-loop effective action Gamma_E = sum_species w * Tr ln Delta in a
plane-wave background A = 2 a cos(q.x), with a = e_0 and q = Q e_3 (so a is transverse). For each species
Delta = -D^2 + m^2 - E with D = d - i e A and E = c i e S_ab F_ab (S_ab Lorentz generators of the field).
  orbital: -1/2 Tr(G V1 G V1), V1 vertex -e (2k+q).a (seagull is Q-independent, dropped);
  spin   : -1/2 Tr(G E G E) = +4 c^2 e^2 Q^2 tr(S_30 S_30) B(Q),  B = int G(k) G(k+q);
  orbital x spin vanishes since tr S_ab = 0.
The O(Q^4) coefficient is UV-finite, so the integrand is Taylor-expanded in Q under the integral and the
4D integral is done exactly: angular averages <prod k_i^(2n_i)> = prod (2n_i - 1)!! k^(2N) / (4.6...(2N+2)),
radial int k^3 dk k^(2N)/(k^2+m^2)^n / (8 pi^2) = B(N+2, n-N-2) m^(2(N+2-n)) / (16 pi^2).
Gamma_2 = Q^2 Pi0 + Q^4 Pi'_E, and c (d_m F_mn)^2 contributes 2 c Q^4, so c_divF2 = Pi'_E / 2 in the S_E
density convention of P5 (kinetic +F^2/4). Weights w: complex boson +1, Dirac -1/2 (Tr ln(-Dslash^2 + m^2)),
W = vector(4) + Goldstone - 2 ghosts. Electric charge enters as e^2 = 4 pi alpha; results in alpha/(pi m^2).
"""
import json
import os

import sympy as sp

HERE = os.path.dirname(os.path.abspath(__file__))
k = sp.symbols("k0:4")
Q, Dd = sp.symbols("Q D", positive=True)


def dfact(n):
    return sp.factorial2(n) if n > 0 else 1


def integrate_4d(expr):
    """Exact int d^4k/(2 pi)^4 of a sum of monomial(k) / D^n with D = k^2 + 1, times 16 pi^2."""
    expr = sp.expand(expr)
    total = sp.Integer(0)
    for term in sp.Add.make_args(expr):
        c, rest = term.as_independent(*k, Dd)
        powers = [sp.degree(rest, ki) for ki in k]
        num, den = sp.together(rest).as_numer_denom()
        assert not num.has(Dd)
        n = sp.Poly(den, Dd).degree()
        if any(p % 2 for p in powers):
            continue
        N = sum(powers) // 2
        ang = sp.prod([dfact(p - 1) for p in powers]) / sp.prod([4 + 2 * j for j in range(N)])
        assert n - N - 2 > 0, "UV-divergent term reached"
        total += c * ang * sp.beta(N + 2, n - N - 2)
    return sp.nsimplify(sp.simplify(total))


def inv_shifted(order):
    """1/D(k+q) = sum_j (-1)^j (2 k3 Q + Q^2)^j / D^(j+1), through Q^order."""
    s = sum((-1) ** j * (2 * k[3] * Q + Q ** 2) ** j / Dd ** (j + 1) for j in range(order + 1))
    return sp.series(s, Q, 0, order + 1).removeO()


def q4(expr):
    return sp.expand(expr).coeff(Q, 4)


def orbital_q4():
    # -e^2 int (2k+q)_0^2 / (D D') ; (2k+q).e_0 = 2 k0 ; in units e^2/(16 pi^2 m^2)
    return -integrate_4d(q4(4 * k[0] ** 2 / Dd * inv_shifted(4)))


def bubble_q2():
    return integrate_4d(sp.expand(1 / Dd * inv_shifted(2)).coeff(Q, 2))


def gammas():
    I2, Z2 = sp.eye(2), sp.zeros(2)
    sx, sy, sz = sp.Matrix([[0, 1], [1, 0]]), sp.Matrix([[0, -sp.I], [sp.I, 0]]), sp.Matrix([[1, 0], [0, -1]])
    blk = lambda a, b, c, d: sp.Matrix(sp.BlockMatrix([[a, b], [c, d]]))
    return [blk(Z2, -sp.I * s, sp.I * s, Z2) for s in (sx, sy, sz)] + [blk(Z2, I2, I2, Z2)]


def spin_trace(kind):
    """c^2 tr(S_30 S_30) with E = c i e S_ab F_ab summed over a, b."""
    if kind == "vector":   # E_rn = -2 i e F_rn  -> S_ab = e_a e_b^T - e_b e_a^T, c = -1
        S = lambda a, b: sp.Matrix(4, 4, lambda r, n: int(r == a and n == b) - int(r == b and n == a))
        c = -1
    else:                  # -Dslash^2 = -D^2 + (i e/2) gamma gamma F -> S_ab = (1/4)[g_a, g_b], c = 1 (sign irrelevant)
        g = gammas()
        for a in range(4):
            for b in range(4):
                assert g[a] * g[b] + g[b] * g[a] == 2 * int(a == b) * sp.eye(4)
        S = lambda a, b: (g[a] * g[b] - g[b] * g[a]) / 4
        c = 1
    return c ** 2 * (S(3, 0) * S(3, 0)).trace()


def run(spin_scale=1, ghosts=2):
    orb = orbital_q4()                          # per complex scalar d.o.f., e^2/(16 pi^2 m^2)
    spin_unit = 4 * bubble_q2()                  # times c^2 tr(S30 S30); spin term = 4 c^2 e^2 Q^2 tr B
    sv = spin_scale * spin_trace("vector") * spin_unit
    sd = spin_scale * spin_trace("dirac") * spin_unit
    to_alpha = sp.Rational(1, 4)                 # e^2/(16 pi^2) = alpha/(4 pi)
    pp = {
        "complex_scalar": orb,
        "dirac": -sp.Rational(1, 2) * (4 * orb + sd),
        "w_boson_Rxi1": (4 * orb + sv) + orb - ghosts * orb,
    }
    pp = {k_: sp.nsimplify(v * to_alpha) for k_, v in pp.items()}
    claim = {"complex_scalar": sp.Rational(-1, 240), "dirac": sp.Rational(-1, 30), "w_boson_Rxi1": sp.Rational(37, 240)}
    out = {
        "orbital_q4_per_complex_dof_e2_over_16pi2m2": str(orb),
        "bubble_q2_e2_over_16pi2m2": str(bubble_q2()),
        "c2_tr_S30S30": {"vector": str(spin_trace("vector")), "dirac": str(spin_trace("dirac"))},
        "pi_prime_E_alpha_over_pi_m2": {k_: str(v) for k_, v in pp.items()},
        "c_divF2_alpha_over_pi_m2": {k_: str(v / 2) for k_, v in pp.items()},
        "c_divF2_matches_target_and_P5": {k_: sp.simplify(pp[k_] / 2 - claim[k_]) == 0 for k_ in pp},
        "w_split": {"orbital_net_dof": "3", "orbital": str(sp.nsimplify(3 * orb * to_alpha / 2)),
                    "spin": str(sp.nsimplify(sv * to_alpha / 2))},
        "sign_note": "Pi'_E here multiplies +F^2/4 in S_E; the target's Lorentzian Pi'_W(0) = -37/120 is the same "
                     "quantity with the opposite sign convention (L = -(1/4) F (1 + Pi) F).",
    }
    out["grade"] = "VERIFIED_PASS" if all(out["c_divF2_matches_target_and_P5"].values()) else "MAJOR_DEFECT"
    return out


if __name__ == "__main__":
    print(json.dumps(run(), indent=1, allow_nan=False))
