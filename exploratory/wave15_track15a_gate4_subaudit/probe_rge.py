"""Probe 1(e): independent two-loop gauge running (own coefficients, own integrator).

Coefficients are re-derived here from the standard general two-loop formula
  dg_i/dt = g_i^3/(16 pi^2) [ b_i + (sum_j B_ij g_j^2 - sum_f C_if y_f^2)/(16 pi^2) ]
(Machacek-Vaughn; Martin-Vaughn hep-ph/9311340 for the MSSM), GUT-normalised g1, third
family only, written in terms of a_i = 1/alpha_i:
  da_i/dt = -b_i/(2 pi) - sum_j B_ij/(8 pi^2 a_j) + sum_f C_if y_f^2/(32 pi^3).
Yukawas run at one loop.  The integrator is a classical fixed-step RK4 in t = ln(mu/GeV),
with step halving to estimate its error; nothing is imported from the audited folder.

Inputs that are ASSUMPTIONS of the control (not outputs of the Z12 vacuum):
  alpha_em^-1(MZ) = 127.955, sin^2 theta_W(MZ) = 0.2312, alpha_s(MZ) = 0.1180 (boundary data),
  a single common SUSY threshold M_SUSY = 1 TeV, tan beta = 10,
  approximate third-family Yukawas at MZ (0.99, 0.016, 0.010),
  one-loop MSbar -> DRbar gauge conversion  a_i(DR) = a_i(MS) - C_A(i)/(12 pi), C_A = (0, 2, 3),
  tree Yukawa matching y_t/sin(beta), y_b/cos(beta), y_tau/cos(beta),
  no high-scale threshold corrections (string, KK, Wilson-line or hidden-sector).

Usage: python3 probe_rge.py [--out rge_results.json]
"""
import argparse
import json
from fractions import Fraction as F
from math import exp, log, pi, sqrt
from pathlib import Path

HERE = Path(__file__).resolve().parent
MZ = 91.1876
BASE = {"msusy": 1000.0, "tanb": 10.0, "aem_inv": 127.955, "s2w": 0.2312, "als": 0.1180,
        "y": (0.99, 0.016, 0.010), "two_loop": True, "scheme_shift": True}
AUDITED = {"alpha_s_MZ": 0.120748, "sin2w_MZ": 0.231225, "crossing_GeV": 1.5613e16,
           "a3_minus_a1_at_crossing": 0.19457}


def sm_coeffs():
    # one loop: b_i = (41/10, -19/6, -7)
    b = [F(41, 10), F(-19, 6), F(-7)]
    # two loop gauge (GUT normalised U(1))
    B = [[F(199, 50), F(27, 10), F(44, 5)], [F(9, 10), F(35, 6), F(12)], [F(11, 10), F(9, 2), F(-26)]]
    # Yukawa terms, rows g1,g2,g3; columns (t, b, tau)
    C = [[F(17, 10), F(1, 2), F(3, 2)], [F(3, 2), F(3, 2), F(1, 2)], [F(2), F(2), F(0)]]
    # 16 pi^2 dy_f/dt = y_f [ sum_g S_fg y_g^2 - sum_i G_fi g_i^2 ]
    # SM: y_t: 3/2 y_t^2 - 3/2 y_b^2 + Y2,  y_b: 3/2 y_b^2 - 3/2 y_t^2 + Y2,  y_tau: 3/2 y_tau^2 + Y2,
    #     Y2 = 3 y_t^2 + 3 y_b^2 + y_tau^2
    S = [[F(9, 2), F(3, 2), F(1)], [F(3, 2), F(9, 2), F(1)], [F(3), F(3), F(5, 2)]]
    G = [[F(17, 20), F(9, 4), F(8)], [F(1, 4), F(9, 4), F(8)], [F(9, 4), F(9, 4), F(0)]]
    return b, B, C, S, G


def mssm_coeffs():
    b = [F(33, 5), F(1), F(-3)]
    B = [[F(199, 25), F(27, 5), F(88, 5)], [F(9, 5), F(25), F(24)], [F(11, 5), F(9), F(14)]]
    C = [[F(26, 5), F(14, 5), F(18, 5)], [F(6), F(6), F(2)], [F(4), F(4), F(0)]]
    S = [[F(6), F(1), F(0)], [F(1), F(6), F(1)], [F(0), F(3), F(4)]]
    G = [[F(13, 15), F(3), F(16, 3)], [F(7, 15), F(3), F(16, 3)], [F(9, 5), F(3), F(0)]]
    return b, B, C, S, G


def check_one_loop_b():
    """Re-derive b_i from field content: b = (2/3) sum_Weyl T(R) + (1/3) sum_cplx scalars T(R) - (11/3) C_A,
    GUT-normalised hypercharge (3/5 factor).  Returns the derived SM and MSSM vectors."""
    fam_Y2 = 3 * 2 * F(1, 36) + 3 * F(4, 9) + 3 * F(1, 9) + 2 * F(1, 4) + F(1)   # Q, u^c, d^c, L, e^c: sum Y^2
    sm_b1 = F(3, 5) * (F(2, 3) * 3 * fam_Y2 + F(1, 3) * 2 * F(1, 4))
    sm_b2 = F(2, 3) * 3 * (3 * F(1, 2) + F(1, 2)) + F(1, 3) * F(1, 2) - F(22, 3)
    sm_b3 = F(2, 3) * 3 * (2 * F(1, 2) + F(1, 2) + F(1, 2)) - 11
    # MSSM: chiral superfield contributes T(R) per superfield (fermion 2/3 + complex scalar 1/3); vector -3 C_A
    ms_b1 = F(3, 5) * (3 * fam_Y2 + 2 * 2 * F(1, 4))
    ms_b2 = 3 * (3 * F(1, 2) + F(1, 2)) + 2 * F(1, 2) - 6
    ms_b3 = 3 * (2 * F(1, 2) + F(1, 2) + F(1, 2)) - 9
    return [sm_b1, sm_b2, sm_b3], [ms_b1, ms_b2, ms_b3]


def deriv(z, co, two_loop):
    b, B, C, S, G = co
    a, y = z[:3], z[3:]
    al = [1.0 / x for x in a]
    g2 = [4 * pi * x for x in al]
    ysq = [x * x for x in y]
    da = []
    for i in range(3):
        v = -float(b[i]) / (2 * pi)
        if two_loop:
            v -= sum(float(B[i][j]) * al[j] for j in range(3)) / (8 * pi ** 2)
            v += sum(float(C[i][f]) * ysq[f] for f in range(3)) / (32 * pi ** 3)
        da.append(v)
    dy = [y[f] * (sum(float(S[f][g]) * ysq[g] for g in range(3)) - sum(float(G[f][i]) * g2[i] for i in range(3)))
          / (16 * pi ** 2) for f in range(3)]
    return da + dy


def rk4(z, t0, t1, co, two_loop, steps):
    h = (t1 - t0) / steps
    z = list(z)
    for _ in range(steps):
        k1 = deriv(z, co, two_loop)
        k2 = deriv([a + h / 2 * k for a, k in zip(z, k1)], co, two_loop)
        k3 = deriv([a + h / 2 * k for a, k in zip(z, k2)], co, two_loop)
        k4 = deriv([a + h * k for a, k in zip(z, k3)], co, two_loop)
        z = [a + h / 6 * (p + 2 * q + 2 * r + s) for a, p, q, r, s in zip(z, k1, k2, k3, k4)]
    return z


def to_mssm(z, p, direction):
    cb = 1 / sqrt(1 + p["tanb"] ** 2)
    sb = p["tanb"] * cb
    shift = [0.0, 2 / (12 * pi), 3 / (12 * pi)] if p["scheme_shift"] else [0.0, 0.0, 0.0]
    a = [z[i] - direction * shift[i] for i in range(3)]
    div = [sb, cb, cb]
    y = [z[3 + f] / div[f] ** direction for f in range(3)]
    return a + y


def observables(z):
    a1, a2, a3 = z[:3]
    aem_inv = a2 + 5 * a1 / 3
    return {"alpha_s": 1 / a3, "sin2w": a2 / aem_inv, "alpha_em_inv": aem_inv}


def predict(p, steps_per_efold=60):
    sm, ms = sm_coeffs(), mssm_coeffs()
    z0 = [F(3, 5).__float__() * (1 - p["s2w"]) * p["aem_inv"], p["s2w"] * p["aem_inv"], 1 / p["als"], *p["y"]]
    t_z, t_s = log(MZ), log(p["msusy"])
    n1 = max(4, int(steps_per_efold * (t_s - t_z)))
    zs = rk4(z0, t_z, t_s, sm, p["two_loop"], n1)
    zm = to_mssm(zs, p, +1)

    # integrate upward once on a fixed grid, bracket the a1 = a2 crossing, refine inside one step
    t_hi = log(1e18)
    nup = max(8, int(steps_per_efold * (t_hi - t_s)))
    h = (t_hi - t_s) / nup
    grid = [zm]
    for _ in range(nup):
        grid.append(rk4(grid[-1], 0.0, h, ms, p["two_loop"], 1))
    k = next(i for i in range(nup) if (grid[i][0] - grid[i][1]) > 0 >= (grid[i + 1][0] - grid[i + 1][1]))
    tk = t_s + k * h

    def up(t):
        return rk4(grid[k], tk, t, ms, p["two_loop"], 1)

    lo, hi = tk, tk + h
    for _ in range(60):
        mid = (lo + hi) / 2
        z = up(mid)
        if z[0] - z[1] > 0:
            lo = mid
        else:
            hi = mid
    tc = (lo + hi) / 2
    zc = up(tc)
    gap = zc[2] - zc[0]
    zu = [zc[0], zc[0], zc[0]] + zc[3:]
    zd = rk4(zu, tc, t_s, ms, p["two_loop"], max(4, int(steps_per_efold * (tc - t_s))))
    zl = rk4(to_mssm(zd, p, -1), t_s, t_z, sm, p["two_loop"], n1)
    obs = observables(zl)
    return {"crossing_GeV": exp(tc), "a3_minus_a1_at_crossing": gap, "alpha_inv_at_crossing": zc[:3],
            "alpha_s_MZ": obs["alpha_s"], "sin2w_MZ": obs["sin2w"]}


def main():
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument("--out", type=Path, default=HERE / "rge_results.json")
    args = ap.parse_args()
    sm_b, ms_b = check_one_loop_b()
    coarse = predict(BASE, 30)
    fine = predict(BASE, 60)
    base = predict(BASE, 120)
    integ_err = max(abs(base[k] - fine[k]) for k in ("alpha_s_MZ", "sin2w_MZ", "a3_minus_a1_at_crossing"))
    sens = {}
    for key, vals in (("msusy", [500.0, 2000.0, 3000.0, 10000.0]), ("tanb", [3.0, 30.0, 50.0])):
        for v in vals:
            p = dict(BASE, **{key: v})
            sens[f"{key}={v:g}"] = predict(p, 60)["alpha_s_MZ"]
    for lbl, upd in (("yukawas_x1.1", {"y": tuple(1.1 * x for x in BASE["y"])}),
                     ("yukawas_x0.9", {"y": tuple(0.9 * x for x in BASE["y"])}),
                     ("no_scheme_shift", {"scheme_shift": False}), ("one_loop_gauge", {"two_loop": False}),
                     ("alpha_s_input_0.1179", {"als": 0.1179}), ("sin2w_input_0.23122", {"s2w": 0.23122})):
        sens[lbl] = predict(dict(BASE, **upd), 60)["alpha_s_MZ"]
    out = {
        "one_loop_b_derived_from_field_content": {"SM": [str(x) for x in sm_b], "MSSM": [str(x) for x in ms_b]},
        "one_loop_b_match_tables": [str(x) for x in sm_b] == ["41/10", "-19/6", "-7"]
                                   and [str(x) for x in ms_b] == ["33/5", "1", "-3"],
        "base_inputs": {k: (list(v) if isinstance(v, tuple) else v) for k, v in BASE.items()},
        "recomputed": base,
        "integrator_error_estimate": integ_err,
        "coarse_vs_fine_alpha_s": [coarse["alpha_s_MZ"], fine["alpha_s_MZ"]],
        "audited": AUDITED,
        "abs_diff_alpha_s": abs(base["alpha_s_MZ"] - AUDITED["alpha_s_MZ"]),
        "abs_diff_sin2w": abs(base["sin2w_MZ"] - AUDITED["sin2w_MZ"]),
        "rel_diff_crossing": abs(base["crossing_GeV"] / AUDITED["crossing_GeV"] - 1),
        "abs_diff_gap": abs(base["a3_minus_a1_at_crossing"] - AUDITED["a3_minus_a1_at_crossing"]),
        "sensitivity_alpha_s_MZ": sens,
        "sensitivity_span": [min(sens.values()), max(sens.values())],
        "assumptions": [
            "alpha_em^-1(MZ)=127.955, sin^2(theta_W)(MZ)=0.2312, alpha_s(MZ)=0.1180 boundary inputs",
            "single common SUSY threshold 1 TeV; tan(beta)=10",
            "approximate third-family Yukawas at MZ (0.99, 0.016, 0.010), one-loop Yukawa running",
            "one-loop MSbar->DRbar gauge conversion; tree Yukawa matching",
            "no string, KK, Wilson-line or hidden-sector thresholds at the unification scale",
            "three-way equality imposed at the alpha1-alpha2 crossing (a field-theory GUT assumption, not "
            "the heterotic string-scale relation)",
        ],
        "reading": "alpha_s(MZ)=0.12075 is a generic MSSM-unification control; the Z12 vacuum fixes none of "
                   "its inputs, so it is a consistency check of the running code, not a prediction of the vacuum",
    }
    args.out.write_text(json.dumps(out, indent=2, allow_nan=False) + "\n")
    print(json.dumps({k: out[k] for k in ("recomputed", "integrator_error_estimate", "abs_diff_alpha_s",
                                           "rel_diff_crossing", "abs_diff_gap", "sensitivity_span",
                                           "one_loop_b_match_tables")}, indent=1))


if __name__ == "__main__":
    main()
