"""Probe 1(f): derive (not posit) the no-scale structure with sympy Wirtinger calculus.

Holomorphic and antiholomorphic fields are independent symbols (S, Sb, T, Tb, U, Ub).
K = -log(S+Sb) - 3 log(T+Tb) + k(U, Ub)  with k a generic function,
W = W(S, U) a generic holomorphic function (no T dependence), Wb its conjugate.
V = e^K ( K^{i jb} D_i W D_jb Wb - 3 W Wb ) is built from the full 3x3 Kaehler metric.

Checks:
  1. the T-block contribution equals +3 W Wb exactly (the no-scale cancellation);
  2. V * (T+Tb)^3 is independent of T and Tb, so V = F(S,U)/(2t)^3 with
     F = e^k [ (S+Sb) |D_S W|^2 + k^{U Ub} |D_U W|^2 / (S+Sb) ] >= 0;
  3. dV/dt = -3 V / t, so a finite stationary point needs F = 0, where d2V/dt2 = 0 and the
     Hessian in t is degenerate (no positive-definite Hessian); the T axion never appears;
  4. single condensate W = A exp(-a S), frozen supersymmetric U: V(s) and its log derivative,
     compared with Gate 4's -(4 a^2 s^2 + 1)/[s (2 a s + 1)].
Usage: python3 probe_noscale.py [--out noscale_results.json]
"""
import argparse
import json
from pathlib import Path

import sympy as sp

HERE = Path(__file__).resolve().parent


def build():
    S, Sb, T, Tb, U, Ub = sp.symbols("S Sb T Tb U Ub")
    k = sp.Function("k")(U, Ub)
    W = sp.Function("W")(S, U)
    Wb = sp.Function("Wb")(Sb, Ub)
    K = -sp.log(S + Sb) - 3 * sp.log(T + Tb) + k
    hol, ahol = [S, T, U], [Sb, Tb, Ub]
    G = sp.Matrix(3, 3, lambda i, j: sp.diff(K, hol[i], ahol[j]))
    Ginv = sp.simplify(G.inv())
    DW = [sp.diff(W, z) + sp.diff(K, z) * W for z in hol]
    DWb = [sp.diff(Wb, z) + sp.diff(K, z) * Wb for z in ahol]
    t_block = sp.simplify(Ginv[1, 1] * DW[1] * DWb[1])
    cross_TS = sp.simplify(Ginv[0, 1]), sp.simplify(Ginv[1, 2])
    V = sp.exp(K) * (sum(Ginv[i, j] * DW[i] * DWb[j] for i in range(3) for j in range(3)) - 3 * W * Wb)
    return locals()


def main():
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument("--out", type=Path, default=HERE / "noscale_results.json")
    a = ap.parse_args()
    L = build()
    S, Sb, T, Tb, U, Ub, W, Wb, k, V = (L[x] for x in ("S", "Sb", "T", "Tb", "U", "Ub", "W", "Wb", "k", "V"))
    out = {}
    out["metric_block_diagonal"] = all(sp.simplify(c) == 0 for c in L["cross_TS"])
    out["t_block_equals_3WWb"] = sp.simplify(L["t_block"] - 3 * W * Wb) == 0
    scaled = sp.simplify(sp.expand(V * (T + Tb) ** 3))
    out["V_times_(T+Tb)^3_T_independent"] = sp.simplify(sp.diff(scaled, T)) == 0 and sp.simplify(sp.diff(scaled, Tb)) == 0
    Ginv = L["Ginv"]
    DW, DWb = L["DW"], L["DWb"]
    F_expected = sp.exp(k) * ((S + Sb) * DW[0] * DWb[0] + Ginv[2, 2] * DW[2] * DWb[2] / (S + Sb))
    out["F_matches_sum_of_squares"] = sp.simplify(scaled - F_expected) == 0
    out["k_inverse_metric_UU"] = str(sp.simplify(Ginv[2, 2]))
    # t dependence along real t (T = t + i tau): V = F / (2t)^3
    t, tau, Fs = sp.symbols("t tau F", positive=True)
    Vt = Fs / (2 * t) ** 3
    out["dV_dt"] = str(sp.simplify(sp.diff(Vt, t)))
    out["dV_dt_equals_minus3V_over_t"] = sp.simplify(sp.diff(Vt, t) + 3 * Vt / t) == 0
    F0 = sp.Symbol("F0", nonnegative=True)
    stationary = sp.solve(sp.Eq(sp.diff(F0 / (2 * t) ** 3, t), 0), F0)
    out["stationary_forces_F_zero"] = stationary == [0]
    out["second_derivative_at_F0"] = str(sp.diff(F0 / (2 * t) ** 3, t, 2).subs(F0, 0))
    out["T_axion_absent"] = not scaled.has(sp.I) and sp.simplify(scaled.subs({T: t + sp.I * tau, Tb: t - sp.I * tau}).diff(tau)) == 0
    # single condensate, U frozen supersymmetric (D_U W = 0), real S = Sb = s
    s, aa, A = sp.symbols("s a A", positive=True)
    Wsym = A * sp.exp(-aa * S)
    Wbsym = A * sp.exp(-aa * Sb)
    DS = sp.diff(Wsym, S) - Wsym / (S + Sb)
    DSb = sp.diff(Wbsym, Sb) - Wbsym / (S + Sb)
    Vs = sp.simplify((1 / (S + Sb)) * (S + Sb) ** 2 * DS * DSb)   # e^{-log(S+Sb)} K^{SSb} |D_S W|^2, times (2t)^3 e^{-k}
    Vs = sp.simplify(Vs.subs({S: s, Sb: s}))
    gate4_form = sp.exp(-2 * aa * s) * (1 + 2 * aa * s) ** 2 / (2 * s) * A ** 2
    out["dilaton_potential"] = str(sp.factor(Vs))
    out["dilaton_matches_gate4_form"] = sp.simplify(Vs - gate4_form) == 0
    logd = sp.factor(sp.simplify(sp.diff(sp.log(Vs), s)))
    out["dilaton_log_derivative"] = str(logd)
    out["log_derivative_matches_gate4"] = sp.simplify(logd + (4 * aa ** 2 * s ** 2 + 1) / (s * (2 * aa * s + 1))) == 0
    num, den = sp.fraction(sp.together(-logd))
    out["log_derivative_negative_for_s_a_positive"] = bool(sp.ask(sp.Q.positive(num * den),
                                                                  sp.Q.positive(s) & sp.Q.positive(aa)))
    out["gate4_evidence_note"] = ("Gate 4 hidden_moduli.no_scale_analysis posits potential = u/(2t)^3 and differentiates "
                                  "it; the cancellation itself is asserted, not derived. This script derives it from K and W.")
    out["scope"] = ("tree-level K with one overall T, W independent of T, no D-terms, no T-dependent uplift or "
                    "threshold/alpha' corrections; says nothing about stabilisation once those are added")
    a.out.write_text(json.dumps(out, indent=2, allow_nan=False) + "\n")
    print(json.dumps(out, indent=1))


if __name__ == "__main__":
    main()
