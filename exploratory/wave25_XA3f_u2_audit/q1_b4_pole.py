"""X-A3f-U2 Q1: independent exact check of the B_4 graviton double-pole cancellation (target quasar c47d25b6).

Zero target imports. Own route: explicit Laurent coefficients (series in eps around each pole), not the target's
total-derivative argument, plus the B_2 control (where the graviton 1/t term must survive) and kernel mutations.
Run: uv run --isolated --no-project --with sympy python q1_b4_pole.py
"""
import json
from pathlib import Path

import sympy as sp

HERE = Path(__file__).resolve().parent
s, t, MP, c0, c1, c2, eps = sp.symbols("s t M_P c0 c1 c2 epsilon")
u = -s - t
F_grav = 1 / (MP**2 * s * t * u)
F_eft = c0 + c1 * t + c2 * (s**2 + u**2)


def laurent_res(expr, pole):
    """Coefficient of eps^-1 of expr at s = pole + eps (explicit series, no sympy.residue)."""
    e = sp.together(expr.subs(s, pole + eps))
    return sp.simplify(sp.series(e, eps, 0, 1).removeO().coeff(eps, -1))


def residues(kernel, F):
    return {"s=0": laurent_res(kernel * F, 0), "s=-t": laurent_res(kernel * F, -t)}


k4 = (2 * s + t) / (s * (s + t))
k2 = 2 * s + t
out = {}
r4g = residues(k4, F_grav)
r4e = residues(k4, F_eft)
r2g = residues(k2, F_grav)
r2e = residues(k2, F_eft)
out["B4_graviton_residues"] = {k: str(v) for k, v in r4g.items()}
out["B4_graviton_cancels_each_pole"] = all(v == 0 for v in r4g.values())
out["B4_eft_sum"] = str(sp.expand(sum(r4e.values())))
out["B4_eft_sum_equals_2c0_plus_2c1t_plus_2c2t2"] = sp.expand(sum(r4e.values()) - (2 * c0 + 2 * c1 * t + 2 * c2 * t**2)) == 0
# double pole of the graviton integrand at both s = 0 and s = -t
den = sp.factor(sp.denom(sp.together(k4 * F_grav)))
out["B4_graviton_denominator"] = str(den)
out["B4_graviton_is_double_pole_at_both"] = (sp.degree(sp.gcd(den, s**3), s) == 2
                                            and sp.degree(sp.gcd(den, (s + t) ** 3), s) == 2)
# B_2 control: graviton contributes -2/(MP^2 t) (the 1/t pole the B_4 kernel removes)
out["B2_graviton_sum"] = str(sp.simplify(sum(r2g.values())))
out["B2_graviton_sum_equals_minus2_over_MP2_t"] = sp.simplify(sum(r2g.values()) + 2 / (MP**2 * t)) == 0
out["B2_eft_sum_zero"] = sp.simplify(sum(r2e.values())) == 0
# mutations: a kernel without the s<->u antisymmetric numerator leaves a graviton residue
mut = {"(s+t)/(s(s+t))": (s + t) / (s * (s + t)), "(2s+t)/s^2": (2 * s + t) / s**2, "(3s+t)/(s(s+t))": (3 * s + t) / (s * (s + t))}
out["mutations_leave_graviton_residue"] = {k: any(v != 0 for v in residues(kk, F_grav).values()) for k, kk in mut.items()}
# kernel antisymmetry under s <-> u at fixed t (u = -s - t); F_grav and F_eft symmetric
sw = {s: -s - t}
out["k4_antisymmetric_s_u"] = sp.simplify(k4.subs(sw, simultaneous=True) + k4) == 0
out["F_grav_symmetric_s_u"] = sp.simplify(F_grav.subs(sw, simultaneous=True) - F_grav) == 0
out["F_eft_symmetric_s_u"] = sp.simplify(F_eft.subs(sw, simultaneous=True) - F_eft) == 0
out["Q1_pass"] = bool(out["B4_graviton_cancels_each_pole"] and out["B4_eft_sum_equals_2c0_plus_2c1t_plus_2c2t2"]
                      and out["B4_graviton_is_double_pole_at_both"] and out["B2_graviton_sum_equals_minus2_over_MP2_t"]
                      and out["B2_eft_sum_zero"] and all(out["mutations_leave_graviton_residue"].values())
                      and out["k4_antisymmetric_s_u"] and out["F_grav_symmetric_s_u"] and out["F_eft_symmetric_s_u"])
(HERE / "q1_results.json").write_text(json.dumps(out, indent=1, allow_nan=False) + "\n")
print(json.dumps(out, indent=1))
