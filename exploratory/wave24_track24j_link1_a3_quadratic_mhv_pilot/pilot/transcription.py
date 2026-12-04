"""Part B, gates G1 and G2: exact transcription of the a3^2 term and its frozen-row coefficients.

G1 (sympy, exact):
  * BKZ (4.1) term |beta_R3|^2 s_B u_B / t_B, stripped by (kappa/2)^2 with a3 = beta_R3/(kappa/2);
  * the 24E label map t_B -> s, s_B -> t, u_B -> u turns it into a3^2 t u / s, and maps the F35 soft
    double-log part onto 24E's archived source formula f_A exactly;
  * row residues: oint a3^2 t u / s^(k+1) ds/(2 pi i) around s = 0 and s = q (u = 0), t = -q;
  * BKZ (6.11)-(6.12): (1/m^2 + d/ds) Res_{t_B = 0} f(s_B, -s_B - t_B)/t_B at s_B = 0 gives
    f00/m^2 - a3^2, i.e. coefficient -1 (m_gap = 1);
  * bosonic string (6.7): a3^2 = 1 <= f00 = 3 + 2 zeta(3) with a rational zeta(3) enclosure.
A normalization factor N multiplies the a3^2 term; N = 2 is the erratum-33 negative control.
G2: exact smeared coefficients c_f = <residue>_f; the X24H X01 pattern is recomputed under the
swapped map (pole in the fixed-transfer channel) for comparison.
"""
from fractions import Fraction as Q
from pathlib import Path
import sys

import sympy as sp

sys.path.insert(0, str(Path(__file__).resolve().parent.parent))
import common24j as c  # noqa: E402

s, t, u, q, a3, f00, kap, beta, m = sp.symbols("s t u q a3 f00 kappa2 beta m", nonzero=True)
sB, tB, uB = sp.symbols("s_B t_B u_B", nonzero=True)
Ls, Lt, Lu = sp.symbols("Ls Lt Lu")


def zeta3_enclosure(n=2000):
    """sum_{k<=n} k^-3 + tail, with 1/(2 (n+1)^2) <= tail <= 1/(2 n^2) (integral test)."""
    partial = sum(Q(1, k ** 3) for k in range(1, n + 1))
    return partial + Q(1, 2 * (n + 1) ** 2), partial + Q(1, 2 * n ** 2)


def g1(norm=1):
    N = sp.Integer(norm)
    term_bkz = N * beta ** 2 * sB * uB / tB                  # BKZ (4.1), times the test factor
    stripped = sp.simplify(term_bkz.subs(beta, a3 * kap) / kap ** 2)
    unit = sp.simplify(stripped / (a3 ** 2 * sB * uB / tB)) == 1
    mapped = stripped.subs({tB: s, sB: t, uB: u}, simultaneous=True)
    label_ok = sp.simplify(mapped - N * a3 ** 2 * t * u / s) == 0
    # F35 soft part under the same map versus the archived 24E f_A (one_loop_ab.py docstring)
    LsB, LtB, LuB = Lt, Ls, Lu    # log(-s_B) = log(-t), log(-t_B) = log(-s), log(-u_B) = log(-u)
    soft_bkz = 2 * (uB * LtB * LsB + tB * LsB * LuB + sB * LtB * LuB) / (sB * tB * uB)
    soft_24e = soft_bkz.subs({tB: s, sB: t, uB: u}, simultaneous=True) / (2 * sp.pi)
    f_A_24e = (u * Ls * Lt + t * Ls * Lu + s * Lt * Lu) / (s * t * u) / sp.pi
    soft_ok = sp.simplify(soft_24e - f_A_24e) == 0
    # row residues (cf3: k = 1, cf5: k = 3) of the mapped term, t = -q, u = q - s
    term = mapped.subs({t: -q, u: q - s})
    res = {}
    for k in (1, 3):
        expr = sp.together(term / s ** k)
        r0 = sp.residue(expr, s, 0)
        rq = sp.residue(expr, s, q)
        res[k] = sp.simplify(r0 + rq)
    residue_ok = sp.simplify(res[1] - N * a3 ** 2 * q) == 0 and sp.simplify(res[3]) == 0
    # BKZ (6.11)-(6.12): Res_{t_B=0} (1/t_B) f(s_B, u_B = -s_B - t_B), then (1/m^2 + d/ds_B) at s_B = 0
    f_low = f00 + stripped
    integrand = sp.together((f_low / tB).subs(uB, -sB - tB))
    resid = sp.residue(integrand, tB, 0)
    rule = sp.simplify((resid / m ** 2 + sp.diff(resid, sB)).subs(sB, 0).subs(m, 1))
    coeff = sp.Poly(sp.expand(rule), a3).coeff_monomial(a3 ** 2)
    rule_f00 = sp.Poly(sp.expand(rule), a3).coeff_monomial(1)
    z_lo, z_hi = zeta3_enclosure()
    a3sq_bos = Q(1)          # BKZ (6.7): |beta_R3|^2 = (kappa/2)^2, i.e. a3^2 = 1 (m_gap^2 = 1)
    f00_bos_lo = 3 + 2 * z_lo
    # (6.12) as measured: f00 + coeff a3^2 >= 0, i.e. (6.13) a3^2 <= f00 when coeff = -1
    bos_slack = f00_bos_lo + Q(int(coeff)) * a3sq_bos
    runs = c.read_json("inputs/24e/c5_runs.json")["runs"]
    n8 = c.read_json("inputs/24e/one_loop_ab.json")["n8_identity"]
    # accepted maximal-slice records carry a3 = 0; an a3 != 0 record (24E adversary I5_off_slice) is INVALID
    sliced = [d for d in runs.values() if isinstance(d.get("record"), dict)
              and isinstance(d["record"].get("slice"), dict) and d["record"]["slice"].get("susy_slice") == "maximal"]
    off_slice = [d for d in sliced if Q(d["record"]["slice"]["a3"]) != 0]
    n8_ok = (all(v == "0" for v in n8) and bool(off_slice)
             and all(Q(d["record"]["slice"]["a3"]) == 0 for d in sliced if d["expected"] != "INVALID")
             and all(d["expected"] == "INVALID" for d in off_slice))
    return {
        "normalization_factor": str(norm),
        "stripped_term": str(stripped), "mapped_term_24e_labels": str(mapped),
        "row_residue_cf3": str(res[1]), "row_residue_cf5": str(res[3]),
        "bkz_612_rule": str(rule), "bkz_612_f00_coefficient": str(rule_f00),
        "zeta3_enclosure": [c.fstr(z_lo), c.fstr(z_hi)],
        "zeta3_enclosure_float": [float(z_lo), float(z_hi)],
        "checks": {"unit_coefficient": bool(unit), "label_map_24e_bkz": bool(label_ok and soft_ok),
                   "soft_part_matches_24e_f_A": bool(soft_ok),
                   "row_residue_identity": bool(residue_ok), "n8_slice_a3_zero": bool(n8_ok),
                   "bkz_612_a3sq_coefficient": str(coeff),
                   "bosonic_613_slack_lower": c.fstr(c.round_down(bos_slack, 10**12))},
    }


def x24h_pattern_inverse_moment(row):
    """<1/q> under the swapped map (a3^2 pole at t = -q): numerical (mpmath), for comparison only."""
    import mpmath as mp
    _, a, b, _ = c.ROWS[row]
    a, b = mp.mpf(a.numerator) / a.denominator, mp.mpf(b.numerator) / b.denominator
    return float(mp.quad(lambda x: 30 * x ** 2 * (1 - x) ** 2 / (a + (b - a) * x), [0, 0.01, 0.1, 1]))


def g2():
    coeffs = {}
    for r, (moment, a, b, _) in c.ROWS.items():
        coeffs[r] = beta_moment_row(moment, a, b)
    swapped = {}
    for r, (moment, a, b, _) in c.ROWS.items():
        # under the swapped map the term is a3^2 s u / t with t = -q fixed: oint s(q - s)/(-q) / s^(k+1)
        expr = sp.together(s * (q - s) / (-q) / s ** (1 if moment == "cf3" else 3))
        rr = sp.simplify(sp.residue(expr, s, 0) + sp.residue(expr, s, q))
        swapped[r] = {"residue": str(rr),
                      "smeared_float": 0.0 if rr == 0 else x24h_pattern_inverse_moment(r) * float(sp.simplify(rr * q))}
    return {"coefficients": {r: c.fstr(v) for r, v in coeffs.items()},
            "coefficients_float": {r: float(v) for r, v in coeffs.items()},
            "exact": True, "smearing_finite": True,
            "rule": "c_f = smeared row residue of a3^2 t u / s (24E labels): cf3 <q>, cf5 0",
            "x24h_x01_pattern_recomputed_under_swapped_map": swapped}


def beta_moment_row(moment, a, b):
    return c.beta_moment(1, a, b) if moment == "cf3" else Q(0)


def run():
    return {"G1": g1(1), "G1_negative_control_factor_2": g1(2), "G2": g2()}


if __name__ == "__main__":
    res = c.guarded("B", "g1_g2_transcription", run)
    c.write_json("pilot/transcription.json", res)
    print(res["G1"]["checks"], res["G2"]["coefficients"], file=sys.stderr)
