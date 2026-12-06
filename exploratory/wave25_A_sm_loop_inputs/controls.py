"""Controls T3, T4, T5, T6 for the Wave 25 Lane A SM light-spectrum inputs.

T3: Euler-Heisenberg c1, c2 from the Schwinger proper-time integrand, expanded with sympy.
T4: Breit-Wheeler threshold and asymptotic limits (mpmath, 50 digits).
T5: exact sums and the S1 split (fractions).
T6: normalization map to the 24E window and G = 1/M_Pl^2.
A secondary DH80 magnitude cross-check is recorded and labelled as not verified against the original.

Run with: python3 -I -B controls.py   (writes controls.json and controls.sha256.json)
"""
import hashlib
import json
import os
import sys
from fractions import Fraction

FOLDER = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, FOLDER)

import mpmath as mp  # noqa: E402
import sympy as sp  # noqa: E402

import spectrum_defs as d  # noqa: E402

OUT_JSON = os.path.join(FOLDER, "controls.json")
OUT_SHA = os.path.join(FOLDER, "controls.sha256.json")


def fs(x):
    x = Fraction(x)
    return str(x.numerator) if x.denominator == 1 else f"{x.numerator}/{x.denominator}"


def schwinger_eh():
    """Expand the spinor proper-time integrand and return the EH data as exact strings."""
    x, y, a, b, e, m, s = sp.symbols("x y a b e m s", positive=True)
    xcot = sp.series(x * sp.cot(x), x, 0, 8).removeO()
    ycoth = sp.series(y * sp.coth(y), y, 0, 8).removeO()
    # Bracket: x y cot x coth y - 1 - (y^2 - x^2)/3 ; the subtraction removes the Maxwell-order term.
    bracket = sp.expand(xcot * ycoth - 1 - (y**2 - x**2) / 3)
    poly = sp.Poly(bracket, x, y)
    deg2 = sum((c * x**i * y**j for (i, j), c in poly.terms() if i + j == 2), sp.Integer(0))
    deg4 = sum((c * x**i * y**j for (i, j), c in poly.terms() if i + j == 4), sp.Integer(0))
    quartic_expected = -(x**4 + y**4) / 45 - x**2 * y**2 / 9
    checks = {
        "quadratic_term_vanishes": sp.simplify(deg2) == 0,
        "quartic_matches_expected": sp.simplify(deg4 - quartic_expected) == 0,
    }
    # Proper-time integral: L4 = -(1/(8 pi^2)) int ds s^-3 exp(-m^2 s) bracket(x=e s a, y=e s b)
    integrand = sp.expand(deg4.subs({x: e * s * a, y: e * s * b}) / s**3 * sp.exp(-(m**2) * s))
    I_s = sp.simplify(sp.integrate(integrand, (s, 0, sp.oo), conds="none"))
    L4 = sp.simplify(-I_s / (8 * sp.pi**2))
    u = a**2 - b**2  # equals B^2 - E^2
    v = a * b        # equals |E.B|
    target = e**4 / (360 * sp.pi**2 * m**4) * (u**2 + 7 * v**2)
    checks["L4_equals_HE_form_with_1_to_7_ratio"] = sp.simplify(L4 - target) == 0
    # Convert to alpha = e^2/(4 pi): e^4/(360 pi^2) = 2 alpha^2 / 45
    alpha = sp.symbols("alpha", positive=True)
    coeff_EB = sp.simplify((target.subs(e, sp.sqrt(4 * sp.pi * alpha)) * m**4) / (u**2 + 7 * v**2))
    checks["prefactor_equals_2_alpha2_over_45"] = sp.simplify(coeff_EB - sp.Rational(2, 45) * alpha**2) == 0
    # F-invariants: (E^2-B^2)^2 = (F^2)^2/4 ; (E.B)^2 = (F Ftilde)^2/16
    c1 = sp.Rational(2, 45) / 4
    c2 = sp.Rational(2, 45) * 7 / 16
    checks["c1_is_1_over_90"] = c1 == sp.Rational(1, 90)
    checks["c2_is_7_over_360"] = c2 == sp.Rational(7, 360)
    return {
        "checks": {k: bool(v) for k, v in checks.items()},
        "quadratic_coefficients": "0",
        "quartic_bracket": "-(x^4 + y^4)/45 - x^2 y^2/9",
        "L4_form": "e^4/(360 pi^2 m^4) [(E^2-B^2)^2 + 7 (E.B)^2]",
        "c1_per_N_c_Q4_units_alpha2_over_m4": fs(Fraction(int(c1.p), int(c1.q))),
        "c2_per_N_c_Q4_units_alpha2_over_m4": fs(Fraction(int(c2.p), int(c2.q))),
    }


def breit_wheeler():
    threshold_ratio = []
    for beta in ["1e-3", "1e-4"]:
        with mp.workdps(50):
            b = mp.mpf(beta)
            r = 4 / (1 - b**2)
            val = d.bw_sigma_hat(r)
            threshold_ratio.append({"beta": beta, "sigma_hat_over_pi_beta": mp.nstr(val / (mp.pi * b), 12)})
    asym = []
    for r_str in ["1e4", "1e8"]:
        with mp.workdps(50):
            r = mp.mpf(r_str)
            val = d.bw_sigma_hat(r)
            ref = (4 * mp.pi / r) * (mp.log(r) - 1)
            asym.append({"r_s_over_m2": r_str, "relative_error": mp.nstr(abs(val / ref - 1), 6)})
    return {"threshold_ratio": threshold_ratio, "asymptotic": asym,
            "formula": "sigma = (2 pi alpha^2 / s)[(3-b^4) ln((1+b)/(1-b)) - 2b(2-b^2)], b = sqrt(1-4m^2/s)"}


def normalization():
    with mp.workdps(40):
        g = d.g_from_m_pl()
        g_ref = mp.mpf(d.G_REF_GEV_MINUS2)
        rel = abs(g / g_ref - 1)
        m1 = d.m_gap_from_lambda(mp.mpf(1) / 1600)
        m2 = d.m_gap_from_lambda(mp.mpf(1) / 100)
        return {
            "G_from_M_Pl_GeV_minus2": mp.nstr(g, 10),
            "G_reference_GeV_minus2": d.G_REF_GEV_MINUS2,
            "relative_difference": mp.nstr(rel, 4),
            "M_gap_lambda_1_over_1600_GeV": mp.nstr(m1, 8),
            "M_gap_lambda_1_over_100_GeV": mp.nstr(m2, 8),
            "window_24E_GeV": ["3.05e17", "1.22e18"],
            "matches_window_3_sig_figs": bool(mp.nstr(m1, 3) == "3.05e+17" and mp.nstr(m2, 3) == "1.22e+18"),
        }


def dh80_cross_check():
    """Secondary: commonly quoted DH80 magnitudes. Not verified against the 1980 text."""
    spin = d.spinor_dh_units_alpha_over_pi_per_nc_q2()
    quoted = {"RF2": Fraction(-1, 144), "RicciFF": Fraction(13, 360), "RiemFF": Fraction(-1, 360)}
    rows = []
    for k, q in quoted.items():
        rows.append({
            "operator": k,
            "BDS08_value": fs(spin[k]),
            "DH80_quoted_value_secondary": fs(q),
            "uniform_sign_flip": spin[k] == -q,
        })
    uniform = all(r["uniform_sign_flip"] for r in rows)
    return {
        "label": "SECONDARY_UNVERIFIED_ORIGINAL",
        "rows": rows,
        "uniform_sign_flip_across_operators": uniform,
        "note": "The 2602.06083 paper defines the same operator basis but does not print the numbers; the DH80 values are quoted here from the standard literature and are not checked against the 1980 text.",
    }


def sums_exact():
    s = d.sums()
    return {
        "sum_N_c": fs(Fraction(s["sum_nc"])),
        "sum_N_c_Q2": fs(s["sum_nc_q2"]),
        "sum_N_c_Q4": fs(s["sum_nc_q4"]),
        "heavy_names": s["heavy_names"],
        "light_names": s["light_names"],
        "heavy_sum_N_c_Q2": fs(s["heavy_sum_nc_q2"]),
        "heavy_sum_N_c_Q4": fs(s["heavy_sum_nc_q4"]),
        "light_sum_N_c_Q2": fs(s["light_sum_nc_q2"]),
        "light_sum_N_c_Q4": fs(s["light_sum_nc_q4"]),
    }


def external_2408_03439():
    """External control and W-sector candidate from Alviani and Falkowski, arXiv:2408.03439.

    The paper writes L = -(1/4) F^2 + (C1/16)(F^2)^2 + (C2/16)(F Ftilde)^2 and C_i = Y_i q^4/(pi^2 m^4).
    Since q^4/(16 pi^2) = alpha^2, the coefficients in units alpha^2/m^4 are c_i = Y_i.
    Spin-1/2 values (Y1, Y2) = (1/90, 7/360) are an external normalization control.
    Spin-1 values at delta = 0 (Y1, Y2) = (29/160, 27/160) are a W-sector CANDIDATE only.
    Applicability to the SM W, whose Goldstone and ghost sectors are not in the spin-1 minimal EFT, is OPEN.
    """
    y_half = {"c1": Fraction(1, 90), "c2": Fraction(7, 360)}
    y_w_candidate = {"c1": Fraction(29, 160), "c2": Fraction(27, 160)}
    return {
        "source": "arXiv:2408.03439 (Alviani, Falkowski), sources/arxiv_2408_03439/fulltext.txt",
        "normalization": "C_i = Y_i q^4/(pi^2 m^4), c_i = Y_i in units alpha^2/m^4 (since q^4/(16 pi^2) = alpha^2)",
        "spin_half_control": {
            "Y_c1": fs(y_half["c1"]),
            "Y_c2": fs(y_half["c2"]),
            "matches_schwinger_constants": bool(y_half["c1"] == d.EH_C1_PER_NCQ4 and y_half["c2"] == d.EH_C2_PER_NCQ4),
        },
        "spin_one_candidate": {
            "Y_c1": fs(y_w_candidate["c1"]),
            "Y_c2": fs(y_w_candidate["c2"]),
            "delta": "0 (minimal on-shell coupling)",
            "status": "CANDIDATE_NOT_EMITTED_IN_SM_TABLE",
            "applicability": "OPEN: Goldstone and ghost sectors of the SM W in R_xi gauge are not in the spin-1 minimal EFT; the mixed RFF coefficients for spin-1 are not in this source",
        },
    }


def build():
    return {
        "schema": "wave25-A-controls/1",
        "T3_euler_heisenberg_schwinger": schwinger_eh(),
        "T3_external_control_2408_03439": external_2408_03439(),
        "T4_breit_wheeler": breit_wheeler(),
        "T5_exact_sums": sums_exact(),
        "T6_normalization": normalization(),
        "DH80_cross_check": dh80_cross_check(),
    }


def write_all():
    obj = build()
    text = json.dumps(obj, indent=2, sort_keys=True, allow_nan=False, ensure_ascii=True) + "\n"
    with open(OUT_JSON, "w", encoding="utf-8") as fh:
        fh.write(text)
    with open(OUT_JSON, "rb") as fh:
        raw = fh.read()
    rec = {"schema": "wave25-A-sha256-record/1", "file": "controls.json",
           "sha256": hashlib.sha256(raw).hexdigest(), "bytes": len(raw)}
    with open(OUT_SHA, "w", encoding="utf-8") as fh:
        fh.write(json.dumps(rec, indent=2, sort_keys=True, allow_nan=False) + "\n")
    return obj


if __name__ == "__main__":
    out = write_all()
    print(json.dumps({"T3": out["T3_euler_heisenberg_schwinger"]["checks"],
                      "T4_threshold": out["T4_breit_wheeler"]["threshold_ratio"],
                      "T4_asym": out["T4_breit_wheeler"]["asymptotic"],
                      "T6": out["T6_normalization"]}, indent=2, sort_keys=True))
