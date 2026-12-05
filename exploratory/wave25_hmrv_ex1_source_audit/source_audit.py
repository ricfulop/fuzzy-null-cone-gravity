"""Source transcription audit of HMRV arXiv:2203.08164v2, Example 1 (M = 1).

Pre-registration: design_gate.json (commit 5da058f) and design_gate_amendment_1.json (commit 996b347).

EXACT (fractions.Fraction, written here, no builder code):
  S1  the closed form (3.43) expanded in p equals the coefficient list of (3.48), n = 0..7;
  S2  normalization (3.42): int_0^1 phi = 1 and int_0^1 phi p^2 = 0;
  S3  residue (3.44): no p^-2 term, log coefficient c1, m^0 part 42 - 91 c1/30;
  S4  tail (3.49): -phi_2 = 75 (c1 - 28)/8.

NUMERICAL (labelled, mpmath or double precision):
  K1  P_l(z) = 2F1(-l, l+1; 1; (1-z)/2), mpmath at 50 digits;
  K2  direct Ig1 equals x^2 (P_l(1-2s) - s)/(1-s) for even l;
  K3  direct Ig2 equals x^2 (s/(1+s) + 2F1(2-l, l+3; 1; s));
  E1  endpoint fit of I(b) - S(b) to the p = 1 term (amended rule, see the amendment file).

Affine numbers are (a, b) meaning a + b c1, with Fraction entries.
"""
import json
import math
import pathlib
from fractions import Fraction as F

HERE = pathlib.Path(__file__).resolve().parent

# ----------------------------------------------------------------- affine arithmetic
AZERO = (F(0), F(0))


def aff(a, b=0):
    return (F(a), F(b))


def aadd(x, y):
    return (x[0] + y[0], x[1] + y[1])


def ascale(q, x):
    q = F(q)
    return (q * x[0], q * x[1])


def conv_scalar_affine(s, p):
    """Product of a list of scalars s with a list of affine numbers p (index = degree)."""
    out = [AZERO] * (len(s) + len(p) - 1)
    for i, si in enumerate(s):
        for j, pj in enumerate(p):
            out[i + j] = aadd(out[i + j], ascale(si, pj))
    return out


def fmt(x):
    return f"{x.numerator}/{x.denominator}"


def fmt_aff(x):
    return {"const": fmt(x[0]), "c1": fmt(x[1])}


# ----------------------------------------------------------------- closed form (3.43)
def phi_closed_form(cube_coeff_p1=-3, B_shift=60):
    """phi(p) = (1-p)^3 * p * (c1 + p A + p^2 B), A = (2100 - 51 c1)/8, B = 63 (c1 - B_shift)/8."""
    cube = [F(math.comb(3, k)) * (-1) ** k for k in range(4)]  # (1-p)^3
    if cube_coeff_p1 != -3:
        cube[1] = F(cube_coeff_p1)
    A = ascale(F(1, 8), aff(2100, -51))
    B = ascale(F(63, 8), aff(-B_shift, 1))
    inner = [AZERO, aff(0, 1), A, B]  # p * (c1 + p A + p^2 B) = c1 p + A p^2 + B p^3
    return conv_scalar_affine(cube, inner), A, B


def paper_348_targets(shift3=-30):
    """Coefficient list of (3.48) as printed. shift3 = -30 gives 30 (c1 - 42)."""
    t = [AZERO] * 8
    t[1] = aff(0, 1)                                  # c1 C_{0,1}
    t[2] = ascale(F(-75, 8), aff(-28, 1))             # -75/8 (c1 - 28) C_{0,2}
    t[3] = ascale(30, aff(-42, 1))                    # 30 (c1 - 42) C_{0,3}
    t[4] = aff(2205, F(-175, 4))                      # (2205 - 175 c1/4) C_{0,4}
    t[5] = ascale(30, aff(-56, 1))                    # 30 (c1 - 56) C_{0,5}
    t[6] = ascale(F(-63, 8), aff(-60, 1))             # -63/8 (c1 - 60) C_{0,6}
    return t


def exact_checks(cube_coeff_p1=-3, B_shift=60, n3_shift=-42):
    phi, A, B = phi_closed_form(cube_coeff_p1, B_shift)
    phi = phi + [AZERO] * (8 - len(phi))
    targets = paper_348_targets()
    if n3_shift != -42:
        targets[3] = ascale(30, aff(n3_shift, 1))
    s1 = {f"n{n}": phi[n] == targets[n] for n in range(8)}

    def integral(f, shift):
        total = AZERO
        for n, x in enumerate(f):
            total = aadd(total, ascale(F(1, n + shift + 1), x))
        return total

    s2_norm = integral(phi, 0) == (F(1), F(0))
    s2_p2 = integral(phi, 2) == (F(0), F(0))

    s3_no_inv_sq = phi[0] == AZERO
    s3_log = phi[1] == (F(0), F(1))
    const = AZERO
    for n in range(2, len(phi)):
        const = aadd(const, ascale(F(1, n - 1), phi[n]))
    s3_const = const == (F(42), F(-91, 30))

    minus_phi2 = ascale(-1, phi[2])
    s4_tail = minus_phi2 == ascale(F(75, 8), aff(-28, 1))

    return {
        "S1_transcription_n0_to_n7": s1,
        "S1_all": all(s1.values()),
        "S2_norm_int_phi": s2_norm,
        "S2_int_phi_p2": s2_p2,
        "S3_no_inverse_square": s3_no_inv_sq,
        "S3_log_coefficient_is_c1": s3_log,
        "S3_constant_is_42_minus_91c1_over_30": s3_const,
        "S4_minus_phi2_is_75_c1_minus_28_over_8": s4_tail,
        "phi_coefficients": {str(n): fmt_aff(phi[n]) for n in range(8)},
        "h_at_1_from_closed_form": fmt_aff(aadd(aadd(aff(0, 1), A), B)),
        "h_at_1_matches_5c1_over_2_minus_210": aadd(aadd(aff(0, 1), A), B) == (F(-210), F(5, 2)),
    }


# ----------------------------------------------------------------- kernel identities (K1-K3)
def kernel_checks():
    import mpmath as mp

    mp.mp.dps = 50
    tol = mp.mpf("1e-20")
    out = {"tolerance": "1e-20", "K1_legendre_identity": {}, "K2_Ig1_reduction": {},
           "K3_Ig2_reduction": {}}

    zs = [mp.mpf(z) for z in ("-0.9", "-0.3", "0.2", "0.7", "0.95")]
    worst = mp.mpf(0)
    for ell in range(0, 13):
        for z in zs:
            err = abs(mp.legendre(ell, z) - mp.hyp2f1(-ell, ell + 1, 1, (1 - z) / 2))
            worst = max(worst, err)
    out["K1_legendre_identity"] = {"max_abs_error": mp.nstr(worst, 5), "pass": worst <= tol}

    points = [(mp.mpf("0.2"), mp.mpf("1.5")), (mp.mpf("0.5"), mp.mpf("2.2")),
              (mp.mpf("0.7"), mp.mpf("3.7")), (mp.mpf("0.9"), mp.mpf("6.1")),
              (mp.mpf("1.0"), mp.mpf("9.0"))]
    worst2 = mp.mpf(0)
    for ell in range(0, 11, 2):
        for p, m in points:
            u = -p * p
            direct = (u + m * m * mp.hyp2f1(-ell, ell + 1, 1, -u / (m * m))) / (m**4 * (u + m * m))
            x = 1 / (m * m)
            s = p * p * x
            reduced = x * x * (mp.legendre(ell, 1 - 2 * s) - s) / (1 - s)
            worst2 = max(worst2, abs(direct - reduced) / abs(direct))
    out["K2_Ig1_reduction"] = {"max_rel_error": mp.nstr(worst2, 5), "pass": worst2 <= tol}

    worst3 = mp.mpf(0)
    for ell in range(2, 9):
        for p, m in points:
            u = -p * p
            direct = (u + (u - m * m) * mp.hyp2f1(2 - ell, ell + 3, 1, -u / (m * m))) / (
                m**4 * (u - m * m))
            x = 1 / (m * m)
            s = p * p * x
            reduced = x * x * (s / (1 + s) + mp.hyp2f1(2 - ell, ell + 3, 1, s))
            worst3 = max(worst3, abs(direct - reduced) / abs(direct))
    out["K3_Ig2_reduction"] = {"max_rel_error": mp.nstr(worst3, 5), "pass": worst3 <= tol}
    out["K_all"] = bool(out["K1_legendre_identity"]["pass"] and out["K2_Ig1_reduction"]["pass"]
                        and out["K3_Ig2_reduction"]["pass"])
    return out


# ----------------------------------------------------------------- endpoint check (E1)
def moments_M(nmax=6):
    import mpmath as mp

    mp.mp.dps = 30
    return [float(2 ** n * mp.gamma(mp.mpf(n + 1) / 2) * mp.rgamma(mp.mpf(1 - n) / 2))
            for n in range(nmax + 1)]


def phi_coeffs_float(c1):
    """Exact (3.48) coefficients phi_n at a given c1, as floats, n = 0..6."""
    t = paper_348_targets()
    return [float(t[n][0]) + float(t[n][1]) * c1 for n in range(7)]


def h1_float(c1):
    return 2.5 * c1 - 210.0  # equals the exact closed-form value, checked in exact_checks


def phi_numeric(p, c1):
    return (1 - p) ** 3 * p * (c1 + p * ((2100 - 51 * c1) / 8) + p * p * (63 * (c1 - 60) / 8))


def integral_I(b, c1, panels=2000, nodes=24):
    import numpy as np
    from scipy.special import j0

    t, w = np.polynomial.legendre.leggauss(nodes)
    edges = np.linspace(0.0, 1.0, panels + 1)
    a = edges[:-1][:, None]
    width = (edges[1:] - edges[:-1])[:, None]
    p = a + width * (t[None, :] + 1.0) / 2.0
    weights = width * w[None, :] / 2.0
    return float(np.sum(weights * phi_numeric(p, c1) * j0(b * p)))


def series_S(b, c1, M):
    phi = phi_coeffs_float(c1)
    return sum(M[n] * phi[n] * b ** (-(n + 1)) for n in range(7))


def endpoint_residual_data(c1, bs, panels=2000):
    import numpy as np

    M = moments_M()
    y = np.array([integral_I(b, c1, panels) - series_S(b, c1, M) for b in bs])
    return y


def fit_endpoint(bs, y):
    """Least squares fit of y to {cos, sin}(b - pi/4) x {b^-9/2, b^-11/2}."""
    import numpy as np

    bs = np.asarray(bs, dtype=float)
    ph = bs - np.pi / 4
    cols = [np.cos(ph) * bs ** (-4.5), np.sin(ph) * bs ** (-4.5),
            np.cos(ph) * bs ** (-5.5), np.sin(ph) * bs ** (-5.5)]
    X = np.column_stack(cols)
    coef, *_ = np.linalg.lstsq(X, y, rcond=None)
    resid = y - X @ coef
    return {"a_cos_b9half": float(coef[0]), "s_sin_b9half": float(coef[1]),
            "a_cos_b11half": float(coef[2]), "s_sin_b11half": float(coef[3]),
            "max_abs_fit_residual": float(np.max(np.abs(resid)))}


def a_pred_from_h(h):
    return 6.0 * h * math.sqrt(2.0 / math.pi)


def primary_pass(fit, a_pred, tol=0.02):
    """Amended primary rule: fitted cos-amplitude within 2 percent of a_pred, sine part within 2 percent."""
    if a_pred == 0.0:
        return False  # null prediction: never passes
    return (abs(fit["a_cos_b9half"] - a_pred) <= tol * abs(a_pred)
            and abs(fit["s_sin_b9half"]) <= tol * abs(a_pred))


def endpoint_checks(c1_values=(28.5, 31.0), b_fit=None, panels=2000, noise_panels=4000):
    import numpy as np

    if b_fit is None:
        b_fit = list(np.linspace(250.0, 750.0, 200))
    results = {"grid": {"c1": list(c1_values), "b_fit_range": [250.0, 750.0], "n_b": len(b_fit),
                        "panels": panels, "nodes_per_panel": 24},
               "per_c1": {}}
    data = {}
    for c1 in c1_values:
        y = endpoint_residual_data(c1, b_fit, panels)
        data[c1] = y
        h = h1_float(c1)
        fit = fit_endpoint(b_fit, y)
        a_pred = a_pred_from_h(h)
        fit["h_fit_from_a"] = fit["a_cos_b9half"] / (6.0 * math.sqrt(2.0 / math.pi))
        fit["h_predicted"] = h
        fit["a_pred"] = a_pred
        fit["rel_dev_a"] = (fit["a_cos_b9half"] - a_pred) / a_pred
        fit["primary_pass"] = bool(primary_pass(fit, a_pred))
        results["per_c1"][str(c1)] = fit

    # pointwise secondary rule at b = 250, 500, 750
    sec = {}
    for c1 in c1_values:
        h = h1_float(c1)
        a_pred = a_pred_from_h(h)
        for b in (250.0, 500.0, 750.0):
            E = a_pred * math.cos(b - math.pi / 4) * b ** (-4.5)
            R = integral_I(b, c1, panels) - series_S(b, c1, moments_M()) - E
            sec[f"c1={c1},b={b}"] = {"ratio_R_over_E": (abs(R) / abs(E)) if E != 0 else None,
                                     "pass": bool(abs(R) <= 0.25 * abs(E))}
    results["pointwise_secondary"] = sec
    results["pointwise_secondary_all_pass"] = all(v["pass"] for v in sec.values())

    # quadrature noise: 2000 vs 4000 panels at a few b values
    noise = {}
    for c1 in c1_values:
        diffs = []
        for b in (250.0, 500.0, 750.0):
            d = abs(integral_I(b, c1, panels) - integral_I(b, c1, noise_panels))
            diffs.append(d)
        noise[str(c1)] = {"max_abs_diff_I_2000_vs_4000_panels": max(diffs)}
    results["quadrature_noise"] = noise

    # mutations on the primary rule, same residual data
    mut = {}
    for name in ("M8_h1_plus_10", "M9_prefactor_3", "M10_null_zero"):
        per = {}
        for c1 in c1_values:
            fit = fit_endpoint(b_fit, data[c1])
            if name == "M8_h1_plus_10":
                a_m = a_pred_from_h(h1_float(c1) + 10.0)
            elif name == "M9_prefactor_3":
                a_m = 3.0 * h1_float(c1) * math.sqrt(2.0 / math.pi)
            else:
                a_m = 0.0
            per[str(c1)] = {"a_mutant": a_m,
                            "primary_pass_under_mutant": bool(primary_pass(fit, a_m))}
        mut[name] = {"per_c1": per, "fails_on_all_c1": all(not v["primary_pass_under_mutant"]
                                                         for v in per.values())}
    results["mutations"] = mut
    results["primary_all_pass"] = all(v["primary_pass"] for v in results["per_c1"].values())
    return results


def endpoint_diagnostics(c1_values=(28.5, 31.0), b_fit=None, panels=2000):
    """POST-HOC DIAGNOSTICS, added after the primary run. Not part of the verdict.

    (a) three-level fit adding {cos, sin} x b^-13/2, to test whether the b^-11/2 cosine term
        in the primary fit is an unmodeled higher-order effect;
    (b) analytic prediction of the sine coefficient at b^-11/2,
        s11 = sqrt(2/pi) (51/4 h(1) - 24 h'(1)), derived from the endpoint expansion;
    (c) envelope-scaled residual |I - S - E| / (|a_pred| b^-9/2), which is well-posed
        where cos(b - pi/4) is small (the pointwise relative rule is not).
    """
    import numpy as np

    if b_fit is None:
        b_fit = list(np.linspace(250.0, 750.0, 200))
    bs = np.asarray(b_fit, dtype=float)
    ph = bs - np.pi / 4
    out = {}
    for c1 in c1_values:
        y = endpoint_residual_data(c1, bs, panels)
        h = h1_float(c1)
        a_pred = a_pred_from_h(h)
        A = (2100 - 51 * c1) / 8
        B = 63 * (c1 - 60) / 8
        hp = c1 + 2 * A + 3 * B
        s11_pred = math.sqrt(2.0 / math.pi) * (51.0 / 4.0 * h - 24.0 * hp)
        X3 = np.column_stack([np.cos(ph) * bs ** -4.5, np.sin(ph) * bs ** -4.5,
                              np.cos(ph) * bs ** -5.5, np.sin(ph) * bs ** -5.5,
                              np.cos(ph) * bs ** -6.5, np.sin(ph) * bs ** -6.5])
        c3, *_ = np.linalg.lstsq(X3, y, rcond=None)
        fit2 = fit_endpoint(bs, y)
        rows = {}
        for b in (250.0, 500.0, 750.0):
            E = a_pred * math.cos(b - math.pi / 4) * b ** (-4.5)
            R = integral_I(b, c1, panels) - series_S(b, c1, moments_M()) - E
            rows[str(b)] = {"env_scaled_residual": abs(R) / (abs(a_pred) * b ** (-4.5)),
                            "ratio_R_over_E": (abs(R) / abs(E)) if E != 0 else None}
        out[str(c1)] = {
            "a9_fit_two_level": fit2["a_cos_b9half"],
            "a9_fit_three_level": float(c3[0]),
            "a9_pred": a_pred,
            "rel_dev_a9_two_level": (fit2["a_cos_b9half"] - a_pred) / a_pred,
            "rel_dev_a9_three_level": (float(c3[0]) - a_pred) / a_pred,
            "a11_fit_two_level": fit2["a_cos_b11half"],
            "a11_fit_three_level": float(c3[2]),
            "a13_fit_three_level": float(c3[4]),
            "s11_fit_two_level": fit2["s_sin_b11half"],
            "s11_pred_analytic": s11_pred,
            "rel_dev_s11": (fit2["s_sin_b11half"] - s11_pred) / s11_pred,
            "h_prime_1": hp,
            "pointwise_envelope_scaled": rows,
        }
    return out


def method_validation(bs=None, panels=2000):
    """POST-HOC DIAGNOSTIC: the same fit applied to phi = (1-p)^3 h(p) with h = 1, p, p^2, p^3,
    where the non-oscillatory Mellin part is exact. Shows the method's accuracy on known cases."""
    import numpy as np
    from scipy.special import j0

    if bs is None:
        bs = np.linspace(250.0, 750.0, 200)
    bs = np.asarray(bs, dtype=float)
    M = moments_M()
    t, w = np.polynomial.legendre.leggauss(24)
    e = np.linspace(0.0, 1.0, panels + 1)
    a = e[:-1][:, None]
    wd = (e[1:] - e[:-1])[:, None]
    pp = a + wd * (t[None, :] + 1.0) / 2.0
    wt = wd * w[None, :] / 2.0
    N = math.sqrt(2.0 / math.pi)
    out = {}
    for k in (0, 1, 2, 3):
        hvals = pp ** k
        phi = (1.0 - pp) ** 3 * hvals
        Ib = np.array([float(np.sum(wt * phi * j0(b * pp))) for b in bs])
        coeffs = np.zeros(7)
        for j, cj in enumerate((1, -3, 3, -1)):
            coeffs[j + k] += cj
        S = np.array([sum(coeffs[n] * M[n] * b ** (-(n + 1)) for n in range(7)) for b in bs])
        y = Ib - S
        fit = fit_endpoint(bs, y)
        h1 = 1.0 if k == 0 else 1.0  # h(1) = 1 for each test h
        hp1 = float(k)              # h'(1) = k
        pred_a9 = 6.0 * h1 * N
        pred_s11 = N * (51.0 / 4.0 * h1 - 24.0 * hp1)
        out[f"h=p^{k}"] = {
            "a9_rel_dev": (fit["a_cos_b9half"] - pred_a9) / pred_a9,
            "s11_rel_dev": (fit["s_sin_b11half"] - pred_s11) / pred_s11 if pred_s11 != 0 else None,
            "a11_fit_two_level": fit["a_cos_b11half"],
            "s11_pred": pred_s11,
        }
    return out


def main():
    exact = exact_checks()
    mutants = {
        "M5_n3_constant_1290": exact_checks(n3_shift=-43),
        "M6_cube_p1_minus2": exact_checks(cube_coeff_p1=-2),
        "M7_B_c1_minus_59": exact_checks(B_shift=59),
    }
    mutant_exact = {k: {"S1_all": v["S1_all"], "any_exact_fail": not all(
        v[x] for x in ("S2_norm_int_phi", "S2_int_phi_p2", "S3_log_coefficient_is_c1",
                       "S3_constant_is_42_minus_91c1_over_30", "S4_minus_phi2_is_75_c1_minus_28_over_8"))}
        for k, v in mutants.items()}
    kern = kernel_checks()
    endpoint = endpoint_checks()
    diag = endpoint_diagnostics()
    out = {
        "schema": "wave25_hmrv_ex1_source_audit_results_v1",
        "gate": "design_gate.json @ 5da058f; design_gate_amendment_1.json @ 996b347",
        "exact": exact,
        "exact_mutants": mutant_exact,
        "kernel_NUMERICAL": kern,
        "endpoint_E1_NUMERICAL": endpoint,
        "endpoint_diagnostics_POST_HOC_not_in_verdict": diag,
        "method_validation_POST_HOC_not_in_verdict": method_validation(),
        "verdicts": {
            "S1_S4_exact_pass": bool(exact["S1_all"] and exact["S2_norm_int_phi"]
                                     and exact["S2_int_phi_p2"] and exact["S3_no_inverse_square"]
                                     and exact["S3_log_coefficient_is_c1"]
                                     and exact["S3_constant_is_42_minus_91c1_over_30"]
                                     and exact["S4_minus_phi2_is_75_c1_minus_28_over_8"]),
            "K_pass": kern["K_all"],
            "E1_primary_pass": endpoint["primary_all_pass"],
            "E1_secondary_pass": endpoint["pointwise_secondary_all_pass"],
        },
    }
    text = json.dumps(out, indent=2, sort_keys=True, allow_nan=False) + "\n"
    (HERE / "source_audit_results.json").write_text(text, encoding="utf-8")
    print(json.dumps(out["verdicts"], indent=2, sort_keys=True))
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
