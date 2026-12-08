"""Adversarial replay using direct quadrature and exact fractions, without local imports."""

import argparse
import ast
import hashlib
import json
import subprocess
from fractions import Fraction
from pathlib import Path

import mpmath as mp


def audit_imports():
    allowed = {"argparse", "ast", "hashlib", "json", "subprocess", "fractions", "pathlib", "mpmath"}
    imports = set()
    for node in ast.walk(ast.parse(Path(__file__).read_text())):
        if isinstance(node, ast.Import):
            imports.update(alias.name.split(".")[0] for alias in node.names)
        elif isinstance(node, ast.ImportFrom):
            if node.level or not node.module:
                raise AssertionError("relative import")
            imports.add(node.module.split(".")[0])
        elif isinstance(node, ast.Call) and getattr(node.func, "id", "") in {"eval", "exec", "__import__"}:
            raise AssertionError("dynamic import is not auditable")
    assert imports <= allowed
    return sorted(imports)


def check(data):
    mp.mp.dps = 55
    checks = {}

    def record(name, condition):
        if not condition:
            raise AssertionError(name)
        checks[name] = True

    F = Fraction
    alpha = mp.mpf(5)
    r = mp.sqrt(3)
    # D(5,b) expanded in b; these roots mark all clipping changes.
    clip_points = [mp.re(z) for z in mp.polyroots([1, 0, -46, 120, -11], maxsteps=100)
                   if not mp.im(z)]
    breaks = sorted([mp.mpf(-50), -r, mp.mpf(1), r, mp.mpf(3), mp.mpf(10), *clip_points])

    def integrands(b):
        q = b*b - 3*b + 3
        separation = mp.sqrt(max(mp.mpf(0), q*q - (b*b - 3)**2/4))
        start = min(alpha, max(mp.mpf(0), q-separation))
        end = min(alpha, max(mp.mpf(0), q+separation))
        negative = start if b*b > 3 else 0
        complex_width = end-start
        return complex_width, negative, alpha-complex_width-negative

    for index, name in enumerate(("complex", "both_negative", "both_positive")):
        area = mp.quad(lambda beta: integrands(beta)[index], breaks)
        record(f"independent_integral_{name}", abs(area-data["plane"]["finite_cutoff_scalar_plane"][name]["area"]) < mp.mpf("2e-11"))

    # Direct rational quadratic roots avoid using the discriminant factorization.
    for a, b, expected in [(F(1), F(1), (F(1), F(1))), (F(5, 2), F(1), (F(1), F(5, 2)))]:
        product = 4*a / ((b-3)*(b-3))
        total = 2*(2*a-b*b+3) / ((b-3)*(b-3))
        record(f"scalar_root_sum_and_product_at_{a}", sum(expected) == total and expected[0]*expected[1] == product)

    plane = data["plane"]
    record("three_family_weyl_trace", F(plane["matter_c_weyl"]) == sum(F(n, d) for n, d in [(1, 30), (6, 5), (6, 5)]))
    record("heat_coefficient_fermion_and_vector_cancel", 24*F(1, 3) - 12*F(2, 3) == 0)
    record("matter_eta_from_d4_projection", F(plane["matter_eta_shift_times_pi"]) == -F(1, 15) + F(9, 5) + F(18, 5))
    c1, c2 = F(-69, 100), F(262, 100)
    record("photon_absolute_value_margin", 4*c1+3*c2-abs(4*c1+c2) == F(plane["photon_landau_main_pms_margin_rounded_uv"]))

    knorr = data["knorr"]
    for beta, key in [(1, "g_wrap_at_beta_1"), (-1, "g_wrap_at_beta_minus_1")]:
        x = mp.mpf(2)/(3-beta)
        unshifted = (-12*x*x+192*x-41)/(48*mp.pi)
        phase = mp.pi*knorr[key]*(unshifted + 16/(3*mp.pi))/2
        record(f"phase_wrap_{beta:+}", abs(phase-mp.pi) < mp.mpf("1e-14"))
    for edge in knorr["uv_phase_gt_pi_open_beta_at_example_g"]:
        x = mp.mpf(2)/(3-edge)
        phase_over_pi = mp.mpf("0.5")*(-12*x*x+192*x+215)/(96*mp.pi)
        record(f"phase_wrap_edge_{edge:.3f}", abs(1-phase_over_pi) < mp.mpf("1e-13"))

    for b, key in [(1, "pure_scalar_IR_rho_over_GN_squared_at_beta_1_signed_eq2"),
                   (-1, "pure_scalar_IR_rho_over_GN_squared_at_beta_minus_1_signed_eq2")]:
        x = F(2, 3-b)
        p = 110 + x*(-455 + x*(879 + x*(-717 + 225*x)))
        q = -mp.mpf(p.numerator)/p.denominator/(24*mp.pi)
        z = mp.mpc("-1e-25", "-1e-70")
        propagator = -1/(z*(1+z*q*mp.log(z)))
        literal = F(knorr[key])
        record(f"scalar_literal_log_sign_{b:+}", abs(2*mp.im(propagator)-mp.mpf(literal.numerator)/literal.denominator) < mp.mpf("1e-18"))

    # Eq. (2.21) as a direct integral in phase and in energy at kappa=2 log 2.
    def integrand(u):
        return mp.sinc(u)**2

    # Integrate by parts before summing the oscillatory tail.
    sinc_total = mp.quadosc(lambda u: mp.sin(2*u)/u, [0, mp.inf], omega=2)
    record("eikonal_positive_moment_normalization", abs(sinc_total-mp.pi/2) < mp.mpf("1e-49"))
    benchmark = data["eikonal"]
    phase_median = mp.mpf(benchmark["phase_median_delta_einstein"])
    record("eikonal_phase_median_direct_quadrature", abs(mp.quad(integrand, [0, phase_median])/sinc_total - mp.mpf("0.5")) < mp.mpf("1e-14"))
    kappa = 2*mp.log(2)
    s_median = mp.mpf(benchmark["d4_regulated_example_GN_s50"])
    partial_energy_integral = mp.quad(lambda s: kappa**2 * integrand(kappa*s), [0, s_median])
    record("d4_s50_regulated_direct_quadrature", abs(partial_energy_integral/(kappa*sinc_total) - mp.mpf("0.5")) < mp.mpf("1e-14"))
    for s, t in [(11, -2), (207, -11), (800, -1)]:
        u = -s-t
        record(f"crossed_exchange_kernel_{s}", s*s-4*s*u+u*u-t*t == 6*s*(s+t))

    a1c = data["a1c"]
    raw = subprocess.check_output(["git", "show", f"{a1c['baseline']}:{a1c['path_at_baseline']}"], cwd=Path(__file__).parent)
    pure = json.loads(raw)["benchmarks"]["pure_g2_sharp"]
    record("pinned_a1c_digest", hashlib.sha256(raw).hexdigest() == a1c["sha256"])
    record("pinned_a1c_exact_log_slope", F(a1c["negative_log_slope"]) == -F(pure["c1_eff_exact_rational"]) == F(-3243,125))

    # Use W37-B's unevaluated threshold functional rather than its rational expression.
    def yukawa_functional(eta):
        tt = 75*(6-12*mp.quad(lambda x: x**(2-eta/2), [0, 1]))
        scalar = 2+48*mp.quad(lambda x: x*x, [0, 1])
        return (tt+scalar)/(160*mp.pi)

    y = data["yukawa"]
    record("minimal_yukawa_boundary_direct_quadrature", abs(yukawa_functional(2)+y["minimal_fy_over_G_at_eta_2"]) < mp.mpf("1e-16"))
    zero = mp.findroot(yukawa_functional, (2, mp.mpf("2.3")))
    record("minimal_yukawa_root_direct_quadrature", abs(zero-2-mp.mpf(2)/13) < mp.mpf("1e-48"))
    record("minimal_yukawa_normalization_at_eta_zero", abs(yukawa_functional(0) - 21/(20*mp.pi)) < mp.mpf("1e-48"))
    record("reweighted_nlo_shift", F(y["frozen_table3_reweighted_Og2_coefficient"]) - F(y["frozen_table3_sm45_Og2_coefficient"]) == F(8, 3))
    record("lorentzian_theta_y_undetermined", y["full_lorentzian_sm48_theta_y"] is None)

    cc = data["cc"]
    for theta, amplification in cc["amplification_dex"].items():
        expected = mp.log10(mp.power(mp.power(10, mp.mpf("60.228948753348654")), mp.mpf(theta)))
        record(f"cc_amplification_{theta}", abs(expected-amplification) < mp.mpf("3e-14"))
    for name, threshold in [("ew", "1.1888e8"), ("qcd", "1.6e-3")]:
        record(f"cc_threshold_{name}", abs(mp.log10(mp.mpf(threshold)/mp.mpf("2.546e-47"))-cc["threshold_shifts_dex"][name]) < mp.mpf("1e-14"))
    record("unknowns_fail_closed", plane["joint_overlap"] is None and all(v is None for v in benchmark["sm48_spinful_amplitude_margins"].values()))
    return {"imports_ast": audit_imports(), "local_imports": 0, "precision_digits": mp.mp.dps,
            "passed": len(checks), "checks": checks}


if __name__ == "__main__":
    parser = argparse.ArgumentParser()
    parser.add_argument("results", type=Path)
    arguments = parser.parse_args()
    print(json.dumps(check(json.loads(arguments.results.read_text())), indent=2, sort_keys=True, allow_nan=False))
