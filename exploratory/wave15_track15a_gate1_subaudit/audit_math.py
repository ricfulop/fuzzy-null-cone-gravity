"""Independent exact arithmetic, symbolic controls, and source-only audit."""

import argparse
import ast
from fractions import Fraction as F
import json
from pathlib import Path
import re
import subprocess

import mpmath as mp
import sympy as sp


T4 = "exploratory/wave13_track4_live_observational_tests"
V1 = "exploratory/wave12_reverse_physics_postulate_lattice"
GATE = "exploratory/wave14_gate1_audit_and_lattice_v2"


def corner_spectrum():
    mp.mp.dps = 65
    l = sp.symbols("l")
    n = ((2*l-1)*(2*l+1)*(2*l+3))**2
    d = 6*(l-1)*l**2*(l+1)**2*(l+2)
    lower = sp.Poly((3*n-32*d).subs(l, l+2), l)
    step = sp.Poly((n*d.subs(l, l+1)-n.subs(l, l+1)*d).subs(l, l+2), l)
    assert all(c > 0 for c in lower.all_coeffs() + step.all_coeffs())
    analytical_limit = sp.limit(n/d, l, sp.oo)

    def nu(degree):
        numerator = ((2*degree-1)*(2*degree+1)*(2*degree+3))**2
        denominator = 6*(degree-1)*degree**2*(degree+1)**2*(degree+2)
        return mp.sqrt(mp.mpf(numerator)/denominator)/mp.pi

    limit = mp.sqrt(mp.mpf(str(analytical_limit)))/mp.pi
    thresholds = [mp.mpf("1.0396"), mp.mpf("1.039596"), mp.mpf("1.0395957")]
    crossing = [None] * len(thresholds)
    prev = mp.inf
    for degree in range(2, 100001):
        value = nu(degree)
        assert limit < value < prev
        for i, threshold in enumerate(thresholds):
            if crossing[i] is None and value < threshold:
                crossing[i] = degree
        prev = value
    plot_degrees = sorted({round(10**(k/30)) for k in range(10, 151)})
    return {"precision_digits": mp.mp.dps, "last_l": 100000,
            "samples": {str(k): mp.nstr(nu(k), 45) for k in (2, 301, 302, 400, 1212, 1213, 100000)},
            "plot_points": [[k, float(nu(k)-limit)] for k in plot_degrees],
            "limit": mp.nstr(limit, 45), "first_below": dict(zip(map(str, thresholds), crossing)),
            "lower_polynomial_coefficients_descending": [int(c) for c in lower.all_coeffs()],
            "monotonic_cross_product_coefficients_descending": [int(c) for c in step.all_coeffs()]}


def projected_residuals():
    a, b, c = [sp.Matrix(sp.symbols("x:3")), sp.Matrix(sp.symbols("y:3")), sp.Matrix(sp.symbols("z:3"))]
    projector = sp.Matrix(3, 3, sp.symbols("p:9"))
    eye = sp.eye(3)

    def residuals(p):
        inner_outer = [(a.cross(b), c), (b.cross(c), a), (c.cross(a), b)]
        return [sum((p*(t*ab).cross(v) for ab, v in inner_outer), sp.zeros(3, 1))
                for t in (p, eye-p)]

    j, q = residuals(projector)
    assert all(sp.expand(entry) == 0 for entry in j+q)
    p = sp.Matrix([[1, 0, -2], [0, 1, 2], [0, 0, 0]])
    # ambient inputs e1, e2, e3 demonstrate the identity with nonzero leakage.
    inputs = [sp.Matrix([1, 0, 0]), sp.Matrix([0, 1, 0]), sp.Matrix([0, 0, 1])]
    subs = dict(zip([*a, *b, *c], [*inputs[0], *inputs[1], *inputs[2]]))
    j1, q1 = [result.subs(subs) for result in residuals(p)]
    assert p**2 == p and j1 != sp.zeros(3, 1) and j1 + q1 == sp.zeros(3, 1)
    # The actual action residual uses orthogonal projection of two inner products.
    fixed, a0, a1, u0, u1, b0, b1, v0, v1 = sp.symbols("f a0 a1 u0 u1 b0 b1 v0 v1")
    full = fixed + (a0*u0 + a1*u1)/2 + b0*v0 + b1*v1
    truncated, flux = fixed + a0*u0/2 + b0*v0, a1*u1/2 + b1*v1
    assert sp.expand(full - truncated - flux) == 0
    assert full.subs({fixed: 1, a0: 0, a1: 0, b0: 0, b1: 0}) == 1
    return {"general_projected_jacobiator_plus_flux": [str(sp.expand(x)) for x in j+q],
            "example_projector": [[int(x) for x in row] for row in p.tolist()],
            "example_jacobiator": [int(x) for x in j1], "example_flux": [int(x) for x in q1],
            "action_remainder": str(sp.expand(full - truncated - flux)),
            "action_without_full_ward_hypothesis_example": {"finite_W3": 1, "Q_flux": 0}}


def algebra_controls():
    omega_m, omega_de, w, beta, scale = sp.symbols("m d w beta a", nonzero=True)
    exponent = 3*(1+w)+beta
    rho_de = omega_de*scale**(-exponent)
    matter_like = omega_m + beta*omega_de/(exponent-3)
    rho_m = matter_like*scale**(-3) - beta*rho_de/(exponent-3)
    assert sp.simplify(scale*sp.diff(rho_de, scale) + 3*(1+w)*rho_de + beta*rho_de) == 0
    assert sp.simplify(scale*sp.diff(rho_m, scale) + 3*rho_m - beta*rho_de) == 0
    u, mu = sp.symbols("u mu")
    # In the normalized cap formula take Omega/(2*pi)=u and sin²(alpha)=u(2-u).
    cap = 8*u-4*u**2-3*(u*(2-u))**2
    expected = u*(2-u)*(3*(u-1)**2+1)
    assert sp.expand(cap-expected) == 0
    # Integral of every P_l (l=1..14) over the full sphere vanishes. General result is
    # orthogonality to P_0, with the same measure. The monopole integral is nonzero.
    monopole = [int(sp.integrate(sp.legendre(k, mu), (mu, -1, 1))) for k in range(15)]
    assert monopole == [2]+[0]*14
    box = [(F(i, 4), F(j, 4)) for i in range(17) for j in range(17)]
    tri_check = (F(1), F(3))
    p = sp.diag(1, 0, 0, 0)
    return {"wcdm_continuity_residual": [0, 0], "w_shift": str(w+beta/3),
            "cap_factorization": str(sp.factor(cap)), "full_sphere_legendre_integrals": monopole,
            "projector_4x4_rank": p.rank(), "projector_4x4_idempotent": p*p == p,
            "triangle": {"box_count": len(box), "excluded_by_lean_triangle": sum(y > x for x, y in box),
                         "excluded_by_report_triangle": sum(x+y > 4 for x, y in box),
                         "point_1_3_passes_lean": tri_check[1] <= tri_check[0],
                         "point_1_3_passes_report": sum(tri_check) <= 4}}


def photon_countermodel():
    a3, xi, epsilon, curvature = sp.symbols("a3 xi h R1")
    k, k1, k2, distance, mass = sp.symbols("k k1 k2 Dist M", positive=True)
    # Riemann is order h on flat background. All cubic contractions start at h³.
    higher_curvature = a3*(epsilon*curvature)**3
    quadratic_variation = sp.diff(higher_curvature, epsilon, 2).subs(epsilon, 0)
    assert quadratic_variation == 0
    # For omega±=k(1±xi k/M), v_group=domega/dk and rotation uses half the phase split.
    dispersion = [k*(1+sign*xi*k/mass) for sign in (1, -1)]
    group = [sp.diff(branch, k) for branch in dispersion]
    rotation_difference = sp.simplify((dispersion[0]-dispersion[1])*distance/2)
    rotation_difference = sp.expand(rotation_difference.subs(k, k2)-rotation_difference.subs(k, k1))
    # Two allowed EFT points share the photon quadratic action and give identical results here.
    observables = [*group, rotation_difference]
    p = [ob.subs({xi: 0, a3: 0}) for ob in observables]
    q = [ob.subs({xi: 0, a3: 1}) for ob in observables]
    assert p == q
    finite_bound = F(327, 10**14)
    allowed_nonzero = finite_bound/2
    assert 0 < allowed_nonzero < finite_bound
    return {"flat_graviton_quadratic_variation_of_curvature_cubed": str(quadratic_variation),
            "photon_group_velocities": list(map(str, group)),
            "differential_polarization_rotation": str(rotation_difference),
            "a3_zero_and_nonzero_share_observables": list(map(str, p)),
            "nonzero_xi_under_literal_bound": str(allowed_nonzero)}


def source_controls(subjects, original_paper):
    c_path = subjects / T4 / "front_c_heasarc_multimessenger_bounds.py"
    track4 = ast.parse(c_path.read_text())
    verdict = next(node.value for node in ast.walk(track4) if isinstance(node, ast.Assign)
                   and any(isinstance(t, ast.Name) and t.id == "verdict" for t in node.targets))
    literals = {key.value: {"value": val.value, "line": val.lineno}
                for key, val in zip(verdict.keys, verdict.values)
                if isinstance(val, ast.Constant) and isinstance(val.value, bool)}
    assert literals["lorentz_invariant_a3_eq_0_required_by_data"]["value"] is True
    driver = ast.parse((subjects / V1 / "build_reverse_physics_lattice.py").read_text())
    get_assign = lambda name: next(node.value for node in ast.walk(driver)
                                   if isinstance(node, ast.Assign) and any(
                                       isinstance(t, ast.Name) and t.id == name for t in node.targets))
    controls = [{ast.literal_eval(k): v for k, v in zip(node.keys, node.values)}
                for node in get_assign("negative_controls").elts]
    passes = [{"name": ast.literal_eval(control["name"]),
               "pass_expression": ast.unparse(control["passed"])} for control in controls]
    assert passes[0]["pass_expression"] == passes[1]["pass_expression"] == "True"
    sweep = ast.literal_eval(get_assign("flrw_lambda_scales"))
    assert " / (GAMMA_BI * s * LAMBDA_OBS_LP2)" in ast.unparse(get_assign("flrw_check"))
    assert F(str(sweep[2]))/F(str(sweep[0])) == 100
    assert (F(20)/F(10))**2 == 4
    v1 = (subjects/V1/"wave12_reverse_physics_lattice.lean").read_text()
    headlines = re.findall(r"^theorem (\w+)", v1, re.M)
    tbc = {1: "spin cap and puncture inequality in premises; auxiliary Nat division is general",
           7: "size comparison of two monomials with no entropy or physical state input",
           12: "clock order can vary freely subject to sign, no clock observable tested",
           14: "injectivity carried by tag stored in the record",
           15: "definition expansion; no Pfaffian or interaction coefficient in conclusion",
           17: "arithmetic over six unconnected local numeral bindings"}
    partial = {8: "existential S=0 and rank-one flag=false, both independent of any operator algebra",
               10: "free Pfaffian labels paired with two legitimate model witnesses"}
    assert len(headlines) == 17
    for anchor in ("(h_jcap : 2 * m.j_max = m.k_BY)", "has_rank1 = false",
                   "refine ⟨Iff.rfl", "let wave12_equiv_classes_pre_kklt := 5"):
        assert anchor in v1

    def new_witness(k, dim, static):
        # Keep wBase_A's other fields, solve the HP lock for alpha-prime, and change its free Pfaffian labels.
        gamma, g_s, c_eff = 1, 24, 3
        alpha_prime = 3*gamma*g_s**2*k//c_eff
        assert 3*gamma*g_s**2*k == c_eff*alpha_prime
        assert 2*3**2*1 == 9*1**2*2
        return {"k_BY": k, "alpha_prime": alpha_prime, "alpha_CS": 1, "pfaff_D": dim, "static_label": static}

    paper = " ".join(original_paper.read_text().split())
    manuscript = (subjects / "paper2/paper2_einstein_gravity.tex").read_text().splitlines()
    for text in ("conditions BR-BORN, BR-ENT and BR-ORME are equivalent",
                 "conditions EQ-MEAS, EQ-LIND and EQ-HS are equivalent",
                 "the conditions CL-HBAR, CL-HENT and CL-CST are equivalent",
                 "Orthogonal states are mutually exclusive"):
        assert text in paper, text
    assert "Planck-scale quantization" in manuscript[757] and "relinquishing" in manuscript[582]
    return {"track4_boolean_literals": literals, "v1_controls": passes,
            "v1_control_values": [True, True, 100, 4],
            "v1_headlines": headlines, "v1_true_by_construction": tbc, "v1_partial": partial,
            "v1_conditional_with_partial_hypothesis_restatement": [16],
            "v1_witnesses": [new_witness(36, 10, False), new_witness(1, 4, True)],
            "citation_comparison": {"arxiv": "2608.27543v2", "paper2_commit": "d0e2d6f",
                "thm_7": ["BR-BORN", "BR-ENT", "BR-ORME"], "thm_9": ["EQ-MEAS", "EQ-LIND", "EQ-HS"],
                "thm_11": ["CL-HBAR: small hbar", "CL-HENT: high entropy", "CL-CST: classical approximation"],
                "paper2_conflicting_lines": [583, 758, 762]}}


def ancestry(repo, gate):
    def git(*args):
        return subprocess.run(["git", "-C", str(repo), *args], capture_output=True, text=True)

    def includes(base, tip):
        proc = git("merge-base", "--is-ancestor", base, tip)
        assert proc.returncode in (0, 1), proc.stderr
        return proc.returncode == 0

    tips = {tip: includes("c3c4dca", tip) for tip in ("08845d8", "bae4bee", "a0a5f68", "417c8be", "d0e2d6f")}
    assert tips == {"08845d8": False, "bae4bee": False, "a0a5f68": True,
                    "417c8be": True, "d0e2d6f": False}
    globs = [*gate.rglob("*.py"), *gate.rglob("*.lean"), *gate.rglob("*.sh")]
    flags = {}
    for path in globs:
        hits = [i for i, line in enumerate(path.read_text().splitlines(), 1)
                if re.search(r"\b(a0a5f68|417c8be|wave12_[a-z0-9_]+|build_reverse_physics_lattice\.py)\b",
                             line, re.I)]
        if hits:
            flags[str(path.relative_to(gate))] = hits
    return {"quarantine_is_ancestor": tips,
            "gate0_is_ancestor_of_final": includes("2e64ac6", "08845d8"),
            "final_parent": git("rev-parse", "08845d8^").stdout.strip(),
            "code_reference_lines": flags}


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--gate", type=Path, required=True)
    parser.add_argument("--subjects", type=Path, required=True)
    parser.add_argument("--original-paper", type=Path, required=True)
    parser.add_argument("--repo", type=Path, default=Path.cwd())
    parser.add_argument("--output", type=Path, default=Path(__file__).with_name("math_results.json"))
    args = parser.parse_args()
    result = {"spectrum": corner_spectrum(), "ward": projected_residuals(),
              "algebra": algebra_controls(), "sources": source_controls(args.subjects, args.original_paper),
              "photon": photon_countermodel(),
              "ancestry": ancestry(args.repo, args.gate)}
    args.output.write_text(json.dumps(result, indent=2, allow_nan=False) + "\n")


if __name__ == "__main__":
    main()
