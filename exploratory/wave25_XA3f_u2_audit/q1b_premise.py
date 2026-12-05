"""X-A3f-U2 Q1b: premise record and premise controls for Q1 (helix #3050, quasar #3098).

Q1 (03008232, q1_results.json) stays byte-unchanged. This addendum
  (a) pins the premise: the target defines the stripped graviton term as F_grav = 1/(M_P^2 s t u)
      (docstring line 8 and code line 56 of a3f_dispersive_bounds.py at c47d25b6, read via git show + sha check);
  (b) checks the modulus consistency quasar reports from the U0 engine (a3f_tree_eft.py:514-526, not re-run here):
      |M_3/2|^2 = s^3(-u)/(M_P^4 t^2) and |K_3/2|^2 = s^5(-u)^3 give |M/K|^2 = |1/(M_P^2 s t u)|^2;
  (c) adds helix's premise controls: graviton terms with an s- or u-dependent numerator must leave a
      nonzero B_4 residue, so the zero in Q1 is tied to the 1/(stu) form, not to the kernel alone;
  (d) a general lemma: for F = N/(M_P^2 s t u) with N = n0 + n1 s u + n2 (s^2 + u^2), the B_4 graviton
      residue sum is (2 n1 - 4 n2)/(M_P^2 t): it vanishes iff n1 = 2 n2, i.e. iff
      N = n0 + n2 (s + u)^2 = n0 + n2 t^2 has no s- or u-dependence.
Zero target imports. Run: uv run --isolated --no-project --with sympy python q1b_premise.py
"""
import hashlib
import json
import subprocess
from pathlib import Path

import sympy as sp

HERE = Path(__file__).resolve().parent
GATE = json.loads((HERE / "design_gate.json").read_text())
s, t, MP, eps, n0, n1, n2 = sp.symbols("s t M_P epsilon n0 n1 n2")
u = -s - t
k4 = (2 * s + t) / (s * (s + t))


def git_show(rel):
    tgt = GATE["target"]
    blob = subprocess.run(["git", "show", f"{tgt['commit']}:{tgt['path']}/{rel}"], check=True,
                          capture_output=True).stdout
    assert hashlib.sha256(blob).hexdigest() == tgt["files_sha256"][rel], f"target pin mismatch {rel}"
    return blob.decode()


def laurent_res(expr, pole):
    e = sp.together(expr.subs(s, pole + eps))
    return sp.simplify(sp.series(e, eps, 0, 1).removeO().coeff(eps, -1))


def b4_sum(F):
    return sp.simplify(laurent_res(k4 * F, 0) + laurent_res(k4 * F, -t))


def main():
    out = {"target_commit": GATE["target"]["commit"], "probe": "Q1b", "q1_results_unchanged": True}
    lines = git_show("a3f_dispersive_bounds.py").splitlines()
    out["premise_docstring_line_8"] = lines[7].strip()
    out["premise_code_line_56"] = lines[55].strip()
    out["premise_docstring_defines_1_over_MP2_stu"] = "1/(M_P^2 s t u)" in lines[7]
    out["premise_code_defines_F_grav"] = lines[55].strip() == "F_grav = 1 / (sp_MP**2 * sp_s * sp_t * u_expr)"
    out["premise_K_modulus_line_9"] = lines[8].strip()

    # (b) modulus consistency in the s-channel physical region (s > 0, t < 0, u < 0)
    S, T = sp.symbols("S T", positive=True)          # s = S, t = -T, u = -S + T with -u = S - T > 0
    sub = {s: S, t: -T}
    M2 = (s**3 * (-u) / (MP**4 * t**2)).subs(sub)
    K2 = (s**5 * (-u) ** 3).subs(sub)
    F2 = (1 / (MP**2 * s * t * u)) ** 2
    out["modulus_3_2_ratio_identity"] = sp.simplify(M2 / K2 - F2.subs(sub)) == 0
    # the s<->u image (u-channel, |J_z| = 5/2) of the same identity
    M2u = (u**3 * (-s) / (MP**4 * t**2))
    K2u = (u**5 * (-s) ** 3)
    out["modulus_s_u_image_ratio_identity"] = sp.simplify(M2u / K2u - F2) == 0

    # (c) helix #3050 controls: must leave a nonzero B_4 graviton residue sum
    controls = {
        "(su/t + tu/s + st/u)/MP^2": (s * u / t + t * u / s + s * t / u) / MP**2,
        "(tu/s + st/u)/MP^2": (t * u / s + s * t / u) / MP**2,
        "(s^2+u^2)/(MP^2 s t u)": (s**2 + u**2) / (MP**2 * s * t * u),
    }
    expected = {"(su/t + tu/s + st/u)/MP^2": -4 * t / MP**2, "(tu/s + st/u)/MP^2": -4 * t / MP**2,
                "(s^2+u^2)/(MP^2 s t u)": -4 / (MP**2 * t)}
    ctl = {}
    for k, F in controls.items():
        r = b4_sum(F)
        ctl[k] = {"b4_residue_sum": str(r), "nonzero": r != 0, "matches_helix": sp.simplify(r - expected[k]) == 0}
    out["premise_controls"] = ctl
    out["premise_target_form_zero"] = b4_sum(1 / (MP**2 * s * t * u)) == 0

    # (d) general symmetric numerator
    gen = sp.expand(b4_sum((n0 + n1 * s * u + n2 * (s**2 + u**2)) / (MP**2 * s * t * u)))
    out["general_numerator_b4_sum"] = str(gen)
    coeffs = sp.Poly(sp.expand(gen * MP**2 * t), t).all_coeffs()
    sol = sp.solve(coeffs, [n1], dict=True)
    out["general_zero_iff_n1_eq_2n2"] = sol == [{n1: 2 * n2}]
    out["n1_eq_2n2_numerator_is_t_only"] = sp.expand(n0 + 2 * n2 * s * u + n2 * (s**2 + u**2) - (n0 + n2 * t**2)) == 0

    out["Q1b_pass"] = bool(out["premise_docstring_defines_1_over_MP2_stu"] and out["premise_code_defines_F_grav"]
                           and out["modulus_3_2_ratio_identity"] and out["modulus_s_u_image_ratio_identity"]
                           and all(v["nonzero"] and v["matches_helix"] for v in ctl.values())
                           and out["premise_target_form_zero"] and out["general_zero_iff_n1_eq_2n2"]
                           and out["n1_eq_2n2_numerator_is_t_only"])
    (HERE / "q1b_results.json").write_text(json.dumps(out, indent=1, sort_keys=True) + "\n")
    print(json.dumps(out, indent=1, sort_keys=True))


if __name__ == "__main__":
    main()
