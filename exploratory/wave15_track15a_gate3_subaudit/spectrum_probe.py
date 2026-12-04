"""Recompute the spectrum and inspect the pinned source without importing it."""
import ast
from pathlib import Path
import re
import subprocess

import mpmath as mp
import sympy as sp

from algebra_probe import handoff, write

HERE = Path(__file__).resolve().parent
PIN = "89cf71b102ab93445035fc9917d84d5a8a8e188f"
ROOT = "exploratory/wave14_gate3_nonlinear_corner_regulator"


def git(*args):
    return subprocess.check_output(["git", *args], cwd=HERE, text=True)


def track1_provenance():
    common = ast.parse(git("show", f"{PIN}:{ROOT}/gate3_common.py"))
    reference = next(node.value for node in common.body if isinstance(node, ast.AnnAssign)
                     and isinstance(node.target, ast.Name) and node.target.id == "TRACK1_REFERENCE")
    constants = ast.literal_eval(reference)
    source_uses = {}
    for name in ("module1_nonlinear_corner_charges.py", "module2_positive_diamond_regulator.py",
                 "module3_modular_backreaction_gate6.py"):
        tree = ast.parse(git("show", f"{PIN}:{ROOT}/{name}"))
        for function in (n for n in tree.body if isinstance(n, ast.FunctionDef)):
            for node in ast.walk(function):
                if (isinstance(node, ast.Subscript) and isinstance(node.slice, ast.Constant)
                        and ast.unparse(node.value) == "gc.TRACK1_REFERENCE"):
                    source_uses.setdefault(node.slice.value, []).append(
                        {"file": name, "function": function.name, "line": node.lineno}
                    )

    # Replay the two branches from their inputs. No audited source is executed.
    r = mp.mpf(str(constants["wave10_mean_ratio_to_hemisphere"]))
    j = mp.mpf(str(constants["wave10_gamma_J"]))
    geometry = handoff()
    gamma = mp.mpf(geometry["Gamma"])
    area = geometry["horizon_area_rows"]["70"]["area_relative_rms"]
    ratio_to_hemisphere = 12*gamma
    trials = {}
    for label, r_input, j_input in [
        ("quoted_inputs", r, j), ("double_quoted_ratio", 2*r, j),
        ("double_quoted_gamma", r, 2*j), ("hundredfold_quoted_ratio", 100*r, j),
    ]:
        equiv = j_input * (r_input/ratio_to_hemisphere)**2
        trials[label] = {
            "wave10_gamma_J_equivalent": float(equiv),
            "wave10_comparison_check_passes": bool(equiv <= mp.mpf("0.001")),
            "calibrated_Gamma": geometry["Gamma"],
            "geometric_area_rms_at_70": area,
        }
    return {
        "track1_commit_declared_by_gate3": constants["commit"],
        "track1_ancestry_scope": ("The lead verified that Track 1 descends from the quarantined commit. "
                                 "This audit did not read that commit or load Track 1 source."),
        "quoted_constant_uses": source_uses,
        "quoted_wave10_inputs": {"mean_ratio_to_hemisphere": float(r), "gamma_J": float(j)},
        "independent_sensitivity": trials,
        "gamma_dependency": ("Local Track 1 spectrum and thermal limit -> capacity/entropy -> "
                             "Gamma_inf -> geometry RMS -> value mislabeled as delta w."),
        "quoted_inputs_feed": ["wave10_comparison", "wave10_gamma_J_not_derived",
                               "Module 1 aggregate all_checks_pass", "Wave 10 comparison prose"],
        "handoff_reads_wave10_comparison_or_module1_aggregate": False,
    }


def audit():
    mp.mp.dps = 70

    def nu(ell):
        return ((2*ell-1)*(2*ell+1)*(2*ell+3)
                / (mp.pi*mp.sqrt(6*(ell-1)*ell**2*(ell+1)**2*(ell+2))))

    infimum = 8/(mp.sqrt(6)*mp.pi)
    values = [nu(i) for i in range(2, 10001)]
    assert all(a > b > infimum for a,b in zip(values,values[1:]))
    first_fail = next(i for i in range(2, 10001) if nu(i) < mp.mpf("1.0396"))
    first_six_digit_fail = next(i for i in range(2, 10001) if nu(i) < mp.mpf("1.039596"))

    # Algebraic monotonicity for ell >= 2 for the squared spectrum with pi² removed.
    ell, u = sp.symbols("ell u")
    squares = ((2*ell-1)*(2*ell+1)*(2*ell+3))**2/(6*(ell-1)*ell**2*(ell+1)**2*(ell+2))
    numerator, denominator = (sp.cancel(sp.diff(squares,ell)).as_numer_denom())
    num_poly, den_poly = [sp.Poly(p.subs(ell,u+2),u) for p in (numerator, denominator)]
    assert max(num_poly.all_coeffs()) <= 0 and num_poly.TC() < 0
    assert min(den_poly.all_coeffs()) >= 0 and den_poly.TC() > 0
    assert sp.limit(squares,ell,sp.oo) == sp.Rational(32,3)

    paths = git("ls-tree","--full-tree","-r","--name-only",PIN,"--",ROOT).splitlines()
    assert paths
    text_paths = [p for p in paths if p.endswith((".py",".lean",".json",".md",".tsv",".svg"))]
    inventory, import_calls, blocked_literals, range_mentions = {}, {}, [], []
    for path in text_paths:
        source = git("show",f"{PIN}:{path}")
        name = Path(path).name
        if path.endswith(".py"):
            tree = ast.parse(source)
            inventory[name] = sorted({ast.unparse(n) for n in ast.walk(tree)
                                      if isinstance(n,(ast.Import,ast.ImportFrom))})
            for node in ast.walk(tree):
                if isinstance(node, ast.Call) and ast.unparse(node.func).split(".")[-1] in {
                    "import_isolated", "spec_from_file_location", "exec_module", "import_module",
                }:
                    import_calls.setdefault(name, []).append([node.lineno,ast.unparse(node)])
        for line_number, line in enumerate(source.splitlines(),1):
            if re.search(r"a0a5f68|417c8be|wave13_track[24]|wave12[_/]",line,re.I):
                blocked_literals.append([name,line_number,line.strip()])
            if re.search(r"1\.0396|1\.039596|1\.1371|1\.137058|nu_inf|nu_l\s*[><]|nu_l\s*\\ge",line):
                range_mentions.append([name,line_number,line.strip()[:260]])

    return {
        "max": mp.nstr(nu(2),55), "infimum": mp.nstr(infimum,55),
        "max_attained_at": 2, "lower_endpoint_attained": False, "numerical_scan_through_l": 10000,
        "points": {str(i): mp.nstr(nu(i),48) for i in
                   (2,3,200,301,302,1000,first_six_digit_fail,10000)},
        "first_l_below_1.0396": first_fail,
        "first_l_below_1.039596": first_six_digit_fail,
        "derivative_numerator_coefficients_after_l_eq_u_plus_2": [int(k) for k in num_poly.all_coeffs()],
        "derivative_denominator_coefficients_after_l_eq_u_plus_2": [int(k) for k in den_poly.all_coeffs()],
        "pinned_files_reviewed": [Path(p).name for p in text_paths],
        "static_python_imports": inventory, "dynamic_python_import_calls": import_calls,
        "specified_forbidden_commit_or_folder_hits": blocked_literals,
        "range_mentions": range_mentions,
        "track1_provenance": track1_provenance(),
        "conclusion": ("Gate 3 uses the defining formula, nu_l >= 1 and the correct limiting value; "
                       "its rounded nu_2 is an example, and it supplies no explicit range clamp. "
                       "The only pinned external dynamic target is the main Attack 1 builder. "
                       "The local Track 1 port and provenance literals are present."),
    }


if __name__ == "__main__":
    write("spectrum_results.json", audit())
