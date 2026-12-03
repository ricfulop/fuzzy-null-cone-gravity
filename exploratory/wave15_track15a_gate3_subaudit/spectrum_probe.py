"""Recompute the spectrum and inspect the pinned source without importing it."""
import ast
from pathlib import Path
import re
import subprocess

import mpmath as mp
import sympy as sp

from algebra_probe import write

HERE = Path(__file__).resolve().parent
PIN = "89cf71b102ab93445035fc9917d84d5a8a8e188f"
ROOT = "exploratory/wave14_gate3_nonlinear_corner_regulator"


def git(*args):
    return subprocess.check_output(["git", *args], cwd=HERE, text=True)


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
        "conclusion": ("Gate 3 uses the defining formula, nu_l >= 1 and the correct limiting value; "
                       "its rounded nu_2 is an example, and it supplies no explicit range clamp. "
                       "The only pinned external dynamic target is the main Attack 1 builder. "
                       "The local Track 1 port and provenance literals are present."),
    }


if __name__ == "__main__":
    write("spectrum_results.json", audit())
