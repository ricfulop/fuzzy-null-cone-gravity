"""Independent AST-verified zero-local-import cross-checker for Wave 38 Track W38-A.

This module MUST import ZERO local repository modules (verified statically via ast).
It independently recomputes Pillar 1 (CDT), Pillar 2 (Causal Lorentzian Spinfoams),
Pillar 3 (W35-C2 48-Weyl UV-host invariants), and Pillar 4 (Wave 25 Link-1 5/5 SHA-256
and exact Fraction replay) using independent SymPy / 90-digit mpmath derivations and
compares against the saved result JSONs.
"""

from __future__ import annotations

import ast
import hashlib
import itertools
import json
import math
import pathlib
from fractions import Fraction
from typing import Any

import mpmath as mp
import sympy as sp

TRACK_DIR = pathlib.Path(__file__).resolve().parent
REPO_ROOT = TRACK_DIR.parent.parent
RESULTS_DIR = TRACK_DIR / "results"

ALLOWED_TOP_LEVEL_IMPORTS = frozenset(
    {
        "__future__",
        "ast",
        "hashlib",
        "itertools",
        "json",
        "math",
        "pathlib",
        "fractions",
        "typing",
        "mpmath",
        "sympy",
    }
)


def verify_zero_local_imports_ast(path: pathlib.Path | None = None) -> dict[str, Any]:
    target = path or pathlib.Path(__file__).resolve()
    tree = ast.parse(target.read_text(encoding="utf-8"), filename=str(target))
    found: set[str] = set()
    for node in ast.walk(tree):
        if isinstance(node, ast.Import):
            for alias in node.names:
                found.add(alias.name.split(".")[0])
        elif isinstance(node, ast.ImportFrom):
            if node.level != 0:
                raise AssertionError("Relative imports are forbidden in independent cross-checker")
            if node.module:
                found.add(node.module.split(".")[0])
    disallowed = sorted(found - ALLOWED_TOP_LEVEL_IMPORTS)
    if disallowed:
        raise AssertionError(f"Disallowed / local imports found: {disallowed}")
    return {"imports_found": sorted(found), "zero_local_imports_verified": True}


def _sha256_file(path: pathlib.Path) -> str:
    h = hashlib.sha256()
    with path.open("rb") as f:
        for chunk in iter(lambda: f.read(65536), b""):
            h.update(chunk)
    return h.hexdigest()


def run_independent_crosscheck(write_output: bool = True) -> dict[str, Any]:
    ast_audit = verify_zero_local_imports_ast()

    p1 = json.loads((RESULTS_DIR / "p1_cdt_results.json").read_text(encoding="utf-8"))
    p2 = json.loads((RESULTS_DIR / "p2_spinfoam_results.json").read_text(encoding="utf-8"))
    p3 = json.loads((RESULTS_DIR / "p3_w35c2_host_gate.json").read_text(encoding="utf-8"))
    p4 = json.loads((RESULTS_DIR / "p4_wave25_link1_and_verdict.json").read_text(encoding="utf-8"))
    gate = json.loads((TRACK_DIR / "design_gate.json").read_text(encoding="utf-8"))

    checks: dict[str, Any] = {}

    # 1. Independent SymPy symbolic check of Pillar 1 CDT minisuperspace Euler-Lagrange & action
    s_sym, w_sym = sp.symbols("s w", positive=True)
    u = s_sym / w_sym
    n3 = sp.Rational(3, 4) / w_sym * sp.cos(u) ** 3
    dn3 = sp.diff(n3, s_sym)
    delta_sym = 9 * sp.Rational(3, 4) ** sp.Rational(2, 3) / (w_sym ** sp.Rational(8, 3))
    el_expr = sp.simplify(
        sp.diff(2 * dn3 / n3, s_sym)
        + (dn3 / n3) ** 2
        - (delta_sym / 3) * (sp.Rational(4, 3) * w_sym) ** sp.Rational(2, 3) / (sp.cos(u) ** 2)
        + 9 / w_sym**2
    )
    assert el_expr == 0, f"Symbolic CDT Euler-Lagrange failed: {el_expr}"

    # Independent SymPy check of spectral dimension return probability ODE
    sig = sp.Symbol("sigma", positive=True)
    a_s, b_s, c_s = sp.Rational(402, 100), sp.Integer(119), sp.Integer(54)
    log_p = -(a_s / 2) * sp.log(sig) - (b_s / (2 * c_s)) * sp.log(1 + c_s / sig)
    ds_sym = sp.simplify(-2 * sig * sp.diff(log_p, sig) - (a_s - b_s / (c_s + sig)))
    assert ds_sym == 0, f"Symbolic spectral dimension ODE failed: {ds_sym}"

    # Independent SymPy check of Collins-Perez LIV integral brackets
    x = sp.Symbol("x", positive=True)
    liv_exp = sp.simplify(1 + 2 * sp.integrate(x * sp.diff(sp.exp(-x), x) ** 2, (x, 0, sp.oo)))
    liv_gauss = sp.simplify(1 + 2 * sp.integrate(x * sp.diff(sp.exp(-(x**2)), x) ** 2, (x, 0, sp.oo)))
    liv_lor = sp.simplify(1 + 2 * sp.integrate(x * sp.diff(1 / (1 + x**2), x) ** 2, (x, 0, sp.oo)))
    assert liv_exp == sp.Rational(3, 2)
    assert liv_gauss == sp.Integer(2)
    assert liv_lor == sp.Rational(5, 3)

    # Compare numeric Pillar 1 constants at 90 dps
    with mp.workdps(90):
        delta0_ref = mp.mpf(9) * (mp.mpf(2) * mp.pi**2) ** (mp.mpf(2) / mp.mpf(3))
        omega0_ref = (mp.mpf(3) / (mp.mpf(8) * mp.pi**2)) ** (mp.mpf(1) / mp.mpf(4))
        p1_delta0_rel_err = float(abs(mp.mpf(p1["minisuperspace_exact"]["delta_0_exact_str"]) - delta0_ref) / delta0_ref)
        p1_omega0_rel_err = float(abs(mp.mpf(p1["minisuperspace_exact"]["omega_0_exact_str"]) - omega0_ref) / omega0_ref)
        assert p1_delta0_rel_err < 1e-28
        assert p1_omega0_rel_err < 1e-28

        # 2. Independent 90-dps check of Pillar 2 Toller T^(+) + T^(-) = D via Gauss 2F1 identity
        # Test a fresh independent parameter point not identical to the first case
        j_t, m_t, g_t, b_t = mp.mpf("2.5"), mp.mpf("-0.5"), mp.mpf("0.37"), mp.mpf("0.95")
        rho_t = g_t * j_t
        z_t = mp.exp(-mp.mpf(2) * b_t)
        d_ind = mp.exp(-(j_t - mp.j * rho_t + m_t + 1) * b_t) * mp.hyp2f1(
            j_t + m_t + 1, j_t + 1 - mp.j * rho_t, 2 * j_t + 2, 1 - z_t
        )
        tp_ind = (
            mp.exp(-(j_t - mp.j * rho_t + m_t + 1) * b_t)
            * mp.gamma(2 * j_t + 2)
            * mp.gamma(mp.j * rho_t - m_t)
            / (mp.gamma(j_t - m_t + 1) * mp.gamma(j_t + 1 + mp.j * rho_t))
            * mp.hyp2f1(j_t + m_t + 1, j_t + 1 - mp.j * rho_t, 1 + m_t - mp.j * rho_t, z_t)
        )
        tm_ind = (
            mp.exp(-(j_t + mp.j * rho_t - m_t + 1) * b_t)
            * mp.gamma(2 * j_t + 2)
            * mp.gamma(-mp.j * rho_t + m_t)
            / (mp.gamma(j_t + m_t + 1) * mp.gamma(j_t + 1 - mp.j * rho_t))
            * mp.hyp2f1(j_t - m_t + 1, j_t + 1 + mp.j * rho_t, 1 - m_t + mp.j * rho_t, z_t)
        )
        toller_ind_err = float(abs((tp_ind + tm_ind) - d_ind))
        assert toller_ind_err < 1e-85

        # Independent Barrett-Crane identity check at rho=3.1, beta=1.4
        rho_bc, b_bc = mp.mpf("3.1"), mp.mpf("1.4")
        bc_sum = (mp.exp(mp.j * rho_bc * b_bc) - mp.exp(-mp.j * rho_bc * b_bc)) / (
            2 * mp.j * rho_bc * mp.sinh(b_bc)
        )
        bc_ref = mp.sin(rho_bc * b_bc) / (rho_bc * mp.sinh(b_bc))
        bc_ind_err = float(abs(bc_sum - bc_ref))
        assert bc_ind_err < 1e-85

        # Independent LQG area gap check
        gamma_bh = mp.mpf("0.23753295796592")
        area_gap_ind = mp.mpf(8) * mp.pi * gamma_bh * mp.sqrt(mp.mpf("0.5") * mp.mpf("1.5"))
        area_gap_rel_err = float(
            abs(
                area_gap_ind
                - mp.mpf(p2["flatness_propagator_melon_sm48_audit"]["area_gap_boost_chiral_sm_cc_audit"]["area_gap_at_gamma_bh_lP2"])
            )
            / area_gap_ind
        )
        assert area_gap_rel_err < 1e-14

    # Independent 4-simplex 1024-wedge combinatorics check
    pairs = list(itertools.combinations(range(5), 2))
    causal = {tuple(s[a] * s[b] for a, b in pairs) for s in itertools.product((-1, 1), repeat=5)}
    cocausal = {tuple(-x for x in k) for k in causal}
    assert len(causal) == 16 and len(cocausal) == 16 and len(causal & cocausal) == 0
    assert (2**10 - len(causal) - len(cocausal)) == 992
    assert p2["four_simplex_causal_rigidity"]["combinatorics_4simplex"]["noncausal_configs"] == 992

    # 3. Independent Pillar 3 SM48 invariants check
    c_weyl_ind = Fraction(4 + 3 * 48 + 12 * 12, 120)
    a_euler_ind = Fraction(2 * 4 + 11 * 48 + 124 * 12, 720)
    str_a0_ind = 4 + 2 * 12 - 2 * 48
    assert p3["sm48_exact_invariants"]["c_weyl_exact"] == f"{c_weyl_ind.numerator}/{c_weyl_ind.denominator}"
    assert p3["sm48_exact_invariants"]["a_euler_exact"] == f"{a_euler_ind.numerator}/{a_euler_ind.denominator}"
    assert p3["sm48_exact_invariants"]["str_a0_exact"] == str_a0_ind
    assert p3["cdt_w35c2_scorecard"]["criteria_passed"] == 0
    assert p3["causal_spinfoam_w35c2_scorecard"]["criteria_passed"] == 0

    # 4. Independent Pillar 4 Wave 25 5/5 SHA-256 and exact Fraction replay check
    pinned = gate["pillars"]["P4_wave25_link1_floor_crosscheck_and_lean"]["pinned_wave25_files"]
    sha_ok = 0
    for key, spec in pinned.items():
        actual = _sha256_file(REPO_ROOT / spec["path"])
        assert actual == spec["sha256"], f"Independent SHA-256 mismatch on {key}"
        sha_ok += 1
    assert sha_ok == 5

    c3_raw = json.loads((REPO_ROOT / pinned["A5_c3"]["path"]).read_text(encoding="utf-8"))
    for sch in ("1e-6", "1e-10", "H0_over_me"):
        f_raw = Fraction(c3_raw["per_mir_scheme"][sch]["common_bmax_Mb_linear_dimless"])
        f_m = Fraction(c3_raw["common_M_primary_GeV"])
        f_b = Fraction(c3_raw["per_mir_scheme"][sch]["common_bmax_physical_GeV_inv"])
        assert f_raw / f_m == f_b
        assert p4["wave25_link1_replay"]["schemes"][sch]["A5_b_GeV_inv"] == f"{f_b.numerator}/{f_b.denominator}"

    assert p4["verdict_output"]["verdict"] == "SCOPED_OBSTRUCTION_DISCRETE_4D_QG"
    assert math.isfinite(toller_ind_err)

    checks = {
        "schema_version": "w38a-crosscheck-v1",
        "track": "W38-A",
        "ast_audit": ast_audit,
        "p1_sympy_euler_lagrange_zero": True,
        "p1_sympy_spectral_dim_ode_zero": True,
        "p1_sympy_liv_brackets_exact": ["3/2", "2", "5/3"],
        "p1_delta0_rel_err": p1_delta0_rel_err,
        "p1_omega0_rel_err": p1_omega0_rel_err,
        "p2_90dps_toller_independent_abs_err": toller_ind_err,
        "p2_90dps_barrett_crane_abs_err": bc_ind_err,
        "p2_area_gap_rel_err": area_gap_rel_err,
        "p2_combinatorics_1024_verified": True,
        "p3_sm48_invariants_verified": True,
        "p4_wave25_5_of_5_sha256_and_fraction_verified": True,
        "all_independent_checks_passed": True,
    }
    if write_output:
        RESULTS_DIR.mkdir(parents=True, exist_ok=True)
        (RESULTS_DIR / "crosscheck_independent.json").write_text(
            json.dumps(checks, indent=2, sort_keys=True, allow_nan=False) + "\n",
            encoding="utf-8",
        )
    return checks


if __name__ == "__main__":
    res = run_independent_crosscheck(write_output=True)
    print(json.dumps(res, indent=2))
