"""Live checks of the independent Gate 3 audit evidence."""
import ast
import csv
from fractions import Fraction
import json
import re
import subprocess

import numpy as np
import pytest

from algebra_probe import handoff, joint_projection, rigidity
from attack1_probe import HERE, system
from farkas_probe import exact_dual
from lean_probe import audit as lean_audit
from spectrum_probe import audit as spectrum_audit


@pytest.fixture(scope="session", autouse=True)
def clean_bytecode():
    yield
    for path in HERE.rglob("*.pyc"):
        path.unlink()
    for path in sorted(HERE.rglob("__pycache__"), key=lambda p: len(p.parts), reverse=True):
        if not any(path.iterdir()):
            path.rmdir()


def reject_nonfinite(value):
    raise ValueError(value)


def data(filename):
    return json.loads((HERE / filename).read_text(), parse_constant=reject_nonfinite)


def test_smooth_filters_and_hidden_mode():
    results = rigidity()
    rows = results["partial_wave_tests"]
    assert abs(rows["sharp"]["relative_optical_defect"]) < 1e-12
    for name, row in rows.items():
        assert abs(row["optical_formula_residual"]) < 1e-12
        if name != "sharp":
            assert row["relative_optical_defect"] > 1e-3
    assert results["invisible_mode_exact_defect"] == "Matrix([[0, 0], [0, 1/4]])"
    assert results["damped_k_matrix_unitarity_error"] < 1e-16


def test_products_and_meets():
    result = joint_projection()
    assert result["exact_zero_intersection"]
    assert result["exact_nonempty_intersection_dimension"] == 2
    assert result["meet_gibbs_trace_distance_beta_1"] == pytest.approx(0.02861384625)
    sample = result["illustrative_oscillator_embedding"]
    assert sample["projector_commutator_operator_norm"] > .49
    assert sample["product_idempotency_defect_operator_norm"] > .36


def test_attack1_scan_and_tolerances():
    a = data("attack1_results.json")
    assert [a[key] for key in ("scalars", "blocks", "equations")] == [5543,2591,57]
    assert a["scan"]["40"]["phase"]["1"]["relative_distance"] == pytest.approx(.01451133, rel=5e-4)
    for cap in ("41","45"):
        assert a["scan"][cap]["phase"]["1"]["relative_distance"] < 1e-6
        assert max(row["relative_distance"] for row in a["cap_tolerance_checks"][cap]) < 1e-6
    assert min(row["relative_distance"] for row in a["cap_tolerance_checks"]["40"]) > .014
    assert a["scan"]["inf"]["phase"]["-1"]["relative_distance"] > .98
    schur = a["schur_max"]
    assert schur[0]["status"] == "Solved" and schur[1]["status"] == "AlmostSolved"
    assert schur[1]["a3"] == pytest.approx(schur[0]["a3"], abs=1e-8)
    assert 8.964 < schur[1]["a3"]**2 < 8.976
    fixed = a["fixed"]
    assert fixed["3.00625"]["phase"]["relative_distance"] < 1e-6
    assert fixed["3.00625"]["direct"]["min_block_soc_slack"] < 0
    assert 1e-6 < fixed["3.009375"]["phase"]["relative_distance"] < 1e-4


def test_exact_farkas_live_replay():
    stored = data("farkas_results.json")
    ctx, _, bs, bp = system()
    for name, cap, sign, fixed, bound in [
        ("b40_physical", 40, 1, None, False),
        ("full_inverted", np.inf, -1, None, False),
        ("b500_inverted", 500, -1, None, False),
        ("fixed_3.00625", np.inf, 1, Fraction("3.00625"), False),
        ("fixed_3.009375", np.inf, 1, Fraction("3.009375"), False),
        ("bound_3.01", np.inf, 1, Fraction("3.01"), True),
    ]:
        row = stored[name]
        witness = [Fraction(v) for v in row["rational_separator"]]
        proof = exact_dual(ctx, bs <= cap, bp <= cap, sign, fixed, witness, bound=bound)
        assert proof["proved"] and proof["f0_dot"] == "0"
        assert proof["target_margin"] == row["target_margin"]
        if fixed is not None and not bound:
            assert proof["excludes_all_relaxed_a3_ge_fixed"]
        if bound:
            assert 2.995 < proof["bound_value"] < 3.01


def test_primal_repair_reports_failed_cone_signs():
    evidence = data("primal_results.json")
    for cap in ("b41_physical","b45_physical"):
        point = evidence[cap]
        assert point["exact_equalities"] and point["equations"] == 57
        assert not point["proved"] and point["raw_cone"]["min_scalar"] < 0


def test_lean_offline_and_mutations():
    result = lean_audit()
    assert result == data("lean_results.json")
    assert result["exit_code"] == result["warnings"] == 0
    assert result["theorem_count"] == 29 and result["all_declarations_printed"]
    assert result["admissions"] == result["explicit_imports"] == []
    assert result["axiom_union_within_allowlist"]
    assert len(result["mutations"]) == 3
    assert all(row["exit_code"] != 0 and row["errors"] for row in result["mutations"].values())


def test_gate6_geometry_and_counterexample():
    result = handoff()
    assert float(result["Gamma"]) == pytest.approx(12.8509622699751365, rel=1e-12)
    assert result["horizon_area_rows"]["70"]["area_relative_rms"] == pytest.approx(1.236800272e-61, rel=1e-9, abs=0)
    assert result["w_for_constant_random_density_offset"] == -1
    assert result["interacting_example_total_enthalpy"] == "1/6"


def test_spectrum_and_imports():
    result = spectrum_audit()
    assert result == data("spectrum_results.json")
    assert result["first_l_below_1.0396"] == 302
    assert result["first_l_below_1.039596"] == 1213
    assert result["max_attained_at"] == 2 and not result["lower_endpoint_attained"]
    assert len(result["pinned_files_reviewed"]) >= 17
    assert result["specified_forbidden_commit_or_folder_hits"] == []
    assert "ATTACK1_DIR" in result["dynamic_python_import_calls"]["module2_positive_diamond_regulator.py"][0][1]


def test_track1_comparison_inputs_versus_handoff_arithmetic():
    evidence = data("spectrum_results.json")["track1_provenance"]
    trials = evidence["independent_sensitivity"]
    original = trials["quoted_inputs"]
    equivalent = original["wave10_gamma_J_equivalent"]
    assert equivalent == pytest.approx(9.68232665516469e-7, rel=1e-12, abs=0)
    assert trials["double_quoted_ratio"]["wave10_gamma_J_equivalent"] == 4*equivalent
    assert trials["double_quoted_gamma"]["wave10_gamma_J_equivalent"] == 2*equivalent
    assert not trials["hundredfold_quoted_ratio"]["wave10_comparison_check_passes"]
    assert len({row["calibrated_Gamma"] for row in trials.values()}) == 1
    assert len({row["geometric_area_rms_at_70"] for row in trials.values()}) == 1
    for key in ("wave10_mean_ratio_to_hemisphere", "wave10_gamma_J"):
        assert evidence["quoted_constant_uses"][key][0]["function"] == "section_gamma"


def test_pdf_and_png():
    result = subprocess.check_output(
        ["/opt/homebrew/bin/pdffonts", HERE / "phase_one.pdf"], text=True
    )
    fonts = {line.split()[0].split("+")[-1] for line in result.splitlines()[2:] if line.strip()}
    assert fonts == {"ArialMT", "Arial-BoldMT"}
    assert (HERE / "phase_one.png").read_bytes().startswith(b"\x89PNG\r\n\x1a\n")
    assert (HERE / "phase_one.png").stat().st_size < 100000


def test_findings_ledger_and_package_hygiene():
    allowed = {"CRITICAL", "MAJOR", "MINOR", "VERIFIED_PASS"}
    ledger = data("audit_results.json")["findings"]
    ids = {row["id"] for row in ledger}
    assert len(ids) == len(ledger)
    report = (HERE / "report.md").read_text()
    for row in ledger:
        assert row["severity"] in allowed and row["id"] in report
        assert (HERE / row["evidence_file"]).is_file()
    assert all(link.startswith("file://") for link in re.findall(r"]\(([^)]+)\)", report))
    with (HERE / "decisions.tsv").open() as handle:
        decisions = list(csv.DictReader(handle, delimiter="\t"))
    assert len({row["id"] for row in decisions}) == len(decisions)
    forbidden = (chr(111) + chr(114) + chr(120)).encode()
    for path in HERE.rglob("*"):
        if path.is_file():
            assert path.suffix != ".pyc"
            assert forbidden not in path.read_bytes().lower(), path.name
        if path.suffix == ".json":
            data(path.name)
        if path.suffix == ".py":
            parsed = ast.parse(path.read_text())
            for statement in ast.walk(parsed):
                if isinstance(statement, (ast.Import, ast.ImportFrom)):
                    assert not re.search(r"gate3_common|module[123]_", ast.unparse(statement))
