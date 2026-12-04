"""Audit evidence checks. Run with pytest -p no:cacheprovider -W error."""

import ast
import csv
from decimal import Decimal
import json
from pathlib import Path
import re
import subprocess

import pytest


HERE = Path(__file__).resolve().parent
TAXONOMY = {"CRITICAL", "MAJOR", "MINOR", "VERIFIED_PASS"}


@pytest.fixture(scope="session", autouse=True)
def clear_bytecode():
    yield
    for bytecode in HERE.rglob("*.pyc"):
        bytecode.unlink()
    for cache in sorted(HERE.rglob("__pycache__"), key=lambda p: len(p.parts), reverse=True):
        if cache.is_dir() and not any(cache.iterdir()):
            cache.rmdir()


def reject_nonfinite(token):
    raise ValueError(f"Nonfinite JSON token {token}")


def read(name):
    return json.loads((HERE/f"{name}.json").read_text(), parse_constant=reject_nonfinite)


def test_spectrum_endpoints_and_crossings():
    s = read("math_results")["spectrum"]
    point = {int(k): Decimal(v) for k, v in s["samples"].items()}
    assert s["last_l"] == 100000 and s["precision_digits"] >= 60
    assert point[301] > Decimal("1.0396") > point[302]
    assert point[1212] > Decimal("1.039596") > point[1213]
    assert point[2] > Decimal("1.1370578")
    assert point[2] < Decimal("1.137058")
    assert 1 < Decimal(s["limit"]) < point[100000]
    assert s["first_below"]["1.0396"] == 302 and s["first_below"]["1.039596"] == 1213
    assert min(s["monotonic_cross_product_coefficients_descending"]) > 0


def test_ward_and_photon_controls():
    result = read("math_results")
    ward = result["ward"]
    assert ward["general_projected_jacobiator_plus_flux"] == ["0"]*3
    assert ward["example_jacobiator"] == [2, 2, 0]
    assert ward["example_flux"] == [-2, -2, 0]
    assert ward["action_remainder"] == "0"
    assert ward["action_without_full_ward_hypothesis_example"]["finite_W3"] == 1
    assert result["photon"]["flat_graviton_quadratic_variation_of_curvature_cubed"] == "0"
    assert result["photon"]["a3_zero_and_nonzero_share_observables"] == ["1", "1", "0"]
    assert result["sources"]["track4_boolean_literals"]["lorentz_invariant_a3_eq_0_required_by_data"] == {
        "value": True, "line": 607}


def test_joint_fit_and_sensitivity():
    p = read("pantheon_results")
    c = p["cases"]
    assert p["input"]["pantheon_selected"] == 1590 and p["input"]["calibrators_selected"] == 10
    assert c["full"]["profile_95"] == pytest.approx(.10833, abs=3e-5)
    assert c["legacy_distance"]["delta_chi2_at_0p10"] == pytest.approx(2.26144, abs=3e-5)
    assert c["full"]["delta_chi2_at_0p10"] < 2.70554
    assert c["diagonal"]["profile_95"] > c["full"]["profile_95"]
    assert c["fixed_m_minus19p25"]["chi2_min"] - c["full"]["chi2_min"] > 300
    assert c["gaussian_m_minus19p25_sd0p05"]["profile_95"] < c["full"]["profile_95"]
    assert c["free_sigma8"]["profile_95"] == pytest.approx(.13403, abs=4e-5)
    prior = c["full"]["laplace_refinement_q95_beta_prior_upper"]
    assert 0 < prior["0.08"] < .08 < prior["0.15"] < .13
    assert prior["0.45"] == pytest.approx(prior["0.3"], abs=5e-4)
    assert p["sn_only"]["pantheon"]["omega_m"] == pytest.approx(.33143, abs=2e-6)


def test_v1_headlines_and_negative_controls():
    v1 = read("math_results")["sources"]
    assert len(v1["v1_headlines"]) == 17
    assert set(v1["v1_true_by_construction"]) == {"1", "7", "12", "14", "15", "17"}
    assert v1["v1_control_values"] == [True, True, 100, 4]
    assert all(x["pass_expression"] == "True" for x in v1["v1_controls"][:2])
    assert v1["citation_comparison"]["thm_11"][0].endswith("small hbar")


def test_lean_replays_and_typing_limits():
    result = read("lean_results")
    assert "version 4.36.0" in result["lean"]
    allowed = {"propext", "Classical.choice", "Quot.sound"}
    for name, count in (("v1", 17), ("v2", 57)):
        compile_info = result[name]
        assert compile_info["theorem_count"] == count
        assert compile_info["warning_count"] == compile_info["sorry_count"] == 0
        assert compile_info["returncode"] == 0 and compile_info["imports"] == []
        assert compile_info["lean_uses_implicit_init"]
        assert all(set(axioms) <= allowed for axioms in compile_info["axioms"].values())
    assert len(result["v1_countermodels"]) == 3
    assert result["link_count"] == 21 and result["distinct_link_targets"] == 20
    assert result["link_kinds"] == {"iff": 8, "implies": 5, "independent": 6, "excludes": 2}
    assert result["unproved_target_names"] == []
    for label, count in (("reported_mutations", 8), ("new_mutations", 3)):
        assert len(result[label]) == count
        assert all(x["returncode"] != 0 and x["error_count"] > 0 for x in result[label])
    assert result["label_weakening"]["returncode"] == 0


def test_ancestry_and_portability():
    data = read("math_results")["ancestry"]
    assert data["gate0_is_ancestor_of_final"]
    assert data["final_parent"].startswith("bae4bee")
    assert data["quarantine_is_ancestor"] == {"08845d8": False, "bae4bee": False,
                                              "a0a5f68": True, "417c8be": True, "d0e2d6f": False}
    suite = read("suite_results")
    assert suite["faulthandler"] and len({r["seed"] for r in suite["runs"]}) >= 3
    assert all(r["exit_code"] is not None for r in suite["runs"])
    assert any(r["passed"] == 89 and r["failed"] == 2 for r in suite["runs"])
    assert suite["guard_portability"]["recipe_bakes_absolute_author_path"]
    assert not suite["guard_portability"]["guard_patch_changes_copied_recipe"]
    crash = next(r for r in suite["runs"] if r["fatal_interpreter_message"])
    assert crash["exit_code"] in (-11, 139)
    assert any("scipy/linalg/blas.py" in frame for frame in crash["relevant_crash_frames"])
    assert len(suite["isolated_supernova_test"]) == 3


def test_ledger_report_and_decisions_align():
    report = (HERE/"report.md").read_text()
    records = read("audit_results")["findings"]
    ids = {row["id"] for row in records}
    assert len(ids) == len(records)
    assert {row["probe"] for row in records} == set(range(1, 10))
    assert all(row["severity"] in TAXONOMY for row in records)
    for row in records:
        assert (HERE/row["evidence_file"]).is_file()
        assert f"| {row['id']} |" in report
    assert "## Honest Open Limits" in report and "## Release blockers" in report
    with (HERE/"decisions.tsv").open() as fh:
        decisions = list(csv.DictReader(fh, delimiter="\t"))
    assert len({tuple(row.values()) for row in decisions}) == len({row["id"] for row in decisions}) == len(decisions)
    assert all((HERE/row["evidence"]).is_file() for row in decisions)


def test_files_hygiene_and_strict_json():
    token = (chr(111)+chr(114)+chr(120)).encode()
    for file in HERE.rglob("*"):
        assert token not in file.name.encode().lower()
        if not file.is_file() or file.suffix == ".pyc":
            continue
        data = file.read_bytes()
        assert token not in data.lower(), file.name
        if file.suffix == ".json":
            read(file.stem)
        if file.suffix == ".md":
            assert chr(27) not in data.decode()
            assert all(link.startswith("file://") for link in re.findall(r"\]\(([^)]+)\)", data.decode()))


def test_independent_scripts_import_no_audited_modules():
    for filename in ("audit_math.py", "fit_pantheon.py", "replay_lean.py", "suite_replay.py"):
        source = (HERE/filename).read_text()
        for item in ast.walk(ast.parse(source)):
            if isinstance(item, ast.Import):
                assert all(not name.name.startswith(("front_", "wave", "probes_")) for name in item.names)
            elif isinstance(item, ast.ImportFrom):
                assert not (item.module or "").startswith(("front_", "wave", "probes_"))
            elif isinstance(item, ast.Call):
                assert not (isinstance(item.func, ast.Name) and item.func.id == "__import__")
                assert not (isinstance(item.func, ast.Attribute) and
                            item.func.attr in {"import_module", "exec_module", "spec_from_file_location"})


def test_arial_pdf_and_raster_preview():
    pdf = HERE/"gate1_crossings.pdf"
    png = HERE/"gate1_crossings.png"
    fonts = subprocess.check_output(["/opt/homebrew/bin/pdffonts", str(pdf)], text=True)
    names = {row.split()[0].split("+")[-1] for row in fonts.splitlines()[2:] if row.strip()}
    assert names == {"ArialMT", "Arial-BoldMT"}
    assert pdf.stat().st_size < 100000 and png.stat().st_size < 200000
    assert png.read_bytes()[:8] == bytes.fromhex("89504e470d0a1a0a")
