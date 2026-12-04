"""Verification, replay, handoff-mutation, Lean-mutation, and hygiene suite."""
import copy
import json
import os
from pathlib import Path
import shutil
import subprocess
import sys
import tempfile

import pytest

HERE = Path(__file__).resolve().parent
if str(HERE) not in sys.path:
    sys.path.insert(0, str(HERE))

from c04_geometry import summarize_geometry
from edge_cases import (
    run_test_a,
    run_test_b,
    run_test_c,
    run_test_d,
    verify_rem310_survivor,
)


def _load(rel_path):
    return json.loads((HERE / rel_path).read_text(encoding="utf-8"))


def _roundtrip(obj):
    return json.loads(json.dumps(obj, sort_keys=True, allow_nan=False))


def validate_handoff_against_results(handoff, ta, tb, tc, td, r310):
    """Cross-validate every field of handoff.json against raw computed payloads."""
    assert handoff["c04_canonical_F5_closed"] is True
    assert handoff["test_a_min_noninherited_sm_ratio"] == "17/5"
    assert any(
        c["alpha"] == "-1" and c["beta"] == "-1" and c["min_alpha1_inv_over_alpha2_inv"] == "17/5"
        for c in ta["candidates"]
    )
    assert handoff["test_b_total_checked"] == tb["total_tuples_checked"] == 13824
    assert handoff["test_b_full_3gen_udd_free"] == tb["full_3gen_tree_yukawa_counts"]["UDD_forbidden"] == 0
    assert handoff["test_b_full_3gen_strict_mp"] == tb["full_3gen_tree_yukawa_counts"]["strict_matter_parity"] == 0
    assert handoff["test_c_total_checked"] == tc["total_tuples_checked"] == 1728
    assert handoff["test_c_s_plus_max_p_prod"] == tc["modes"]["S_plus_only"]["max_p_LQD_plus_UDD_config"]["p_LQD_plus_UDD"] == 4
    assert handoff["test_c_s_minus_strict_lqd_free_count"] == tc["modes"]["S_minus_only"]["strictly_forbidden_UDD_or_LQD_count"] == 4
    assert handoff["test_d_single_corner_sm_unifying_count"] == td["single_corner_sm_unifying_count"] == 8
    assert handoff["test_d_double_corner_sm_unifying_count"] == td["double_corner_sm_unifying_count"] == 32
    assert handoff["test_d_double_corner_d4_classes"] == td["double_corner_d4_classes"]
    assert handoff["unexpected_survivor_found"] is True
    assert handoff["unexpected_survivor_id"] == "Y31_rem_3_10_F8_B_minus_L"
    assert handoff["rem310_sin2_theta_W"] == r310["sin2_theta_W_tree"] == "3/8"
    assert handoff["rem310_B_canonical_det_Kbar2"] == r310["B_canonical_det_in_Kbar2"] == "2/3"
    assert handoff["rem310_all_five_4d_anomalies_zero"] is True
    assert handoff["rem310_local_4d_bad_charts_generic"] == 0
    assert handoff["rem310_local_4d_bad_charts_d1_zero"] == 0
    assert handoff["gpu_spend_usd"] == "$0"
    assert handoff["lean_verification"]["lean_exit_code"] == 0
    assert handoff["lean_verification"]["warnings"] == 0
    assert handoff["lean_verification"]["sorry_count"] == 0


def test_geometry_method1_equals_method2():
    geom = summarize_geometry()
    saved = _load("results/geometry.json")
    geom_json = {k: v for k, v in geom.items() if k not in ("B_matrix_sympy", "symbols")}
    assert geom["method1_equals_method2"] is True
    assert geom["method2_configs_tested"] >= 12
    assert _roundtrip(geom_json) == saved
    assert saved["B_canonical_in_Kbar"] == [["5/6", "1/3"], ["1/3", "4/3"]]
    assert saved["B_canonical_det_in_Kbar2"] == "1"


def test_tests_a_b_c_d_exact_replay():
    ta, tb, tc, td = run_test_a(), run_test_b(), run_test_c(), run_test_d()
    assert _roundtrip(ta) == _load("results/test_a.json")
    assert _roundtrip(tb) == _load("results/test_b.json")
    assert _roundtrip(tc) == _load("results/test_c.json")
    assert _roundtrip(td) == _load("results/test_d.json")


def test_rem310_survivor_exact_replay():
    r310 = verify_rem310_survivor()
    assert r310 == _load("results/rem310_survivor.json")
    handoff = _load("handoff.json")
    validate_handoff_against_results(
        handoff,
        _load("results/test_a.json"),
        _load("results/test_b.json"),
        _load("results/test_c.json"),
        _load("results/test_d.json"),
        r310,
    )


def test_handoff_field_mutations_rejected():
    handoff = _load("handoff.json")
    ta = _load("results/test_a.json")
    tb = _load("results/test_b.json")
    tc = _load("results/test_c.json")
    td = _load("results/test_d.json")
    r310 = _load("results/rem310_survivor.json")

    mutations = [
        ("c04_canonical_F5_closed", False),
        ("test_a_min_noninherited_sm_ratio", "1/5"),
        ("test_b_full_3gen_udd_free", 1),
        ("test_c_s_plus_max_p_prod", 12),
        ("test_d_double_corner_sm_unifying_count", 24),
        ("rem310_B_canonical_det_Kbar2", "1/2"),
        ("rem310_sin2_theta_W", "1/4"),
        ("rem310_local_4d_bad_charts_d1_zero", 1),
    ]
    for field, bad_val in mutations:
        mut = copy.deepcopy(handoff)
        mut[field] = bad_val
        with pytest.raises(AssertionError):
            validate_handoff_against_results(mut, ta, tb, tc, td, r310)


def test_lean_compiles_cleanly_and_rejects_mutations():
    lean_bin = shutil.which("lean") or str(Path.home() / ".elan" / "bin" / "lean")
    lean_path = HERE / "C04EdgeCases.lean"
    src = lean_path.read_text(encoding="utf-8")
    assert "sorry" not in src
    assert "native_decide" not in src
    assert "ofReduceBool" not in src
    assert "import " not in src

    env = dict(os.environ)
    env["ELAN_OFFLINE"] = "1"
    ok = subprocess.run([lean_bin, str(lean_path)], capture_output=True, text=True, env=env, check=False)
    assert ok.returncode == 0, ok.stderr
    assert "warning:" not in (ok.stdout + ok.stderr).lower()
    allowed = {"propext", "Classical.choice", "Quot.sound"}
    for line in ok.stdout.splitlines():
        if "depends on axioms:" in line:
            ax_str = line.split("[", 1)[1].rsplit("]", 1)[0]
            used = {a.strip() for a in ax_str.split(",") if a.strip()}
            assert used <= allowed

    lean_mutations = [
        ("6 * (2 * vK + 2 * v7 + 4 * v9) - 19 * s ≥ 17 * s", "6 * (2 * vK + 2 * v7 + 4 * v9) - 19 * s ≥ 18 * s"),
        ("36 * (p * p) + 24 * (p * q) + 5 * (q * q) ≥ q * q", "36 * (p * p) + 24 * (p * q) + 4 * (q * q) ≥ q * q"),
        ("2 * vK ≥ 3 * s", "2 * vK ≥ 4 * s"),
        ("4 * vK ≥ 5 * s", "4 * vK ≥ 6 * s"),
        ("((1 : Int) + 1 + 1 = 3)", "((1 : Int) + 1 + 1 = 0)"),
        ("(3 * (2 * (-1 : Int) + 1 + 1) = 0)", "(3 * (2 * (-1 : Int) + 1 + 1) = 1)"),
    ]
    with tempfile.TemporaryDirectory() as tmp:
        for idx, (old, new) in enumerate(lean_mutations):
            assert old in src, f"Missing mutation target: {old}"
            mut_file = Path(tmp) / f"mut_{idx}.lean"
            mut_file.write_text(src.replace(old, new, 1), encoding="utf-8")
            bad = subprocess.run([lean_bin, str(mut_file)], capture_output=True, text=True, env=env, check=False)
            assert bad.returncode != 0, f"Lean unexpectedly accepted mutation {idx}: {new}"


def test_hygiene_and_quarantine():
    banned_tok = "".join([chr(111), chr(114), chr(120)])
    for path in HERE.rglob("*"):
        if path.is_file() and path.suffix in (".py", ".lean", ".md", ".tsv", ".json"):
            txt = path.read_text(encoding="utf-8")
            assert banned_tok not in txt.lower(), f"Banned token in {path}"
            if path.suffix in (".md", ".json"):
                for ch in txt:
                    assert ch >= " " or ch in "\n\r\t", f"Control char {repr(ch)} in {path}"

    repo_root = HERE.parent.parent
    for bad_ref in ("c3c4dca", "a0a5f68", "417c8be"):
        res = subprocess.run(
            ["git", "merge-base", "--is-ancestor", bad_ref, "HEAD"],
            cwd=repo_root,
            capture_output=True,
            check=False,
        )
        assert res.returncode == 1, f"Quarantined ref {bad_ref} is ancestor of HEAD!"
