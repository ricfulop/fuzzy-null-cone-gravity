"""Verification, replay, handoff-mutation, Lean-mutation, and hygiene suite for rem=(3,10) flux screen."""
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

from chow_flux import run_chow_flux
from pointfibre_smooth import run_pointfibre_smooth


def _load(rel_path):
    return json.loads((HERE / rel_path).read_text(encoding="utf-8"))


def _roundtrip(obj):
    return json.loads(json.dumps(obj, sort_keys=True, allow_nan=False))


def validate_handoff_against_results(handoff, cf, ps):
    """Cross-validate every key field of handoff.json against raw computed payloads."""
    ks410 = [b for b in cf["hit_bases"] if b["name"] == "KS410_T2"][0]
    sf1 = ps["point_fibre_three_routes"]
    pr = ps["ks410_global_witness_and_reference"]["primes"]

    assert handoff["verdict"] == "OBSTRUCTED"
    assert handoff["recommend"] == "KILL_VERTICAL_THREE_FAMILY_ZERO_EXOTIC"
    assert handoff["all_hit_bases_obstructed"] is True and cf["all_hit_bases_obstructed"] is True
    assert handoff["universal_36_surfaces_nonint_at_K3_30"] == cf["universal_chow"]["universal_36_surfaces_nonint_at_K3_30"] == 0
    assert handoff["ks410_H22_vert_rank"] == ks410["H22_vert_rank"] == 43
    assert handoff["ks410_dim_ns_Y"] == ks410["dim_gauge_inv_massless_Y"] == 7
    assert handoff["ks410_dim_K_sigP_zero"] == ks410["dim_with_K_sigP_zero"] == 6
    assert handoff["ks410_dim_all_Bi_sigP_zero"] == ks410["dim_with_all_Bi_sigP_zero"] == 1
    assert handoff["ks410_chi_Y4"] == ks410["chi_Y4"] == 648
    assert handoff["ks410_chi_over_24"] == ks410["chi_over_24"] == "27"
    assert handoff["ks410_N_D3_F0"] == ks410["univ_3fam_F0_N_D3"] == "132/5"
    assert handoff["erratum26_G_unit_dot_S_F1"] == sf1["G_unit_dot_S_route1_chow"] == sf1["G_unit_dot_S_route2_toric"] == "-4"
    assert handoff["erratum26_c2_dot_S_F1"] == sf1["c2_dot_S_route1_chow"] == sf1["c2_dot_S_route3_normal_bundle"] == "0"
    assert handoff["erratum26_S_F1_self_int"] == sf1["S_self_intersection_Y4"] == 4
    assert handoff["erratum26_x_dot_S_F1_K3_30"] == sf1["three_family_x_dot_S_Kbar3_30"] == "-2/5"
    assert handoff["erratum26_x_dot_S_F1_K3_64"] == sf1["three_family_x_dot_S_Kbar3_64"] == "-3/16"
    assert handoff["stueckelberg_K2perp_keeps_Erratum26_invariant"] is True
    assert handoff["beta_nonzero_min_chiral_exotics"] == 12
    assert handoff["global_ks410_wit1_extra_bad_32003"] == pr["32003"]["wit1_extra_or_bad_charts"] == 0
    assert handoff["global_ks410_wit1_extra_bad_32009"] == pr["32009"]["wit1_extra_or_bad_charts"] == 0
    assert handoff["global_ks410_wit2_extra_bad_32003"] == pr["32003"]["wit2_extra_or_bad_charts"] == 0
    assert handoff["global_ks410_wit2_extra_bad_32009"] == pr["32009"]["wit2_extra_or_bad_charts"] == 0
    assert handoff["global_ks410_ref_common_32003"] == pr["32003"]["ref_common_zero_charts"] == 0
    assert handoff["global_ks410_ref_common_32009"] == pr["32009"]["ref_common_zero_charts"] == 0
    assert handoff["global_ks410_bad_C_32003"] == pr["32003"]["bad_C_W2_cap_W3_charts"] == 0
    assert handoff["fibre_4d_bad_wit1_32003"] == pr["32003"]["fibre_4d_bad_wit1"] == 0
    assert handoff["fibre_4d_bad_wit1_32009"] == pr["32009"]["fibre_4d_bad_wit1"] == 0
    assert handoff["fibre_4d_bad_wit2_32003"] == pr["32003"]["fibre_4d_bad_wit2"] == 0
    assert handoff["fibre_4d_bad_wit2_32009"] == pr["32009"]["fibre_4d_bad_wit2"] == 0
    assert handoff["universal_k3_only_even_survivors_F0"] == [2, 6]
    assert handoff["gpu_spend_usd"] == "$0"
    assert handoff["lean_verification"]["lean_exit_code"] == 0
    assert handoff["lean_verification"]["warnings"] == 0
    assert handoff["lean_verification"]["sorry_count"] == 0


def test_chow_flux_and_pointfibre_exact_replay():
    cf = run_chow_flux()
    ps = run_pointfibre_smooth()
    assert _roundtrip(cf) == _load("results/chow_flux.json")
    assert _roundtrip(ps) == _load("results/pointfibre_smooth.json")
    validate_handoff_against_results(_load("handoff.json"), cf, ps)


def test_handoff_field_mutations_rejected():
    handoff = _load("handoff.json")
    cf = _load("results/chow_flux.json")
    ps = _load("results/pointfibre_smooth.json")

    mutations = [
        ("verdict", "VIABLE"),
        ("all_hit_bases_obstructed", False),
        ("ks410_H22_vert_rank", 42),
        ("ks410_N_D3_F0", "27"),
        ("erratum26_x_dot_S_F1_K3_30", "0"),
        ("beta_nonzero_min_chiral_exotics", 0),
        ("global_ks410_bad_C_32003", 1),
        ("universal_k3_only_even_survivors_F0", [2, 6, 30]),
    ]
    for field, bad_val in mutations:
        mut = copy.deepcopy(handoff)
        mut[field] = bad_val
        with pytest.raises(AssertionError):
            validate_handoff_against_results(mut, cf, ps)


def test_lean_compiles_cleanly_and_rejects_mutations():
    lean_bin = shutil.which("lean") or str(Path.home() / ".elan" / "bin" / "lean")
    lean_path = HERE / "Rem310FluxObstruction.lean"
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
        ("(30 : Int) * k ≠ -12", "(30 : Int) * k ≠ 0"),
        ("(64 : Int) * k ≠ -12", "(64 : Int) * k ≠ 0"),
        ("12 - 30 * k ≥ 12 ∨ 30 * k - 12 ≥ 12", "12 - 30 * k ≥ 13 ∨ 30 * k - 12 ≥ 13"),
        ("(5 : Int) * n ≠ 132", "(5 : Int) * n ≠ 130"),
        ("((-(-2 : Int) * (-2) + 2 * (-2) * (-3)) - 4 = 4)", "((-(-2 : Int) * (-2) + 2 * (-2) * (-3)) - 4 = 5)"),
        ("↔ K3 = 2 ∨ K3 = 6", "↔ K3 = 2"),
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
