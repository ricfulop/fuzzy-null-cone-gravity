import json
import os
from pathlib import Path
import re
import shutil
import subprocess

import pytest
from sympy import Matrix, eye

from flavor import flavor_control
from hidden_moduli import hidden_summary
from running import run
from spectrum import spectrum


HERE = Path(__file__).resolve().parent


def test_spectrum_and_quotient_index():
    result = spectrum()
    assert result["branch"] == [3, 4, 4]
    assert result["cover_euler"] == -72 and result["quotient_euler"] == -6
    assert result["determinant_twist"] == 1
    assert result["h1_v_extra_characters"] == (1, 3, 7, 9, 10, 11)
    assert result["h1_wedge2_v_dual"] == (0, 1)
    assert result["visible"] == {"Q": 3, "u": 3, "e": 3, "d": 3, "L_plus_Hd": 4,
                                 "Hu": 1, "exotic_triplet_pairs": 0}
    assert result["higgs_pairs"] == 1
    assert set(result["projected_anti_ten"].values()) == {0}


def test_integral_anomaly_inputs():
    result = spectrum()
    action = Matrix(result["toric_h2_action"])
    assert action**12 == eye(8)
    assert action**6 != eye(8) and action**4 != eye(8)
    assert result["coinvariant_smith_diagonal"] == [1]*7 + [0]
    assert result["h4_integral"] == "Z"
    assert result["c2_difference_coefficient_of_flat_l_squared"] == 50


def test_hidden_sector_scan_and_flat_direction():
    result = hidden_summary()
    rows = result["classes"]
    assert len(rows) == len({r["labels"] for r in rows}) == 270
    assert result["classes_with_photons"] == 262
    assert result["faithful_classes"] == result["faithful_classes_with_photons"] == 236
    assert result["fully_semisimple_nontrivial_classes"] == 7
    assert result["best_bottleneck_dual_coxeter_after_breaking"] == 14
    (best,) = result["best_examples"]
    assert best["factors"] == ["D8"] and best["order"] == 2 and best["u1"] == 0
    assert best["light_helicities_before_confinement"] == 480
    assert max(row["light_helicities_before_confinement"] for row in rows) == 992
    assert 0.023 < result["benchmark_best_broken_last_gap_over_matching"] < 0.024
    assert result["moduli"]["t_hessian_when_critical"] == "0"
    assert result["matched_hidden_mass_gap_GeV"] is None


def test_rank_control_does_not_identify_physical_yukawas():
    flavor = flavor_control()
    assert set(flavor["rank"].values()) == {3}
    assert flavor["determinants"]["up"] == "1/244140625"
    assert flavor["determinants"]["down"] == "1/244140625"
    assert flavor["CKM_angles_degrees_12_23_13"] == pytest.approx([13.04, 2.34, 0.208], abs=0.004)
    assert flavor["PMNS_angles_degrees_12_23_13"] == pytest.approx([33.40, 48.46, 8.58], abs=0.005)
    assert flavor["same_allowed_pattern_can_have_rank_one"] == 1
    assert flavor["compactification_yukawas"] is None


def test_baryon_number_and_visible_anomalies():
    result = flavor_control()
    assert set(result["visible_anomalies"].values()) == {0}
    for op in ("qqql", "uude"):
        check = result["operators"][op]
        assert check["cover_total"] == check["wilson_total"] == check["hypercharge6"] == 0
        assert check["matter_parity_allows"]
        assert not check["example_z4r_superpotential_allows"]
    proton = result["proton"]
    assert proton["single_operator_abs_C6_upper_GeV_minus2"] == pytest.approx(9.23e-32, rel=0.001)
    assert proton["compactification_proton_lifetime_yr"] is None


def test_gauge_two_loop_reference_and_roundtrip():
    result = run()
    tighter = run(rtol=2e-13)
    assert result["roundtrip_max_abs"] < 1e-8
    point = result["points"]["alpha1_alpha2_crossing"]
    assert point["scale_GeV"] == pytest.approx(1.56128e16, rel=1e-5)
    assert point["scale_GeV"] == pytest.approx(tighter["points"]["alpha1_alpha2_crossing"]["scale_GeV"], rel=1e-7)
    assert point["alpha_inverse_3_minus_1"] == pytest.approx(0.19457, abs=1e-5)
    assert point["mZ_from_forced_three_way_equality_at_alpha1"]["alpha_s"] == pytest.approx(0.120748, abs=1e-6)
    assert result["matched_compactification_thresholds"] is None


def test_gravity_output_keeps_joint_control_scope():
    result = json.loads((HERE/"gravity_results.json").read_text())
    assert result["gate0_verifier_sha256"]
    for run_data in result["finite_grid_solves"]:
        points = run_data["points"]
        assert points["heterotic"]["gate0_dual"]["t_margin"] < 0
        assert points["type_ii"]["gate0_dual"]["t_margin"] < 0
        out = points["g0_50"]["gate0_dual"]["exact_raw_fraction_check"]
        assert out["raw_exact_b_dot_y"] < 0 < min(out["raw_exact_min_nn"], out["raw_exact_min_psd_rel_slack"])
    assert result["finite_grid_solves"][0]["points"]["heterotic"]["scaled_residual_inf"] < 1e-6
    assert result["finite_grid_solves"][-1]["points"]["heterotic"]["scaled_residual_inf"] < 1e-5
    assert not result["track4_anchors"]["imply_a3_zero"]
    assert result["scales"]["matched_vacuum_wilson_coefficients"]["R4"] is None
    assert result["gate2_matched_point"] is None


def lean(path):
    executable = shutil.which("lean") or str(Path.home()/".elan/bin/lean")
    env = os.environ | {"ELAN_OFFLINE": "1"}
    return subprocess.run([executable, "+leanprover/lean4:v4.36.0", str(path)],
                          capture_output=True, text=True, env=env, timeout=60)


def test_offline_lean_and_axiom_whitelist():
    source = HERE/"Gate4.lean"
    content = source.read_text()
    assert re.findall(r"^import (\S+)", content, re.MULTILINE) == ["Init"]
    assert not re.search(r"\b(sorry|admit|native_decide|axiom)\b", content)
    result = lean(source)
    assert result.returncode == 0, result.stdout + result.stderr
    assert "warning:" not in result.stdout + result.stderr
    assert len(result.stdout.splitlines()) == 9
    for axioms in re.findall(r"depends on axioms: \[([^\]]*)\]", result.stdout):
        assert set(axioms.split(", ")) <= {"propext", "Quot.sound", "Classical.choice"}


def test_lean_rejects_wrong_wilson_line(tmp_path):
    changed = tmp_path/"WrongWilson.lean"
    text = (HERE/"Gate4.lean").read_text().replace("def k : Nat := 4", "def k : Nat := 1")
    changed.write_text(text)
    result = lean(changed)
    assert result.returncode != 0
    assert "reducing the expression" in result.stdout or "false" in result.stdout


@pytest.mark.parametrize("name", ["hidden_confinement", "gauge_running"])
def test_pdf_embeds_only_arial(name):
    fonts = subprocess.check_output(["pdffonts", str(HERE/"figures"/f"{name}.pdf")], text=True)
    rows = fonts.splitlines()[2:]
    assert rows and all("Arial" in row.split()[0] and re.search(r"yes\s+yes\s+yes", row) for row in rows)
