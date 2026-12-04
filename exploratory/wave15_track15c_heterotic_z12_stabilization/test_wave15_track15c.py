"""Regression tests for the exact checks and offline proof mutations."""

import os
from pathlib import Path
import subprocess

import pytest

from effective import gauge_and_species, hidden_holonomies, stationary_controls
from geometry import (cohomology_blocks, curves, fan_symmetries, gauge_anomalies,
                      operator_characters, spectrum, topological_data)
from polynomials import conic_transversality, degree_one_curve_transversality, polynomial_checks, syzygy_block


ROOT = Path(__file__).resolve().parent
DEFAULT_LEAN = Path.home()/".elan/toolchains/leanprover--lean4---v4.36.0/bin/lean"


@pytest.fixture(scope="session", autouse=True)
def bytecode_cleanup():
    yield
    for bytecode in ROOT.glob("__pycache__/*.pyc"):
        bytecode.unlink()


def test_dual_twist_and_spectrum():
    blocks = cohomology_blocks()
    assert [b["rank"] for b in blocks] == [2, 1, 2, 1, 2, 1, 2, 1, 2, 1, 1, 0]
    data = spectrum(blocks)
    assert data["determinant_raw_character"] == 7
    assert data["dual_exterior_square_twist"] == 10
    assert data["actual_dual_exterior_square_generic"] == [8, 9]
    assert data["quotient_generic"] == {"Q": 3, "u": 3, "e": 3, "Hu": 0, "triplet": 1,
                                        "d_color_antitriplets": 4, "negative_hypercharge_doublets": 3}


def test_anomaly_topology():
    data = topological_data()
    assert data["coinvariant_smith"] == [1]*7+[0]
    assert (data["euler"], data["primitive_divisor_cube"], data["tangent_c2_pairing"]) == (-6, 18, 12)
    assert data["bianchi_class_times_primitive_divisor"] == 0
    assert set(gauge_anomalies().values()) == {0}


def test_polynomial_minors_and_basis():
    data = polynomial_checks()
    assert data["rank_of_phi_in_degree_one_on_hypersurface"] == 6
    assert data["rank_of_twisted_phi_on_hypersurface"] == 312
    assert len(data["ambient_degree_two_minor_columns_zero_indexed"]) == 361
    assert all(len(row["orbit_section_indices"]) == 3 for row in data["h1_v_witness_basis"].values())


@pytest.mark.parametrize("raw_character,nonpolynomial", [(2, 1), (10, 0)])
def test_wedge_square_representatives(raw_character, nonpolynomial):
    data = syzygy_block(raw_character, 2)
    assert len(data["section_vectors_mod_97"]) == 3
    assert spectrum(cohomology_blocks())["cover_raw_wedge_square_nonpolynomial_multiplicity"][
        raw_character] == nonpolynomial


def test_primitive_instanton_count_and_zero_modes():
    checks = degree_one_curve_transversality()
    assert checks["all_six_singularity_ideals_unit"]
    assert checks["all_opposite_surface_boundary_ideals_unit"]
    data = curves()
    assert data["degree_one_quotient_count_on_transverse_locus"] == 6
    assert data["twisted_bundle_h0_lower_bound"] == 1
    assert data["primitive_pfaffian"] == data["all_multicovers_of_primitive_pfaffian"] == 0


def test_conic_count_and_pfaffian_witness():
    data = conic_transversality()
    assert data["eligible_degree_two_curves_on_quotient"] == 12
    assert data["pfaffian_nonvanishing_witness_charts"] == 6


def test_no_deck_r_protection():
    assert set(operator_characters().values()) == {0}
    assert fan_symmetries()["omega_phase_counts"] == {1: 24}


def test_hidden_wilson_classes_and_d8():
    data = hidden_holonomies()
    assert data["total"] == 270
    assert data["distinct_exponent_candidates"] == 177
    d8, = [row for row in data["classes"] if row["simple_factors"] == ["D8"]]
    assert d8["flat_hidden_cs_universal_mod_12"] == 0
    assert d8["helicities_above_strong_scales"] == 480
    assert d8["one_loop_gap_ratios_at_alpha_1_over_25"] == pytest.approx([0.0237543108791])


def test_weak_control_and_threshold_monotonicity():
    controls = stationary_controls()
    assert controls["threshold_only"]["stationary_with_nonzero_F_or_W"] is False
    ref = controls["visible_alpha_1_over_25_control"]
    assert ref["weak_coupling_upper_t"] == pytest.approx(1.701903921214641)
    assert ref["curve"][-1]["g_s"] == pytest.approx(1.0)


def test_corrected_running_and_species():
    data = gauge_and_species()
    assert data["one_loop_b"] == ["32/5", "0", "-2"]
    assert data["partial_known_helicities_above_D8"] == 760
    assert data["proton_lifetime_years"] is None


def compile_lean(path):
    return subprocess.run([os.environ.get("LEAN_BIN", str(DEFAULT_LEAN)), str(path)],
                          text=True, capture_output=True, timeout=30,
                          env=os.environ | {"ELAN_OFFLINE": "1"})


def test_lean_axiom_audit():
    process = compile_lean(ROOT/"Wave15C.lean")
    assert process.returncode == 0, process.stdout+process.stderr
    assert not process.stderr and "warning:" not in process.stdout
    assert sum(line.startswith("'") for line in process.stdout.splitlines()) == 14
    assert "sorry" not in process.stdout


@pytest.mark.parametrize("before,after", [
    ("(24 - 2 * twist) % 12", "(2 * twist) % 12"),
    ("(chars.filter fun n => (n + charge) % 12 == 0)", "(chars.filter fun n => (n + charge) % 12 == 1)"),
    ("+16*b^2*t^2*(pr^2+qi^2)", "+15*b^2*t^2*(pr^2+qi^2)"),
])
def test_live_lean_mutations(tmp_path, before, after):
    source = (ROOT/"Wave15C.lean").read_text()
    assert source.count(before) == 1
    path = tmp_path/"Mutation.lean"
    path.write_text(source.replace(before, after))
    result = compile_lean(path)
    assert result.returncode != 0 and "error:" in result.stdout, result.stdout+result.stderr
