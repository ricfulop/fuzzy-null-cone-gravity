import pytest

from audit import run
from verdict import grade


@pytest.fixture(scope="module")
def evidence():
    return run()


def test_holomorphic_candidate(evidence):
    v = evidence["visible"]
    assert v["nonzero_extension_channels"] == ("21", "41", "43")
    assert v["visible_massless_extra_u1"] == 0
    assert v["visible_atiyah_rank_monad"] == v["visible_atiyah_rank_extension"] == 0
    s = evidence["spectrum"]
    assert set(s["three_generation_fields"].values()) == {3}
    assert s["Higgs_doublet_pair_counts"] == [1, 1]
    assert s["Higgs_triplet_pair_counts"] == [0, 0]


def test_operator_branch_difference(evidence):
    ops = evidence["operators"]
    assert ops["theta_higgs_charges"] == [5, 5, -5]
    assert ops["S25_X_charge"] == -5
    assert ops["bilinear_with_S25_allowed"] == ["L45 H_u"]
    assert ops["trilinear_assignments_excluded_perturbatively"] == 8
    assert ops["quartic_assignments_excluded_perturbatively"] == 16


def test_bianchi_and_stability_wall(evidence):
    h = evidence["hidden"]
    assert h["embedding_index"] == 3
    assert h["components_root_count_and_rank"] == [(2, 1), (72, 6)]
    assert h["effective_fivebrane_pullback"] == (0, 4, 4, 0)
    assert h["destabilizing_subbundle_c1"] == (1, 2, -1, -2)
    assert h["hidden_zero_slope_forces_visible_strict_inequality_to_equality"]


def test_hidden_condensate_input(evidence):
    h = evidence["hidden"]
    assert h["charged_downstairs_E6_multiplets"] == 0
    assert h["downstairs_A1_doublets_by_charge"] == {"-3": 2, "3": 2}
    assert h["massless_one_loop_beta_coefficients"] == [36, 4]
    assert h["universal_topological_threshold_vector_rank_at_most"] == 1


@pytest.mark.parametrize(("potential", "minimum"), [
    ("single_condensate", 3),
    ("two_condensates", 2),
    ("two_plus_flux", 1),
    ("common_kinetic_two_plus_flux", 2),
])
def test_phase_budget(evidence, potential, minimum):
    assert evidence["phase"][potential]["exact_flat_directions_at_least"] == minimum


def test_release_withheld(evidence):
    assert evidence["verdict"] == grade(evidence["gates"]) == "OBSTRUCTED"
    assert evidence["link4"] == {
        "released": False, "physical_scales": None, "fabricated_proxy_spectrum_used": False
    }
