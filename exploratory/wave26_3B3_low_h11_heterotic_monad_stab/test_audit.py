"""Independent expectations on the pinned same-pair calculation."""

from pathlib import Path

import pytest

from audit import results
from verdict import read_json, verdict


@pytest.fixture(scope="module")
def record():
    return results()


def test_pin(record):
    geom = record["geometry"]
    assert geom["cover_circulant"] == [1, 2, 5]
    assert geom["quotient_hodge"] == [2, 11]
    assert geom["minors_by_size"][-1] == [104]
    assert geom["distinct_fixed_points_excluded"] == 36
    assert len(geom["map_surjective_charts"]) == 9


def test_bianchi_stability_and_atiyah(record):
    pair = record["pair"]
    assert pair["H2_quotient_torsion_order"] == 1
    assert pair["five_brane_class_quotient_pairings"] == [0, 0]
    assert pair["chern"]["tangent"]["c2_quotient_pairings"] == [8, 12]
    assert pair["chern"]["visible"] == pair["chern"]["hidden"]
    assert len(pair["slope_map_tests"]) == 39
    assert sum(row["columns"] != row["map_rank"] for row in pair["slope_map_tests"]) == 0
    assert (pair["atiyah_rank_combined"], pair["atiyah_tangent_dimension"]) == (0, 11)


def test_chirality_and_wilson_projection(record):
    visible = record["visible"]
    assert (visible["h1_V_quotient"], visible["h2_V_quotient"]) == (3, 0)
    assert (visible["symmetric_map_exact_rank"], visible["H0_Sym2_C"]) == (350, 351)
    assert visible["wedge2_H1_characters"]["00"] == 1
    assert sum(visible["wedge2_H1_characters"].values()) == 1
    assert set(visible["families"].values()) == {3}
    assert set(visible["H1_wedge2_V_Wilson_invariants"].values()) == {0}
    assert visible["extra_massless_U1"] == 1
    assert visible["hypercharge_level"] == "5/3"


def test_proton_and_hidden(record):
    visible, hidden = record["visible"], record["hidden"]
    charges = visible["operators_B_minus_L_charge_times_three"]
    assert all(charges[name] == -3 for name in ("udd", "QLd", "LLe", "LH_u"))
    assert all(charges[name] == 0 for name in ("QQQL", "uude", "uddN"))
    assert hidden == {"algebra": "D5", "chiral_16": 3, "vector_10": 1,
                      "one_loop_b0": 17, "pure_SYM": False}


def test_nulls_remain_conditional(record):
    moduli = record["moduli"]
    assert moduli["required_nonzero_terms"] == 4
    assert moduli["T_only_sector_flat_physical_axion_lower_bound"] == 1
    assert moduli["physical_relative_phase_rank"] is None
    assert moduli["real_mass_squared"] is None
    assert record["grades"]["controlled_stationary_point"] == "unverified"


def test_saved_results_and_release(record):
    assert read_json(Path(__file__).with_name("results.json")) == record
    assert verdict(record["grades"]) == "OBSTRUCTED"
    assert record["link4"] == {"released": False, "physical_scales": None,
                               "fabricated_proxy_spectrum_used": False}
