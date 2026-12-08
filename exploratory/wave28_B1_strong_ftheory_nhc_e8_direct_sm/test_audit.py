"""Target regressions in toric linear algebra, cutoff arithmetic and scope."""

from fractions import Fraction as Q

from geometry import generic_bundle, rank, repaired_b17, rigid_divisor_tuning_ceiling
from reproduce import f11_flux


def test_elimination_uses_updated_entries():
    assert rank([[1, 1], [2, 2]]) == 1
    assert rank([[1, 1], [2, 1]]) == 2


def test_nonminimal_loci():
    assert generic_bundle(17)["generic_nonminimal_curve_degree_on_S"] == 1
    assert generic_bundle(18)["generic_nonminimal_curve_degree_on_S"] == 0
    assert generic_bundle(19)["generic_nonminimal_divisor"]
    assert generic_bundle(10)["generic_nonminimal_isolated_points_on_S"] == 16


def test_toric_line_repair():
    data = repaired_b17()
    assert data["rigid_toric_rank"] == data["picard_rank"] == 3
    assert data["generic_nhc_rank"] == 1
    assert data["vertical_m5_index_necessary_only_E_and_H_minus_E"] == [1, 1]
    assert data["physical_nonperturbative_charge_rank"] is None


def test_f11_volumes_and_rank_screen():
    assert [Q(f11_flux(k)["N_D3_vertical_only"]) for k in (6, 12, 18, 24)] == [
        12, Q(141, 8), 22, Q(417, 16)
    ]
    assert rigid_divisor_tuning_ceiling()["split_I_m_star_Nc_upper"] == 42
