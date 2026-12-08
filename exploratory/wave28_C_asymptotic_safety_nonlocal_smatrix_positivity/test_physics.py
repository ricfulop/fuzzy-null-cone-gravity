from fractions import Fraction as Q

from physics import run
from pinned import build_packets


def test_poles_and_counts():
    poles = run()["pole_audit"]
    assert poles["pade_1_1"]["w_zero_of_P"] == "105/53"
    assert poles["pade_1_1"]["propagator_residue_at_each_nonzero_pole"] == "25/371"
    assert poles["published_atanh_kernel"]["exact_extra_poles"] == 0
    for row in poles["taylor_truncations"]:
        assert len(row["zeros_in_z"]) == row["discrete_winding_by_radius"]["5.0"]
        assert row["discrete_winding_by_radius"]["0.9"] == 0
        assert float(row["max_absolute_residual"]) < 1e-11
    for pole in poles["draper_tanh"]["positive_imaginary_poles"]:
        assert float(pole["residue"]) < 0
        assert float(pole["absolute_residual"]) < 1e-35


def test_entire_wedges_and_finite_spin_growth():
    result = run()
    last = result["entire_rays"][-1]
    assert last["exp_linear_damping_ray"] < 0 < last["exp_linear_growth_ray"]
    assert last["modesto_positive_real_ray"] < 0 < last["modesto_pi_over_8_ray"]
    for phase in result["finite_spin_upper_half_plane"]:
        assert 0 < float(phase["arg_s_over_pi"]) < 1
        assert phase["linearized_modulus"] == "1.01"


def test_eikonal_scope_and_tuned_case():
    data = run()["eikonal"]
    assert all(float(row["lower_eigenvalue"]) > 0 for row in data if row["A"] in (0, 1))
    assert any(float(row["lower_eigenvalue"]) < 0
               for row in data if row["A"] == 4000000 and row["b_times_M"] >= 10)


def test_quadratic_tree_input_is_partial():
    tree = build_packets()["fakeon_minimal_tree_at_published_mass_benchmark"]
    assert set(tree) == {"g_2", "f_2", "g_3", "beta"}
    assert Q(tree["g_2"]) == -2/(Q("2.43536e18")**2 * Q(10**11)**2)
    assert tree["f_2"] == tree["g_3"] == tree["beta"] == 0
