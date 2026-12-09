from fractions import Fraction
from math import isclose

from cosmology import wall_result, wall_vacua
from eft import helicity_moments, run as score
from flow import solve
from model import HIGGS_JUMP, P, spectrum


def test_exact_uv_counts_and_axion_charges():
    counts = spectrum()
    assert (counts["W"], counts["gstar_UV"], counts["supertrace_UV"]) == (411, 186, -129)
    assert (counts["N_DW"], counts["E_over_N"], counts["additional_colored_multiplets"]) == (1, "2/3", 0)


def test_bias_and_tree_matching_have_expected_limits():
    result = wall_result()
    assert result["T_dom"] < result["T_ann"] < result["T_c_unbiased"] < result["T_reh"]
    assert wall_vacua(0, cubic=0, odd_portal=0)["Delta_V"] < 1e-6 * result["Delta_V"]
    tolerance = 1e-8
    assert isclose(HIGGS_JUMP, P["delta_lambda_H_reference"], rel_tol=tolerance)
    assert result["tau_S"] < 1e-20


def test_g3_dispersion_moments():
    assert helicity_moments() == {"complex_scalar": Fraction(1, 210), "dirac": Fraction(4, 315)}


def test_matching_uses_strict_physical_thresholds():
    evidence = score(*solve())
    scales = [row for row in evidence["live_scores"] if row["rung"] == "2QD"]
    assert all(all(field["mass_GeV"] > row["scale_GeV"]
                   for field in row["integrated_masses"]) for row in scales)
    assert all({field["field"] for field in row["integrated_masses"]} == {"PQ_radial", "Phi1", "Phi2"}
               for row in scales)
    assert evidence["matching"]["g_3"] is None
    assert evidence["g_3_on_shell"]["unit"] != evidence["g_3_on_shell"]["gate_input_unit"]
