from pathlib import Path
import sys

import pytest

sys.path.insert(0, str(Path(__file__).resolve().parents[1]))
from audit import read
from physics import cuts, heavy_density, mp_cut
from verdict import PARTIAL, classify


def test_benchmark_and_tail_controls():
    b1 = read("b1")
    assert b1["required_pole_ratio"] > b1["j_le_2_ratio_upper"]
    assert b1["negative_g4_slack"] < 0 and b1["vs_g4"] > 0
    assert b1["tree_ratio_bound"] == [-1, 1]
    assert b1["finite"]["upper"]["out_of_sample_slack_min"] < -1e-2
    assert b1["finite"]["lower"]["out_of_sample_slack_min"] < -1e-2
    assert b1["sampled_tail"]["upper"]["status"] == 2
    assert max(b1["mp_max_error"], b1["mp_tail_max_error"]) < 1e-11


def test_black_disc_support_and_unmasked_continuation():
    disk = read("b2")
    assert len(disk["rows"]) == 60
    assert all(row["no_isolated_poles"] and row["first_smeared_pole_fraction_bessel_model"] < 0.01
               and row["tree_pole_saturation_as_p_goes_to_zero"] == 0 for row in disk["rows"])
    for sample in disk["wave58_friedrichs_control"]["positive_fixed_transfer_continuation"]:
        s, q2 = sample["s"], sample["q2"]
        assert 1 < s < q2 < 2
        assert heavy_density(s, q2)[0] == pytest.approx(sample["continued_im"])
        assert sample["continued_im"] > 0
    uv = disk["uv_arc_scan"]["rows"]
    assert uv[-1]["smeared_arc"] > uv[-2]["smeared_arc"]
    assert uv[-1]["smeared_leading_tail"] > 0


def test_cut_branches_ir_and_subtraction():
    s, t, u, m = 1, -0.2, -0.8, 1e-4
    direct, crossed, finite = cuts(s, t, u, m)
    assert finite < 0
    assert direct == pytest.approx(mp_cut(s, t, u, m), rel=1e-13)
    assert crossed + finite == pytest.approx(mp_cut(u, t, s, m), rel=1e-13)
    cut = read("b3")
    assert cut["cut_max_relative_error"] < 1e-10
    assert cut["cut_j0_optical_max_relative_error"] < 1e-30
    assert cut["log_coefficient"] > 0
    assert all(row["c2_min"] is None and row["c2_max"] is None for row in cut["rows"])
    controls = read("counterfactuals")
    assert len(controls) == 7
    assert controls["F5_shift_unmatched_subtraction"] == {"jump": "0", "real_shift_per_unit_at_nu_2": 4}
    assert classify(read("evidence")) == PARTIAL
