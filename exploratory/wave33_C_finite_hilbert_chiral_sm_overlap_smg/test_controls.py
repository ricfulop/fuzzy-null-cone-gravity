"""Physical regressions outside the frozen verdict policy."""

from fractions import Fraction

from ir import audited_floor
from lattice import free_overlap, smg, transfer
from matter import anomaly_and_symmetry, proton


def test_transfer_repair_preserves_support_and_changes_sign():
    for row in transfer():
        assert row["hard_negative_modes"] > 0
        assert row["hard_negative_witness_eigenvalue_exact"] == -1
        assert row["repaired_min_eigenvalue_ed"] == 1
        assert [v > 0 for v in row["hard_first_row_exact"]] == [
            v > 0 for v in row["repaired_first_row_exact"]
        ]
    overlap = free_overlap()
    assert overlap["fixed_theta_rank_histogram"] == {"0": 15, "2": 241}
    assert overlap["wilson_map_north_pole_degree_exact"] == 1


def test_finite_smg_and_wall_mixing():
    result = smg()
    for row in result["null_vertex_blocks"]:
        assert row["gap_ed"] == 1
        assert row["max_centered_normal_bilinear_ed"] == row["max_anomalous_bilinear_ed"] == 0
        assert row["lehmann_residues_ed"] == [0.5, 0.5]
        assert row["elementary_R_zero_ed"] == 0
        assert row["composite_augmented_R_zero_ed"] == [[0, 1], [1, 0]]
    assert sum(result["decoupled_two_patch_spectrum_exact"].values()) == 4096
    walls = result["wall"]["boundary_hybridization_ed"]
    assert walls[0]["ground_degeneracy_within_1e_9"] == 16
    assert all(row["ground_degeneracy_within_1e_9"] == 1 for row in walls[1:])
    assert all(row["gap_above_lowest_16_ed"] > 0 for row in walls)


def test_proton_selection_and_curvature():
    data = anomaly_and_symmetry()
    assert data["curved_coframe_probe"]["trace_R_wedge_R_coefficient_exact"] == -16
    without, with_ = (data["anomalies"][k] for k in ("without_nu_R", "with_3nu_R"))
    assert without["mixed_Y_curvature_trace_probe"] == with_["mixed_Y_curvature_trace_probe"] == "0"
    assert without["Dai_Freed_Spin_Z4_mod16_LH_plus_one"] == 13
    assert with_["Dai_Freed_Spin_Z4_mod16_LH_plus_one"] == 0
    for name in ("QQQL", "u_cu_cd_ce_c"):
        op = data["operator_charges"][name]
        assert op["X_mod4"] == op["3BminusL"] == 0
        assert op["L_mod3"] != 0
    rate = proton()
    assert 3.28e15 < rate["conditional_Lambda_min_GeV_at_unit_matched_coefficient"] < 3.30e15


def test_link1_common_cap_preserves_the_audited_scope():
    data = audited_floor()
    assert data["link1"]["link1_full_pass_granted"] is False
    for row in data["comparison"].values():
        a5_raw = Fraction(row["A5_raw_Mb_exact"])
        assert a5_raw < row["A2d_raw_Mb"]
        assert a5_raw < row["A3g_raw_Mb"] == row["A3g_tilde_b"] - 1
