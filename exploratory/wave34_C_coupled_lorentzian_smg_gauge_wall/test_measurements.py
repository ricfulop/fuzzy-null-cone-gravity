"""Independent checks of spectral, arithmetic and source invariants."""

import numpy as np

from hamiltonian import ORDER, projected_wall, spatial_scan, wall_cell
from ir_floor import wave25_replay
from triality import anomaly_arithmetic, mirror_ed


def test_positive_transfer_and_gauge_coupling():
    basis, hamiltonian, gauge, coupling = wall_cell(4, 0.06)
    assert len(basis) == 70*ORDER
    assert np.array_equal(hamiltonian, hamiltonian.T)
    assert np.max(np.abs(gauge @ coupling - coupling @ gauge)) > 0.01
    row, _ = projected_wall(2)
    assert row["transfer_min_at_dt_0p2"] > 0
    assert row["unitary_error"] < 1e-11
    assert row["above_band_gap"] > 0.27
    assert row["mirror_probe_above_band_weight"] > 0.99


def test_spatial_lehmann_and_even_dispersion():
    row, ground = projected_wall(4)
    spatial = spatial_scan(row["ssh_tunneling"], ground)
    for probe in spatial["probes"].values():
        assert abs(probe["elementary_sum_rule"] - 1) < 1e-12
        assert min(probe["charged_all_momentum_sector_gap"].values()) > 0.019
    left = spatial["probes"]["left"]
    assert left["stationary_total_low_weight"] > 0.99
    assert all(left["stationary_zero_frequency_root_pairs_at_transverse_pi_over_2"].values())
    for first, last in zip(spatial["rows"][:129], reversed(spatial["rows"][:129])):
        assert abs(first["determinant"] - last["determinant"]) < 1e-12
        assert abs(first["R01"]-1) < 1e-12


def test_triality_and_exact_inertia():
    anomaly = anomaly_arithmetic()
    assert not any(anomaly["Spin_c_background_cross_terms_per_family"].values())
    assert anomaly["pure_spin_Z3_lens_mod9"] == 0
    assert anomaly["pure_spin_Z3_lens_mod9_without_nu"] == 3
    assert all(not any(row["center_residues"]) for row in anomaly["quotients"].values())
    onsite = mirror_ed()
    assert onsite["exact_inertia"]["negative_inertia_by_threshold"] == {"-17/2": 1, "-15/2": 1}
    assert onsite["lepton_triality_commutator_exact_zero"]
    assert onsite["product_gap"] == 1


def test_link1_never_promotes():
    results = wave25_replay()
    assert results["status"]["link1_full_pass_granted"] is False
    assert results["new_amplitude_matched"] is False
