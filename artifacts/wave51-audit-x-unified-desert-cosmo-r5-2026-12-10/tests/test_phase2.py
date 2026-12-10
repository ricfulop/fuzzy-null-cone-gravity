from math import isclose, pi
from pathlib import Path
import sys

import pytest

sys.path.insert(0, str(Path(__file__).resolve().parents[1]))

from eft_running import CHANNELS
from phase2_checks import amd_complete
from probe_a import RESULTS, read
from verdict import GATE, PHYSICAL_NONCLOSURE, reduce


def test_active_phase_beta_vectors():
    record = read(RESULTS/"dense_69_state.json")
    assert len(record) == 8
    for loops in record.values():
        assert set(loops) == {"1", "2"}
        assert set(loops["1"]["vector"]) == set(loops["2"]["vector"])
        for r in loops.values():
            assert max(r["reference_residual"].values()) < GATE["limits"]["beta_max_abs"]
            assert r["compressed_residual"] < GATE["limits"]["beta_max_abs"]
    full = record["FULL_UV"]["2"]
    assert len(full["vector"]) == 69
    assert max(full["out_of_basis_yukawa"], full["out_of_basis_scalar"]) < GATE["limits"]["beta_max_abs"]


def test_spurion_generation_and_central_stability():
    record = read(RESULTS/"spurion_flow.json")
    assert any(r["basis_coordinates"] == 366 for r in record["spurion_probes"].values())
    assert max(r["lH3B"] for r in record["spurion_probes"].values()) > 0
    assert max(r["mHB_GeV2"] for r in record["spurion_probes"].values()) > 0
    assert record["fcnc"]["B"]["kinetic_mixing_anomalous_dimension"] > 0
    assert max(record["fcnc"]["Z_mix"]["bounds_ratios"].values()) < 1
    assert record["coupled_row"]["min_unit_sphere_V4_lower_bound"] > 0


def test_covariant_mode_start_and_symmetry_controls():
    record = read(RESULTS/"covariant_inflation.json")
    pivot, moved, valley = (record[k] for k in ("baseline", "larger_initial_frequency", "symmetry_valley_control"))
    assert moved["vacuum_k_over_aH"] > pivot["vacuum_k_over_aH"]
    for diagnostic in ("n_s", "r", "A_s", "H_star_GeV"):
        assert isclose(moved[diagnostic], pivot[diagnostic], rel_tol=1e-5)
    assert valley["beta_iso"] < pivot["beta_iso"] < 1e-18
    assert max(x["parallel_frame_metric_error"] for x in record.values()) < 3e-10


@pytest.mark.parametrize("name", ["eft_running_independent", "eft_running_target_anchors"])
def test_all_wilson_channels_with_running_thresholds(name):
    archive = read(RESULTS/f"{name}.json")
    assert set(archive["matching"]) == set(CHANNELS)
    assert amd_complete(archive)
    states = {r["field"]:r for r in archive["thresholds"]}
    assert all(0 < r["alpha_em"] < 1 for r in states.values())
    assert states["D"]["L_kernel"] == 1/6400 and states["D"]["R_kernel"] == 0
    assert states["Q"]["R_kernel"] == 7/38400 and states["Q"]["L_kernel"] == 0
    assert states["S"]["L_kernel"]+states["S"]["R_kernel"] == 1/3200
    assert states["Phi1"]["shifts"]["c_hpsi"] == states["Phi2"]["shifts"]["c_hpsi"] == 0
    assert archive["charm_shifts"]["Phi2"] > 0


def test_physical_repair_outputs():
    ledger = read(RESULTS/"phase2_repair_sets.json")
    for name,row in ledger["sets"].items():
        assert name in GATE["repair_sets"]
        assert row["physical_counterfactual_complete"]
        assert row["verdict"] in PHYSICAL_NONCLOSURE | {GATE["closure"]}
    assert ledger["sets"]["F0"]["verdict"] == GATE["closure"]


def test_coupled_spark_and_frozen_gate():
    result = read(RESULTS/"spark_coupled.json")
    shard = read(RESULTS/"spark_shard_plan.json")
    assert len(shard) == len(result["shards"]) == 5
    assert all(r["host"] == "spark-0808" and r["paid_usd"] == 0 for r in result["shards"])
    assert max(r["snapshot_gzip_bytes"] for r in result["shards"]) < 2_500_000
    extended = result["grids"]["3"]
    assert [r for r in extended if max(map(abs,r["offsets"])) <= 2] == result["grids"]["2"]
    assert len(extended) == 343 and len(result["grids"]["2"]) == 125 and len(result["degenerate"]) == 27
    assert max(r["max_yukawa_squared"] for r in extended) < 4*pi
    ledger = read(RESULTS/"phase2_repair_sets.json")
    assert set(ledger["sets"]) == set(GATE["repair_sets"])
    main = read(RESULTS/"repair_sets.json")["sets"]
    assert {key:main[key] for key in ledger["sets"]} == ledger["sets"]
    assert amd_complete(ledger["eft_on_spark_anchors"])
    outcome = reduce(read(RESULTS/"audit_record.json"))
    assert outcome == read(RESULTS/"verdict.json")
    assert outcome["verdict"] in {"AMENDED", "REFUTED", "VERIFIED"}
    assert not outcome["pending"]
