import sys
from math import isclose
from pathlib import Path

import pytest

HERE = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(HERE))

from lean_check import MUTATIONS
from probe_a import RESULTS, read
from reproduce import tree_hygiene

CLOSURE = "UNIFIED_DESERT_COSMO_R5_UNCONDITIONAL_CLOSURE"


def test_replay():
    record = read(RESULTS/"probe_a.json")
    assert record["pytest_passed"] == 50
    assert record["lean_theorems"] == record["lean_mutations_killed"] == 46
    assert record["mirror_diff_exit"] == record["reproduce_exit"] == 0


@pytest.mark.parametrize("vector", [f"T{i}" for i in range(1, 5)] +
                         [f"E{i:02}" for i in range(1, 19)] + [f"F{i:02}" for i in range(1, 11)])
def test_tamper(vector):
    cases = read(RESULTS/"tampers.json")
    assert cases["control"] == CLOSURE
    assert cases["vectors"][vector]["rejected"] is (not vector.startswith("F") or vector in {"F03", "F06"})


@pytest.mark.parametrize("box,rows,passed", [("2", 125, 125), ("3", 343, 343), ("1_control", 27, 0)])
def test_spark_summary(box, rows, passed):
    archive = read(RESULTS/"spark_gauge_screening.json")
    grid = archive["data"]["grids"][box]
    assert archive["host"] == "spark-0808"
    assert archive["snapshot_gzip_bytes"] < 2_500_000
    assert len(grid) == len({tuple(r["offsets"]) for r in grid}) == rows
    assert sum(r["passes_M_U_only"] for r in grid) == passed


def test_loop_orders():
    compare = read(RESULTS/"probe_b.json")
    assert len(compare["phase_beta"]) == 8
    assert max(err for values in compare["phase_beta"].values() for err in values.values()) < 1e-12


def test_kinetic_counting_changes_conclusion():
    k = read(RESULTS/"kinetics.json")
    physical = k["RIS_crossed_CP_normalized"]
    assert 0 < physical["sin_delta_fit"] < 1 < k["RIS_and_crossed"]["sin_delta_fit"]
    assert physical["one_gen"]["Delta_N_eff_FD"] < physical["three_gen"]["Delta_N_eff_FD"] < 0.17
    assert len(physical["unit_phase_eta"]) == 4
    for sol in physical["unit_phase_eta"].values():
        assert isclose(sol["LSODA"], sol["Radau"], rel_tol=5e-6)


def test_leading_reheating_channels():
    r = read(RESULTS/"reheating.json")
    assert len(r["stress_grid"]) == 24
    assert r["formation_GeV"]["fragmented"] > r["wall"]["physical_gstar"]["T_ann"]
    for key, channel in (("coupled_oscillating_condensate", "G_LD_coherent"),
                         ("incoherent_fragmented", "G_LD_broken")):
        case = r["regimes"][key]
        rates = case["channels_GeV"]
        assert rates["G_12"] == rates["G_22"] == 0
        assert rates[channel] > 0.99*sum(rates.values())


@pytest.mark.parametrize("key", ["F0", "F1", "F2", "F3", "F123", "F2_with_Tdec", "F123_with_Tdec"])
def test_repair_closure(key):
    sets = read(RESULTS/"repair_sets.json")["sets"]
    assert sets[key]["verdict"] == CLOSURE
    assert sets["F2_legacy_multiplier"]["verdict"] == "OBSTRUCTED_UNIFIED_DESERT_COSMO_R5"


def test_amd_replay():
    scores = read(RESULTS/"eft.json")["scores"]
    assert len(scores) == sum(s["matches"] for s in scores) == 80
    assert sum(s["admissible"] for s in scores) == 72


def test_lean_mutations_and_hygiene():
    record = read(RESULTS/"lean.json")
    assert set(record["mutations_killed"]) == set(MUTATIONS)
    assert record["imports"] == record["sorry"] == record["warnings"] == 0
    assert not tree_hygiene()
