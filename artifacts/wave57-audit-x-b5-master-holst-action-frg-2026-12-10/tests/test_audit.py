import json
from pathlib import Path

import pytest

HERE = Path(__file__).resolve().parents[1]


def receipt(name):
    return json.loads((HERE/"results"/f"{name}.json").read_bytes())


@pytest.mark.parametrize("shape",["litim","exponential"])
def test_physical_sign_changes_one_loop_fixed_point(shape):
    doc = receipt("frg")
    for model in ("one_loop","matched","type_I"):
        assert doc["roots"][f"{shape}/{model}/target"][0]["g"] > 0
        assert not doc["roots"][f"{shape}/{model}/plateau"]
        assert not doc["roots"][f"{shape}/{model}/minimal"]
    assert doc["B_mat_plateau"] == pytest.approx(280.8)


def test_m1_and_m3_benchmark_invariants():
    doc = receipt("physics")
    assert all(doc["m1"]["checks"].values())
    collider = doc["m3"]["collider"]
    for row in collider.values():
        assert row["elp_4pi_cross_TeV"]/row["elp_2pi_cross_TeV"] == pytest.approx(2**.5)
    for row in doc["m3"]["ringdown"].values():
        assert row["220"]["ratio_nonext"] < 1 < row["220"]["ratio_ext"]
        assert row["finite_k_fractional_omega_shift"] < 1e-160


def test_target_layers_and_counterfactual():
    doc = receipt("tamper")
    assert len(doc["fixtures"])==41
    assert sum(r["assemble"] for r in doc["fixtures"].values())==12
    assert sum(r["reproduce_custody"] for r in doc["fixtures"].values())==0
    case = doc["counterfactuals"]["physical_sign"]
    assert case["verdict"]=="MASTER_HOLST_OBSTRUCTED"
    assert case["any_c1a_n1_uv_fp_exists"] is False
    assert all(not r["full_reproduce"] for r in receipt("committed_tamper").values())


def test_lean_axioms_and_pins():
    doc = receipt("formal")
    assert doc["theorems"]==doc["killed"]==23
    assert all(line.endswith("does not depend on any axioms") for line in doc["axiom_diagnostics"])
    pins = receipt("pins")
    assert pins["total"]==110 and len(pins["records"])==4
    assert all(row["status"]==200 and row["matches"] for row in pins["records"])
