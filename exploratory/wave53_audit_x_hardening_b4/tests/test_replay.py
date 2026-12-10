from pathlib import Path
import sys

import pytest

HERE = Path(__file__).resolve().parents[1]
sys.path.insert(0,str(HERE))

from audit_target import load
from harvest import validate


@pytest.mark.parametrize("kind",["core","supplement"])
def test_transport_digest_and_chunk_order(kind):
    saved = load(HERE,"spark_"+kind)
    text = saved["transport"]
    assert validate(text.encode(),kind)==saved
    first_stage = saved["identity"]["packets"][0]
    with pytest.raises(AssertionError):
        validate(text.replace(f"CHUNK {first_stage} 0 ",f"CHUNK {first_stage} 1 ",1).encode(),kind)


def test_horizon_bounds():
    a = load(HERE,"spark_core")["data"]["horizon"]
    assert a["matrices_compared"]==24 and a["dims_checked"]==[396,342]
    assert max(a["unified_max_evr_vs_evd"],a["unified_max_evr_vs_evx"])<1e-22
    assert a["unified_max_rel_vs_mp60"]<1e-15


def test_page_covariance_but_protocol_dependence():
    b = load(HERE,"spark_core")["data"]["page"]
    assert b["total_rotated_pairs"]==512 and max(b["max_spreads"].values())<1e-13
    assert b["raw_step7_all_flip_sign"]
    assert all(r["original_step7"]["full_mi"]!=r["alternate_step7"]["full_mi"] for r in b["rows"])


def test_amplitude_coverage_and_regge_scope():
    data = load(HERE,"spark_supplement")["data"]
    amp,regge = data["components_and_limits"],data["regge"]
    assert len(amp["rows"])==24
    assert all(amp["maxima"][key]==0 for key in ("diffeo_ward","u1_ward","basis_h+","basis_h-"))
    assert regge["multi_regge_slopes"]==192
    assert regge["multi_regge_max_slope"]<2<regge["tree_max_slope"]


def test_live_head_and_signature_criteria():
    values = load(HERE,"counterfactuals")["cases"]
    assert all(values[key]["output"]["verdict"]=="PARTIAL_BOUNDARY4" for key in
               ("F0","F1","F2","F3","F123"))
    assert values["F123_signature_content_only"]["output"]["verdict"]=="BOUNDARY4_CLOSED_AND_HARDENED"
