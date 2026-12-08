from fractions import Fraction as Q

import pytest

from corridor import H0, SCALES, SPINS, smear
from math_audit import PHI, exact_constants
from reproduce import result
from verdict import CRITERIA, decide


def test_all_frozen_outcomes():
    good={k:True for k in CRITERIA}
    assert decide(good|{"load_bearing_counterexample":False})=="VERIFIED_PASS"
    assert decide(good|{"c2_corridor":False,"load_bearing_counterexample":False})=="AMENDED"
    assert decide(good|{"load_bearing_counterexample":True})=="REFUTED"


def test_frozen_gate_requires_literal_booleans():
    with pytest.raises(ValueError):
        decide(dict.fromkeys(CRITERIA,1)|{"load_bearing_counterexample":False})


def test_c1_normalization_and_resolved_weights():
    row=exact_constants()
    assert row["beta"]=="1759/660"
    assert Q(row["constant_trial"])<Q(row["envelope"])
    assert [Q(v["w_hg"]) for v in row["witnesses"].values()]==[Q(2753,10000),Q(1261,5000),Q(7,25),Q(7,25)]


@pytest.mark.parametrize("eps", SCALES.values())
def test_mps_defects_and_norm(eps):
    _,_,norm,next_defect=smear(PHI,eps)
    assert norm>0 and next_defect!=0


def test_labeled_seam_points_straddle_their_own_threshold():
    doc=result("cells_and_seams")
    assert len(doc["points"])==127
    gaps=[r for r in doc["points"] if "angular gap" in r["label"]]
    assert len(gaps)==21 and all(r["pass"] for r in doc["points"])
    assert sorted(v for r in gaps for v in r["straddled_angular_seams"])==[20]*9+[130]*7+[165]*5


def test_corridor_sweep_coverage():
    rows=result("corridor")
    assert {r["J"] for r in rows}==set(SPINS)
    assert {r["scale"] for r in rows}==set(SCALES)
    assert SCALES["H0_over_me"]==H0


def test_product_boundary_is_reproducible():
    cases={r["case"]:r for r in result("uv")["new"]}
    below,exact,above=(cases[f"limits_positive_{k}"] for k in ("below","exact","above"))
    assert below["status"]=="ADMISSIBLE" and exact["status"]=="ADMISSIBLE" and above["status"]=="FAIL_CLOSED_INVALID"
    assert exact["details"]["validation_errors"]==[]
    assert exact["details"]["dimensionless_couplings"]["g2_M2_MP2"]==1e300
    assert above["details"]["validation_errors"]==["term_magnitude_guard:g2"]
