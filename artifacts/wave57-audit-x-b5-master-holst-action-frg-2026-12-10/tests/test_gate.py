import runpy
from pathlib import Path

gate = runpy.run_path(str(Path(__file__).resolve().parents[1] / "verdict.py"))
classify = gate["classify"]


def baseline():
    return {
        **dict.fromkeys(gate["FLAGS"], True),
        **dict.fromkeys(gate["FINDINGS"], False),
        **gate["COUNTS"],
        "sign_derivation_valid": True,
        "paid_usd": 0,
        "baseline_verdict": "MASTER_HOLST_PARTIALLY_BRIDGED",
        "physical_sign_verdict": "MASTER_HOLST_PARTIALLY_BRIDGED",
    }


def test_verdicts():
    doc = baseline()
    assert classify(doc) == "VERIFIED"
    assert classify({**doc, "material_amendments": True}) == "AMENDED"
    assert classify({**doc, "decisive_other_contradiction": True}) == "REFUTED"
    corrected = {**doc, "physical_sign_verdict": "MASTER_HOLST_OBSTRUCTED"}
    assert classify(corrected) == "REFUTED"
    assert classify({**corrected, "sign_derivation_valid": False}) == "AMENDED"


def test_fail_closed():
    doc = baseline()
    for key in gate["FLAGS"]:
        assert classify({**doc, key: False}) == "INVALID_FAIL_CLOSED"
        assert classify({**doc, key: 1}) == "INVALID_FAIL_CLOSED"
    for key in gate["COUNTS"]:
        assert classify({**doc, key: True}) == "INVALID_FAIL_CLOSED"
        assert classify({**doc, key: doc[key] - 1}) == "INVALID_FAIL_CLOSED"
    assert classify({**doc, "paid_usd": 1}) == "INVALID_FAIL_CLOSED"
    assert classify({**doc, "paid_usd": False}) == "INVALID_FAIL_CLOSED"
    assert classify({**doc, "extra": 1}) == "INVALID_FAIL_CLOSED"
    assert classify({**doc, "physical_sign_verdict": "INVALID_FAIL_CLOSED"}) == "INVALID_FAIL_CLOSED"
