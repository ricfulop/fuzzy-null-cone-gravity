"""Frozen verdict rules. Only literal booleans satisfy predicates."""

EXPECTED = {
    "scope_ok": True,
    "core_counterexample": False,
    "custody_ok": True,
    "live_replay_ok": True,
    "s1_optical_ok": True,
    "high_spin_ok": True,
    "analyticity_pv_regge_ok": True,
    "wilson_and_ceiling_ok": True,
    "deliverables_ok": True,
}


def classify(evidence):
    if evidence.get("scope_ok") is False or evidence.get("core_counterexample") is True:
        return "REFUTED"
    if any(evidence.get(key) is not expected for key, expected in EXPECTED.items()):
        return "AMENDED"
    return "VERIFIED_PASS"
