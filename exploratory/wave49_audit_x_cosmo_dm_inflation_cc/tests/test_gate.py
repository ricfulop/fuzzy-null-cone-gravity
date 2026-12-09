"""Frozen Task-0 fail-closed tests for the W49-XCOSMO audit reducer."""
from __future__ import annotations

import json
import sys
from pathlib import Path

import pytest

LANE = Path(__file__).resolve().parents[1]
sys.dont_write_bytecode = True
if str(LANE) not in sys.path:
    sys.path.insert(0, str(LANE))

from verdict import AMEND_KEYS, AMENDED, CONFIRMED, REFUTE_KEYS, REFUTED, fired, verdict  # noqa: E402


def _design() -> dict:
    with open(LANE / "design_gate.json", encoding="utf-8") as fh:
        return json.load(fh)


def clean_refute() -> dict[str, bool]:
    return dict.fromkeys(sorted(REFUTE_KEYS), False)


def clean_amend() -> dict[str, bool]:
    return dict.fromkeys(sorted(AMEND_KEYS), False)


def test_frozen_label_order_and_key_sets() -> None:
    d = _design()
    assert d["labels_in_priority_order"] == ["REFUTED", "AMENDED", "CONFIRMED"]
    assert (REFUTED, AMENDED, CONFIRMED) == ("REFUTED", "AMENDED", "CONFIRMED")
    assert sorted(REFUTE_KEYS) == [
        "R1_custody_provenance_broken",
        "R2_w48_reducer_flips_under_F1",
        "R3_w48_reducer_flips_under_F2",
        "R4_w48_reducer_flips_under_F3",
        "R5_w48_reducer_flips_under_F123",
    ]
    assert len(AMEND_KEYS) == 13
    assert sorted(int(k.split("_")[0][1:]) for k in AMEND_KEYS) == list(range(1, 14))
    assert d["audit_target"]["commit"] == "4d4348c9099ea0f69ee87e654755492928d29268"
    assert d["audit_target"]["task0_freeze_commit"] == "75be76a02b3c238373fa60570850eae356fa1639"
    assert d["audit_target"]["frozen_label"] == "COSMO_DM_INFLATION_VIABLE_CC_OBSTRUCTED"
    assert d["baseline_main_sha"] == "9a33928b676bd7ec4837b9d476d052d52b399371"
    assert d["quarantined_commits"] == [
        "c3c4dca468a3024c2850e16d0cb2809dc2bc34e9",
        "a0a5f688fbb2e7f5059e872d5cf42876024236f8",
        "417c8bef2b3726c30a28f50eb7ae417347029945",
    ]
    assert d["forbidden_ancestors_of_audit_head"][:3] == d["quarantined_commits"]
    assert d["forbidden_ancestors_of_audit_head"][3] == "1f63a926e7cb3d70c21635b74ee96f8847aefbf9"
    assert all(len(s) == 40 for s in d["forbidden_ancestors_of_audit_head"])
    assert set(d["repair_sets"]) >= {"F0", "F1", "F2", "F3", "F123"}


def test_all_clear_is_confirmed() -> None:
    assert verdict(clean_refute(), clean_amend(), True) == CONFIRMED


@pytest.mark.parametrize("key", sorted(AMEND_KEYS))
def test_single_amend_trigger_gives_amended(key: str) -> None:
    a = clean_amend()
    a[key] = True
    assert verdict(clean_refute(), a, True) == AMENDED
    assert fired(a) == [key]


@pytest.mark.parametrize("key", sorted(REFUTE_KEYS))
def test_single_refute_trigger_gives_refuted(key: str) -> None:
    r = clean_refute()
    r[key] = True
    assert verdict(r, clean_amend(), True) == REFUTED
    a = dict.fromkeys(sorted(AMEND_KEYS), True)
    assert verdict(r, a, True) == REFUTED


def test_refute_dominates_amend() -> None:
    r = clean_refute()
    r["R2_w48_reducer_flips_under_F1"] = True
    a = clean_amend()
    a["A3_w261r2_scoring_invalid"] = True
    assert verdict(r, a, True) == REFUTED


def test_fail_closed_on_controls() -> None:
    with pytest.raises(ValueError, match="controls_resolved"):
        verdict(clean_refute(), clean_amend(), False)
    with pytest.raises(TypeError, match="strict bool"):
        verdict(clean_refute(), clean_amend(), 1)  # type: ignore[arg-type]


def test_fail_closed_on_malformed_maps() -> None:
    r = clean_refute()
    r[next(iter(sorted(REFUTE_KEYS)))] = 1  # type: ignore[assignment]
    with pytest.raises(TypeError, match="strict bool"):
        verdict(r, clean_amend(), True)
    r2 = clean_refute()
    r2.pop(next(iter(sorted(REFUTE_KEYS))))
    with pytest.raises(ValueError, match="frozen set"):
        verdict(r2, clean_amend(), True)
    a2 = clean_amend()
    a2["A99_extra"] = False
    with pytest.raises(ValueError, match="frozen set"):
        verdict(clean_refute(), a2, True)
    with pytest.raises(TypeError, match="mapping"):
        verdict([("x", True)], clean_amend(), True)  # type: ignore[arg-type]
    a3 = clean_amend()
    a3[next(iter(sorted(AMEND_KEYS)))] = None  # type: ignore[assignment]
    with pytest.raises(TypeError, match="strict bool"):
        verdict(clean_refute(), a3, True)
