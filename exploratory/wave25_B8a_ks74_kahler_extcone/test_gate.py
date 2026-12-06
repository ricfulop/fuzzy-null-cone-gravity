"""Task-0 frozen gate verification tests for Wave 25 Lane B8a-KS74-Kahler-ExtCone."""

from __future__ import annotations

import json
import math
import re
import sys
from pathlib import Path
from typing import Any

import pytest

LANE_DIR = Path(__file__).resolve().parent
if str(LANE_DIR) not in sys.path:
    sys.path.insert(0, str(LANE_DIR))

import verdict as vmod

BANNED_TOKEN = chr(111) + chr(114) + chr(120)


def _strict_loads(text: str) -> Any:
    def _no_dups(pairs: list[tuple[str, Any]]) -> dict[str, Any]:
        out: dict[str, Any] = {}
        for k, v in pairs:
            if k in out:
                raise ValueError(f"Duplicate key: {k!r}")
            out[k] = v
        return out

    def _no_const(tok: str) -> None:
        raise ValueError(f"Non-RFC8259 constant: {tok!r}")

    def _finite_float(tok: str) -> float:
        val = float(tok)
        if not math.isfinite(val):
            raise ValueError(f"Non-finite float: {tok!r}")
        return val

    return json.loads(text, object_pairs_hook=_no_dups, parse_constant=_no_const, parse_float=_finite_float)


def test_design_gate_schema_and_six_upstream_pins() -> None:
    gate = _strict_loads((LANE_DIR / "design_gate.json").read_text(encoding="utf-8"))
    assert gate["lane"] == "B8a-KS74-Kahler-ExtCone"
    assert gate["compute_budget"]["remote_spend_usd"] == 0.0
    assert gate["compute_budget"]["tracked_runs_allowed"] == 0
    assert gate["link3_full_pass_claimed"] is False
    assert gate["link4_gate5_claimed"] is False
    assert set(gate["probes"].keys()) == set(vmod.REQUIRED_PROBES)
    assert tuple(gate["verdict_classes"]) == vmod.VERDICT_CLASSES
    assert len(gate["pinned_upstream_blobs"]) == 6
    for name, info in gate["pinned_upstream_blobs"].items():
        assert len(info["commit"]) == 40, name
        assert len(info["sha256"]) == 64, name
        assert isinstance(info["bytes"], int) and info["bytes"] > 0, name
    assert len(gate["target_champions_and_fans"]) == 3
    for ch in gate["target_champions_and_fans"]:
        assert len(ch["primal_fan_sha256"]) == 64
    assert len(gate["positive_control_chambers"]) == 1
    assert len(gate["positive_control_chambers"][0]["primal_fan_sha256"]) == 64


def test_all_five_verdict_classes_reachable_by_single_flips() -> None:
    base_grades = {p: "VERIFIED_PASS" for p in vmod.REQUIRED_PROBES}
    base_flags = {
        "pins_and_quarantine_ok": True,
        "aligned_interior_chamber_found": True,
        "stretched_curve_control_met": True,
        "extcone_exhaustively_obstructed": False,
    }
    r1 = vmod.compute_verdict(base_grades, base_flags)
    assert r1["verdict"] == "EXTCONE_STRETCHED_ALIGNED_CHAMBER_CERTIFIED"

    # Single flip: stretched_curve_control_met -> False
    f2 = dict(base_flags, stretched_curve_control_met=False)
    r2 = vmod.compute_verdict(base_grades, f2)
    assert r2["verdict"] == "EXTCONE_ALIGNED_UNSTRETCHED_ONLY"

    # Single flip from f2: aligned_interior_chamber_found -> False
    f3 = dict(f2, aligned_interior_chamber_found=False)
    r3 = vmod.compute_verdict(base_grades, f3)
    assert r3["verdict"] == "SINGLE_FRST_OBSTRUCTED_EXTCONE_PARTIAL_OR_OPEN"

    # Scoped exhaustive obstruction
    g4 = dict(base_grades, K2="OBSTRUCTED_SCOPED", K3="OBSTRUCTED_SCOPED")
    f4 = dict(f3, extcone_exhaustively_obstructed=True)
    r4 = vmod.compute_verdict(g4, f4)
    assert r4["verdict"] == "OBSTRUCTED_SCOPED_KAHLER_ALIGNMENT"

    # Single flip: K5 -> OPEN (or pins_and_quarantine_ok -> False) -> INCOMPLETE
    r5a = vmod.compute_verdict(dict(base_grades, K5="OPEN"), base_flags)
    assert r5a["verdict"] == "INCOMPLETE"
    r5b = vmod.compute_verdict(base_grades, dict(base_flags, pins_and_quarantine_ok=False))
    assert r5b["verdict"] == "INCOMPLETE"


def test_strict_type_and_consistency_guards() -> None:
    grades = {p: "VERIFIED_PASS" for p in vmod.REQUIRED_PROBES}
    flags = {
        "pins_and_quarantine_ok": True,
        "aligned_interior_chamber_found": False,
        "stretched_curve_control_met": False,
        "extcone_exhaustively_obstructed": False,
    }
    with pytest.raises(TypeError):
        vmod.compute_verdict(grades, dict(flags, pins_and_quarantine_ok=1))
    with pytest.raises(ValueError):
        vmod.compute_verdict(dict(grades, K2="BOGUS"), flags)
    with pytest.raises(ValueError):
        vmod.compute_verdict(grades, dict(flags, stretched_curve_control_met=True))
    with pytest.raises(ValueError):
        vmod.compute_verdict(
            grades,
            dict(flags, aligned_interior_chamber_found=True, extcone_exhaustively_obstructed=True),
        )


def test_anti_overclaim_flags_always_false() -> None:
    grades = {p: "VERIFIED_PASS" for p in vmod.REQUIRED_PROBES}
    flags = {
        "pins_and_quarantine_ok": True,
        "aligned_interior_chamber_found": True,
        "stretched_curve_control_met": True,
        "extcone_exhaustively_obstructed": False,
    }
    res = vmod.compute_verdict(grades, flags)
    assert res["link3_full_pass_claimed"] is False
    assert res["link4_gate5_claimed"] is False


def test_gate_files_hygiene_no_banned_tokens_control_bytes_or_secrets() -> None:
    secret_re = re.compile(
        "(" + "laun" + r"ch\.json" + "|" + "BEGIN RSA" + r" PRIVATE KEY|api_key\s*=\s*['\"][A-Za-z0-9])",
        re.IGNORECASE,
    )
    for fname in ("design_gate.json", "verdict.py", "test_gate.py", "decisions.tsv"):
        raw = (LANE_DIR / fname).read_bytes()
        bad_ctrl = [b for b in raw if b < 32 and b not in (9, 10, 13)]
        assert not bad_ctrl, f"Control bytes in {fname}"
        txt = raw.decode("utf-8")
        assert BANNED_TOKEN not in txt.lower(), f"Banned token in {fname}"
        assert not secret_re.search(txt), f"Secret/metadata hit in {fname}"


def test_decisions_tsv_has_d00_freeze() -> None:
    lines = [ln for ln in (LANE_DIR / "decisions.tsv").read_text(encoding="utf-8").splitlines() if ln.strip()]
    assert len(lines) >= 2
    assert lines[0] == "decision_id\tdate_utc\tstatus\tsummary"
    assert lines[1].startswith("D00\t")
