"""Task 0 gate, pinned-input integrity, verdict reachability, and hygiene tests for Wave 25 B6b."""

from __future__ import annotations

import hashlib
import json
import pathlib
import sys

import pytest

ROOT = pathlib.Path(__file__).resolve().parents[1]
if str(ROOT) not in sys.path:
    sys.path.insert(0, str(ROOT))

from verdict import VALID_OVERALL_VERDICTS, compute_verdict  # noqa: E402


def _no_dup_pairs(pairs: list[tuple[str, object]]) -> dict:
    out: dict = {}
    for k, v in pairs:
        if k in out:
            raise ValueError(f"Duplicate JSON key: {k!r}")
        out[k] = v
    return out


def _strict_load(path: pathlib.Path) -> dict:
    return json.loads(
        path.read_text(encoding="utf-8"),
        object_pairs_hook=_no_dup_pairs,
        parse_constant=lambda c: (_ for _ in ()).throw(ValueError(c)),
    )


def test_design_gate_frozen_and_pinned_inputs() -> None:
    gate = _strict_load(ROOT / "design_gate.json")
    assert gate["status"] == "FROZEN_BEFORE_RUN"
    assert gate["lane"] == "wave25_B6b_torsion_free_gv"
    assert len(gate["targets"]) == 4
    total_pfvs = sum(int(t["expected_pfv_count"]) for t in gate["targets"])
    assert total_pfvs == 100
    for info in gate["pinned_inputs"].values():
        p = ROOT / info["path"]
        assert p.is_file(), f"Missing pinned input {p}"
        assert hashlib.sha256(p.read_bytes()).hexdigest() == info["sha256"]


def test_verdict_all_five_classes_reachable_and_strict_types() -> None:
    base = {
        "lean_pass": True,
        "pins_ok": True,
        "benchmarks_ok": True,
        "total_pfvs_evaluated": 100,
        "bad_integrability_count": 0,
        "non_integer_gv_count": 0,
        "exact_hkty_weak_gs_small_w0_count": 17,
        "lp_complete_pass_count": 12,
        "multi_shell_stable_pass_count": 12,
    }
    cases = [
        {**base, "lean_pass": False},
        {**base, "total_pfvs_evaluated": 0},
        {**base, "exact_hkty_weak_gs_small_w0_count": 0, "lp_complete_pass_count": 0, "multi_shell_stable_pass_count": 0},
        {**base, "lp_complete_pass_count": 0},
        base,
    ]
    seen = {compute_verdict(c)["overall_verdict"] for c in cases}
    assert seen == set(VALID_OVERALL_VERDICTS)

    # Reject bad integrability or non-integer GV
    assert compute_verdict({**base, "bad_integrability_count": 1})["overall_verdict"] == "B6B-FAIL"
    assert compute_verdict({**base, "non_integer_gv_count": 1})["overall_verdict"] == "B6B-FAIL"
    assert compute_verdict({**base, "benchmarks_ok": False})["overall_verdict"] == "B6B-FAIL"

    with pytest.raises(TypeError):
        compute_verdict({**base, "lean_pass": 1})
    with pytest.raises(TypeError):
        compute_verdict({**base, "benchmarks_ok": "true"})
    with pytest.raises(ValueError):
        compute_verdict({**base, "total_pfvs_evaluated": True})


def test_zero_banned_tokens_or_control_bytes() -> None:
    banned = chr(111) + chr(114) + chr(120)
    for path in sorted(ROOT.rglob("*")):
        if not path.is_file() or "__pycache__" in path.parts:
            continue
        assert banned not in path.name.lower(), f"Banned token in filename {path}"
        if path.suffix.lower() in (".png", ".pdf", ".gz", ".pyc"):
            continue
        text = path.read_text(encoding="utf-8")
        assert banned not in text.lower(), f"Banned token in {path}"
        for idx, ch in enumerate(text):
            code = ord(ch)
            if code < 32 and ch not in ("\n", "\r", "\t"):
                raise AssertionError(f"Control byte 0x{code:02x} at {path}:{idx}")
