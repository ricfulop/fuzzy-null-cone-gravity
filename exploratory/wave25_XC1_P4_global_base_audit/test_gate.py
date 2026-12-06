"""Pre-registration tests for Wave 25 X-C1-P4/P5 design_gate.json and verdict.py."""
from __future__ import annotations

import copy
import json
from pathlib import Path
import re
import shutil

import pytest

import verdict

LANE_DIR = Path(__file__).resolve().parent


@pytest.fixture(scope="session", autouse=True)
def cleanup_bytecode():
    yield
    for pycache in LANE_DIR.rglob("__pycache__"):
        if pycache.is_dir():
            shutil.rmtree(pycache)
    for pyc in LANE_DIR.rglob("*.pyc"):
        if pyc.is_file():
            pyc.unlink()


def test_gate_strict_rfc8259_json():
    gate, digest = verdict.load_gate()
    assert len(digest) == 64
    required = {
        "schema_version",
        "track",
        "lane",
        "role",
        "model_family_pairing",
        "core_link",
        "baseline_commit",
        "quarantine_excluded",
        "disjoint_split",
        "pinned_targets",
        "primary_sources",
        "probes",
        "overall_verdicts",
        "compute_caps",
    }
    assert required.issubset(set(gate.keys()))
    assert gate["lane"] == "X-C1-P4/P5"
    assert len(gate["probes"]) == 6
    pinned = gate["pinned_targets"]["pinned_files_sha256"]
    assert len(pinned) == 5
    for sha in pinned.values():
        assert re.fullmatch(r"[0-9a-f]{64}", sha)
    assert gate["compute_caps"]["remote_spend_usd"] == 0


def test_verdict_reachability_all_four_classes():
    gate, _ = verdict.load_gate()
    cases = verdict.synthetic_reachability_cases()
    seen = set()
    for name, case in cases.items():
        out = verdict.compute_verdict(case["grades"], gate=gate)
        assert out["verdict"] == case["expected"], f"{name} mismatch"
        seen.add(out["verdict"])
    assert seen == set(gate["overall_verdicts"])


def test_single_probe_flip_mutations():
    gate, _ = verdict.load_gate()
    base = dict(verdict.synthetic_reachability_cases()["AUDIT_VERIFIED_PASS"]["grades"])
    assert verdict.compute_verdict(base, gate=gate)["verdict"] == "AUDIT_VERIFIED_PASS"

    mut_b1_fail = dict(base)
    mut_b1_fail["B1_blowup_ring_and_normal_bundle"] = "FAIL"
    assert verdict.compute_verdict(mut_b1_fail, gate=gate)["verdict"] == "AUDIT_OBSTRUCTED_SCOPED"

    mut_b1_corr = dict(base)
    mut_b1_corr["B1_blowup_ring_and_normal_bundle"] = "CORRECTION_NEEDED"
    assert verdict.compute_verdict(mut_b1_corr, gate=gate)["verdict"] == "AUDIT_VERIFIED_WITH_CORRECTIONS"

    for probe in (
        "B2_base_loci_and_restriction_surjectivity",
        "B3_global_flatness_and_singularities",
        "B4_p4b_yukawa_incidence",
        "B5_p5_g4_flux_and_tadpole",
    ):
        mut_obs = dict(base)
        mut_obs[probe] = "OBSTRUCTED_SCOPED"
        assert verdict.compute_verdict(mut_obs, gate=gate)["verdict"] == "AUDIT_OBSTRUCTED_SCOPED"

        mut_corr = dict(base)
        mut_corr[probe] = "CORRECTION_NEEDED"
        assert verdict.compute_verdict(mut_corr, gate=gate)["verdict"] == "AUDIT_VERIFIED_WITH_CORRECTIONS"

    mut_b5_open = dict(base)
    mut_b5_open["B5_p5_g4_flux_and_tadpole"] = "OPEN"
    assert verdict.compute_verdict(mut_b5_open, gate=gate)["verdict"] == "AUDIT_VERIFIED_WITH_CORRECTIONS"

    mut_b6_fail = dict(base)
    mut_b6_fail["B6_lean_certificates"] = "FAIL"
    assert verdict.compute_verdict(mut_b6_fail, gate=gate)["verdict"] == "AUDIT_INCOMPLETE"

    for probe in gate["probes"]:
        mut_inc = dict(base)
        mut_inc[probe] = "INCOMPLETE"
        assert verdict.compute_verdict(mut_inc, gate=gate)["verdict"] == "AUDIT_INCOMPLETE"


def test_invalid_grade_and_nan_rejection(tmp_path):
    gate, _ = verdict.load_gate()
    base = dict(verdict.synthetic_reachability_cases()["AUDIT_VERIFIED_PASS"]["grades"])

    missing = dict(base)
    missing.pop("B1_blowup_ring_and_normal_bundle")
    with pytest.raises(ValueError):
        verdict.validate_grades(missing, gate)

    extra = dict(base)
    extra["B7_extra"] = "VERIFIED_PASS"
    with pytest.raises(ValueError):
        verdict.validate_grades(extra, gate)

    bad_enum = dict(base)
    bad_enum["B3_global_flatness_and_singularities"] = "BOGUS"
    with pytest.raises(ValueError):
        verdict.validate_grades(bad_enum, gate)

    nan_file = tmp_path / "bad_gate.json"
    nan_file.write_text('{"x": NaN}\n', encoding="utf-8")
    with pytest.raises(ValueError):
        verdict.load_gate(nan_file)


def test_decisions_tsv_no_duplicates():
    lines = (LANE_DIR / "decisions.tsv").read_text(encoding="utf-8").splitlines()
    assert len(lines) >= 2
    assert lines[0].split("\t") == ["id", "date", "category", "decision", "rationale"]
    ids = []
    for row in lines[1:]:
        cols = row.split("\t")
        assert len(cols) == 5
        assert all(col.strip() for col in cols)
        ids.append(cols[0])
    assert len(ids) == len(set(ids))


def test_hygiene_no_banned_token_no_control_bytes():
    banned = (chr(111) + chr(114) + chr(120)).encode("ascii")
    allowed_ctrl = {9, 10}
    binary_magic = {
        ".png": b"\x89PNG\r\n\x1a\n",
        ".pdf": b"%PDF-",
    }
    for path in sorted(LANE_DIR.rglob("*")):
        if not path.is_file():
            continue
        raw = path.read_bytes()
        magic = binary_magic.get(path.suffix.lower())
        if magic is not None:
            assert raw.startswith(magic), f"Invalid binary header in {path.name}"
            continue
        assert banned not in raw.lower(), f"Banned token found in {path.name}"
        for b in raw:
            assert not ((b < 32 and b not in allowed_ctrl) or b == 127), (
                f"Control byte 0x{b:02x} in {path.name}"
            )


def test_gate_digest_sensitivity_mutation(tmp_path):
    gate, orig_digest = verdict.load_gate()
    mutated = copy.deepcopy(gate)
    old_sha = mutated["pinned_targets"]["pinned_files_sha256"]["p4_results.json"]
    flipped_char = "0" if old_sha[0] != "0" else "1"
    mutated["pinned_targets"]["pinned_files_sha256"]["p4_results.json"] = flipped_char + old_sha[1:]
    mut_path = tmp_path / "design_gate.json"
    mut_path.write_text(
        json.dumps(mutated, indent=2, allow_nan=False) + "\n", encoding="utf-8"
    )
    _, mut_digest = verdict.load_gate(mut_path)
    assert mut_digest != orig_digest
