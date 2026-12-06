"""Frozen gate, reachability, contradiction, and hygiene test suite for Wave 25 X-A1-Ex2-BetaG2."""
from __future__ import annotations

import copy
import json
import subprocess
from pathlib import Path

import pytest

from verdict import REQUIRED_RAYS, VALID_OVERALL, compute_verdict, grade_repaired_ray

HERE = Path(__file__).resolve().parent
REPO_ROOT = HERE.parent.parent
BANNED_TOKEN = chr(111) + chr(114) + chr(120)
SKIP_BINARY_EXTS = {".png", ".pdf", ".jpg", ".jpeg", ".gif", ".ico", ".olean", ".ilean"}


def _strict_json_load(path: Path) -> object:
    def _reject_const(c: str) -> None:
        raise ValueError(f"Non-RFC-8259 constant: {c}")

    def _no_dup_pairs(pairs: list[tuple[str, object]]) -> dict[str, object]:
        out: dict[str, object] = {}
        for k, v in pairs:
            if k in out:
                raise ValueError(f"Duplicate JSON key: {k!r}")
            out[k] = v
        return out

    return json.loads(
        path.read_text(encoding="utf-8"),
        parse_constant=_reject_const,
        object_pairs_hook=_no_dup_pairs,
    )


def _passing_ray() -> dict[str, bool]:
    return {
        "certified_negative_witness": False,
        "exact_psi2_eq_mu1": True,
        "exact_psi4_eq_0": True,
        "strictly_beats_hmrv_c1": True,
        "rlow_ig1_certified": True,
        "rlow_ig2_certified": True,
        "t2_ig1_certified": True,
        "t2_ig2_certified": True,
        "t3_ig1_certified": True,
        "t3_ig2_certified": True,
    }


def _sample_passing_payload() -> dict:
    return {
        "e1_table2_audit": {
            "all_5_sign_flip_refuted": True,
            "all_5_psi4_rounding_nonzero": True,
            "all_5_psi2_ne_mu1": True,
            "pi_direct_finite_l_neg_witness_after_sign_psi4_fix": True,
            "three_rays_neg_minusP2_at_x1": True,
            "two_rays_l2_x1_ig2_negative": True,
            "ray_7pi8_cinf_negative_witness": True,
        },
        "e2_repaired_rays": {r: _passing_ray() for r in REQUIRED_RAYS},
        "e2_t4_spotchecks": {
            "spotcheck_count": 25,
            "all_spotchecks_above_certified_lb": True,
        },
        "e3_g3_sm": {
            "pins_verified": True,
            "sm_inside_all_5_rays_both_hadronic_endpoints": True,
            "species_bound_N_SM_certified_finite": True,
            "pi_ray_sharper_than_ex1_by_gt_2p4x": True,
            "outward_rounded_ir_cutoffs_pass_H0_over_me": True,
        },
        "e4_lean": {
            "returncode": 0,
            "warnings": 0,
            "sorry_count": 0,
            "native_decide_count": 0,
            "theorem_count": 20,
            "mutations_total": 8,
            "mutations_rejected": 8,
            "used_axioms": ["Classical.choice", "Quot.sound", "propext"],
            "imports": ["Init"],
        },
        "provenance": {"clean_ancestry_no_quarantine": True},
        "figures": {
            "fig1_png_pdf_exist": True,
            "fig2_png_pdf_exist": True,
            "all_arial_only_pass": True,
        },
    }


def test_design_gate_strict_rfc8259_and_schema() -> None:
    gate = _strict_json_load(HERE / "design_gate.json")
    assert isinstance(gate, dict)
    assert gate["frozen"] is True
    assert tuple(gate["preregistered_rays"]) == REQUIRED_RAYS
    assert tuple(gate["verdict_classes"]) == VALID_OVERALL
    assert gate["scope_disclosure"]["link1_pass_claimed"] is False
    assert gate["scope_disclosure"]["full_gravitational_consistency_claimed"] is False
    assert gate["budget"]["remote_spend_usd"] == 0
    assert gate["budget"]["tracked_compute_runs"] == 0


def test_all_four_verdict_classes_reachable() -> None:
    seen = set()

    # 1. EX2_UNCONDITIONAL_CERTIFIED_G3_PASS
    p1 = _sample_passing_payload()
    v1 = compute_verdict(p1)
    assert v1["overall_verdict"] == "EX2_UNCONDITIONAL_CERTIFIED_G3_PASS"
    assert v1["certified_ray_count"] == 5
    seen.add(v1["overall_verdict"])

    # 2. EX2_PARTIAL_CERTIFIED_ONLY (drop t3_ig2 on one ray)
    p2 = _sample_passing_payload()
    p2["e2_repaired_rays"]["3pi/4"]["t3_ig2_certified"] = False
    v2 = compute_verdict(p2)
    assert v2["overall_verdict"] == "EX2_PARTIAL_CERTIFIED_ONLY"
    assert v2["certified_ray_count"] == 4
    seen.add(v2["overall_verdict"])

    # 3. EX2_AUDIT_ONLY_NO_REPAIR (all repaired rays fail exact_psi2_eq_mu1)
    p3 = _sample_passing_payload()
    for r in REQUIRED_RAYS:
        p3["e2_repaired_rays"][r]["exact_psi2_eq_mu1"] = False
    v3 = compute_verdict(p3)
    assert v3["overall_verdict"] == "EX2_AUDIT_ONLY_NO_REPAIR"
    assert v3["certified_ray_count"] == 0
    seen.add(v3["overall_verdict"])

    # 4. AUDIT_INCOMPLETE (Lean theorem count below threshold)
    p4 = _sample_passing_payload()
    p4["e4_lean"]["theorem_count"] = 19
    v4 = compute_verdict(p4)
    assert v4["overall_verdict"] == "AUDIT_INCOMPLETE"
    seen.add(v4["overall_verdict"])

    assert seen == set(VALID_OVERALL)


def test_single_mutations_fail_closed_and_contradictions_raise() -> None:
    base = _sample_passing_payload()
    assert compute_verdict(base)["overall_verdict"] == "EX2_UNCONDITIONAL_CERTIFIED_G3_PASS"

    # Drop one E1 forensic witness -> AUDIT_INCOMPLETE
    m1 = copy.deepcopy(base)
    m1["e1_table2_audit"]["ray_7pi8_cinf_negative_witness"] = False
    assert compute_verdict(m1)["overall_verdict"] == "AUDIT_INCOMPLETE"

    # Drop G3 SM species check -> EX2_PARTIAL_CERTIFIED_ONLY (no G3 PASS credit!)
    m2 = copy.deepcopy(base)
    m2["e3_g3_sm"]["species_bound_N_SM_certified_finite"] = False
    assert compute_verdict(m2)["overall_verdict"] == "EX2_PARTIAL_CERTIFIED_ONLY"

    # Extra Lean axiom -> AUDIT_INCOMPLETE
    m3 = copy.deepcopy(base)
    m3["e4_lean"]["used_axioms"].append("Lean.ofReduceBool")
    assert compute_verdict(m3)["overall_verdict"] == "AUDIT_INCOMPLETE"

    # Non-Arial figure -> AUDIT_INCOMPLETE
    m4 = copy.deepcopy(base)
    m4["figures"]["all_arial_only_pass"] = False
    assert compute_verdict(m4)["overall_verdict"] == "AUDIT_INCOMPLETE"

    # Contradictory ray flags raise ValueError
    m5 = _passing_ray()
    m5["certified_negative_witness"] = True
    with pytest.raises(ValueError, match="Contradictory"):
        grade_repaired_ray(m5, "pi/2")

    # Non-bool injection raises ValueError (no int/bool aliasing)
    m6 = _passing_ray()
    m6["exact_psi2_eq_mu1"] = 1  # type: ignore[assignment]
    with pytest.raises(ValueError, match="Expected bool"):
        grade_repaired_ray(m6, "pi/2")


def test_calcite_2750_e4_metadata_mutations_all_rejected() -> None:
    """All 7 pre-code E4 reducer mutations flagged by @calcite #2750 (+ bool T4 count) fail closed!"""
    base = _sample_passing_payload()
    assert compute_verdict(base)["overall_verdict"] == "EX2_UNCONDITIONAL_CERTIFIED_G3_PASS"

    mutations = [
        ("bool_returncode", lambda p: p["e4_lean"].__setitem__("returncode", False)),
        ("bool_warnings", lambda p: p["e4_lean"].__setitem__("warnings", False)),
        ("bool_native_decide", lambda p: p["e4_lean"].__setitem__("native_decide_count", False)),
        ("float_sorry_count", lambda p: p["e4_lean"].__setitem__("sorry_count", 0.0)),
        ("float_mutations_rejected", lambda p: p["e4_lean"].__setitem__("mutations_rejected", 8.0)),
        ("omitted_used_axioms", lambda p: p["e4_lean"].pop("used_axioms")),
        ("mathlib_import", lambda p: p["e4_lean"].__setitem__("imports", ["Mathlib"])),
        ("mixed_mathlib_import", lambda p: p["e4_lean"].__setitem__("imports", ["Init", "Mathlib"])),
        ("dup_init_import_calcite_3538", lambda p: p["e4_lean"].__setitem__("imports", ["Init", "Init"])),
        ("dup_used_axiom", lambda p: p["e4_lean"].__setitem__("used_axioms", ["propext", "propext"])),
        ("omitted_imports", lambda p: p["e4_lean"].pop("imports")),
        ("empty_imports", lambda p: p["e4_lean"].__setitem__("imports", [])),
    ]
    for label, fn in mutations:
        mut = copy.deepcopy(base)
        fn(mut)
        v = compute_verdict(mut)
        assert v["overall_verdict"] == "AUDIT_INCOMPLETE", f"Mutation {label} was not rejected: {v}"
        assert v["e4_lean_pass"] is False, f"Mutation {label} left e4_lean_pass True"

    # Also verify bool T4 spotcheck_count cannot slip through isinstance(..., int):
    mut_t4 = copy.deepcopy(base)
    mut_t4["e2_t4_spotchecks"]["spotcheck_count"] = True
    assert compute_verdict(mut_t4)["e2_t4_spotchecks_pass"] is False
    assert compute_verdict(mut_t4)["overall_verdict"] == "EX2_PARTIAL_CERTIFIED_ONLY"


def test_decisions_tsv_no_duplicates() -> None:
    lines = [
        ln.strip()
        for ln in (HERE / "decisions.tsv").read_text(encoding="utf-8").splitlines()
        if ln.strip()
    ]
    assert lines[0].startswith("decision_id\t")
    ids = [ln.split("\t")[0] for ln in lines[1:]]
    assert len(ids) == len(set(ids)), f"Duplicate decision IDs: {ids}"


def test_hygiene_no_control_bytes_or_banned_token() -> None:
    for path in sorted(HERE.rglob("*")):
        if path.is_dir():
            assert "__pycache__" not in path.parts, f"Bytecode dir found: {path}"
            continue
        assert BANNED_TOKEN not in path.name.lower(), f"Banned token in filename: {path}"
        if path.suffix.lower() in SKIP_BINARY_EXTS:
            continue
        raw = path.read_bytes()
        for b in raw:
            if b < 32 and b not in (9, 10, 13):
                raise AssertionError(f"Control byte {b} in {path}")
        text = raw.decode("utf-8")
        assert BANNED_TOKEN not in text.lower(), f"Banned token in {path}"
        if path.suffix == ".json":
            _strict_json_load(path)


def test_clean_ancestry_and_quarantine_non_ancestry() -> None:
    if not (REPO_ROOT / ".git").exists():
        # .git-less scratch mirror copy: verify recorded provenance block in wave25_handoff.json
        handoff = _strict_json_load(HERE / "wave25_handoff.json")
        assert isinstance(handoff, dict)
        assert handoff["ancestry"]["clean_ancestry_no_quarantine"] is True
        return
    rc_base = subprocess.run(
        ["git", "merge-base", "--is-ancestor", "70cee3ff0e9cae87dcb0ec10fb41b28bdef731ca", "HEAD"],
        cwd=str(REPO_ROOT),
        check=False,
    ).returncode
    assert rc_base == 0, "HEAD must descend from 70cee3f"
    for bad in ("c3c4dca", "a0a5f68", "417c8be"):
        rc = subprocess.run(
            ["git", "merge-base", "--is-ancestor", bad, "HEAD"],
            cwd=str(REPO_ROOT),
            check=False,
        ).returncode
        assert rc == 1, f"Quarantined commit {bad} must not be ancestor of HEAD"
