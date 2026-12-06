"""Strict pytest suite for X25-A-HMRV cross-family audit (0 warnings, mutation + tamper tests)."""
from __future__ import annotations

import copy
import hashlib
import json
import pathlib
import subprocess
from fractions import Fraction as Fr

import mpmath as mp
import pytest

from audit_verify import (
    HANDOFF_PATH,
    REPO_ROOT,
    VERDICT_CLASSES,
    _build_hankel_cache,
    _iv_frac,
    cinf_exact_hankel_iv,
    derive_verdict,
)
from lean_verify import ALLOWED_AXIOMS, EXPECTED_THEOREMS, OUT_JSON as LEAN_JSON
from make_figures import check_pdf_fonts_arial_only
from reproduce import check_hygiene

HERE = pathlib.Path(__file__).resolve().parent


def _validate_handoff_schema(doc: dict) -> None:
    """Strict validator over every top-level handoff field (used by tamper test)."""
    required_keys = {
        "schema",
        "audit_id",
        "auditor_handle",
        "auditor_model_family",
        "design_gate_sha256",
        "verdict",
        "severity_counts",
        "findings",
        "provenance_and_replays",
        "exact_algebra",
        "three_way_and_troughs",
        "interval_certifications",
        "finite_spin_witnesses",
        "lean_certificate",
    }
    if set(doc.keys()) != required_keys:
        raise ValueError(f"Key mismatch: {set(doc.keys()) ^ required_keys}")
    if doc["schema"] != "wave25_X_A1_hmrv_audit_handoff_v1":
        raise ValueError("Invalid schema")
    if doc["audit_id"] != "X25-A-HMRV":
        raise ValueError("Invalid audit_id")
    if doc["auditor_handle"] != "argon":
        raise ValueError("Invalid auditor_handle")
    if doc["auditor_model_family"] != "gemini-4-neon-xhigh":
        raise ValueError("Invalid auditor_model_family")
    gate_sha = hashlib.sha256((HERE / "design_gate.json").read_bytes()).hexdigest()
    if doc["design_gate_sha256"] != gate_sha:
        raise ValueError("design_gate_sha256 mismatch")
    recomputed = derive_verdict(doc["findings"])
    if doc["verdict"] != recomputed["verdict"]:
        raise ValueError("verdict mismatch with findings")
    if doc["severity_counts"] != recomputed["counts"]:
        raise ValueError("severity_counts mismatch with findings")
    if not isinstance(doc["findings"], list) or len(doc["findings"]) < 10:
        raise ValueError("findings malformed")
    prov = doc["provenance_and_replays"]
    if not isinstance(prov, dict) or set(prov.keys()) != {
        "cipher_g1_tail",
        "swift_pyrite_hmrv_source",
        "swift_pyrite_lean_g0",
    }:
        raise ValueError("provenance_and_replays malformed")
    alg = doc["exact_algebra"]
    if not isinstance(alg, dict) or alg.get("eq343_matches_eq348") is not True:
        raise ValueError("exact_algebra malformed")
    tw = doc["three_way_and_troughs"]
    if not isinstance(tw, dict) or tw.get("negative_trough_count") != 5:
        raise ValueError("three_way_and_troughs malformed")
    ivc = doc["interval_certifications"]
    if (
        not isinstance(ivc, dict)
        or not ivc.get("negative_witness_28_0033", {}).get("certified_strictly_negative")
    ):
        raise ValueError("interval_certifications malformed")
    fin = doc["finite_spin_witnesses"]
    if not isinstance(fin, dict) or not any(
        r.get("strictly_negative") for r in fin.get("even_spin_Ig1", [])
    ):
        raise ValueError("finite_spin_witnesses malformed")
    lean = doc["lean_certificate"]
    if not isinstance(lean, dict) or lean.get("status") != "PASS" or lean.get("theorem_count") != 12:
        raise ValueError("lean_certificate malformed")


def test_provenance_and_quarantine():
    head = subprocess.run(
        ["git", "rev-parse", "HEAD"], cwd=REPO_ROOT, capture_output=True, text=True, check=True
    ).stdout.strip()
    assert subprocess.run(
        ["git", "merge-base", "--is-ancestor", "70cee3f", head], cwd=REPO_ROOT, check=False
    ).returncode == 0
    for bad in ("c3c4dca", "a0a5f68", "417c8be"):
        assert subprocess.run(
            ["git", "merge-base", "--is-ancestor", bad, head], cwd=REPO_ROOT, check=False
        ).returncode == 1

    handoff = json.loads(HANDOFF_PATH.read_text(encoding="utf-8"))
    for tid, row in handoff["provenance_and_replays"].items():
        assert row["based_on_70cee3f"] is True, tid
        assert row["quarantine_clear"] is True, tid
    assert handoff["provenance_and_replays"]["swift_pyrite_hmrv_source"]["pytest_rc"] == 0
    assert handoff["provenance_and_replays"]["swift_pyrite_hmrv_source"]["lean_rc"] == 0
    assert handoff["provenance_and_replays"]["swift_pyrite_lean_g0"]["pytest_rc"] == 0
    assert handoff["provenance_and_replays"]["swift_pyrite_lean_g0"]["lean_rc"] == 0
    assert handoff["provenance_and_replays"]["swift_pyrite_lean_g0"]["mirror_byte_identical"] is True


def test_three_way_aliasing_and_c13_correction():
    handoff = json.loads(HANDOFF_PATH.read_text(encoding="utf-8"))
    tw = handoff["three_way_and_troughs"]
    three = tw["three_way_60digit_at_308_6165"]
    assert three["max_diff_1_2"] < 1e-55
    assert three["max_diff_1_3"] < 1e-55
    assert three["b3_cinf"] < -1.35e-4

    negs = tw["negative_troughs_at_28_0033"]
    assert len(negs) == 5
    assert [r["k"] for r in negs] == [47, 48, 49, 50, 51]
    # Every single negative trough is aliased to positive on the step-0.25 grid
    for row in negs:
        assert row["b3_cinf_at_28_0033"] < 0.0
        assert row["grid_b3_cinf_at_28_0033"] > 0.0

    gt = tw["global_threshold"]
    assert gt["k"] == 49
    assert 308.616 < gt["b_star"] < 308.617
    assert 0.00331446 < gt["delta_star"] < 0.00331447
    assert gt["b3_cinf_28_0033_at_b_star"] < -1.35e-4
    assert gt["b3_cinf_28_01_at_b_star"] > 0.06

    # Check exact 3-term asymptotic accuracy vs 32.1% slip in tail_spotcheck.py
    alg = handoff["exact_algebra"]
    assert 0.30 < alg["tail_spotcheck_c13_rel_error"] < 0.35
    for row in tw["asymptotic_residual_checks"]:
        assert row["rel_err_3term"] < 2.0e-7


def test_rigorous_interval_and_finite_spin_witnesses():
    handoff = json.loads(HANDOFF_PATH.read_text(encoding="utf-8"))
    ivc = handoff["interval_certifications"]
    assert ivc["negative_witness_28_0033"]["certified_strictly_negative"] is True
    assert ivc["negative_witness_28_0033"]["cinf_hi"] < 0.0
    assert ivc["negative_witness_28_00331446"]["certified_strictly_negative"] is True
    assert ivc["negative_witness_28_00331446"]["cinf_hi"] < 0.0

    certs = {r["c1_exact"]: r for r in ivc["global_positive_certifications"]}
    assert certs["2800331447/100000000"]["certified_positive_all_b"] is True
    assert certs["2801/100"]["certified_positive_all_b"] is True
    assert certs["2801/100"]["hankel_boxes_10_to_Btail"] == 0

    # Live mutation check on mpmath.iv witness: 28.0033 -> negative, 28.01 -> positive at b*
    mp.mp.dps = 40
    mp.iv.dps = 30
    cache = _build_hankel_cache()
    b_wit = _iv_frac(3086165, 10000)
    v_neg = cinf_exact_hankel_iv(Fr(280033, 10000), b_wit, cache, K=10)
    v_pos = cinf_exact_hankel_iv(Fr(2801, 100), b_wit, cache, K=10)
    assert float(v_neg.b) < 0.0
    assert float(v_pos.a) > 0.0

    # Concrete finite-spin negative witnesses at c1 = 28.0033 (m > M)
    fin = handoff["finite_spin_witnesses"]
    assert fin["quadrature_sanity_error_on_Cinf"] < 1e-24
    even_map = {r["l"]: r for r in fin["even_spin_Ig1"]}
    odd_map = {r["l"]: r for r in fin["odd_spin_Ig2"]}
    assert even_map[40000]["strictly_negative"] is False
    assert even_map[50000]["strictly_negative"] is True and even_map[50000]["m_over_M"] > 300.0
    assert even_map[100000]["strictly_negative"] is True
    assert odd_map[40001]["strictly_negative"] is False
    assert odd_map[50001]["strictly_negative"] is True and odd_map[50001]["m_over_M"] > 300.0
    assert odd_map[100001]["strictly_negative"] is True


def test_dynamic_verdict_reachability_and_mutations():
    cases = [
        ([], "CONFIRMED"),
        ([{"severity": "VERIFIED_PASS"}], "CONFIRMED"),
        ([{"severity": "MINOR"}], "CONFIRMED-WITH-MINOR-NOTES"),
        ([{"severity": "MAJOR"}, {"severity": "MINOR"}], "AMENDED-WITH-MAJOR-CORRECTIONS"),
        ([{"severity": "CRITICAL"}, {"severity": "MAJOR"}], "AMENDED-WITH-CRITICAL-CORRECTIONS"),
    ]
    reached = set()
    for rows, expected in cases:
        out = derive_verdict(rows)
        assert out["verdict"] == expected
        reached.add(out["verdict"])
    assert reached == set(VERDICT_CLASSES)

    with pytest.raises(ValueError):
        derive_verdict([{"severity": "BOGUS"}])

    # Mutating actual handoff findings flips the verdict dynamically
    handoff = json.loads(HANDOFF_PATH.read_text(encoding="utf-8"))
    no_crit = [f for f in handoff["findings"] if f["severity"] != "CRITICAL"]
    assert derive_verdict(no_crit)["verdict"] == "AMENDED-WITH-MAJOR-CORRECTIONS"
    no_crit_maj = [f for f in no_crit if f["severity"] != "MAJOR"]
    assert derive_verdict(no_crit_maj)["verdict"] == "CONFIRMED-WITH-MINOR-NOTES"


def test_lean_certificate_and_mutations():
    st = json.loads(LEAN_JSON.read_text(encoding="utf-8"))
    assert st["status"] == "PASS"
    assert st["pure_init_only"] is True
    assert st["warnings_count"] == 0
    assert st["theorem_count"] == len(EXPECTED_THEOREMS) == 12
    assert set(st["axioms_union"]).issubset(ALLOWED_AXIOMS)
    assert st["mutations_tested"] == 4
    assert st["mutations_rejected"] == 4
    assert all(m["rejected"] for m in st["mutations"])


def test_figures_arial_only():
    png = HERE / "figures" / "hmrv_cinf_aliasing_and_threshold.png"
    pdf = HERE / "figures" / "hmrv_cinf_aliasing_and_threshold.pdf"
    assert png.exists() and png.stat().st_size > 20_000
    assert pdf.exists() and pdf.stat().st_size > 10_000
    fonts = check_pdf_fonts_arial_only(pdf)
    assert len(fonts) >= 1 and all("Arial" in f for f in fonts)


def test_every_field_handoff_tamper_and_hygiene():
    check_hygiene(HERE)
    handoff = json.loads(HANDOFF_PATH.read_text(encoding="utf-8"))
    _validate_handoff_schema(handoff)

    # Every top-level field tamper must be rejected
    tamper_values = {
        "schema": "wrong_schema",
        "audit_id": "WRONG",
        "auditor_handle": "wrong",
        "auditor_model_family": "wrong",
        "design_gate_sha256": "0" * 64,
        "verdict": "CONFIRMED",
        "severity_counts": {"CRITICAL": 0, "MAJOR": 0, "MINOR": 0, "VERIFIED_PASS": 0, "OPEN": 0},
        "findings": [],
        "provenance_and_replays": {},
        "exact_algebra": {"eq343_matches_eq348": False},
        "three_way_and_troughs": {"negative_trough_count": 0},
        "interval_certifications": {"negative_witness_28_0033": {"certified_strictly_negative": False}},
        "finite_spin_witnesses": {"even_spin_Ig1": []},
        "lean_certificate": {"status": "FAIL", "theorem_count": 0},
    }
    assert set(tamper_values.keys()) == set(handoff.keys())
    for key, bad_val in tamper_values.items():
        mutated = copy.deepcopy(handoff)
        mutated[key] = bad_val
        with pytest.raises(ValueError, match="."):
            _validate_handoff_schema(mutated)
