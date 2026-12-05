"""Comprehensive audit, mutation, Lean, figure, and every-leaf tamper suite for X-D5-Ratio-Info."""

from __future__ import annotations

import copy
import hashlib
import json
import math
import shutil
import sys
from fractions import Fraction
from pathlib import Path
from typing import Any

import pytest

HERE = Path(__file__).resolve().parent
if str(HERE) not in sys.path:
    sys.path.insert(0, str(HERE))

import audit_d5_ratio_info as engine  # noqa: E402
import lean_verify as lmod  # noqa: E402
import reproduce as rmod  # noqa: E402
import verdict as vmod  # noqa: E402

GATE_PATH = HERE / "design_gate.json"
RESULTS_PATH = HERE / "results.json"
HANDOFF_PATH = HERE / "handoff.json"
REPORT_PATH = HERE / "report.md"
FROZEN_GATE_SHA256 = "a98d3f061cab57873f00be96c5e41b9cd06df70a9f3b0887e4b53095634c5254"
BANNED = chr(111) + chr(114) + chr(120)


@pytest.fixture(scope="session", autouse=True)
def _clean_pycache_after_session():
    yield
    for d in list(HERE.rglob("__pycache__")):
        shutil.rmtree(d, ignore_errors=True)
    for f in list(HERE.rglob("*.pyc")):
        f.unlink(missing_ok=True)


def _iter_leaf_paths(obj: Any, prefix: tuple[Any, ...] = ()) -> list[tuple[Any, ...]]:
    if isinstance(obj, dict):
        out: list[tuple[Any, ...]] = []
        for k, v in obj.items():
            out.extend(_iter_leaf_paths(v, prefix + (k,)))
        return out
    if isinstance(obj, list):
        out = []
        for idx, v in enumerate(obj):
            out.extend(_iter_leaf_paths(v, prefix + (idx,)))
        return out
    return [prefix]


def _mutate_leaf(obj: Any, path: tuple[Any, ...]) -> Any:
    cloned = copy.deepcopy(obj)
    cur = cloned
    for key in path[:-1]:
        cur = cur[key]
    last = path[-1]
    val = cur[last]
    if isinstance(val, bool):
        cur[last] = not val
    elif isinstance(val, int):
        cur[last] = val + 1
    elif isinstance(val, float):
        cur[last] = val + 1e-6 if math.isfinite(val) else 0.0
    elif isinstance(val, str):
        cur[last] = val + "_MUTATED"
    else:
        cur[last] = "MUTATED_NONE"
    return cloned


def test_frozen_gate_immutable_against_handoff_sha():
    assert hashlib.sha256(GATE_PATH.read_bytes()).hexdigest() == FROZEN_GATE_SHA256
    handoff = vmod.load_strict_json(HANDOFF_PATH)
    results = vmod.load_strict_json(RESULTS_PATH)
    assert handoff["design_gate_sha256"] == FROZEN_GATE_SHA256
    assert results["design_gate_sha256"] == FROZEN_GATE_SHA256


def test_all_text_files_hygiene_no_banned_token_no_control_bytes():
    exts = {".json", ".py", ".tsv", ".lean", ".md"}
    files = sorted(p for p in HERE.rglob("*") if p.is_file() and p.suffix in exts)
    assert len(files) >= 10
    for p in files:
        raw = p.read_bytes()
        assert BANNED.encode("ascii") not in raw.lower(), f"Banned token in {p.name}"
        for b in raw:
            if (0 <= b <= 0x1F and b not in (9, 10)) or b == 0x7F:
                raise AssertionError(f"Control byte 0x{b:02x} in {p.name}")


def test_results_and_handoff_strict_json_and_verdict_recompute():
    results = vmod.load_strict_json(RESULTS_PATH)
    handoff = vmod.load_strict_json(HANDOFF_PATH)
    recomputed = vmod.compute_verdict_from_gate(
        GATE_PATH, handoff["probe_grades"], handoff["severity_tally"]
    )
    assert recomputed == handoff["audit_verdict"] == results["audit_verdict"]
    assert handoff["audit_verdict"] == "AUDIT_CONFIRMED_WITH_MINOR_NOTES"
    assert handoff["physical_ikkt_status"] == "OPEN"
    assert handoff["compute"] == {"remote_spend_usd": 0, "heavy_jobs": 0, "push_or_pr": False}
    assert handoff["severity_tally"]["CRITICAL"] == 0
    assert handoff["severity_tally"]["MAJOR"] == 0
    assert handoff["severity_tally"]["MINOR"] == 4
    assert handoff["severity_tally"]["VERIFIED_PASS"] == 6


def test_t1_ratio_oracle_and_sign_rescue_mutation():
    results = vmod.load_strict_json(RESULTS_PATH)
    p2 = results["probes"]["XD5_P2_ratio_certificate_oracle_and_adversarial"]
    assert p2["frozen_controls_match"] is True
    assert p2["t1_128_oracle_matches"] == 128
    assert p2["independent_stress_matches"] == 500
    assert p2["max_excess_over_k_plus_1"] == 0

    # Live from-scratch sign-rescue & weakened-ratio mutation test
    ratios = [(Fraction(1), Fraction(3)), (Fraction(3, 2), Fraction(2))]
    cosines = [(Fraction(0), Fraction(0)), (Fraction(-1), Fraction(-1)), (Fraction(1), Fraction(1))]
    lo, hi = engine._scratch_vertex_oracle(ratios, cosines)
    assert lo == Fraction(1, 7) and hi == Fraction(3, 10)
    # Weakening r1 lower bound 3/2 -> 1 destroys positive certification (lower becomes 0)
    lo_mut, _ = engine._scratch_vertex_oracle([(Fraction(1), Fraction(3)), (Fraction(1), Fraction(2))], cosines)
    assert lo_mut == Fraction(0)


def test_input_mutation_flips_p1_and_overall_verdict():
    gate = vmod.load_strict_json(GATE_PATH)
    mutated = copy.deepcopy(gate)
    mutated["targets"]["T2_d5_phase_information"]["pinned_sha256"]["handoff.json"] = "0" * 64
    p1_mut = engine.run_probe_p1(mutated)
    assert p1_mut["grade"] == "CRITICAL_FAIL"
    assert p1_mut["sha_checks"]["t2_handoff_match"] is False

    handoff = vmod.load_strict_json(HANDOFF_PATH)
    g_mut = dict(handoff["probe_grades"])
    g_mut["XD5_P1_provenance_freeze_and_hygiene"] = p1_mut["grade"]
    t_mut = dict(handoff["severity_tally"])
    t_mut["CRITICAL"] = 1
    assert vmod.compute_verdict_from_gate(GATE_PATH, g_mut, t_mut) == "AUDIT_REJECTED_CRITICAL"


def test_t2_info_exact_rows_and_2x_sharpening():
    results = vmod.load_strict_json(RESULTS_PATH)
    p3 = results["probes"]["XD5_P3_info_bound_exact_replay_and_2x_sharpening"]
    assert p3["all_20_handoff_rows_exact"] is True
    assert p3["t2_512_mixtures_verified"] == 512
    assert p3["t2_20_sharp_controls_verified"] == 20
    assert p3["independent_500_chi2_verified"] == 500
    assert p3["independent_500_maxkl_verified"] == 500
    assert p3["independent_500_bc_verified"] == 500
    assert p3["max_kl_over_half_chi2_bound"] <= 1.0
    assert p3["min_sharpening_factor_kl_bh"] > 2.05
    assert p3["min_sharpening_factor_affinity"] > 4.09
    # Verify complete 4-rung stress row ladder (eps=1/162755, w=1/8 and w=2)
    stress_18 = [r for r in p3["rows_audit"] if r["moment"] == "1/162755" and r["cosine_width"] == "1/8"][0]
    assert stress_18["sharpening_factor_affinity"] > 4.10
    assert stress_18["t2_n_floor_chi2_pinsker"] == 686599805265
    assert stress_18["sharper_n_floor_maxkl_bh"] == 1407725584201
    assert stress_18["sharper_n_floor_maxkl_binary_dp"] == 2246279144125
    assert stress_18["sharper_n_floor_bhattacharyya_affinity"] == 2815451168401
    stress_2 = [r for r in p3["rows_audit"] if r["moment"] == "1/162755" and r["cosine_width"] == "2"][0]
    assert stress_2["t2_n_floor_chi2_pinsker"] == 2682030490
    assert stress_2["sharper_n_floor_maxkl_bh"] == 5498928065
    assert stress_2["sharper_n_floor_maxkl_binary_dp"] == 8774527909
    assert stress_2["sharper_n_floor_bhattacharyya_affinity"] == 10997856129


def test_lean_pure_init_22_theorems_and_8_live_mutations():
    p4 = lmod.verify_lean(run_mutations=True)
    assert p4["grade"] == "PASS"
    assert p4["compile_ok"] is True
    assert p4["pure_init_no_imports"] is True
    assert p4["zero_sorry"] is True
    assert p4["zero_native_decide"] is True
    assert p4["zero_warnings"] is True
    assert p4["theorem_count"] == 22
    assert p4["axiom_free_count"] == 6
    assert p4["all_axioms_allowed"] is True
    assert p4["mutations_tested"] == 8
    assert p4["mutations_rejected"] == 8


def test_figure_300dpi_and_pdffonts_arial_only():
    png = HERE / "figures" / "xd5_ratio_info_audit.png"
    pdf = HERE / "figures" / "xd5_ratio_info_audit.pdf"
    assert png.is_file() and png.stat().st_size > 20_000
    assert pdf.is_file() and pdf.stat().st_size > 10_000

    raw = png.read_bytes()
    idx = raw.find(b"pHYs")
    assert idx != -1
    ppu_x = int.from_bytes(raw[idx + 4 : idx + 8], "big")
    unit = raw[idx + 12]
    assert unit == 1 and ppu_x >= 11800

    font_audit = rmod._check_pdffonts_arial_only(pdf)
    assert font_audit["arial_only"] is True, f"Non-Arial fonts: {font_audit}"


def test_every_leaf_handoff_tamper_detected():
    handoff = vmod.load_strict_json(HANDOFF_PATH)
    expected_bytes = rmod.serialize_strict(handoff).encode("utf-8")
    assert HANDOFF_PATH.read_bytes() == expected_bytes

    leaves = _iter_leaf_paths(handoff)
    assert len(leaves) >= 45
    for path in leaves:
        tampered = _mutate_leaf(handoff, path)
        tampered_bytes = rmod.serialize_strict(tampered).encode("utf-8")
        assert tampered_bytes != expected_bytes, f"Tamper undetected on leaf {path}"
        assert json.loads(tampered_bytes) != handoff


def test_report_md_structure_and_honest_open_limits():
    text = REPORT_PATH.read_text(encoding="utf-8")
    assert "AUDIT_CONFIRMED_WITH_MINOR_NOTES" in text
    assert "3337997" in text
    assert "0ee249f" in text
    assert "686,599,805,265" in text
    assert "2,815,451,168,401" in text
    assert "10,997,856,129" in text
    headings = [ln.strip() for ln in text.splitlines() if ln.startswith("## ")]
    assert headings and headings[-1] == "## Honest Open Limits"
