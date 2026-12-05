"""Final verification suite for Lane B8e Tasks E5 (Zero-Import 80d + Pure-Init Lean 4.36.0) & E6 (Figures, Handoff, Tamper)."""
from __future__ import annotations

import hashlib
import shutil
import sys
import tempfile
from pathlib import Path

import pytest

LANE_DIR = Path(__file__).resolve().parent
if str(LANE_DIR) not in sys.path:
    sys.path.insert(0, str(LANE_DIR))

from crosscheck_zero_import import (
    _load_pinned_file,
    _loads_strict_json,
    _run_80d_schur_checks,
    _run_independent_exact_bhsr_boundary_check,
    audit_zero_repo_imports,
    PIN_BHSR_GATE_REL,
    PIN_BHSR_GATE_REPO,
    PIN_BHSR_GATE_SHA,
    DEFAULT_SCRATCH_ROOT,
)
from figures_b8e import build_overview_figure
from lean_verify import resolve_lean_bin, run_lean_verification
from reproduce import (
    _check_frozen_d00,
    _check_pdf_arial_only,
    check_lane,
)
from verdict import dumps_strict_json, loads_strict_json


def test_e5a_zero_import_ast_and_80digit_crosscheck_artifact() -> None:
    ast_res = audit_zero_repo_imports(LANE_DIR / "crosscheck_zero_import.py")
    assert ast_res["zero_repo_import_verified"] is True
    assert ast_res["forbidden_repo_imports"] == []

    doc = loads_strict_json((LANE_DIR / "results" / "e5_zero_import_crosscheck.json").read_text(encoding="utf-8"))
    assert doc["e5a_summary"]["zero_repo_import_verified"] is True
    assert doc["e5a_summary"]["all_80digit_and_exact_fraction_crosschecks_passed"] is True

    r19 = doc["independent_80digit_r19_checks"]
    assert r19["xi_bbhl_80d_vs_b8d_60d_abs_err"] < 1e-55
    assert r19["r19_dw_stationarity_rel_80d"] < 1e-75
    assert r19["r19_noscale_bbhl_abs_err_80d"] < 1e-70
    assert r19["saxion_2nd_scalar_fd_80d_max_rel_err"] < 1e-10
    assert r19["axion_2nd_scalar_fd_80d_max_rel_err"] < 1e-10
    assert r19["ker_q_86source_O1_shift_max_rel_err_80d"] < 1e-70

    # Live replay of 80-digit Schur + exact-Fraction BHSR checks
    sch = _run_80d_schur_checks(dps=80)
    assert sch == doc["independent_80digit_schur_checks"]
    bhsr_raw = _load_pinned_file(PIN_BHSR_GATE_REL, PIN_BHSR_GATE_REPO, PIN_BHSR_GATE_SHA, DEFAULT_SCRATCH_ROOT)
    bhsr_gate = _loads_strict_json(bhsr_raw.decode("utf-8"), use_decimal=True)
    assert _run_independent_exact_bhsr_boundary_check(bhsr_gate) == doc["independent_exact_fraction_bhsr_checks"]


def test_e5b_pure_init_lean_436_live_and_mutations() -> None:
    lean_bin = resolve_lean_bin()
    assert lean_bin.is_file()

    committed_text = (LANE_DIR / "results" / "e5_lean_status.json").read_text(encoding="utf-8")
    recomputed = run_lean_verification(write_output=False)
    assert dumps_strict_json(recomputed) == committed_text

    assert recomputed["pure_init_zero_imports"] is True
    assert recomputed["zero_sorry_admit_axiom_native_decide"] is True
    assert recomputed["zero_warnings"] is True
    assert recomputed["theorem_count"] >= 24
    assert recomputed["classical_choice_count"] == 0
    assert recomputed["live_mutations_rejected"] >= 10
    assert recomputed["live_mutations_rejected"] == recomputed["live_mutations_tested"]


def test_e6_deterministic_figure_arial_fonts_and_reproduce_check() -> None:
    # 1. Bit-for-bit deterministic PNG & PDF check against committed artifacts
    png_before = hashlib.sha256((LANE_DIR / "figures" / "b8e_ks106_overview.png").read_bytes()).hexdigest()
    pdf_before = hashlib.sha256((LANE_DIR / "figures" / "b8e_ks106_overview.pdf").read_bytes()).hexdigest()
    rebuilt = build_overview_figure()
    assert rebuilt["png_sha256"] == png_before
    assert rebuilt["pdf_sha256"] == pdf_before

    # 2. Arial-only PDF font verification
    fonts = _check_pdf_arial_only(LANE_DIR / "figures" / "b8e_ks106_overview.pdf")
    assert fonts["arial_only_verified"] is True

    # 3. Full custody, reconciliation, and 100% live every-leaf tamper audit via reproduce.py
    summary = check_lane(lane_dir=LANE_DIR)
    assert summary["verdict"] == "OBSTRUCTED_WORLDSHEET_OR_PFAFFIAN_CONTROL"
    assert summary["gate_5_credit"] == "OPEN"
    assert summary["frozen_d00_verified"] is True
    assert summary["upstream_pins_verified"] == 10
    assert summary["zero_import_ast"] is True
    assert summary["hygiene"]["zero_banned_tokens"] is True
    assert summary["hygiene"]["zero_hardcoded_user_paths"] is True
    assert summary["exhaustive_leaf_tamper"]["rejection_rate_percent"] == 100.0
    assert summary["exhaustive_leaf_tamper"]["total_leaves_tested"] >= 80

    # 4. Variant A & Variant B live filesystem tamper controls in an isolated temp copy!
    with tempfile.TemporaryDirectory(prefix="b8e_tamper_copy_") as td:
        copy_root = Path(td) / "lane"
        shutil.copytree(LANE_DIR, copy_root, ignore=shutil.ignore_patterns("__pycache__", ".pytest_cache"))
        # Clean copy must pass!
        copy_res = check_lane(lane_dir=copy_root)
        assert copy_res["verdict"] == "OBSTRUCTED_WORLDSHEET_OR_PFAFFIAN_CONTROL"

        # Variant A: tamper wave25_handoff.json directly leaving results/ untouched -> MUST fail with handoff mismatch!
        hp = copy_root / "wave25_handoff.json"
        h_orig = hp.read_text(encoding="utf-8")
        hp.write_text(h_orig.replace('"OPEN"', '"SURVIVES_DAY0"', 1), encoding="utf-8")
        with pytest.raises(ValueError, match="wave25_handoff.json mismatch"):
            check_lane(lane_dir=copy_root)
        hp.write_text(h_orig, encoding="utf-8")

        # Variant B: tamper a committed result file leaving wave25_handoff.json untouched -> MUST fail digest/reconciliation!
        e2p = copy_root / "results" / "e2_worldsheet_vs_pfaffian_frontier.json"
        e2_orig = e2p.read_text(encoding="utf-8")
        e2p.write_text(e2_orig + " ", encoding="utf-8")
        with pytest.raises(ValueError):
            check_lane(lane_dir=copy_root)
        e2p.write_text(e2_orig, encoding="utf-8")

        # Variant C: tamper frozen D00 design_gate.json -> MUST fail frozen immutability check!
        dgp = copy_root / "design_gate.json"
        dg_orig = dgp.read_text(encoding="utf-8")
        dgp.write_text(dg_orig + " ", encoding="utf-8")
        with pytest.raises(ValueError, match="Frozen D00 immutability violation"):
            _check_frozen_d00(copy_root)
