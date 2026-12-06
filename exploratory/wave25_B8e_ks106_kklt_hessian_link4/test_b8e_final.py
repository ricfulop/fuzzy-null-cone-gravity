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
from PIL import Image
from figures_b8e import build_overview_figure
from lean_verify import _probe_lean_version, resolve_lean_bin, run_lean_verification
from reproduce import (
    _check_frozen_d00,
    _check_pdf_arial_only,
    check_lane,
    derive_physical_gates_from_artifacts,
)
from verdict import REQUIRED_TASKS, dumps_strict_json, loads_strict_json, reduce_b8e_verdict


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


def test_e5b_lean_version_guard_negative_controls(monkeypatch: pytest.MonkeyPatch, tmp_path: Path) -> None:
    """Enforce #10003/#10184 whole-token Lean == 4.36.0 guard on both PATH and LEAN_BIN."""
    empty_home = tmp_path / "empty_home"
    empty_home.mkdir()
    monkeypatch.setattr(Path, "home", classmethod(lambda cls: empty_home))
    monkeypatch.delenv("LEAN_BIN", raising=False)

    # 1. Missing Lean everywhere -> RuntimeError
    monkeypatch.setenv("PATH", str(tmp_path / "no_bin"))
    with pytest.raises(RuntimeError):
        resolve_lean_bin()

    def _make_stub(name: str, body: str) -> Path:
        d = tmp_path / name
        d.mkdir(exist_ok=True)
        p = d / "lean"
        p.write_text("#!/bin/sh\n" + body + "\n", encoding="utf-8")
        p.chmod(0o755)
        return p

    # 2. Bad outputs & wrong versions rejected on BOTH PATH and LEAN_BIN
    bad_cases = [
        ("empty_out", "exit 0"),
        ("garbage_out", "echo 'not lean at all'"),
        ("nonzero_rc", "echo 'Lean (version 4.36.0)' >&2; exit 1"),
        ("v_4_99_0", "echo 'Lean (version 4.99.0, arm64-apple-darwin24.6.0, Release)'"),
        ("v_4_36_0_rc1", "echo 'Lean (version 4.36.0-rc1, arm64-apple-darwin24.6.0, Release)'"),
        ("v_4_36_0_1", "echo 'Lean (version 4.36.0.1, arm64-apple-darwin24.6.0, Release)'"),
    ]
    for label, body in bad_cases:
        stub = _make_stub(label, body)
        monkeypatch.delenv("LEAN_BIN", raising=False)
        monkeypatch.setenv("PATH", str(stub.parent))
        with pytest.raises(RuntimeError):
            resolve_lean_bin()

        monkeypatch.setenv("LEAN_BIN", str(stub))
        with pytest.raises(RuntimeError):
            resolve_lean_bin()

    # 3. Valid exact whole-token 4.36.0 formats accepted (with and without trailing comma)
    for label, line in (
        ("ok_comma", "Lean (version 4.36.0, arm64-apple-darwin24.6.0, Release)"),
        ("ok_paren", "Lean (version 4.36.0)"),
    ):
        stub = _make_stub(label, f"echo '{line}'")
        assert _probe_lean_version(stub) == line
        monkeypatch.setenv("LEAN_BIN", str(stub))
        assert resolve_lean_bin() == stub


def test_e6_deterministic_figure_arial_fonts_and_reproduce_check() -> None:
    # 1. Two-run bit-for-bit deterministic PNG & PDF check against committed artifacts + 300-DPI check
    png_path = LANE_DIR / "figures" / "b8e_ks106_overview.png"
    pdf_path = LANE_DIR / "figures" / "b8e_ks106_overview.pdf"
    png_before = hashlib.sha256(png_path.read_bytes()).hexdigest()
    pdf_before = hashlib.sha256(pdf_path.read_bytes()).hexdigest()
    rebuilt_1 = build_overview_figure()
    rebuilt_2 = build_overview_figure()
    assert rebuilt_1["png_sha256"] == rebuilt_2["png_sha256"] == png_before
    assert rebuilt_1["pdf_sha256"] == rebuilt_2["pdf_sha256"] == pdf_before
    with Image.open(png_path) as im:
        dpi = im.info.get("dpi")
        assert dpi is not None and round(dpi[0]) == 300 and round(dpi[1]) == 300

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
        dgp.write_text(dg_orig, encoding="utf-8")

        # Variant D: tamper hermetic vendored upstream file -> MUST fail closed!
        v_pin = copy_root / "inputs" / "upstream" / "wave25-B8d-ks106-kahler-extcone-2026-12-05" / "wave25_handoff.json"
        v_orig = v_pin.read_bytes()
        v_pin.write_bytes(v_orig + b" ")
        with pytest.raises(ValueError, match="Pin byte length mismatch"):
            check_lane(lane_dir=copy_root, scratch_root=copy_root / "inputs" / "upstream")
        v_pin.write_bytes(v_orig)

        # Variant E: tamper amendment_01.json -> MUST fail handoff digest reconciliation!
        ap = copy_root / "amendment_01.json"
        a_orig = ap.read_text(encoding="utf-8")
        ap.write_text(a_orig + " ", encoding="utf-8")
        with pytest.raises(ValueError):
            check_lane(lane_dir=copy_root, scratch_root=copy_root / "inputs" / "upstream")
        ap.write_text(a_orig, encoding="utf-8")

        # Variant F: tamper amendment_02.json -> MUST fail frozen trust-root verification!
        a2p = copy_root / "amendment_02.json"
        a2_orig = a2p.read_text(encoding="utf-8")
        a2p.write_text(a2_orig + " ", encoding="utf-8")
        with pytest.raises(ValueError, match="Trusted production governance amendment SHA-256 mismatch"):
            check_lane(lane_dir=copy_root, scratch_root=copy_root / "inputs" / "upstream")
        a2p.write_text(a2_orig, encoding="utf-8")


def test_e6_reproduce_link4_gate_wiring_no_masking() -> None:
    """Close @cipher #11419/#11465 & @torus #11448/#11459: reproduce.py MUST wire both Link-4 flags from E4."""
    tasks = {t: "COMPLETED" for t in REQUIRED_TASKS}
    base_e1 = {"e1_summary": {"e1_b8d_intake_and_farkas_nogo_verified": True}}
    base_e2 = {
        "e2_summary": {
            "e2_bbhl_metric_and_pareto_frontier_verified": True,
            "b8e_controlled_worldsheet_and_pfaffian_vacuum_available": True,
        }
    }
    base_e3 = {
        "e3_summary": {
            "physical_controlled_vacuum_found": True,
            "coupled_218x218_d7_position_schur_certified_for_physical_vacuum": True,
        }
    }
    base_b8c = {"chamber_verdicts_preview": {"KS_106_4_17": {"alpha_prime_gv_control_certified": True}}}

    # 1. Exclusion flag propagates unmasked -> BULK_105MOD_KKLT_CERTIFIED_LINK4_EXCLUDED
    e4_excl = {
        "physical_candidate_link4_gate_reduction": {
            "physics_gates": {
                "link4_any_mode_or_corridor_excluded": True,
                "link4_all_105_modes_and_corridors_survives_day0": False,
            }
        }
    }
    g_excl = derive_physical_gates_from_artifacts(base_e1, base_e2, base_e3, e4_excl, base_b8c)
    assert g_excl["link4_any_mode_or_corridor_excluded"] is True
    assert g_excl["link4_all_105_modes_and_corridors_survives_day0"] is False
    assert reduce_b8e_verdict(tasks, g_excl)["verdict"] == "BULK_105MOD_KKLT_CERTIFIED_LINK4_EXCLUDED"

    # 2. Survival flag propagates unmasked -> FULL_C1_C2_LINK4_SURVIVES_DAY0
    e4_surv = {
        "physical_candidate_link4_gate_reduction": {
            "physics_gates": {
                "link4_any_mode_or_corridor_excluded": False,
                "link4_all_105_modes_and_corridors_survives_day0": True,
            }
        }
    }
    g_surv = derive_physical_gates_from_artifacts(base_e1, base_e2, base_e3, e4_surv, base_b8c)
    assert g_surv["link4_any_mode_or_corridor_excluded"] is False
    assert g_surv["link4_all_105_modes_and_corridors_survives_day0"] is True
    assert reduce_b8e_verdict(tasks, g_surv)["verdict"] == "FULL_C1_C2_LINK4_SURVIVES_DAY0"


def test_e6_hermetic_vendoring_and_live_scratch_amendment_01() -> None:
    hermetic_dir = LANE_DIR / "inputs" / "upstream"
    assert hermetic_dir.is_dir()
    res_herm = check_lane(lane_dir=LANE_DIR, scratch_root=hermetic_dir)
    assert res_herm["upstream_pins_verified"] == 10

    live_scratch = Path.home() / ".local" / "share" / "openresearch" / "files" / "scratch-db17dab4"
    if (live_scratch / "wave25-B8d-ks106-kahler-extcone-2026-12-05" / "wave25_handoff.json").is_file():
        res_live = check_lane(lane_dir=LANE_DIR, scratch_root=live_scratch)
        assert res_live["handoff_sha256"] == res_herm["handoff_sha256"]
        assert res_live["upstream_pins_verified"] == 10
