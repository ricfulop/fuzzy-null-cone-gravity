"""Comprehensive verification suite for Wave 25 Lane B10 (K1..K5, Lean 4, AST zero-import, Arial PDF, hygiene)."""

from __future__ import annotations

import os
import shutil
import stat
import struct
import subprocess
import sys
import tempfile
from pathlib import Path

import pytest

LANE_DIR = Path(__file__).resolve().parent
if str(LANE_DIR) not in sys.path:
    sys.path.insert(0, str(LANE_DIR))

from b10_common import (
    D00_FROZEN_SHAS,
    GATE_PATH,
    TEST_GATE_PATH,
    VERDICT_PATH,
    resolve_lean_bin,
    sha256_file,
    strict_load_json,
    verify_upstream_pins,
)
from reproduce import check_banned_token_and_controls, check_every_leaf_tamper, check_k4a_ast_zero_import, run_check
from task_k5_figure_and_handoff import make_figure
from verdict import evaluate_b10_verdict


def test_d00_files_strictly_immutable() -> None:
    assert sha256_file(GATE_PATH) == D00_FROZEN_SHAS["design_gate.json"]
    assert sha256_file(VERDICT_PATH) == D00_FROZEN_SHAS["verdict.py"]
    assert sha256_file(TEST_GATE_PATH) == D00_FROZEN_SHAS["test_gate.py"]


def test_all_8_upstream_pins_verified() -> None:
    audit = verify_upstream_pins()
    assert audit["all_upstream_pins_verified"] is True
    assert audit["upstream_pins_count"] == 8


def test_k1_all_even_both_champions_and_exact_gv() -> None:
    k1 = strict_load_json(LANE_DIR / "results/k1_hkty_gv_pfv_racetracks.json")
    assert k1["k1_mirror_torsion_free"] is True
    assert k1["k1_gv_all_exact_integers"] is True
    assert k1["hkty_gv_audit"]["S12_bad_integrability_count"] == 0
    assert k1["hkty_gv_audit"]["S12_non_integer_gv_count"] == 0
    assert k1["hkty_gv_audit"]["S13_bad_integrability_count"] == 0
    assert k1["hkty_gv_audit"]["S13_non_integer_gv_count"] == 0
    assert k1["k1_weak_even_m_lp_complete_count"] >= 15
    assert k1["k1_weak_all_even_both_lp_complete_count"] >= 2
    assert k1["k1_all_even_both_covariant_dw_pass"] is True
    pae = k1["primary_all_even_both_champion"]
    assert pae["all_even_both"] is True and pae["Q_PFV"] == "36"
    assert pae["M"] == [8, 0, 6, -2] and pae["K_pub"] == [-6, 2, -2, 6]
    assert pae["five_shell_80dps"]["gs"] < 0.15
    assert pae["five_shell_80dps"]["covariant_DW"]["converged"] is True
    assert pae["five_shell_80dps"]["covariant_DW"]["gs"] < 0.15


def test_k2_smooth_k3_d152_and_square_free_primitivity() -> None:
    k2 = strict_load_json(LANE_DIR / "results/k2_smooth_k3_d152_lattice.json")
    assert k2["k2_unconditional_113_zero_flux_verified"] is True
    assert k2["unconditional_zero_flux_audit"]["total_O3_planes_verified"] == 62
    assert k2["unconditional_zero_flux_audit"]["rigid_e3_with_nonzero_h11_minus"] == []
    assert k2["d152_whitney_cox_ring"]["all_degrees_strictly_Sym_k_U_W"] is True
    assert k2["d152_whitney_cox_ring"]["all_26_bulk_o7_frozen_to_SO8"] is True
    lat = k2["d152_19_k3_e3_ambient_lattice"]
    assert lat["k3_e3_curves_count"] == 19
    assert lat["ambient_rank"] == 16 and lat["det"] == -15
    assert lat["snf_invariant_factors"] == [1] * 15 + [15]
    assert lat["abs_det_is_square_free"] is True
    assert lat["nonzero_isotropic_elements_count"] == 0
    assert lat["lambda_amb_strictly_primitive_in_H2_K3"] is True


def test_k3_r_star_farkas_and_226_sugra_50dps_fd() -> None:
    k3 = strict_load_json(LANE_DIR / "results/k3_kahler_farkas_sugra_226.json")
    assert k3["k3_full_113_R_star"] == "181/28"
    assert k3["k3_k3_disjoint_94_R_star"] == "1"
    assert k3["exact_farkas_stretched_cy3_walls"]["E_134_hirzebruch_F2"]["exact_tau_s_lower_bound_coeff_of_c_sq"] == "18"
    assert k3["exact_farkas_stretched_cy3_walls"]["universal_c_eq_1_bounds"]["all_even_champ_5shell_E134_log10_exp_min"] > 346.0
    for key in ("cy3_tip_all_even_champ", "cy3_slp_all_even_champ"):
        pt = k3["live_sugra_226_points"][key]
        assert pt["passes_bbhl_0p05_control"] is True
        assert pt["K_metric_spd"] is True
        assert pt["tachyon_count_m2_le_0_of_226"] == 0
        assert pt["mpmath_50dps_fd_audit"]["passes_1e_6_gate"] is True
        assert pt["mpmath_50dps_fd_audit"]["max_fd_relative_error_overall"] < 1e-18
    assert k3["k3_kahler_sugra_classification"] == "EXTREME_PFAFFIAN_HIERARCHY_OR_UNCONTROLLED_REGIME"
    assert k3["link3_full_pass_claimed"] is False and k3["link4_day0_pass_claimed"] is False


def test_k4a_zero_import_crosscheck_and_ast() -> None:
    assert check_k4a_ast_zero_import()["zero_local_or_peer_imports"] is True
    k4a = strict_load_json(LANE_DIR / "results/k4a_zero_import_crosscheck.json")
    assert k4a["all_crosschecks_passed"] is True
    assert k4a["k2_crosscheck"]["discriminant_Z15_size_checked"] == 15
    assert k4a["k2_crosscheck"]["nonzero_isotropic_count"] == 0
    assert k4a["k3_crosscheck"]["exact_E134_farkas_lb_18_verified"] is True


def test_k4b_lean_pure_init_and_mutants() -> None:
    k4b = strict_load_json(LANE_DIR / "results/k4b_lean_status.json")
    assert k4b["k4b_lean_pure_init_pass"] is True
    assert k4b["pure_init_zero_imports"] is True
    assert k4b["compile_returncode"] == 0 and k4b["compile_zero_warnings"] is True
    assert k4b["theorem_count"] >= 30
    assert k4b["uses_classical_choice"] is False
    assert k4b["mutants_killed"] == k4b["mutants_total"] >= 12


def test_k5_handoff_verdict_tamper_and_arial_pdf() -> None:
    handoff = strict_load_json(LANE_DIR / "wave25_handoff.json")
    ve = evaluate_b10_verdict(handoff["verdict_summary_inputs"])
    assert ve["valid"] is True and ve["verdict"] == "B10-ALL-EVEN-WEAK-PFV-FOUND-KAHLER-PFAFFIAN-WALL"
    assert check_every_leaf_tamper(handoff)["tamper_coverage_pct"] == 100.0
    pdf = LANE_DIR / "figures/b10_ks114_r20_audit.pdf"
    proc = subprocess.run(["pdffonts", str(pdf)], capture_output=True, text=True, check=True)
    lines = [ln for ln in proc.stdout.splitlines()[2:] if ln.strip()]
    assert len(lines) >= 1
    for ln in lines:
        assert "Arial" in ln.split()[0], f"Non-Arial font: {ln}"


def test_hygiene_and_reproduce_check() -> None:
    assert check_banned_token_and_controls()["clean"] is True
    assert run_check()["check_passed"] is True


def test_lean_version_enforcement_missing_and_wrong_version(monkeypatch: pytest.MonkeyPatch) -> None:
    monkeypatch.setenv("LEAN_BIN", "/nonexistent/path/to/lean")
    with pytest.raises(RuntimeError):
        resolve_lean_bin()

    bad_versions = [
        "Lean (version 4.99.0, fake)",
        "Lean (version 4.36.0-rc1, fake)",
        "Lean (version 4.36.0.1, fake)",
        "unparseable output without parens",
    ]
    with tempfile.TemporaryDirectory() as td:
        for idx, banner in enumerate(bad_versions):
            fake = Path(td) / f"lean_{idx}"
            fake.write_text(f"#!/bin/sh\necho '{banner}'\n", encoding="utf-8")
            fake.chmod(fake.stat().st_mode | stat.S_IXUSR)
            monkeypatch.setenv("LEAN_BIN", str(fake))
            with pytest.raises(RuntimeError, match="4.36.0"):
                resolve_lean_bin()

    monkeypatch.delenv("LEAN_BIN", raising=False)
    lean_bin, ver_str = resolve_lean_bin()
    assert Path(lean_bin).is_file()
    assert "(version 4.36.0," in ver_str


def test_zero_hardcoded_host_paths_and_all_files_raw_bytes_clean() -> None:
    res = check_banned_token_and_controls()
    assert res["clean"] is True and res["files_scanned"] >= 33
    forbidden_prefixes = ("/" + "Users" + "/", "/" + "var/folders" + "/")
    text_exts = {".py", ".json", ".md", ".tsv", ".lean", ".txt"}
    for p in sorted(LANE_DIR.rglob("*")):
        if p.is_file() and p.suffix in text_exts and "__pycache__" not in p.parts:
            txt = p.read_text(encoding="utf-8")
            for pref in forbidden_prefixes:
                assert pref not in txt, f"Hardcoded host path {pref!r} in {p}"


def test_hermetic_vendored_upstream_pins_and_tamper_rejection(monkeypatch: pytest.MonkeyPatch) -> None:
    monkeypatch.delenv("WAVE25_SCRATCH_ROOT", raising=False)
    audit = verify_upstream_pins()
    assert audit["pin_source"] == "vendored_inputs_upstream"
    assert audit["all_upstream_pins_verified"] is True
    assert audit["upstream_pins_count"] == 8

    # Mutating a single byte in a copy of inputs/upstream/ must fail closed!
    with tempfile.TemporaryDirectory() as td:
        tmp_up = Path(td) / "upstream"
        shutil.copytree(LANE_DIR / "inputs/upstream", tmp_up)
        target = tmp_up / "wave25-B8d-ks106-kahler-extcone-2026-12-05/wave25_handoff.json"
        target.write_bytes(target.read_bytes() + b" ")
        tampered = verify_upstream_pins(tmp_up)
        assert tampered["all_upstream_pins_verified"] is False
        assert tampered["pins"]["b8d_handoff"]["match"] is False


def _read_png_dpi(path: Path) -> tuple[float, float]:
    data = path.read_bytes()
    assert data[:8] == b"\x89PNG\r\n\x1a\n"
    pos = 8
    while pos + 8 <= len(data):
        length = struct.unpack(">I", data[pos : pos + 4])[0]
        ctype = data[pos + 4 : pos + 8]
        cdata = data[pos + 8 : pos + 8 + length]
        if ctype == b"pHYs":
            ppu_x, ppu_y, unit = struct.unpack(">IIB", cdata)
            assert unit == 1
            return ppu_x * 0.0254, ppu_y * 0.0254
        pos += 12 + length
    raise AssertionError(f"No pHYs DPI chunk found in {path}")


def test_figure_300dpi_and_two_run_byte_determinism() -> None:
    handoff = strict_load_json(LANE_DIR / "wave25_handoff.json")
    png_path = LANE_DIR / "figures/b10_ks114_r20_audit.png"
    dpi_x, dpi_y = _read_png_dpi(png_path)
    assert abs(dpi_x - 300.0) < 0.5 and abs(dpi_y - 300.0) < 0.5

    k1 = strict_load_json(LANE_DIR / "results/k1_hkty_gv_pfv_racetracks.json")
    k2 = strict_load_json(LANE_DIR / "results/k2_smooth_k3_d152_lattice.json")
    k3 = strict_load_json(LANE_DIR / "results/k3_kahler_farkas_sugra_226.json")
    with tempfile.TemporaryDirectory() as td:
        r1 = make_figure(k1, k2, k3, out_dir=Path(td) / "run1")
        r2 = make_figure(k1, k2, k3, out_dir=Path(td) / "run2")
        assert r1["png_sha256"] == r2["png_sha256"] == handoff["figure"]["png_sha256"]
        assert r1["pdf_sha256"] == r2["pdf_sha256"] == handoff["figure"]["pdf_sha256"]
