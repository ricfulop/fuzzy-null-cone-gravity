"""Comprehensive verification test suite for Track D9(b)."""

from __future__ import annotations

import hashlib
import json
from pathlib import Path
import struct
import subprocess
import sys

import pytest
import reproduce
import verdict

HERE = Path(__file__).resolve().parent
BANNED_TOK = chr(111) + chr(114) + chr(120)


def _sha256(path: Path) -> str:
    return hashlib.sha256(path.read_bytes()).hexdigest()


def _strict_load_json(path: Path) -> dict:
    def _no_dups(pairs: list[tuple[str, object]]) -> dict:
        out = {}
        for k, v in pairs:
            if k in out:
                raise ValueError(f"Duplicate JSON key: {k}")
            out[k] = v
        return out

    def _reject_const(tok: str) -> object:
        raise ValueError(f"Non-RFC8259 constant: {tok}")

    return json.loads(
        path.read_text(encoding="utf-8"),
        object_pairs_hook=_no_dups,
        parse_constant=_reject_const,
    )


def test_frozen_d00_hashes_unchanged() -> None:
    for fn, want in reproduce.FROZEN_D00_SHA256.items():
        assert _sha256(HERE / fn) == want


def test_strict_json_and_text_hygiene() -> None:
    json_files = list(HERE.rglob("*.json"))
    assert len(json_files) >= 3
    for jf in json_files:
        _strict_load_json(jf)

    text_exts = {".py", ".json", ".lean", ".tsv", ".md"}
    for path in sorted(HERE.rglob("*")):
        if not path.is_file() or path.suffix not in text_exts or "__pycache__" in path.parts:
            continue
        raw = path.read_bytes()
        for idx, byte in enumerate(raw):
            assert not (byte < 32 and byte not in (9, 10, 13)), f"Control byte 0x{byte:02x} in {path}:{idx}"
        txt = raw.decode("utf-8")
        assert BANNED_TOK not in txt.lower(), f"Banned token in {path}"


def test_results_and_handoff_gates() -> None:
    res = _strict_load_json(HERE / "results" / "d9b_results.json")
    handoff = _strict_load_json(HERE / "wave25_handoff.json")
    assert res["remote_spend_usd"] == 0.0
    assert handoff["remote_spend_usd"] == 0.0
    assert res["evaluation"] == verdict.evaluate(res["measured"])
    assert handoff["verdict"] == verdict.VERDICT_OBSTRUCTED
    assert all(g == verdict.PASS for g in handoff["gates"].values())

    m = res["measured"]
    assert m["R0"]["iwasawa_rigidity_unique_tau_one"] is True
    assert m["R0"]["table11_k0_control"]["total_weighted_ratio"] == "-1/17"
    assert m["R1"]["sympy_pairwise_6of6_exact"] is True
    assert m["R1"]["sympy_eighth_factorization_exact"] is True
    assert m["R1"]["factorizable_scan_count"] == 9216
    assert m["R1"]["factorizable_violations"] == 0
    assert m["R1"]["bfgs_min_q0"] >= -0.125 - 1e-12
    assert m["R2"]["generic_points_agree"] is True
    assert m["R2"]["unit_area_mod4_law_exact"] is True
    assert m["R2"]["half_area_equal_density_exact"] is True
    assert m["R2"]["valid_lattice_configs_count"] == 68
    assert m["R3"]["exhaustive_configs_checked"] == 544
    assert m["R3"]["all_farkas_duals_verified"] is True
    assert m["R3"]["feasible_nonzero_k_count"] == 0
    assert m["R3"]["universal_continuous_nogo_all_classes"] is True
    assert m["R4"]["all_15_open_moduli_nontrivial_z2z2_character"] is True
    assert m["R4"]["twisted_fixed_tori_k2_aaa"]["total"] == 48
    assert m["R4"]["twisted_fixed_tori_k4_bbb"]["total"] == 44


def test_reproduce_check_mode() -> None:
    proc = subprocess.run(
        [sys.executable, str(HERE / "reproduce.py"), "--check"],
        cwd=str(HERE),
        capture_output=True,
        text=True,
        check=False,
    )
    assert proc.returncode == 0, f"reproduce.py --check failed:\n{proc.stdout}\n{proc.stderr}"
    assert "CHECK PASSED" in proc.stdout


def test_lean_theorems_and_live_mutations() -> None:
    info = reproduce.verify_lean_and_mutations()
    assert info["lean_compiled"] is True
    assert info["lean_warnings"] == 0
    assert info["lean_sorry_count"] == 0
    assert info["lean_classical_choice_count"] == 0
    assert info["lean_theorem_count"] >= 18
    assert info["lean_mutations_total"] >= 8
    assert info["lean_mutations_rejected"] == info["lean_mutations_total"]


def test_figure_dpi_and_arial_font() -> None:
    png_path = HERE / "figures" / "fig_iwasawa_dt_nogo.png"
    pdf_path = HERE / "figures" / "fig_iwasawa_dt_nogo.pdf"
    assert png_path.exists() and png_path.stat().st_size > 10_000
    assert pdf_path.exists() and pdf_path.stat().st_size > 10_000

    # Parse PNG pHYs chunk to verify 300 DPI (~11811 pixels per meter)
    raw = png_path.read_bytes()
    assert raw[:8] == b"\x89PNG\r\n\x1a\n"
    idx = raw.find(b"pHYs")
    assert idx != -1, "Missing pHYs DPI chunk in PNG"
    ppux, ppuy, unit = struct.unpack(">IIB", raw[idx + 4 : idx + 13])
    assert unit == 1
    assert abs(ppux - round(300 / 0.0254)) <= 2
    assert abs(ppuy - round(300 / 0.0254)) <= 2

    # Check PDF font embedding references Arial
    pdf_raw = pdf_path.read_bytes()
    assert b"Arial" in pdf_raw, "Expected Arial font in PDF"
