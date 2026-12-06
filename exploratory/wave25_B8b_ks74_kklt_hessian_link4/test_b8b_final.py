"""Final end-to-end packaging, zero-import AST, Pure-Init Lean, Arial figure, & EXHAUSTIVE leaf-tamper suite for B8b."""
from __future__ import annotations

import ast
import copy
import hashlib
import sys
from pathlib import Path
from typing import Any

import pytest

HERE = Path(__file__).resolve().parent
if str(HERE) not in sys.path:
    sys.path.insert(0, str(HERE))

from figures_b8b import ALLOWED_PDF_FONTS, extract_pdf_font_names
from lean_verify import verify_lean_cert
from reproduce import check_lane_integrity, verify_handoff_payload
from task_h1_calibration import run_h1_ckm94_calibration
from task_h4_canonical_spectrum_and_link4_audit import run_task_h4
from verdict import dumps_strict_json, loads_strict_json


def _iter_leaf_paths(obj: Any, prefix: tuple[Any, ...] = ()) -> list[tuple[tuple[Any, ...], Any]]:
    """Return every single scalar leaf (path, value) in a nested JSON object."""
    leaves: list[tuple[tuple[Any, ...], Any]] = []
    if isinstance(obj, dict):
        for k, v in obj.items():
            leaves.extend(_iter_leaf_paths(v, prefix + (k,)))
    elif isinstance(obj, list):
        for i, v in enumerate(obj):
            leaves.extend(_iter_leaf_paths(v, prefix + (i,)))
    else:
        leaves.append((prefix, obj))
    return leaves


def _mutate_leaf(doc: Any, path: tuple[Any, ...]) -> Any:
    """Return a deep copy of doc with the single leaf at path deterministically altered."""
    out = copy.deepcopy(doc)
    cur = out
    for key in path[:-1]:
        cur = cur[key]
    last = path[-1]
    val = cur[last]
    if type(val) is bool:
        cur[last] = not val
    elif type(val) is int:
        cur[last] = val + 1
    elif type(val) is float:
        cur[last] = val + 1.0 if val == 0.0 else val * 1.0001 + 1e-12
    elif type(val) is str:
        cur[last] = val + "_TAMPERED"
    else:
        cur[last] = "TAMPERED_NONE"
    return out


def test_h1_and_h4_reproducible_byte_for_byte() -> None:
    h1_raw = (HERE / "results" / "h1_calibration.json").read_text("utf-8")
    assert dumps_strict_json(run_h1_ckm94_calibration()) == h1_raw

    h4_raw = (HERE / "results" / "h4_link4_screen_and_controls.json").read_text("utf-8")
    assert dumps_strict_json(run_task_h4(write_output=False)) == h4_raw


def test_h5a_zero_import_ast_and_80digit_thresholds() -> None:
    # AST audit: crosscheck_zero_import.py MUST import ONLY stdlib + mpmath + numpy (ZERO lane imports!)
    src = (HERE / "crosscheck_zero_import.py").read_text("utf-8")
    tree = ast.parse(src)
    allowed_roots = {"__future__", "decimal", "fractions", "hashlib", "json", "math", "mpmath", "numpy", "pathlib", "typing"}
    imported_roots: set[str] = set()
    for node in ast.walk(tree):
        if isinstance(node, ast.Import):
            for alias in node.names:
                imported_roots.add(alias.name.split(".")[0])
        elif isinstance(node, ast.ImportFrom) and node.module:
            imported_roots.add(node.module.split(".")[0])
    assert imported_roots <= allowed_roots, f"Disallowed imports in zero-import crosscheck: {imported_roots - allowed_roots}"

    # Verify committed H5a results beat EVERY frozen design_gate.json threshold!
    dg = loads_strict_json((HERE / "design_gate.json").read_text("utf-8"))
    thr = dg["verification_thresholds"]
    h5a = loads_strict_json((HERE / "results" / "h5_zero_import_crosscheck.json").read_text("utf-8"))
    assert h5a["all_crosschecks_passed"] is True
    assert h5a["h1_ckm94_80digit_check"]["h1_80digit_internal_err"] < thr["susy_ads_pairing_max_rel_err"]
    assert h5a["h2_farkas_36of36_and_bbhl_check"]["farkas_duals_independently_verified"] == 36
    assert h5a["h2_farkas_36of36_and_bbhl_check"]["max_xi_bbhl_rel_err_vs_h2"] < thr["zero_import_crosscheck_max_rel_err"]
    r3 = h5a["h3_r11_80digit_cholesky_fd_and_nullspace_check"]
    assert r3["r11_dw_stationarity_norm_80digit"] < thr["diw_stationarity_max_rel_residual"]
    assert r3["r11_cholesky_susy_pairing_err_tt_80digit"] < thr["susy_ads_pairing_max_rel_err"]
    assert r3["r11_cholesky_susy_pairing_err_cc_80digit"] < thr["susy_ads_pairing_max_rel_err"]
    assert r3["r11_6diag_scalar_2nd_fd_vs_analytic_err_80digit"] < thr["hessian_146x146_fd_vs_analytic_max_rel_err"]
    assert all(x < thr["ker_q_nullspace_max_abs_over_max_eig"] for x in r3["h3_r11_ker_q_exact_zero_residuals"])


def test_h5b_pure_init_lean_28_theorems_and_10_live_mutations() -> None:
    dg = loads_strict_json((HERE / "design_gate.json").read_text("utf-8"))
    thr = dg["verification_thresholds"]
    committed = loads_strict_json((HERE / "results" / "h5_lean_status.json").read_text("utf-8"))
    live = verify_lean_cert(write_output=False)
    assert live == committed
    assert live["pure_init_zero_imports"] is True
    assert live["theorem_count"] >= thr["min_pure_init_lean_theorems"]
    assert live["theorem_count"] == 28
    assert live["classical_choice_count"] == 0
    assert live["mutations_rejected"] >= thr["min_lean_live_mutations_rejected"]
    assert live["mutations_rejected"] == live["mutations_total"] == 10


def test_h6_arial_figure_reproduce_check_and_exhaustive_leaf_tamper() -> None:
    # 1. Arial-only PDF font whitelist check
    pdf_path = HERE / "figures" / "b8b_overview.pdf"
    png_path = HERE / "figures" / "b8b_overview.png"
    assert pdf_path.exists() and png_path.exists()
    fonts = extract_pdf_font_names(pdf_path.read_bytes())
    assert fonts and all(f in ALLOWED_PDF_FONTS for f in fonts), f"Non-Arial fonts: {fonts}"

    # 2. Full reproduce.py --check PASS
    res = check_lane_integrity(HERE)
    assert res["check_passed"] is True
    assert res["verdict"] == "OBSTRUCTED_NEUTRAL_RANK_OR_ALIGNMENT"
    assert res["gate_5_credit"] == "OPEN"

    # 3. Exhaustive 100% live leaf-tamper test on wave25_handoff.json (ZERO tautology!)
    handoff = loads_strict_json((HERE / "wave25_handoff.json").read_text("utf-8"))
    leaves = _iter_leaf_paths(handoff)
    assert len(leaves) >= 70, f"Expected rich handoff with >= 70 leaves, got {len(leaves)}"
    for path, _ in leaves:
        mutated = _mutate_leaf(handoff, path)
        with pytest.raises(ValueError):
            verify_handoff_payload(mutated, lane_dir=HERE)

    # Also test deleting a top-level key and adding a spurious key -> both refused!
    missing_key_doc = copy.deepcopy(handoff)
    del missing_key_doc["verdict"]
    with pytest.raises(ValueError):
        verify_handoff_payload(missing_key_doc, lane_dir=HERE)

    extra_key_doc = copy.deepcopy(handoff)
    extra_key_doc["spurious_unverified_claim"] = True
    with pytest.raises(ValueError):
        verify_handoff_payload(extra_key_doc, lane_dir=HERE)
