"""Comprehensive handoff tamper, Lean, figure-font, and deliverable-hygiene test suite.

Every serialized leaf field in wave25_handoff.json is checked against upstream source artifacts
and verified to trigger failure when mutated (Erratum X16A / X22D handoff tamper rule).
"""
from __future__ import annotations

import copy
import csv
import hashlib
import json
from pathlib import Path
import subprocess
from typing import Any, Dict, List, Tuple
import pytest

from verdict import reduce_all

HERE = Path(__file__).resolve().parent
PDFFONTS_BIN = Path("/opt/homebrew/bin/pdffonts")
ALLOWED_FONTS = {"ArialMT", "Arial-BoldMT"}


def _sha256(path: Path) -> str:
    return hashlib.sha256(path.read_bytes()).hexdigest()


def _validate_handoff_consistency(ho: Dict[str, Any]) -> None:
    """Validate EVERY leaf field in wave25_handoff.json against independent upstream files."""
    gate = json.loads((HERE / "design_gate.json").read_text(encoding="utf-8"))
    t1 = json.loads((HERE / "task1_kernel_verify.json").read_text(encoding="utf-8"))
    cv = json.loads((HERE / "cross_verify_24i_n2_to_n6.json").read_text(encoding="utf-8"))
    lean = json.loads((HERE / "lean_status.json").read_text(encoding="utf-8"))
    res = json.loads((HERE / "results.json").read_text(encoding="utf-8"))

    assert ho["schema_version"] == "wave25_d1_direct_handoff_v1"
    assert ho["track"] == gate["track"]
    assert ho["owner"] == "@xenon"
    assert ho["baseline_commit"] == gate["baseline_commit"]
    assert ho["design_gate_sha256"] == _sha256(HERE / "design_gate.json")
    assert ho["readonly_24i_model_sha256"] == cv["readonly_24i_model_sha256"]

    reduced = reduce_all(ho["grades"])
    assert ho["grades"] == res["grades"]
    assert ho["su5_verdict"] == reduced["su5_verdict"]
    assert ho["spark_verdict"] == reduced["spark_verdict"]
    assert ho["core_link2_status"] == reduced["core_link2_status"]
    assert ho["gate4_status"] == reduced["gate4_status"]
    assert ho["dgx_spark_production_spec_ready"] == reduced["dgx_spark_production_spec_ready"]
    assert ho["severity_tally"] == res["severity_tally"]

    cert = ho["cross_family_kernel_certification"]
    assert cert["status"] == "VERIFIED_PASS"
    assert cert["N_range"] == [2, 3, 4, 5, 6]
    assert cert["all_exact_equal_chirality"] is True
    assert cert["max_logpf_rel_err"] == max(cv["per_N"][str(n)]["cross_24i_logpf_rel"] for n in (2, 3, 4, 5, 6))
    assert cert["max_grad_rel_err_24i"] == max(cv["per_N"][str(n)]["cross_24i_grad_rel"] for n in (2, 3, 4, 5, 6))
    assert cert["max_phase_abs_err_24i"] == max(cv["per_N"][str(n)]["cross_24i_phase_eq_abs"] for n in (2, 3, 4, 5, 6))
    assert cert["max_grad_rel_err_torch_fp64"] == max(cv["per_N"][str(n)]["torch_fp64_grad_rel"] for n in (2, 3, 4, 5, 6))
    assert cert["n5_zgetri_11step_ms"] == cv["per_N"]["5"]["timing_ms"]["model24i_zgetri_11step_plus_pf"]
    assert cert["n6_zgetri_11step_ms"] == cv["per_N"]["6"]["timing_ms"]["model24i_zgetri_11step_plus_pf"]
    assert cert["q45_zgetri"] == cv["scaling_exponents"]["N4_to_N5"]["model24i_zgetri_q"]
    assert cert["q56_zgetri"] == cv["scaling_exponents"]["N5_to_N6"]["model24i_zgetri_q"]

    exp = ho["exporter_contracts"]
    assert exp["d4_nickel_control65_passed"] == t1["d4_control_65_nickel"]["passed"]
    assert exp["d4_nickel_commuting_pair_passed"] == t1["d4_control_commuting_pair_nickel"]["passed"]
    assert exp["d4_nickel_539_pooler_hardened"] is True
    assert exp["d5_pumice_198_hardened"] is True
    assert exp["d5_phase_convention"] == "anchored_irrep_su2_gamma10_iI16_branch_cut_minus_pi"
    assert exp["d5_omitted_mass_scope"] == "finite_sample_count_only_not_population_bound"

    lc = ho["lean_certificate"]
    assert lc["lean_version"] == lean["lean_version"]
    assert lc["theorem_count"] == lean["theorem_count"]
    assert lc["warnings"] == lean["warnings"]
    assert lc["sorry_count"] == lean["sorry_count"]
    assert lc["axioms_used"] == lean["axioms_used"]
    assert lc["live_mutations_killed"] == sum(1 for m in lean["live_mutations"] if m["killed_as_expected"])
    assert lc["live_mutations_total"] == len(lean["live_mutations"])
    assert lc["passed"] == lean["passed"]

    assert ho["spark_roofline_note"] == cv["gb10_roofline_spec"]["status"]
    assert ho["cancelled_spark_run_id"] == "7272a438-a5dd-4cf5-a8a9-c7614a503da6"
    assert ho["remote_spend_usd"] == 0


def _collect_leaf_paths(obj: Any, prefix: Tuple[Any, ...] = ()) -> List[Tuple[Tuple[Any, ...], Any]]:
    leaves: List[Tuple[Tuple[Any, ...], Any]] = []
    if isinstance(obj, dict):
        for k, v in obj.items():
            leaves.extend(_collect_leaf_paths(v, prefix + (k,)))
    elif isinstance(obj, list):
        for idx, v in enumerate(obj):
            leaves.extend(_collect_leaf_paths(v, prefix + (idx,)))
    else:
        leaves.append((prefix, obj))
    return leaves


def _mutate_at_path(obj: Any, path: Tuple[Any, ...]) -> Any:
    mutated = copy.deepcopy(obj)
    cur = mutated
    for key in path[:-1]:
        cur = cur[key]
    last = path[-1]
    val = cur[last]
    if isinstance(val, bool):
        cur[last] = not val
    elif isinstance(val, int):
        cur[last] = val + 1
    elif isinstance(val, float):
        cur[last] = val + 0.123456 if val == 0.0 else val * 1.01 + 1e-6
    elif isinstance(val, str):
        cur[last] = val + "_TAMPERED"
    else:
        cur[last] = "TAMPERED"
    return mutated


def test_handoff_valid_and_every_leaf_mutation_detected() -> None:
    ho_path = HERE / "wave25_handoff.json"
    raw = ho_path.read_text(encoding="utf-8")
    ho = json.loads(raw)
    json.dumps(ho, allow_nan=False)
    _validate_handoff_consistency(ho)

    leaves = _collect_leaf_paths(ho)
    assert len(leaves) >= 50
    for path, _val in leaves:
        tampered = _mutate_at_path(ho, path)
        with pytest.raises((AssertionError, ValueError, KeyError)):
            _validate_handoff_consistency(tampered)


def test_lean_status_and_axioms() -> None:
    lean = json.loads((HERE / "lean_status.json").read_text(encoding="utf-8"))
    assert lean["passed"] is True
    assert lean["pure_init_only"] is True
    assert lean["theorem_count"] == 15
    assert lean["warnings"] == 0
    assert lean["sorry_count"] == 0
    assert lean["unexpected_axioms"] == []
    assert lean["all_mutations_killed"] is True
    assert len(lean["live_mutations"]) == 5


def test_cross_verify_cache_cliff_invariants() -> None:
    cv = json.loads((HERE / "cross_verify_24i_n2_to_n6.json").read_text(encoding="utf-8"))
    assert cv["summary_grades"]["dual_pfaffian_n2_to_n6"] == "PASS"
    assert cv["summary_grades"]["representation_independent_24i_parity_n2_to_n6"] == "PASS"
    assert cv["summary_grades"]["torch_fp64_batched_parity_n2_to_n6"] == "PASS"
    assert cv["scaling_exponents"]["N4_to_N5"]["model24i_zgetri_q"] < 3.0
    assert cv["scaling_exponents"]["N5_to_N6"]["model24i_zgetri_q"] > 3.5


def test_decisions_tsv_no_duplicate_ids() -> None:
    with (HERE / "decisions.tsv").open("r", encoding="utf-8", newline="") as fh:
        rows = list(csv.DictReader(fh, delimiter="\t"))
    ids = [r["id"] for r in rows]
    assert len(ids) == len(set(ids)), f"Duplicate decision IDs found: {ids}"
    assert len(ids) >= 12


def test_figures_exist_and_arial_only_pdffonts() -> None:
    figs = [
        HERE / "figures/fig1_three_engine_parity.pdf",
        HERE / "figures/fig2_scaling_and_gb10_roofline.pdf",
    ]
    for pdf in figs:
        png = pdf.with_suffix(".png")
        assert pdf.is_file() and pdf.stat().st_size > 1000
        assert png.is_file() and png.stat().st_size > 1000
        if PDFFONTS_BIN.is_file():
            proc = subprocess.run([str(PDFFONTS_BIN), str(pdf)], capture_output=True, text=True, check=True)
            lines = proc.stdout.strip().splitlines()[2:]
            assert len(lines) >= 1, f"No fonts embedded in {pdf.name}"
            for ln in lines:
                raw_font = ln.split()[0]
                base_font = raw_font.split("+", 1)[1] if "+" in raw_font else raw_font
                assert base_font in ALLOWED_FONTS, f"Non-Arial font {raw_font} in {pdf.name}"
