"""Additive end-to-end integrity, zero-import, and hygiene tests (separate from frozen test_gate.py)."""

import ast
import importlib.util
import json
from pathlib import Path
import re

ROOT = Path(__file__).resolve().parents[1]


def _load_verdict():
    spec = importlib.util.spec_from_file_location("wave58_audit_verdict_mod", ROOT / "verdict.py")
    mod = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(mod)
    return mod


def test_evidence_disk_verdict_is_amended():
    mod = _load_verdict()
    ev_path = ROOT / "results/evidence.json"
    ev = mod.load_strict_json(ev_path)
    assert mod.read_verdict(ev_path) == "AMENDED"
    assert ev["flags"]["verifier_hardening_gap"] is True
    assert ev["flags"]["scope_amendment_required"] is True
    assert ev["flags"]["regulators_distinct"] is True
    assert ev["counts"]["target_pytest_passed"] >= 35
    assert ev["counts"]["tamper_fixtures_total"] >= 25
    assert ev["counts"]["target_lean_theorems"] == 30
    assert ev["counts"]["target_lean_mutations_killed"] == 30
    assert ev["counts"]["audit_lean_theorems"] >= 24
    assert ev["counts"]["audit_lean_mutations_killed"] == ev["counts"]["audit_lean_theorems"]
    assert ev["counts"]["audit_lean_axioms"] == 0
    assert ev["counts"]["audit_lean_imports"] == 0
    assert ev["counts"]["audit_lean_sorry"] == 0
    assert ev["counts"]["audit_lean_warnings"] == 0
    assert ev["counts"]["audit_lean_ground_decide"] == 0
    assert ev["counts"]["gigalean_pins_checked"] == 4
    assert ev["counts"]["gigalean_pins_verified"] == 4
    assert ev["counts"]["gigalean_vbm_writes"] == 0
    assert all(v == "EINSTEIN_DIAMOND_PARTIALLY_CLOSED" for v in ev["counterfactuals"].values())


def test_zero_imports_from_pr150_or_wave56():
    forbidden = (
        "wave58_einstein_diamond_equivalence_relational",
        "wave56_audit_x_b2_edge_mode_lorentz",
        "wave56_b2_edge_mode_lorentz",
    )
    modules = (
        "probe1_tamper.py",
        "probe2_d1_diamond.py",
        "probe3_d2_boost.py",
        "probe4_lean_pins.py",
        "probe5_counterfactuals.py",
        "make_figures.py",
        "reproduce.py",
    )
    for name in modules:
        src = (ROOT / name).read_text(encoding="utf-8")
        tree = ast.parse(src, filename=name)
        for node in ast.walk(tree):
            if isinstance(node, ast.Import):
                for alias in node.names:
                    assert all(bad not in alias.name for bad in forbidden), (name, alias.name)
            elif isinstance(node, ast.ImportFrom):
                mod_name = node.module or ""
                assert all(bad not in mod_name for bad in forbidden), (name, mod_name)
            elif isinstance(node, ast.Call) and isinstance(node.func, ast.Name):
                assert node.func.id not in ("exec", "eval", "__import__"), (name, node.func.id)


def test_full_tree_hygiene_and_ascii_safety():
    banned = (
        bytes((111, 114, 120)),
        b"/" + b"users/",
        b"/" + b"home/",
        b"/" + b"private/var/",
        b"/" + b"private/tmp/",
        b"/" + b"volumes/",
    )
    text_exts = {".py", ".json", ".md", ".lean", ".svg"}
    for path in ROOT.rglob("*"):
        assert not path.is_symlink(), path
        rel = path.relative_to(ROOT).as_posix()
        assert "__pycache__" not in rel and not rel.endswith(".pyc"), rel
        if path.is_file():
            raw = path.read_bytes()
            low = raw.lower()
            assert not any(tok in low for tok in banned), rel
            assert not re.search(rb"chat_[a-z0-9-]{8,}", low), rel
            if path.suffix in text_exts:
                txt = raw.decode("utf-8")
                assert "\u2013" not in txt and "\u2014" not in txt, rel


def test_probe_artifacts_present_and_consistent():
    p1 = json.loads((ROOT / "results/probe1_replay_tamper.json").read_text())
    p2 = json.loads((ROOT / "results/probe2_d1_diamond.json").read_text())
    p3 = json.loads((ROOT / "results/probe3_d2_boost.json").read_text())
    p4 = json.loads((ROOT / "results/probe4_lean_pins.json").read_text())
    cf = json.loads((ROOT / "results/counterfactuals.json").read_text())
    figs = json.loads((ROOT / "results/figures.json").read_text())

    assert p1["fresh_clone_replay"]["pytest_passed"] == 35
    assert p1["fresh_clone_replay"]["reproduce_returncode"] == 0
    assert p1["tamper"]["total_fixtures"] == 30
    assert p1["tamper"]["standalone_verdict_rejected"] == 15
    assert p1["tamper"]["standalone_verdict_accepted"] == 15
    assert p1["tamper"]["boundary_strict_rejected"] == 30
    assert p2["rnc_derivation"]["exact_identities_hold"] is True
    assert p2["pure_weyl_kasner_vacuum_control"]["weyl_absent_at_O_L4"] is True
    assert p2["pure_weyl_kasner_vacuum_control"]["weyl_nonzero_at_O_L6"] is True
    assert p2["regulator_audit"]["regulators_non_equated"] is True
    assert p3["slab"]["dimension"] == 480
    assert p3["comparison_vs_pr150"]["matches_pr150_algebraically"] is True
    assert p3["stress_c_paper6_verdict"]["evades_paper6"] is False
    assert p3["stress_c_paper6_verdict"]["shifts_defect_to_redefined_observer_and_negative_q"] is True
    assert p3["stress_c_paper6_verdict"]["full_operator_norm_grows_with_K"] is True
    assert p4["target_lean_30_of_30"]["killed"] == 30
    assert p4["audit_lean_module"]["killed"] == 26
    assert p4["live_gigalean_pins"]["verified"] == 4
    assert p4["live_gigalean_pins"]["vbm_writes"] == 0
    assert cf["verdict"] == "AMENDED"
    assert cf["audit_gate_scenarios"]["hypothetical_clean_verified"] == "VERIFIED"
    assert cf["audit_gate_scenarios"]["if_F123_flipped"] == "REFUTED"
    assert cf["audit_gate_scenarios"]["broken_audit_lean_fails_closed"] == "INVALID_FAIL_CLOSED"
    assert cf["audit_gate_scenarios"]["conflated_regulators_fail_closed"] == "INVALID_FAIL_CLOSED"
    assert len(figs) == 2
    assert all(v["pdf_rasters"] == 0 and v["svg_rasters"] == 0 and v["dpi"] == 300 for v in figs.values())
