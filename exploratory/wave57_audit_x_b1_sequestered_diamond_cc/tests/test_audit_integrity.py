"""End-to-end audit artifact integrity, hygiene, and zero-import tests (additive to frozen test_gate.py)."""

import ast
import importlib.util
import json
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]


def _load_verdict():
    spec = importlib.util.spec_from_file_location("wave57_audit_verdict_mod", ROOT / "verdict.py")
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
    assert ev["counts"]["tamper_fixtures_total"] >= 24
    assert ev["counts"]["audit_lean_theorems"] >= 20
    assert ev["counts"]["audit_lean_mutations_killed"] == ev["counts"]["audit_lean_theorems"]
    assert ev["counts"]["gigalean_vbm_writes"] == 0
    assert all(v == "BOUNDARY1_PARTIALLY_RESOLVED" for v in ev["counterfactuals"].values())


def test_zero_imports_from_pr141():
    modules = [
        "probe1_tamper.py",
        "probe2_s1_s2.py",
        "probe3_s3_cosmology.py",
        "probe4_lean_pins.py",
        "probe5_counterfactuals.py",
        "make_figures.py",
    ]
    for name in modules:
        tree = ast.parse((ROOT / name).read_text(encoding="utf-8"), filename=name)
        for node in ast.walk(tree):
            if isinstance(node, ast.Import):
                assert all("wave57_b1_sequestered_diamond_cc" not in a.name for a in node.names)
            elif isinstance(node, ast.ImportFrom):
                assert "wave57_b1_sequestered_diamond_cc" not in (node.module or "")


def test_full_tree_hygiene_and_straight_ascii():
    banned = (
        bytes((111, 114, 120)),
        b"/" + b"users/",
        b"/" + b"home/",
        b"/" + b"private/var/",
        b"/" + b"private/tmp/",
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
            if path.suffix in text_exts:
                txt = raw.decode("utf-8")
                assert "\u2013" not in txt and "\u2014" not in txt, rel


def test_probe_artifacts_present_and_consistent():
    p1 = json.loads((ROOT / "results/probe1_replay_tamper.json").read_text())
    p2 = json.loads((ROOT / "results/probe2_s1_s2.json").read_text())
    p3 = json.loads((ROOT / "results/probe3_s3_cosmology.json").read_text())
    p4 = json.loads((ROOT / "results/probe4_lean_pins.json").read_text())
    cf = json.loads((ROOT / "results/counterfactuals.json").read_text())

    assert p1["tamper"]["total_fixtures"] == 29
    assert len(p1["tamper"]["group_a_s4_leaks"]) == 8
    assert len(p1["tamper"]["group_b_payload_bypasses"]) == 5
    assert p2["s1"]["radiation_integral_exact"] == "99/35840"
    assert p2["s1"]["nonlinear_sigma_counterexample"]["quadratic_residual_nonzero"] is True
    assert p2["asymmetric_orbifold_stress_test"]["mod8_broken_constructively"] is True
    assert p2["asymmetric_orbifold_stress_test"]["any_model_hits_minus_129"] is False
    assert p3["baseline_rebuild"]["max_abs_diffs_vs_pr141"]["chi2"] < 1e-5
    assert p3["stress_3c_posterior_audit"]["sobol_draws"] == 4096
    assert p4["target_lean_replay"]["theorems"] == p4["target_lean_replay"]["killed"] == 26
    assert p4["audit_lean_module"]["theorems"] == p4["audit_lean_module"]["killed"] == 24
    assert p4["live_gigalean_pins"]["verified"] == 5 and p4["live_gigalean_pins"]["vbm_writes"] == 0
    assert cf["verdict"] == "AMENDED"
    assert cf["audit_gate_scenarios"]["hypothetical_clean_verified"] == "VERIFIED"
    assert cf["audit_gate_scenarios"]["if_F123_flipped"] == "REFUTED"
    assert cf["audit_gate_scenarios"]["broken_audit_lean_fails_closed"] == "INVALID_FAIL_CLOSED"
