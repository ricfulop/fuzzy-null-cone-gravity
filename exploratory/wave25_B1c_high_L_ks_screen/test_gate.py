"""Task 0 frozen gate, provenance, security hygiene, and strict JSON tests for Wave 25 Lane B1c."""

from __future__ import annotations

import hashlib
import subprocess
from pathlib import Path

import pytest

import verdict as V

HERE = Path(__file__).resolve().parent
REPO_ROOT = HERE.parent.parent
BANNED_TOKEN = chr(111) + chr(114) + chr(120)


def _git_available() -> bool:
    return (REPO_ROOT / ".git").exists()


def test_design_gate_strict_json_and_schema() -> None:
    gate = V.load_strict_json(HERE / "design_gate.json")
    assert gate["schema_version"] == "wave25-B1c-gate-v1"
    assert gate["lane"] == "B1c-HighL-KS"
    assert gate["base_commit"] == "70cee3ff0e9cae87dcb0ec10fb41b28bdef731ca"
    assert gate["compute_policy"]["zero_slot_local_only"] is True
    assert gate["compute_policy"]["tracked_launches_allowed"] is False
    assert gate["compute_policy"]["remote_spend_usd_cap"] == 0.0
    assert tuple(gate["verdict_classes"]) == V.VALID_VERDICTS
    assert tuple(gate["preregistered_stages"].keys()) == V.REQUIRED_STAGE_KEYS
    assert gate["pinned_inputs"]["expected_hodge_pairs_count"] == 88
    assert gate["pinned_inputs"]["expected_total_polytopes"] == 762


def test_strict_json_guards_reject_dup_nan_overflow_underflow() -> None:
    assert V.loads_strict_json('{"a": 1, "b": 0.0, "c": -0.0, "d": 5e-324}') == {
        "a": 1,
        "b": 0.0,
        "c": -0.0,
        "d": 5e-324,
    }
    for bad in (
        '{"a": 1, "a": 2}',
        '{"x": NaN}',
        '{"x": Infinity}',
        '{"x": -Infinity}',
        '{"x": 1e999}',
        '{"x": -1e400}',
        '{"x": 1e-400}',
        '{"x": 2.4703282292062327e-324}',
    ):
        with pytest.raises(ValueError):
            V.loads_strict_json(bad)


def test_verdict_reducer_all_five_classes() -> None:
    all_pass = {k: "PASS" for k in V.REQUIRED_STAGE_KEYS}
    m_base = {
        "certified_high_L_case1_p2_polytopes": 4,
        "lp_complete_multishell_even_m_hkty_finalists": 10,
        "lp_complete_multishell_all_even_hkty_finalists": 2,
        "hkty_zero_integrability_and_integrality_errors": True,
        "link4_all_5_slots_open": True,
    }
    assert V.reduce_verdict(all_pass, m_base)["verdict"] == "B1C-HIGH-L-CASE1-ALL-EVEN-HKTY-PASS"

    m_even_only = dict(m_base, lp_complete_multishell_all_even_hkty_finalists=0)
    assert V.reduce_verdict(all_pass, m_even_only)["verdict"] == "B1C-HIGH-L-CASE1-EVEN-M-HKTY-PASS"

    g_geom = dict(all_pass, P3_exact_hkty_gv_and_multishell_racetrack="FAIL")
    m_geom = dict(m_even_only, lp_complete_multishell_even_m_hkty_finalists=0)
    assert V.reduce_verdict(g_geom, m_geom)["verdict"] == "B1C-HIGH-L-CASE1-GEOM-ONLY"

    g_obs = dict(g_geom, P2_high_L_moritz_trilayer_screen="FAIL")
    m_obs = dict(m_geom, certified_high_L_case1_p2_polytopes=0)
    assert V.reduce_verdict(g_obs, m_obs)["verdict"] == "B1C-OBSTRUCTED-SCOPED"

    g_inc = dict(all_pass, P3_exact_hkty_gv_and_multishell_racetrack="OPEN")
    assert V.reduce_verdict(g_inc, m_base)["verdict"] == "B1C-INCOMPLETE"


def test_verdict_reducer_fails_closed_on_missing_keys_and_bad_types() -> None:
    all_pass = {k: "PASS" for k in V.REQUIRED_STAGE_KEYS}
    m_base = {
        "certified_high_L_case1_p2_polytopes": 1,
        "lp_complete_multishell_even_m_hkty_finalists": 1,
        "lp_complete_multishell_all_even_hkty_finalists": 1,
        "hkty_zero_integrability_and_integrality_errors": True,
        "link4_all_5_slots_open": True,
    }
    # Missing stage grade fails closed to INCOMPLETE
    for sk in V.REQUIRED_STAGE_KEYS:
        g_miss = {k: v for k, v in all_pass.items() if k != sk}
        assert V.reduce_verdict(g_miss, m_base)["verdict"] == "B1C-INCOMPLETE"

    # Link 4 closure attempt fails closed
    assert V.reduce_verdict(all_pass, dict(m_base, link4_all_5_slots_open=False))["verdict"] == "B1C-INCOMPLETE"

    # Strict bool enforcement (int 1 rejected)
    with pytest.raises(ValueError):
        V.reduce_verdict(all_pass, dict(m_base, hkty_zero_integrability_and_integrality_errors=1))

    # Missing metric key rejected
    with pytest.raises(ValueError):
        V.reduce_verdict(all_pass, {k: v for k, v in m_base.items() if k != "certified_high_L_case1_p2_polytopes"})


def test_no_banned_token_no_secrets_no_pycache() -> None:
    secret_markers = ("hf_", "sk-", "AIza", "ghp_", "BEGIN PRIVATE KEY", "launch.json")
    for p in HERE.rglob("*"):
        assert "__pycache__" not in p.parts, f"Cache directory left behind: {p}"
        assert p.suffix != ".pyc", f"Bytecode file left behind: {p}"
        if p.is_file() and p.suffix in {".py", ".json", ".tsv", ".md", ".lean", ".txt"}:
            txt = p.read_text(encoding="utf-8")
            assert BANNED_TOKEN not in txt.lower(), f"Banned token found in {p}"
            if p.name != "test_gate.py":
                for mk in secret_markers:
                    assert mk not in txt, f"Secret marker {mk!r} found in {p}"


def test_git_ancestry_quarantine_and_no_paper_edits() -> None:
    if not _git_available():
        return
    gate = V.load_strict_json(HERE / "design_gate.json")
    base = gate["base_commit"]
    rc_base = subprocess.run(
        ["git", "merge-base", "--is-ancestor", base, "HEAD"],
        cwd=REPO_ROOT,
        check=False,
    ).returncode
    assert rc_base == 0, f"Base commit {base} is not an ancestor of HEAD"
    for q in gate["quarantined_commits"]:
        rc_q = subprocess.run(
            ["git", "merge-base", "--is-ancestor", q, "HEAD"],
            cwd=REPO_ROOT,
            check=False,
        ).returncode
        assert rc_q == 1, f"Quarantined commit {q} must not be an ancestor of HEAD"
    diff_files = subprocess.check_output(
        ["git", "diff", "--name-only", f"{base}..HEAD"],
        cwd=REPO_ROOT,
        text=True,
    ).splitlines()
    for f in diff_files:
        assert not f.startswith("paper"), f"Forbidden paper edit detected: {f}"


def test_pinned_external_manifest_sha256_when_present() -> None:
    gate = V.load_strict_json(HERE / "design_gate.json")
    pins = gate["pinned_inputs"]
    checks = [
        (
            Path("/Users/ricfulop/.local/share/openresearch/files/scratch-db17dab4/wave25-B1b-ks-cache/tuwien/alltoric.spec.gz"),
            pins["alltoric_spec_gz_sha256"],
        ),
        (
            Path("/Users/ricfulop/.local/share/openresearch/files/scratch-db17dab4/wave25-B3-ks-catalogue-census-2026-12-04/census_hodge_pairs.json"),
            pins["b3_census_hodge_pairs_json_sha256"],
        ),
        (
            Path("/Users/ricfulop/.local/share/openresearch/files/scratch-db17dab4/wave25-B1c-ks-high-h11-cache/download_manifest.json"),
            pins["high_h11_cgi_manifest_sha256"],
        ),
    ]
    for path, expected in checks:
        if path.exists():
            actual = hashlib.sha256(path.read_bytes()).hexdigest()
            assert actual == expected, f"SHA-256 mismatch on {path}: {actual} != {expected}"
