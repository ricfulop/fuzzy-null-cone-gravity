"""End-to-end verification, every-leaf handoff tamper, Lean, figure, and hygiene suite for X-B6b."""

from __future__ import annotations

import copy
import pathlib
import subprocess
import sys

import pytest

HERE = pathlib.Path(__file__).resolve().parent
if str(HERE) not in sys.path:
    sys.path.insert(0, str(HERE))

import reproduce  # noqa: E402
from verdict import (  # noqa: E402
    REQUIRED_PROBES,
    VERDICT_MAJOR,
    compute_verdict,
    find_disallowed_control_bytes,
    has_banned_token,
    load_json_strict,
)

PDFFONTS_BIN = "/opt/homebrew/bin/pdffonts"


def _iter_leaf_paths(obj, prefix: tuple = ()):
    if isinstance(obj, dict):
        for k, v in obj.items():
            yield from _iter_leaf_paths(v, prefix + (k,))
    elif isinstance(obj, list):
        for idx, v in enumerate(obj):
            yield from _iter_leaf_paths(v, prefix + (idx,))
    else:
        yield prefix, obj


def _mutate_leaf(obj, path: tuple) -> None:
    cur = obj
    for key in path[:-1]:
        cur = cur[key]
    last = path[-1]
    val = cur[last]
    if isinstance(val, bool):
        cur[last] = not val
    elif isinstance(val, int):
        cur[last] = val + 1
    elif isinstance(val, float):
        cur[last] = val + 1.0 if val != 0.0 else 0.5
    elif isinstance(val, str):
        cur[last] = "TAMPERED_" + val
    else:
        cur[last] = "TAMPERED"


def test_audit_verdict_and_findings_consistency() -> None:
    res = load_json_strict(HERE / "audit_results.json")
    ho = load_json_strict(HERE / "handoff.json")
    recomputed = compute_verdict(res["findings"], REQUIRED_PROBES)
    assert recomputed == res["verdict_summary"]
    assert ho["verdict"] == VERDICT_MAJOR
    assert ho["counts"] == {"CRITICAL": 0, "MAJOR": 2, "MINOR": 4, "PASS": 6, "OPEN": 2}
    fids = {f["id"] for f in res["findings"]}
    assert {"XB6B-M1", "XB6B-M2", "XB6B-m1", "XB6B-m2", "XB6B-m3", "XB6B-m4", "XB6B-O1", "XB6B-O2"} <= fids


def test_probe_p2_and_p3_core_and_xb6b_m1_exact_numbers() -> None:
    res = load_json_strict(HERE / "audit_results.json")
    p2 = res["probes"]["P2"]
    p3 = res["probes"]["P3"]

    assert p2["pass"] is True
    assert p2["totals"]["total_lattice_classes"] == 4349
    assert p2["totals"]["total_nonzero_gv"] == 555
    assert p2["totals"]["total_bad_integrability"] == 0
    assert p2["totals"]["total_non_integer_gv"] == 0
    assert p2["d06_smax13_replay"]["matches_d06"] is True
    assert p2["d06_smax13_replay"]["total_classes"] == 2379
    assert p2["d06_smax13_replay"]["w12_fifth_shell_13_over_8_sum"] == 17000
    assert p2["negative_ell_quad_sign_check_m1"]["buggy_line_present_in_hkty_gv_py"] is True
    assert p2["negative_ell_quad_sign_check_m1"]["o3_exact_mr2_coeff"] == "0"
    assert p2["negative_ell_quad_sign_check_m1"]["o3_buggy_mr2_coeff"] == "-1"

    assert p3["pass_core_opp_sign"] is True
    assert p3["opp_sign_13_lp_s2_count"] == 13
    assert p3["opp_sign_11_lp_5shell_count"] == 11
    assert p3["opp_sign_max_gs_rel_diff_vs_b6b"] < 1e-12
    assert p3["opp_sign_max_w0_rel_diff_vs_b6b"] < 1e-12

    # Verify XB6B-M1 recovered same-sign racetracks
    assert p3["xb6b_m1_confirmed"] is True
    w2 = next(x for x in p3["same_sign_missed_weak_coupling_passes"] if x["witness_index"] == 2)
    d2 = next(x for x in p3["same_sign_missed_weak_coupling_passes"] if x["witness_index"] == -1)
    assert w2["Q_PFV"] == "19" and w2["clears_case1_73_over_2"] is True and w2["lp_complete_5shell"] is True
    assert abs(w2["five_shell_80dps"]["gs"] - 0.11944960) < 1e-5
    assert abs(w2["all_shells_80dps"]["gs"] - 0.11944960) < 2e-4
    assert w2["five_shell_80dps"]["covariant_DW"]["gs"] < 0.13
    assert d2["Q_PFV"] == "38" and d2["all_even_both"] is True and d2["clears_case1_73_over_2"] is False
    assert abs(d2["five_shell_80dps"]["gs"] - 0.23889921) < 1e-5
    assert d2["five_shell_80dps"]["covariant_DW"]["gs"] <= 0.25


def test_probe_p4_p5_and_xb6b_m2_live_tamper_evidence() -> None:
    res = load_json_strict(HERE / "audit_results.json")
    p4 = res["probes"]["P4"]
    p5 = res["probes"]["P5"]
    assert p4["pass"] is True
    assert p4["target_lean_theorem_count"] == 22
    assert p4["target_lean_zero_classical_choice"] is True
    assert p4["target_lean_thm21_25_135_matches_pinned_b1b"] is False
    assert p4["verdict_contradictory_count_bypasses"]["exact_gt_total"] == "B6B-EXACT-HKTY-RACETRACK-CANDIDATE"

    assert p5["pass_untouched_consistency"] is True
    assert p5["handoff_total_leaves"] == 32
    assert p5["handoff_unchecked_by_reproduce_count"] == 11
    assert p5["xb6b_m2_bypass_live_confirmed"] is True


def test_lean_p6_22_theorems_zero_classical_choice_and_8_mutations() -> None:
    ls = load_json_strict(HERE / "lean_status.json")
    assert ls["pass"] is True
    assert ls["pure_init_zero_imports"] is True
    assert ls["theorem_count"] == 22
    assert ls["mutations_failed"] == 8 and ls["mutations_total"] == 8
    assert ls["checks"]["zero_classical_choice"] is True
    assert ls["checks"]["no_warning_text"] is True
    assert ls["checks"]["no_unfinished_proof"] is True
    assert ls["checks"]["no_unsafe_decide"] is True


def test_every_handoff_leaf_tamper_detected_by_validator() -> None:
    gate = load_json_strict(HERE / "design_gate.json")
    res = load_json_strict(HERE / "audit_results.json")
    ls = load_json_strict(HERE / "lean_status.json")
    ho = load_json_strict(HERE / "handoff.json")

    assert reproduce.validate_handoff_every_leaf(ho, res, ls, gate, HERE) == []
    leaves = list(_iter_leaf_paths(ho))
    assert len(leaves) >= 50
    for path, _ in leaves:
        tampered = copy.deepcopy(ho)
        _mutate_leaf(tampered, path)
        mismatches = reproduce.validate_handoff_every_leaf(tampered, res, ls, gate, HERE)
        assert len(mismatches) >= 1, f"Handoff leaf tamper NOT detected for path {path}"


def test_figure_arial_only_and_files_exist() -> None:
    png = HERE / "xb6b_audit_overview.png"
    pdf = HERE / "xb6b_audit_overview.pdf"
    assert png.is_file() and png.stat().st_size > 20000
    assert pdf.is_file() and pdf.stat().st_size > 10000
    pf = subprocess.run([PDFFONTS_BIN, str(pdf)], capture_output=True, text=True, check=True)
    flines = [ln.split()[0] for ln in pf.stdout.splitlines()[2:] if ln.strip()]
    assert len(flines) >= 1
    for font in flines:
        assert "Arial" in font, f"Non-Arial font detected: {font}"


def test_report_ends_with_honest_open_limits_and_full_hygiene() -> None:
    rep = (HERE / "report.md").read_text(encoding="utf-8")
    headings = [ln.strip() for ln in rep.splitlines() if ln.strip().startswith("## ")]
    assert headings[-1] == "## Honest Open Limits"

    for p in sorted(HERE.rglob("*")):
        if not p.is_file() or "__pycache__" in p.parts:
            continue
        assert not has_banned_token(p.name), f"Banned token in filename {p}"
        if p.suffix.lower() in {".png", ".pdf", ".pyc"}:
            continue
        raw = p.read_bytes()
        assert find_disallowed_control_bytes(raw) == [], f"Control byte in {p}"
        txt = raw.decode("utf-8")
        assert not has_banned_token(txt), f"Banned token in {p}"
        if p.suffix.lower() == ".json":
            load_json_strict(txt)


def test_task0_freeze_immutability_and_live_lean_compile() -> None:
    import os

    res = load_json_strict(HERE / "audit_results.json")
    ls = load_json_strict(HERE / "lean_status.json")
    ho = load_json_strict(HERE / "handoff.json")
    gate = load_json_strict(HERE / "design_gate.json")
    assert reproduce.validate_handoff_every_leaf(ho, res, ls, gate, HERE) == []

    # Verify Task 0 freeze immutability when inside git repo
    if reproduce.audit_b6b._has_git_repo():
        for fn in ("design_gate.json", "verdict.py"):
            frozen = reproduce.audit_b6b._git_cmd(
                "show", f"{reproduce.TASK0_FREEZE_COMMIT}:exploratory/wave25_XB6b_torsion_free_gv_audit/{fn}"
            )
            assert frozen.returncode == 0
            assert frozen.stdout == (HERE / fn).read_bytes()

    # Live offline compile of AuditB6b.lean confirming 0 warnings, 0 errors
    env = dict(os.environ, ELAN_OFFLINE="1")
    lres = subprocess.run(
        [reproduce.audit_b6b.TARGET_LEAN_BIN, str(HERE / "AuditB6b.lean")],
        capture_output=True,
        text=True,
        env=env,
        check=False,
    )
    out = lres.stdout + lres.stderr
    assert lres.returncode == 0
    assert "warning" not in out.lower() and "error" not in out.lower()
    assert "Classical.choice" not in out
