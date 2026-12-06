"""Strict pytest suite for X25-E-SRG-STAT cross-family audit (0 warnings, mutation + tamper tests)."""
from __future__ import annotations

import copy
import hashlib
import json
import pathlib
import subprocess

import pytest

from audit_verify import HANDOFF_PATH, REPO_ROOT, VERDICT_CLASSES, derive_verdict
from lean_verify import ALLOWED_AXIOMS, EXPECTED_THEOREMS, OUT_JSON as LEAN_JSON
from make_figures import check_pdf_fonts_arial_only
from reproduce import check_hygiene

HERE = pathlib.Path(__file__).resolve().parent


def _validate_handoff(doc: dict) -> None:
    required = {
        "schema",
        "audit_id",
        "auditor_handle",
        "auditor_model_family",
        "design_gate_sha256",
        "verdict",
        "severity_counts",
        "findings",
        "provenance_and_replays",
        "lee_table_11_4_audit",
        "six_construction_crossings",
        "lean_certificate",
    }
    if set(doc.keys()) != required:
        raise ValueError(f"Key mismatch: {set(doc.keys()) ^ required}")
    if doc["schema"] != "wave25_X_E_srg_stat_audit_handoff_v1":
        raise ValueError("Invalid schema")
    if doc["audit_id"] != "X25-E-SRG-STAT":
        raise ValueError("Invalid audit_id")
    if doc["auditor_handle"] != "argon":
        raise ValueError("Invalid auditor_handle")
    if doc["auditor_model_family"] != "gemini-4-neon-xhigh":
        raise ValueError("Invalid auditor_model_family")
    gate_sha = hashlib.sha256((HERE / "design_gate.json").read_bytes()).hexdigest()
    if doc["design_gate_sha256"] != gate_sha:
        raise ValueError("design_gate_sha256 mismatch")
    rec = derive_verdict(doc["findings"])
    if doc["verdict"] != rec["verdict"]:
        raise ValueError("verdict mismatch")
    if doc["severity_counts"] != rec["counts"]:
        raise ValueError("severity_counts mismatch")
    if not isinstance(doc["findings"], list) or len(doc["findings"]) < 10:
        raise ValueError("findings malformed")
    prov = doc["provenance_and_replays"]
    if not isinstance(prov, dict) or set(prov.get("targets", {}).keys()) != {
        "swift_boron_srg_crosscheck",
        "calcite_srg_v4",
    }:
        raise ValueError("provenance_and_replays malformed")
    stat = doc["lee_table_11_4_audit"]
    if not isinstance(stat, dict) or stat.get("summary", {}).get("row_count") != 21:
        raise ValueError("lee_table_11_4_audit malformed")
    cross = doc["six_construction_crossings"]
    if not isinstance(cross, dict) or "lee_abs_alpha95_alpha1" not in cross.get("crossings_um", {}):
        raise ValueError("six_construction_crossings malformed")
    lean = doc["lean_certificate"]
    if not isinstance(lean, dict) or lean.get("status") != "PASS" or lean.get("theorem_count") != 12:
        raise ValueError("lean_certificate malformed")


def test_provenance_quarantine_and_target_replays():
    head = subprocess.run(
        ["git", "rev-parse", "HEAD"], cwd=REPO_ROOT, capture_output=True, text=True, check=True
    ).stdout.strip()
    assert subprocess.run(
        ["git", "merge-base", "--is-ancestor", "70cee3f", head], cwd=REPO_ROOT, check=False
    ).returncode == 0
    for bad in ("c3c4dca", "a0a5f68", "417c8be"):
        assert subprocess.run(
            ["git", "merge-base", "--is-ancestor", bad, head], cwd=REPO_ROOT, check=False
        ).returncode == 1

    handoff = json.loads(HANDOFF_PATH.read_text(encoding="utf-8"))
    for tid, row in handoff["provenance_and_replays"]["targets"].items():
        assert row["based_on_70cee3f"] is True, tid
        assert row["quarantine_clear"] is True, tid
        assert row["mirror_byte_identical_to_pinned"] or row["mirror_byte_identical_to_branch_tip"], tid
        assert row["pytest_rc"] == 0, tid


def test_21_row_2sigma_and_global_2d_crossover():
    handoff = json.loads(HANDOFF_PATH.read_text(encoding="utf-8"))
    stat = handoff["lee_table_11_4_audit"]
    s = stat["summary"]
    c = stat["constants"]

    assert s["row_count"] == 21
    assert s["max_abs_rel_err_sym_2sigma"] < 0.0032
    assert s["max_abs_rel_err_sym_p95"] > 0.019
    assert s["max_abs_rel_err_one_sided_2sigma"] > 0.0065
    assert 0.18 < c["null_one_sided_breakdown_rel"] < 0.19

    # First-principles global-2D Delta chi^2 = 2.87 + (mu/sig)^2 reproduces all 21 rows
    assert s["max_abs_halfwidth_rel_diff"] < 0.04
    assert abs(s["halfwidth_rel_diff_at_100um"]) < 0.005
    assert s["lambdas_narrower_than_1d_95_um"] == [79.0, 89.0, 100.0]


def test_six_constructions_and_calcite_v4_probes():
    handoff = json.loads(HANDOFF_PATH.read_text(encoding="utf-8"))
    cr = handoff["six_construction_crossings"]["crossings_um"]
    # Verify strict ordering of 6 attractive alpha=1 constructions
    order = [
        cr["1d_one_sided_95_alpha1"]["loglog_local"],
        cr["lee_abs_alpha95_alpha1"]["loglog_local"],
        cr["1d_two_sided_95_alpha1"]["loglog_local"],
        cr["1d_two_sided_2sigma_alpha1"]["loglog_local"],
        cr["lee_global_2d_plus_alpha95_alpha1"]["loglog_local"],
        cr["local_2d_sqrt6p17_alpha1"]["loglog_local"],
    ]
    assert order == sorted(order) and len(set(order)) == 6
    assert 38.62 < cr["lee_abs_alpha95_alpha1"]["loglog_local"] < 38.64
    assert 40.66 < cr["lee_global_2d_plus_alpha95_alpha1"]["loglog_local"] < 40.67
    assert abs(cr["lee_abs_alpha95_alpha1"]["loglog_local"] - cr["lee_abs_alpha95_alpha1"]["pchip_loglog"]) < 0.05

    cp = handoff["provenance_and_replays"]["calcite_v4_probes"]
    v = cp["boundary_and_straddle_verdicts"]
    assert v["yukawa_exact_38p6_point"] == "NO_EXCLUSION_FROM_THIS_RULE"
    assert v["yukawa_just_above_38p6"] == "PUBLISHED_SINGLE_YUKAWA_EXCLUSION"
    assert v["yukawa_exact_100_point"] == "PUBLISHED_SINGLE_YUKAWA_EXCLUSION"
    assert v["yukawa_straddle_lower"] == "UNRESOLVED_BOX_STRADDLE"
    assert v["yukawa_straddle_upper"] == "UNRESOLVED_BOX_STRADDLE"
    assert v["yukawa_straddle_alpha"] == "UNRESOLVED_BOX_STRADDLE"
    assert v["yukawa_below_alpha"] == "NO_EXCLUSION_FROM_THIS_RULE"
    assert v["circle_exact_30_point"] == "NO_EXCLUSION_FROM_THIS_RULE"
    assert v["circle_straddle_30_52"] == "UNRESOLVED_BOX_STRADDLE"
    assert v["circle_inside_32_37"] == "PUBLISHED_LEADING_MODE_EXCLUSION_ONLY"
    # Live mutation finding: unwrapped float 30.2 triggers false exclusion
    assert cp["flat_circle_unwrapped_float_is_bug"] is True


def test_dynamic_verdict_reachability_and_mutations():
    cases = [
        ([], "CONFIRMED"),
        ([{"severity": "MINOR"}], "CONFIRMED-WITH-MINOR-NOTES"),
        ([{"severity": "MAJOR"}], "AMENDED-WITH-MAJOR-CORRECTIONS"),
        ([{"severity": "CRITICAL"}], "AMENDED-WITH-CRITICAL-CORRECTIONS"),
    ]
    reached = {derive_verdict(rows)["verdict"] for rows, exp in cases if derive_verdict(rows)["verdict"] == exp}
    assert reached == set(VERDICT_CLASSES)
    with pytest.raises(ValueError):
        derive_verdict([{"severity": "UNKNOWN"}])

    handoff = json.loads(HANDOFF_PATH.read_text(encoding="utf-8"))
    no_maj = [f for f in handoff["findings"] if f["severity"] != "MAJOR"]
    assert derive_verdict(no_maj)["verdict"] == "CONFIRMED-WITH-MINOR-NOTES"
    with_crit = handoff["findings"] + [{"severity": "CRITICAL"}]
    assert derive_verdict(with_crit)["verdict"] == "AMENDED-WITH-CRITICAL-CORRECTIONS"


def test_lean_certificate_and_mutations():
    st = json.loads(LEAN_JSON.read_text(encoding="utf-8"))
    assert st["status"] == "PASS"
    assert st["pure_init_only"] is True
    assert st["warnings_count"] == 0
    assert st["theorem_count"] == len(EXPECTED_THEOREMS) == 12
    assert set(st["axioms_union"]).issubset(ALLOWED_AXIOMS)
    assert st["mutations_tested"] == 4
    assert st["mutations_rejected"] == 4


def test_figures_arial_only():
    png = HERE / "figures" / "lee_table11_4_stat_constructions.png"
    pdf = HERE / "figures" / "lee_table11_4_stat_constructions.pdf"
    assert png.exists() and png.stat().st_size > 20_000
    assert pdf.exists() and pdf.stat().st_size > 10_000
    fonts = check_pdf_fonts_arial_only(pdf)
    assert len(fonts) >= 1 and all("Arial" in f for f in fonts)


def test_every_field_handoff_tamper_and_hygiene():
    check_hygiene(HERE)
    handoff = json.loads(HANDOFF_PATH.read_text(encoding="utf-8"))
    _validate_handoff(handoff)

    tamper_values = {
        "schema": "bad_schema",
        "audit_id": "BAD",
        "auditor_handle": "bad",
        "auditor_model_family": "bad",
        "design_gate_sha256": "0" * 64,
        "verdict": "CONFIRMED",
        "severity_counts": {"CRITICAL": 0, "MAJOR": 0, "MINOR": 0, "VERIFIED_PASS": 0, "OPEN": 0},
        "findings": [],
        "provenance_and_replays": {},
        "lee_table_11_4_audit": {"summary": {"row_count": 0}},
        "six_construction_crossings": {"crossings_um": {}},
        "lean_certificate": {"status": "FAIL", "theorem_count": 0},
    }
    assert set(tamper_values.keys()) == set(handoff.keys())
    for key, bad_val in tamper_values.items():
        mutated = copy.deepcopy(handoff)
        mutated[key] = bad_val
        with pytest.raises(ValueError, match="."):
            _validate_handoff(mutated)
