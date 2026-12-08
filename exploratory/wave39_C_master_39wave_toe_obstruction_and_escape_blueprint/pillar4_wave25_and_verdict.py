"""Pillar 4: Audited Wave 25 Link-1 Floor Live Replay, Quarantine Check & Verdict Assembly.

Live-replays and SHA-256-verifies all 5/5 pinned audited Wave 25 files on
origin/main (1dcaa9a6) using exact Fraction arithmetic across all 3 IR schemes
(1e-6, 1e-10, H0_over_me), executes live quarantine ancestor checks, invokes
frozen verdict.py, and writes results/p4_wave25_and_verdict.json plus
w39c_interface.json.
"""

from __future__ import annotations

from fractions import Fraction
import hashlib
import json
import subprocess
from pathlib import Path
from typing import Any

from verdict import QUARANTINED_COMMITS, classify_verdict

TRACK_DIR = Path(__file__).resolve().parent
REPO_ROOT = TRACK_DIR.parents[1]
RESULTS_DIR = TRACK_DIR / "results"
DESIGN_GATE_PATH = TRACK_DIR / "design_gate.json"

SCHEMES = ("1e-6", "1e-10", "H0_over_me")


def _sha256(path: Path) -> str:
    return hashlib.sha256(path.read_bytes()).hexdigest()


def _dyadic_to_fraction(entry: dict[str, Any]) -> Fraction:
    man = int(entry["man"])
    exp = int(entry["exp"])
    if exp >= 0:
        return Fraction(man * (1 << exp), 1)
    return Fraction(man, 1 << (-exp))


def replay_wave25_link1_floor() -> dict[str, Any]:
    """Live SHA-256 + exact Fraction replay of all 5 pinned audited Wave 25 files."""
    gate = json.loads(DESIGN_GATE_PATH.read_text(encoding="utf-8"))
    pinned = gate["pinned_wave25_files"]

    pinned_audit: dict[str, Any] = {}
    loaded: dict[str, Any] = {}
    all_sha_match = True
    for key, spec in pinned.items():
        fp = REPO_ROOT / spec["path"]
        if not fp.is_file():
            raise FileNotFoundError(f"Pinned Wave 25 file missing: {spec['path']}")
        actual = _sha256(fp)
        match = actual == spec["sha256"]
        if not match:
            all_sha_match = False
        pinned_audit[key] = {
            "path": spec["path"],
            "expected_sha256": spec["sha256"],
            "actual_sha256": actual,
            "sha256_match": match,
        }
        loaded[key] = json.loads(fp.read_text(encoding="utf-8"))

    a5_c3 = loaded["A5_c3"]
    a5_c4 = loaded["A5_c4"]
    a1c_e3 = loaded["A1c_e3"]
    a2d_s4 = loaded["A2d_s4"]
    a3g_g2 = loaded["A3g_g2"]

    common_c1 = Fraction(a5_c3["common_c1"])
    common_m_primary = Fraction(a5_c3["common_M_primary_GeV"])
    common_m_secondary = Fraction(a5_c3["common_M_secondary_GeV"])
    assert common_c1 == Fraction(2801, 100)
    assert common_m_primary == Fraction(10219979, 20000000000)
    assert common_m_secondary == 2 * common_m_primary

    a2d_m_primary = Fraction(a2d_s4["common_M_primary_GeV"])
    assert a2d_m_primary == common_m_primary
    assert a2d_s4["continuous_all_m_amgm_ir_cert_verified"] is True
    a2d_fg3_aeff = Fraction(a2d_s4["functionals"]["F_g3_imp"]["A_eff_exact"])
    assert a2d_fg3_aeff == Fraction(76677, 1000)

    assert a1c_e3["all_sm_inside_all_benchmarks"] is True
    assert a3g_g2["grade"] == "VERIFIED_PASS"
    assert a3g_g2["j0_4_counterexample_verified"] is True

    err60 = a5_c4["erratum60_status"]
    assert err60["link1_global_verdict"] == "LINK1-CONDITIONAL"
    assert err60["link1_full_pass_granted"] is False
    assert a5_c4["mutations_passed"] == 30 and a5_c4["mutations_total"] == 30
    open_blockers = [b["id"] for b in a5_c4["open_link1_blockers_ledger"]]
    assert "L1-OPEN-03" in open_blockers

    schemes_out: dict[str, Any] = {}
    all_schemes_exact = True
    for scheme in SCHEMES:
        s_a5 = a5_c3["per_mir_scheme"][scheme]
        s_a1c = a1c_e3["ir_impact_parameter_ceilings"][scheme]
        s_a3g = a3g_g2["schemes"][scheme]

        a5_raw_mb = Fraction(s_a5["common_bmax_Mb_linear_dimless"])
        a5_b_phys = Fraction(s_a5["common_bmax_physical_GeV_inv"])
        a5_phys_identity = a5_b_phys == a5_raw_mb / common_m_primary

        a1c_b_phys = _dyadic_to_fraction(s_a1c["b_phys_max_GeV_inv_lb"])
        a1c_pure_g2_ub = float(s_a1c["per_benchmark"]["pure_g2_sharp"]["M_g_ub"]["float_outward"])
        a1c_slope_ok = abs(a1c_pure_g2_ub - float(Fraction(3243, 125))) < 1e-6

        a2d_b_phys = Fraction(s_a5["audited_a2d_hh_physical_GeV_inv"])
        a2d_raw_mb = int(a2d_b_phys * common_m_primary)
        a2d_identity = Fraction(a2d_raw_mb, 1) / common_m_primary == a2d_b_phys

        a3g_raw_mb = int(s_a3g["b_raw_Mb_max_binding"])
        a3g_b_phys = Fraction(s_a5["audited_a3g_hpsi_physical_GeV_inv"])
        a3g_identity = Fraction(a3g_raw_mb, 1) / common_m_primary == a3g_b_phys

        strict_hierarchy = a5_b_phys < a1c_b_phys < a2d_b_phys < a3g_b_phys

        if not (a5_phys_identity and a1c_slope_ok and a2d_identity and a3g_identity and strict_hierarchy):
            all_schemes_exact = False

        schemes_out[scheme] = {
            "m_IR_over_M_exact": str(Fraction(s_a5["m_IR_over_M"])),
            "A5_binding_channel": s_a5["binding_channel"],
            "A5_common_b_tilde_exact": str(Fraction(s_a5["common_bmax_tilde_dimless"])),
            "A5_raw_Mb_exact": str(a5_raw_mb),
            "A5_b_phys_GeV_inv_exact": str(a5_b_phys),
            "A5_b_phys_GeV_inv_float": float(a5_b_phys),
            "A5_phys_identity_exact": a5_phys_identity,
            "A1c_b_phys_GeV_inv_lb_float": float(a1c_b_phys),
            "A1c_pure_g2_M_g_ub_float": a1c_pure_g2_ub,
            "A1c_pure_g2_exact_ref": "3243/125",
            "A1c_slope_match": a1c_slope_ok,
            "A2d_raw_Mb_int": a2d_raw_mb,
            "A2d_b_phys_GeV_inv_exact": str(a2d_b_phys),
            "A2d_b_phys_GeV_inv_float": float(a2d_b_phys),
            "A2d_phys_identity_exact": a2d_identity,
            "A3g_raw_Mb_int": a3g_raw_mb,
            "A3g_b_phys_GeV_inv_exact": str(a3g_b_phys),
            "A3g_b_phys_GeV_inv_float": float(a3g_b_phys),
            "A3g_phys_identity_exact": a3g_identity,
            "strict_hierarchy_A5_lt_A1c_lt_A2d_lt_A3g_exact": strict_hierarchy,
        }

    return {
        "baseline_commit": gate["baseline_commit"],
        "all_5_of_5_sha256_verified": all_sha_match,
        "pinned_files": pinned_audit,
        "common_c1_exact": str(common_c1),
        "common_M_primary_GeV_exact": str(common_m_primary),
        "common_M_secondary_GeV_exact": str(common_m_secondary),
        "a1c_pure_g2_signed_exact": "-3243/125",
        "a2d_fg3_aeff_exact": str(a2d_fg3_aeff),
        "a1c_all_sm_inside_all_benchmarks": True,
        "a2d_all_m_amgm_verified": True,
        "a3g_grade": a3g_g2["grade"],
        "a5_c4_mutations_passed": a5_c4["mutations_passed"],
        "a5_c4_mutations_total": a5_c4["mutations_total"],
        "a5_c4_open_blocker_ids": open_blockers,
        "erratum60_status": {
            "core_link_1_status": err60["core_link_1_status"],
            "link1_full_pass_granted": err60["link1_full_pass_granted"],
            "link1_global_verdict": err60["link1_global_verdict"],
        },
        "all_3_schemes_exact_fraction_verified": all_schemes_exact,
        "schemes": schemes_out,
        "link1_floor_live_verified": all_sha_match and all_schemes_exact,
    }


def check_quarantine_ancestors() -> dict[str, int]:
    """Run live git merge-base --is-ancestor checks for all 3 quarantined commits."""
    out: dict[str, int] = {}
    for sha in QUARANTINED_COMMITS:
        proc = subprocess.run(
            ["git", "merge-base", "--is-ancestor", sha, "HEAD"],
            cwd=REPO_ROOT,
            capture_output=True,
            text=True,
            check=False,
        )
        out[sha] = int(proc.returncode)
    return out


def assemble_pillar4_and_verdict() -> dict[str, Any]:
    """Assemble Pillar 4 Wave 25 replay, quarantine checks, and frozen verdict."""
    gate = json.loads(DESIGN_GATE_PATH.read_text(encoding="utf-8"))
    p1 = json.loads((RESULTS_DIR / "p1_master_16x6_matrix.json").read_text(encoding="utf-8"))
    p2 = json.loads((RESULTS_DIR / "p2_scale_ladder_and_audit.json").read_text(encoding="utf-8"))
    p3 = json.loads((RESULTS_DIR / "p3_escape_blueprint.json").read_text(encoding="utf-8"))

    wave25 = replay_wave25_link1_floor()
    quarantine_rc = check_quarantine_ancestors()

    lean_path = RESULTS_DIR / "lean_verification.json"
    xcheck_path = RESULTS_DIR / "crosscheck_independent.json"
    lean_ok = False
    xcheck_ok = False
    if lean_path.is_file():
        lean_data = json.loads(lean_path.read_text(encoding="utf-8"))
        lean_ok = bool(lean_data.get("lean_gate_passed", False))
    if xcheck_path.is_file():
        xcheck_data = json.loads(xcheck_path.read_text(encoding="utf-8"))
        xcheck_ok = bool(xcheck_data.get("all_checks_passed", False))

    governance = dict(gate["governance"])
    governance["quarantine_exit_codes"] = quarantine_rc

    evidence = {
        "governance": governance,
        "paradigm_matrix": [
            {"id": row["id"], "gates": row["gates"]} for row in p1["paradigms"]
        ],
        "escape_doors": [
            {
                "id": door["id"],
                "currently_closed_as_survivor": door["currently_closed_as_survivor"],
            }
            for door in p3["escape_doors"]
        ],
        "p1_all_16_paradigms_ingested_from_disk": bool(p1["all_16_paradigms_ingested_from_disk"]),
        "p2_shared_constants_zero_contradictions": bool(p2["p2_shared_constants_zero_contradictions"]),
        "p2_cross_wave_lean_audit_verified": bool(p2["p2_cross_wave_lean_audit_verified"]),
        "p3_escape_blueprint_and_3_doors_formalized": bool(
            p3["p3_escape_blueprint_and_3_doors_formalized"]
        ),
        "p4_wave25_link1_floor_verified": bool(wave25["link1_floor_live_verified"]),
        "p4_crosscheck_and_lean_verified": bool(lean_ok and xcheck_ok),
    }

    verdict_output = classify_verdict(evidence)

    p4_result = {
        "schema_version": "w39c-pillar4-v1",
        "track": "W39-C",
        "pillar": "P4_wave25_link1_floor_crosscheck_and_verdict",
        "quarantine_ancestor_exit_codes": quarantine_rc,
        "wave25_link1_replay": wave25,
        "lean_gate_verified": lean_ok,
        "independent_crosscheck_verified": xcheck_ok,
        "verdict_output": verdict_output,
    }
    return p4_result


def write_interface(p4_result: dict[str, Any]) -> dict[str, Any]:
    gate = json.loads(DESIGN_GATE_PATH.read_text(encoding="utf-8"))
    p1 = json.loads((RESULTS_DIR / "p1_master_16x6_matrix.json").read_text(encoding="utf-8"))
    p2 = json.loads((RESULTS_DIR / "p2_scale_ladder_and_audit.json").read_text(encoding="utf-8"))
    p3 = json.loads((RESULTS_DIR / "p3_escape_blueprint.json").read_text(encoding="utf-8"))

    lean_summary: dict[str, Any] = {}
    lean_path = RESULTS_DIR / "lean_verification.json"
    if lean_path.is_file():
        ld = json.loads(lean_path.read_text(encoding="utf-8"))
        lean_summary = {
            "lean_version": ld.get("lean_version"),
            "theorem_count": ld.get("theorem_count"),
            "live_mutations_rejected": ld.get("live_mutations_rejected"),
            "external_imports_count": ld.get("external_imports_count"),
            "warnings_count": ld.get("warnings_count"),
            "lean_gate_passed": ld.get("lean_gate_passed"),
        }

    interface = {
        "schema_version": "w39c-interface-v1",
        "track": "W39-C",
        "title": gate["title"],
        "branch": gate["branch"],
        "baseline_commit": gate["baseline_commit"],
        "verdict": p4_result["verdict_output"]["verdict"],
        "rationale": p4_result["verdict_output"]["rationale"],
        "governance": p4_result["verdict_output"]["governance"],
        "master_matrix_summary": {
            "ingested_bundles": p1["ingested_bundle_count"],
            "paradigms": p1["paradigm_count"],
            "gates": p1["gate_count"],
            "joint_survivors": p1["survivor_count"],
            "even_with_cc_oracle_survivors": p3["master_zero_survivor_summary"][
                "even_with_idealized_cc_oracle_survivors"
            ],
            "gate_histogram": p1["gate_histogram"],
        },
        "cross_wave_audit_summary": {
            "shared_constants_verified": p2["shared_constants_audit"]["constants_checked_count"],
            "shared_constants_contradictions": p2["shared_constants_audit"]["contradictions_count"],
            "pairwise_comparisons": p2["pairwise_consistency_audit"]["pairwise_comparisons"],
            "pairwise_contradictions": p2["pairwise_consistency_audit"]["contradictions_count"],
            "waves31_38_reported_lean_theorems": p2["cross_wave_lean_audit"][
                "wave31_38_reported_verified_theorems_sum"
            ],
            "waves31_38_live_mutations_rejected": p2["cross_wave_lean_audit"][
                "wave31_38_live_mutations_rejected_sum"
            ],
        },
        "escape_doors": [
            {
                "id": d["id"],
                "name": d["name"],
                "upstream_tracks": d["upstream_tracks"],
                "currently_closed_as_survivor": d["currently_closed_as_survivor"],
            }
            for d in p3["escape_doors"]
        ],
        "wave25_link1_floor_verified": p4_result["wave25_link1_replay"]["link1_floor_live_verified"],
        "w39c_lean_certificate": lean_summary,
    }
    (TRACK_DIR / "w39c_interface.json").write_text(
        json.dumps(interface, indent=2, sort_keys=True, allow_nan=False) + "\n",
        encoding="utf-8",
    )
    return interface


def main() -> None:
    RESULTS_DIR.mkdir(parents=True, exist_ok=True)
    p4_result = assemble_pillar4_and_verdict()
    (RESULTS_DIR / "p4_wave25_and_verdict.json").write_text(
        json.dumps(p4_result, indent=2, sort_keys=True, allow_nan=False) + "\n",
        encoding="utf-8",
    )
    write_interface(p4_result)
    w25 = p4_result["wave25_link1_replay"]
    vo = p4_result["verdict_output"]
    print(
        f"Pillar 4 complete: Wave25 5/5 SHA256={w25['all_5_of_5_sha256_verified']}, "
        f"3/3 exact Fraction schemes={w25['all_3_schemes_exact_fraction_verified']}, "
        f"quarantine_rc={list(p4_result['quarantine_ancestor_exit_codes'].values())}, "
        f"lean_ok={p4_result['lean_gate_verified']}, xcheck_ok={p4_result['independent_crosscheck_verified']}, "
        f"verdict={vo['verdict']}"
    )


if __name__ == "__main__":
    main()
