"""Wave 35 Track W35-C2 -- Full End-to-End Verification Test Suite.

Run with: pytest -W error
Verifies Task-0 freeze immutability, quarantine exclusions, Pillars 1-4 exact
results, independent zero-local-import cross-check, Pure-Init Lean 4.36.0
theorems and live mutations, 300-dpi Arial-only figures, strict RFC-8259 JSON,
hygiene scans (zero banned 3-letter token, zero home-path leaks, zero
publication talk), and 100% SHA-256 parity across track, repo artifacts/,
and scratch mirror.
"""

from __future__ import annotations

import hashlib
import json
import re
import subprocess
from fractions import Fraction
from pathlib import Path

TRACK_DIR = Path(__file__).resolve().parent
REPO_ROOT = TRACK_DIR.parents[1]
RESULTS_DIR = TRACK_DIR / "results"
ARTIFACT_NAME = "wave35-C2-5d-aps-eta-chiral-sm-dynamical-gravity-2026-12-07"
REPO_ARTIFACT_DIR = REPO_ROOT / "artifacts" / ARTIFACT_NAME
SCRATCH_MIRROR_DIR = (
    Path.home() / ".local" / "share" / "openresearch" / "files" / "scratch-db17dab4" / ARTIFACT_NAME
)

TASK0_COMMIT = "3c162d200537d8fed21949a3aa287f032f26af90"
TASK0_SHA256 = {
    "design_gate.json": "ee0fa153390440289f2dd7fcae8061952a318a044d5a0f5534e273f62d9e73cf",
    "verdict.py": "8e22081650d9a27434d5598195cf1c2daf423a6f64f487aa55219aaf82211211",
    "test_gate.py": "d78f216f1ffadc5050f569da9de8450c5854e26ebd7328bd963a377d245539c8",
    "conftest.py": "c1f4eb9da50cfcb5c92c2432bceb0b1d9b6358267d3ecd36c4052ebbc7f53d62",
}


def _load(rel: str) -> dict:
    return json.loads((TRACK_DIR / rel).read_text(encoding="utf-8"))


def test_task0_zero_byte_diff_and_sha256_parity() -> None:
    rel_track = TRACK_DIR.relative_to(REPO_ROOT).as_posix()
    for fname, expected in TASK0_SHA256.items():
        actual = hashlib.sha256((TRACK_DIR / fname).read_bytes()).hexdigest()
        assert actual == expected
        diff = subprocess.check_output(
            ["git", "diff", TASK0_COMMIT, "--", f"{rel_track}/{fname}"],
            cwd=REPO_ROOT,
        )
        assert diff == b""


def test_git_baseline_and_three_quarantined_commits() -> None:
    gate = _load("design_gate.json")
    rc_base = subprocess.run(
        ["git", "merge-base", "--is-ancestor", gate["baseline_commit"], "HEAD"],
        cwd=REPO_ROOT,
        check=False,
    ).returncode
    assert rc_base == 0
    for q in gate["quarantined_commits"]:
        rc = subprocess.run(
            ["git", "merge-base", "--is-ancestor", q, "HEAD"],
            cwd=REPO_ROOT,
            check=False,
        ).returncode
        assert rc == 1


def test_pillar1_5d_aps_curved_spin_results() -> None:
    p1 = _load("results/pillar1_5d_aps_curved_spin.json")
    assert p1["mpmath_dps"] >= 100
    assert p1["perturbative_I6_anomalies"]["sm_45_weyl_no_nuR"]["sum_BL_mixed_grav"] == "-3"
    assert p1["perturbative_I6_anomalies"]["sm_48_weyl_with_3nuR"]["sum_BL_mixed_grav"] == "0"
    assert p1["closed_5manifolds_exact"]["pure_gravity_closed_spin_5mfd"][
        "pure_4d_grav_framing_anomaly_exists_on_spin_5mfd"
    ] is False
    assert p1["closed_5manifolds_exact"]["K3_x_S1"]["sm_45_weyl"]["U1_BL_anomaly_free"] is False
    assert p1["closed_5manifolds_exact"]["K3_x_S1"]["sm_48_weyl"]["U1_BL_anomaly_free"] is True
    assert p1["closed_5manifolds_exact"]["CP2_x_S1_Spinc_3BL"]["sm_45_weyl"]["total_CP2_dirac_index"] == 9
    assert p1["closed_5manifolds_exact"]["CP2_x_S1_Spinc_3BL"]["sm_48_weyl"]["total_CP2_dirac_index"] == 12
    assert p1["closed_5manifolds_exact"]["RP5_Spin_Z4"]["sm_45_weyl"]["eta_WY_mod_1_exact"] == "13/16"
    assert p1["closed_5manifolds_exact"]["RP5_Spin_Z4"]["sm_48_weyl"]["anomaly_free"] is True
    assert p1["berger_pontryagin_symbolic"]["rational_part_exact"] == "42351/320000"
    assert p1["berger_pontryagin_symbolic"]["pi2_extrinsic_coeff_exact"] == "3/400"

    gal = p1["curved_5d_aps_galerkin"]
    assert gal["single_charges"]["q_1"]["bulk_diff_rel_err_at_min_delta"] < 0.01
    assert gal["multiplets"]["SU5_10_plus_5bar_1gen"]["ext1_quad_rel_err_vs_4d"] < 0.002
    assert gal["multiplets"]["SM_3gen_U1_Y_48weyl"]["ext1_quad_rel_err_vs_4d"] < 0.002
    assert gal["multiplets"]["SM_3gen_3BL_45weyl_ANOMALOUS"]["bulk_diff_rel_err_at_min_delta"] < 0.01
    assert gal["finite_H_obstruction_demo"]["finite_H_collapse_to_integer_eta_verified"] is True
    assert p1["summary_flags"]["p1_continuum_48_weyl_curved_phase_consistent"] is True
    assert p1["summary_flags"]["p1_finite_H_cutoff_obstructs_exact_continuum_phase"] is True


def test_pillar2_induced_gravity_ghost_and_cc() -> None:
    p2 = _load("results/pillar2_induced_gravity.json")
    assert p2["precision_mpmath_dps"] >= 100
    sd = p2["seeley_dewitt_rosters"]["SM_48_minimal_xi0"]
    assert sd["c_weyl_exact"] == "73/30"
    assert sd["a_euler_exact"] == "253/90"
    assert sd["c_r2_exact"] == "1/18"
    assert sd["k1_fermion_plus_vector_exact"] == "0"
    assert sd["str_a0_matter"] == -68
    assert sd["parity_odd_weyl_anomaly_2512_05545"] == 0

    s2a = p2["scenario_2A_pure_induced_gravity"]
    assert s2a["exact_fermion_vector_cancellation_48"] is True
    assert s2a["minimal_xi0_poles_48"]["regime"] == "TWO_REAL_SUB_CUTOFF_EUCLIDEAN_TACHYONS"

    s2b = p2["scenario_2B_local_stelle_quadratic_gravity"]
    assert s2b["ghost_residue_over_graviton"] == -1
    assert 3.601 < s2b["a1c_breach_threshold_M_over_M2"] < 3.602

    s2c = p2["scenario_2C_resummed_1loop_matter_self_energy"]
    assert s2c["universal_physical_sheet_pole_for_all_finite_Lambda"] is True
    assert 9.39 < s2c["lambda_crit_over_MP_48"] < 9.40

    cc = {b["label"]: b for b in p2["quartic_vacuum_energy_shift"]["benchmarks"]}
    assert cc["LHC_14TeV"]["overshoot_dex_PT_48"] > 62.0
    assert cc["W34C_SMG_3p29e15"]["overshoot_dex_PT_48"] > 107.0
    assert cc["M_P_reduced"]["overshoot_dex_PT_48"] > 119.0
    assert all(p2["pillar2_flags"].values())


def test_pillar3_and_pillar4_interface_and_governance() -> None:
    p3 = _load("results/pillar3_synthesis_and_verdict.json")
    p4 = _load("results/pillar4_wave25_link1.json")
    iface = _load("w35c2_interface.json")

    assert p3["option2_criteria_passed_count"] == 0
    assert p3["verdict_record"]["verdict"] == "SCOPED_OBSTRUCTION_CURVED_SLAB_GRAVITY"
    assert (
        p3["verdict_record"]["option_classification"]
        == "OPTION_3_MATTER_REGULATOR_NEEDING_INDEPENDENT_UV_GRAVITY_HOST"
    )
    assert iface["verdict"] == "SCOPED_OBSTRUCTION_CURVED_SLAB_GRAVITY"
    assert iface["standalone_option2_viable"] is False
    assert iface["continuum_48_weyl_matter_regulator_consistent"] is True

    gov = iface["governance"]
    assert gov["fabricated_proxy_spectrum_used"] is False
    assert gov["link1_full_pass"] is False
    assert gov["link3_full_pass"] is False
    assert gov["link4_day0_pass"] is False
    assert gov["gate5_credit"] == "OPEN"
    assert gov["remote_cloud_spend_usd"] == 0
    assert gov["tracked_cloud_runs"] == 0
    assert gov["unaudited_candidate_tags"]["2d7ad976"] == "W26-1R_UNAUDITED_CANDIDATE"
    assert "ab0ae252" in gov["excluded_refuted_commits"]

    assert p4["link1_status"]["link1_global_verdict"] == "LINK1-CONDITIONAL"
    assert p4["link1_status"]["a5_c4_mutations_killed"] == "30/30"
    assert len(p4["verified_inputs"]) == 5
    assert all(v["sha256_match"] for v in p4["verified_inputs"].values())
    assert Fraction(p4["common_constants"]["common_c1"]) == Fraction(2801, 100)


def test_independent_crosscheck_and_lean_certificate() -> None:
    xc = _load("results/crosscheck_results.json")
    assert xc["ast_audit"]["ast_zero_local_imports_verified"] is True
    assert xc["all_passed"] is True
    assert xc["checks_passed"] == xc["checks_total"] >= 18
    assert xc["max_rel_err"] < 1e-11

    ln = _load("results/lean_status.json")
    assert "4.36.0" in ln["lean_version"]
    assert ln["pure_init_only"] is True
    assert ln["external_imports_count"] == 0
    assert ln["sorry_count"] == 0
    assert ln["admit_count"] == 0
    assert ln["axiom_decl_count"] == 0
    assert ln["classical_choice_used"] is False
    assert ln["native_decide_used"] is False
    assert ln["warnings_count"] == 0
    assert ln["compiled_cleanly"] is True
    assert ln["theorems_total"] >= 15
    assert ln["live_mutations_rejected"] == ln["live_mutations_total"] >= 6


def test_figures_300dpi_and_arial_only() -> None:
    fa = _load("results/figure_audit.json")
    assert fa["figures_count"] >= 2
    assert fa["dpi"] == 300
    assert fa["all_arial_only"] is True
    for info in fa["figures"].values():
        assert info["arial_only_verified"] is True
        assert abs(info["png_info"]["dpi_x"] - 300.0) < 0.5
        assert (TRACK_DIR / info["png_rel_path"]).is_file()
        assert (TRACK_DIR / info["pdf_rel_path"]).is_file()


def test_strict_rfc8259_zero_banned_token_zero_home_leak_and_no_pub_talk() -> None:
    banned_token = "".join(["o", "r", "x"])
    banned_re = re.compile(rf"\b{banned_token}\b", re.IGNORECASE)
    home_str = str(Path.home())
    text_exts = {".py", ".json", ".md", ".lean", ".txt", ""}

    for root in (TRACK_DIR, REPO_ARTIFACT_DIR, SCRATCH_MIRROR_DIR):
        assert root.is_dir(), f"Expected directory missing: {root.name}"
        for p in sorted(root.rglob("*")):
            if not p.is_file() or "__pycache__" in p.parts or ".pytest_cache" in p.parts:
                continue
            if p.suffix.lower() in text_exts or p.name == "SHA256SUMS":
                raw = p.read_text(encoding="utf-8")
                assert banned_re.search(raw) is None, f"Banned 3-letter token in {p.name}"
                assert home_str not in raw, f"Home path leak in {p.name}"
                if p.suffix.lower() == ".json":
                    def _bad(val: str) -> None:
                        raise ValueError(f"Non-RFC-8259 constant {val}")

                    obj = json.loads(raw, parse_constant=_bad)
                    json.dumps(obj, allow_nan=False)

    report_text = (TRACK_DIR / "report.md").read_text(encoding="utf-8")
    assert "`$0`" in report_text
    # Ensure no publication / journal / preprint / manuscript recommendations in report
    pub_re = re.compile(r"\b(submit to|target journal|preprint|arXiv submission|publish|manuscript draft)\b", re.IGNORECASE)
    assert pub_re.search(report_text) is None, "Forbidden publication talk detected in report.md"


def test_artifact_and_scratch_mirror_100_percent_sha256_parity() -> None:
    def map_hashes(root: Path) -> dict[str, str]:
        return {
            p.relative_to(root).as_posix(): hashlib.sha256(p.read_bytes()).hexdigest()
            for p in sorted(root.rglob("*"))
            if p.is_file()
        }

    repo_map = map_hashes(REPO_ARTIFACT_DIR)
    mirror_map = map_hashes(SCRATCH_MIRROR_DIR)
    assert repo_map == mirror_map
    assert "SHA256SUMS" in repo_map
    assert "report.md" in repo_map
    assert "w35c2_interface.json" in repo_map
    for line in (REPO_ARTIFACT_DIR / "SHA256SUMS").read_text(encoding="utf-8").splitlines():
        if not line.strip():
            continue
        expected, rel = line.split("  ", 1)
        assert repo_map[rel] == expected
        assert mirror_map[rel] == expected
