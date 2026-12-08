"""Deterministic reproduction and audit verification driver for Wave 30 Track W30-Q.

Usage:
  python3 reproduce.py          # Full deterministic regeneration of all outputs & figures
  python3 reproduce.py --check  # Verify Task-0 freeze, pins, byte-identical replay, Lean, hygiene
"""

from __future__ import annotations

import argparse
import hashlib
import json
import re
import subprocess
import sys
from pathlib import Path
from typing import Any

import crosscheck_independent
import lean_verify
import make_figures
import p1_string_slopes
import p2_fifth_force_alpha_audit
import p3_coupled_ebao_cosmology
import p4_link1_and_verdict
import verdict

sys.dont_write_bytecode = True

HERE = Path(__file__).resolve().parent
REPO_ROOT = HERE.parent.parent
RESULTS_DIR = HERE / "results"
ARTIFACTS_DIR = REPO_ROOT / "artifacts" / "wave30-Q-string-quintessence-fifth-force-alpha-2026-12-06"

TASK0_FREEZE_COMMIT = "b8338d72c5749792410106ae59139db2203b55fd"
TASK0_FROZEN_SHA256 = {
    "conftest.py": "fcfbe83d52e5c4799f099ffb21af8be830bac79f42a1f262ef5a95fee6c2c39f",
    "decisions.tsv": "e85e1e6c815942f18f4eaff12b5fe56eb8d18c99f53200a58cdea487974f5a21",
    "design_gate.json": "ca758e1ed914d57850284d00dca248e99d62c9ecf01bae39dfde5ba5435d222a",
    "test_gate.py": "a64c0273be940897dc1a254ce7b25a3f1a70110add43e7364d7e9ab4e011b12f",
    "verdict.py": "1cc0ea50658336a6b39cd9a25584923a40194d21e23d873ce2a8da6449dc1066",
}


def _sha256(path: Path) -> str:
    return hashlib.sha256(path.read_bytes()).hexdigest()


def verify_task0_freeze() -> dict[str, Any]:
    results: dict[str, Any] = {}
    all_ok = True
    for fname, expected in TASK0_FROZEN_SHA256.items():
        p = HERE / fname
        actual = _sha256(p)
        diff_proc = subprocess.run(
            ["git", "diff", "--quiet", TASK0_FREEZE_COMMIT, "--", str(p.relative_to(REPO_ROOT))],
            cwd=REPO_ROOT,
        )
        ok = actual == expected and diff_proc.returncode == 0
        all_ok = all_ok and ok
        results[fname] = {"expected": expected, "actual": actual, "zero_byte_diff": diff_proc.returncode == 0, "ok": ok}
    if not all_ok:
        raise RuntimeError(f"Task-0 frozen gate integrity failed: {results}")
    return results


def verify_hygiene(root_dirs: list[Path]) -> dict[str, Any]:
    banned_tok = "o" + "r" + "x"
    secret_re = re.compile(r"(sk-[A-Za-z0-9]{20,}|ghp_[A-Za-z0-9]{20,}|AIza[0-9A-Za-z_-]{30,}|AKIA[0-9A-Z]{16})")
    home_re = re.compile(r"(/Users/[A-Za-z0-9._-]+/|/home/[A-Za-z0-9._-]+/)")

    scanned = 0
    for rdir in root_dirs:
        if not rdir.exists():
            continue
        for p in sorted(rdir.rglob("*")):
            if not p.is_file() or p.suffix.lower() in (".png", ".pdf"):
                continue
            txt = p.read_text(encoding="utf-8")
            scanned += 1
            if p.suffix.lower() == ".json":
                verdict.load_strict_json(p)
            if banned_tok in txt.lower():
                raise RuntimeError(f"Banned 3-letter token detected in {p}")
            if home_re.search(txt):
                raise RuntimeError(f"Hardcoded user-home path detected in {p}")
            if secret_re.search(txt):
                raise RuntimeError(f"Potential secret detected in {p}")
    return {"files_scanned": scanned, "banned_token_hits": 0, "home_path_hits": 0, "secret_hits": 0}


def build_handoff() -> dict[str, Any]:
    p1 = verdict.load_strict_json(RESULTS_DIR / "p1_string_slopes.json")
    p2 = verdict.load_strict_json(RESULTS_DIR / "p2_fifth_force_alpha_audit.json")
    p3 = verdict.load_strict_json(RESULTS_DIR / "p3_coupled_ebao_cosmology.json")
    p4 = verdict.load_strict_json(RESULTS_DIR / "p4_link1_and_verdict.json")
    xc = verdict.load_strict_json(RESULTS_DIR / "v1a_independent_crosscheck.json")
    ln = verdict.load_strict_json(RESULTS_DIR / "v1b_lean_status.json")
    fg = verdict.load_strict_json(RESULTS_DIR / "v2_figures_status.json")

    artifact_hashes = {}
    for rel in (
        "design_gate.json",
        "verdict.py",
        "test_gate.py",
        "p1_string_slopes.py",
        "p2_fifth_force_alpha_audit.py",
        "p3_coupled_ebao_cosmology.py",
        "p4_link1_and_verdict.py",
        "crosscheck_independent.py",
        "lean_verify.py",
        "make_figures.py",
        "lean/Wave30TrackQStringQuintessence.lean",
        "results/p1_string_slopes.json",
        "results/p2_fifth_force_alpha_audit.json",
        "results/p3_coupled_ebao_cosmology.json",
        "results/p4_link1_and_verdict.json",
        "results/v1a_independent_crosscheck.json",
        "results/v1b_lean_status.json",
        "results/v2_figures_status.json",
        "figures/fig1_slopes_ebao_and_hyperbolic.png",
        "figures/fig1_slopes_ebao_and_hyperbolic.pdf",
        "figures/fig2_fifth_force_alpha_guillotine_and_vise.png",
        "figures/fig2_fifth_force_alpha_guillotine_and_vise.pdf",
    ):
        fp = HERE / rel
        if fp.exists():
            artifact_hashes[rel] = _sha256(fp)

    handoff = {
        "schema_version": "wave30-Q-handoff-v1",
        "track_id": "wave30_Q_string_quintessence_fifth_force_alpha",
        "track_code": "W30-Q",
        "target_route2_cell": "N5b_asymptotic_rolling_quintessence_TCC",
        "task0_freeze_commit": TASK0_FREEZE_COMMIT,
        "verdict": p4["verdict_record"]["verdict"],
        "unified_survivor_count": p4["verdict_record"]["unified_survivor_count"],
        "obstructed_family_count": p4["verdict_record"]["obstructed_family_count"],
        "link3_full_pass_claimed": False,
        "link4_day0_pass_claimed": False,
        "gate_5_credit": "OPEN",
        "fabricated_proxy_spectrum_used": False,
        "refuted_w26_1_cited_as_valid": False,
        "remote_cloud_spend_usd": 0,
        "tracked_cloud_runs": 0,
        "key_measurements": {
            "lambda_crit_direct_ebao_95cl": p3["lambda_crit_ebao_95cl_exact"],
            "strong_ds_sqrt2_direct_ebao_dchi2": p3["benchmarks_120digit"][7]["delta_chi2_vs_cpl_ref"],
            "iia_hktt_direct_ebao_dchi2": p3["benchmarks_120digit"][8]["delta_chi2_vs_cpl_ref"],
            "iib_tree_flux_direct_ebao_dchi2": p3["benchmarks_120digit"][9]["delta_chi2_vs_cpl_ref"],
            "microscope_2sig_beta_m_max": p2["experimental_coupling_ceilings"]["microscope_2sigma"]["beta_m_max"],
            "filzinger_2sig_beta_alpha_max_n5b": p2["experimental_coupling_ceilings"]["kinematic_alpha_ceilings_by_slope"]["route2_n5b_witness_0p85"]["beta_alpha_max_atomic_clock_2sig"],
            "s6a_V5000_max_violation_factor": p2["scenarios"][5]["max_violation_factor"],
            "s6_V_min_microscope_2sig": p2["s6_local_n4_volume_thresholds"]["s6_V_min_microscope_2sig"],
            "light_volume_loop_vs_ISL_gap_dex": p1["fibred_cy3_regimes"]["light_volume_and_kl_vise"]["loop_vs_ISL_gap_dex"],
            "light_volume_loop_vs_CMP_gap_dex": p1["fibred_cy3_regimes"]["light_volume_and_kl_vise"]["loop_vs_CMP_gap_dex"],
            "f_term_overshoot_dex": p1["fibred_cy3_regimes"]["f_term_problem_1909_08625"]["log10_overshoot_orders_of_magnitude"],
            "axion_wgc_30TeV_log10_H_inf_max_MP": p1["hilltop_and_sdual"]["lvs_axion_hilltop_2112_10783"][0]["log10_H_inf_max_over_MP"],
            "hydra_na2_Z2_delta_neff": p3["dark_radiation_and_bhsr"]["dark_radiation_table"][1]["delta_N_eff_split_susy_Z2"],
        },
        "verification": {
            "crosscheck_passed": xc["all_passed"],
            "crosscheck_count": f"{xc['checks_passed']}/{xc['checks_total']}",
            "crosscheck_max_rel_err": xc["max_rel_err"],
            "lean_build_succeeded": ln["build_succeeded"],
            "lean_theorems": ln["theorem_count"],
            "lean_axiom_free": ln["axiom_free_theorem_count"],
            "lean_mutations_killed": f"{ln['mutations_killed']}/{ln['mutations_total']}",
            "figures_arial_only": fg["arial_only_verified"],
            "figures_300dpi": fg["dpi_300_verified"],
        },
        "artifact_sha256": artifact_hashes,
    }
    (HERE / "wave30_Q_handoff.json").write_text(
        json.dumps(handoff, indent=2, sort_keys=True) + "\n", encoding="utf-8"
    )
    return handoff


def main() -> None:
    parser = argparse.ArgumentParser()
    parser.add_argument("--check", action="store_true", help="Verify frozen gate, pins, deterministic replay, and hygiene")
    args = parser.parse_args()

    verify_task0_freeze()

    if args.check:
        # Snapshot existing deterministic JSON bytes before replay
        replay_files = [
            RESULTS_DIR / "p1_string_slopes.json",
            RESULTS_DIR / "p2_fifth_force_alpha_audit.json",
            RESULTS_DIR / "p4_link1_and_verdict.json",
            RESULTS_DIR / "v1a_independent_crosscheck.json",
            RESULTS_DIR / "v1b_lean_status.json",
            RESULTS_DIR / "v2_figures_status.json",
        ]
        before = {p.name: p.read_bytes() for p in replay_files}

        p1_string_slopes.run_pillar1()
        p2_fifth_force_alpha_audit.run_pillar2()
        crosscheck_independent.run_crosscheck()
        lean_verify.verify_lean()
        make_figures.run_figures()
        p4_res = p4_link1_and_verdict.run_pillar4(include_verification=True)

        for p in replay_files:
            after = p.read_bytes()
            if after != before[p.name]:
                raise RuntimeError(f"Non-deterministic replay mismatch in {p.name}")

        hyg = verify_hygiene([HERE, ARTIFACTS_DIR])
        if ARTIFACTS_DIR.exists():
            # Verify byte-parity of key mirrored deliverables
            for rel in (
                "report.md",
                "methods.md",
                "wave30_Q_handoff.json",
                "design_gate.json",
                "verdict.py",
                "results/p1_string_slopes.json",
                "results/p2_fifth_force_alpha_audit.json",
                "results/p3_coupled_ebao_cosmology.json",
                "results/p4_link1_and_verdict.json",
                "results/v1a_independent_crosscheck.json",
                "results/v1b_lean_status.json",
                "results/v2_figures_status.json",
                "figures/fig1_slopes_ebao_and_hyperbolic.png",
                "figures/fig1_slopes_ebao_and_hyperbolic.pdf",
                "figures/fig2_fifth_force_alpha_guillotine_and_vise.png",
                "figures/fig2_fifth_force_alpha_guillotine_and_vise.pdf",
            ):
                src = HERE / rel
                dst = ARTIFACTS_DIR / rel
                if src.exists():
                    if not dst.exists() or _sha256(src) != _sha256(dst):
                        raise RuntimeError(f"Artifacts mirror mismatch for {rel}")

        vr = p4_res["verdict_record"]
        assert vr["verdict"] == verdict.VERDICT_OBSTRUCTION, f"Unexpected verdict: {vr}"
        assert vr["all_gates_ok"] is True
        print(
            f"reproduce.py --check PASS | verdict={vr['verdict']} | "
            f"Task-0 freeze=OK (5/5) | replay=byte-identical (6/6) | hygiene={hyg}"
        )
    else:
        p1_string_slopes.run_pillar1()
        p3_coupled_ebao_cosmology.run_pillar3()
        p2_fifth_force_alpha_audit.run_pillar2()
        crosscheck_independent.run_crosscheck()
        lean_verify.verify_lean()
        make_figures.run_figures()
        p4_res = p4_link1_and_verdict.run_pillar4(include_verification=True)
        build_handoff()
        print("Full reproduction complete | verdict =", p4_res["verdict_record"]["verdict"])


if __name__ == "__main__":
    main()
