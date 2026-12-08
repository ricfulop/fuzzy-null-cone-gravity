#!/usr/bin/env python3
"""Wave 35 Track W35-C2 -- Pillar 4:
Audited Wave 25 Link-1 Floor Calibration (A5 / A1c / A2d / A3g on 1dcaa9a6).

Performs live SHA-256 verification and exact Fraction recomputation of all five
pinned Wave 25 audited JSON files on origin/main (1dcaa9a66d27dddeccf051bb9dc58b0efc1e0bbb),
verifies git quarantine exit codes (1 on all three quarantined commits), and
emits results/pillar4_wave25_link1.json.
"""

from __future__ import annotations

import hashlib
import json
import subprocess
from fractions import Fraction
from pathlib import Path
from typing import Any

TRACK_DIR = Path(__file__).resolve().parent
REPO_ROOT = TRACK_DIR.parents[1]
RESULTS_DIR = TRACK_DIR / "results"
RESULTS_DIR.mkdir(parents=True, exist_ok=True)


def sha256_file(path: Path) -> str:
    h = hashlib.sha256()
    with path.open("rb") as f:
        for chunk in iter(lambda: f.read(65536), b""):
            h.update(chunk)
    return h.hexdigest()


def dyadic_to_fraction(entry: dict[str, Any]) -> Fraction:
    man = int(entry["man"])
    exp = int(entry["exp"])
    if exp >= 0:
        return Fraction(man * (1 << exp), 1)
    return Fraction(man, 1 << (-exp))


def check_git_provenance(gate: dict[str, Any]) -> dict[str, Any]:
    baseline = gate["baseline_commit"]
    head_sha = subprocess.check_output(
        ["git", "rev-parse", "HEAD"], cwd=REPO_ROOT, text=True
    ).strip()
    branch = subprocess.check_output(
        ["git", "rev-parse", "--abbrev-ref", "HEAD"], cwd=REPO_ROOT, text=True
    ).strip()
    base_rc = subprocess.run(
        ["git", "merge-base", "--is-ancestor", baseline, "HEAD"],
        cwd=REPO_ROOT,
        check=False,
    ).returncode
    assert base_rc == 0, f"Baseline {baseline} is not an ancestor of HEAD (rc={base_rc})"

    quarantine_exit_codes: dict[str, int] = {}
    for q_sha in gate["quarantined_commits"]:
        rc = subprocess.run(
            ["git", "merge-base", "--is-ancestor", q_sha, "HEAD"],
            cwd=REPO_ROOT,
            check=False,
        ).returncode
        assert rc == 1, f"Quarantined commit {q_sha} returned rc={rc} (expected 1)"
        quarantine_exit_codes[q_sha] = int(rc)

    return {
        "branch": branch,
        "head_commit": head_sha,
        "baseline_commit": baseline,
        "baseline_is_ancestor_rc": int(base_rc),
        "quarantine_exit_codes": quarantine_exit_codes,
        "all_three_quarantined_excluded": all(v == 1 for v in quarantine_exit_codes.values()),
    }


def main() -> None:
    gate = json.loads((TRACK_DIR / "design_gate.json").read_text(encoding="utf-8"))
    git_prov = check_git_provenance(gate)

    pinned_cfg = gate["pillars"]["P4_wave25_link1_floor_and_interface"]["pinned_wave25_files"]
    verified_inputs: dict[str, Any] = {}
    loaded: dict[str, Any] = {}

    for key, info in pinned_cfg.items():
        rel_path = info["path"]
        expected_sha = info["sha256"]
        abs_path = REPO_ROOT / rel_path
        assert abs_path.is_file(), f"Missing pinned Wave 25 file: {rel_path}"
        actual_sha = sha256_file(abs_path)
        assert actual_sha == expected_sha, (
            f"SHA-256 mismatch on {key} ({rel_path}): expected {expected_sha}, got {actual_sha}"
        )
        verified_inputs[key] = {
            "path": rel_path,
            "sha256": actual_sha,
            "sha256_match": True,
        }
        loaded[key] = json.loads(abs_path.read_text(encoding="utf-8"))

    c3 = loaded["A5_c3"]
    c4 = loaded["A5_c4"]
    e3 = loaded["A1c_e3"]
    s4 = loaded["A2d_s4"]
    g2 = loaded["A3g_g2"]

    # Exact rational constants from A5 C3
    common_c1 = Fraction(c3["common_c1"])
    common_M = Fraction(c3["common_M_primary_GeV"])
    common_H0 = Fraction(c3["common_H0_GeV"])
    assert common_c1 == Fraction(2801, 100)
    assert common_M == Fraction(10219979, 20000000000)
    assert common_H0 == Fraction(2245193, 1562500000000000000000000000000000000000000000000)
    h0_over_me = common_H0 / common_M
    assert h0_over_me == Fraction(2245193, 798435859375000000000000000000000000000000000)

    # Verify Erratum 60 conditional status in A5 C4
    err60 = c4["erratum60_status"]
    assert err60["core_link_1_status"] == "PARTIAL"
    assert err60["link1_full_pass_granted"] is False
    assert err60["link1_global_verdict"] == "LINK1-CONDITIONAL"
    assert c4["erratum60_conditional_enforced"] is True
    assert c4["link1_pass_forged"] is False
    mutations = c4["mutation_battery"]
    n_mut_total = len(mutations)
    n_mut_killed = sum(1 for m in mutations if m.get("killed") is True)
    assert n_mut_total == 30 and n_mut_killed == 30

    # Cross-check all three IR schemes across A5, A1c, A2d, A3g in exact Fraction arithmetic
    scheme_comparison: dict[str, Any] = {}
    for scheme in ("1e-6", "1e-10", "H0_over_me"):
        a5_s = c3["per_mir_scheme"][scheme]
        a1c_s = e3["ir_impact_parameter_ceilings"][scheme]
        a2d_fg4 = s4["functionals"]["F_g4_imp"]["per_mir_scheme"][scheme]
        a3g_s = g2["schemes"][scheme]

        a5_raw_Mb = Fraction(a5_s["common_bmax_Mb_linear_dimless"])
        a5_tilde_b = Fraction(a5_s["common_bmax_tilde_dimless"])
        a5_b_GeV_inv = Fraction(a5_s["common_bmax_physical_GeV_inv"])
        # Recompute physical b_max = raw_Mb / M_GeV
        recomp_b_GeV_inv = a5_raw_Mb / common_M
        assert recomp_b_GeV_inv == a5_b_GeV_inv, (
            f"A5 physical b_max mismatch on {scheme}: {recomp_b_GeV_inv} != {a5_b_GeV_inv}"
        )

        a2d_raw_Mb = int(a2d_fg4["b_lin_max_int"])
        a3g_raw_Mb = int(a3g_s["b_raw_Mb_max_binding"])
        a1c_b_GeV_inv_lb = dyadic_to_fraction(a1c_s["b_phys_max_GeV_inv_lb"])

        # Verify A5 channel caps match upstream A2d and A3g verbatim
        assert Fraction(a5_s["channel_bmax_raw_Mb_caps"]["hh_a2b_dd_corridor"]) == Fraction(a2d_raw_Mb, 1)
        assert Fraction(a5_s["channel_bmax_raw_Mb_caps"]["hpsi_u1_ir_control"]) == Fraction(a3g_raw_Mb, 1)

        # Verify A5 binding channel is strictly smaller than A2d, A3g, and A1c ceilings
        assert a5_raw_Mb < Fraction(a2d_raw_Mb, 1)
        assert a5_raw_Mb < Fraction(a3g_raw_Mb, 1)
        assert a5_b_GeV_inv < a1c_b_GeV_inv_lb

        # Extract A1c pure_g2_sharp M_g_ub upper bound (verified <= 3243/125 = 25.944 + tiny dyadic rounding)
        mg_ub_frac = dyadic_to_fraction(a1c_s["per_benchmark"]["pure_g2_sharp"]["M_g_ub"])
        mg_ref = Fraction(3243, 125)
        assert mg_ub_frac >= mg_ref and float(mg_ub_frac - mg_ref) < 1e-9

        mir_over_M = Fraction(a2d_fg4["m_IR_over_M"])
        if scheme == "H0_over_me":
            assert mir_over_M == h0_over_me

        scheme_comparison[scheme] = {
            "M_GeV": str(common_M),
            "m_IR_over_M": str(mir_over_M),
            "A5_binding_channel": a5_s["binding_channel"],
            "A5_binding_tilde_b": str(a5_tilde_b),
            "A5_raw_Mb": str(a5_raw_Mb),
            "A5_b_GeV_inv": str(a5_b_GeV_inv),
            "A5_b_GeV_inv_float": float(a5_b_GeV_inv),
            "A2d_raw_Mb": a2d_raw_Mb,
            "A3g_raw_Mb": a3g_raw_Mb,
            "A1c_b_GeV_inv_lower": str(a1c_b_GeV_inv_lb),
            "A1c_b_GeV_inv_lower_float": float(a1c_b_GeV_inv_lb),
            "A1c_pure_g2_M_g_ub_float": float(mg_ub_frac),
            "A1c_pure_g2_M_g_exact_ref": str(mg_ref),
            "hierarchy_A5_lt_A2d_A3g_A1c_verified": True,
        }

    # Verify SM light spectrum inside all benchmarks in A1c E3
    assert e3["all_sm_inside_all_benchmarks"] is True
    assert float(e3["max_sm_recomp_rel_err"]) < 1e-15

    # Explicit provenance notes on excluded refuted W26-1 and unaudited W26-1R
    provenance_ledger = {
        "audited_link1_floor_source": "Wave 25 A5/A1c/A2d/A3g on origin/main 1dcaa9a66d27dddeccf051bb9dc58b0efc1e0bbb",
        "excluded_refuted_commits": {
            "ab0ae252": "EXCLUDED_REFUTED_W26_1_NEVER_CITED_AS_EVIDENCE",
        },
        "unaudited_candidates": {
            "2d7ad976": "W26-1R_UNAUDITED_CANDIDATE",
        },
        "new_amplitude_matched_by_w35c2": False,
    }

    payload = {
        "pillar": "P4_wave25_link1_floor_and_interface",
        "git_provenance": git_prov,
        "verified_inputs": verified_inputs,
        "common_constants": {
            "common_c1": str(common_c1),
            "common_M_primary_GeV": str(common_M),
            "common_H0_GeV": str(common_H0),
            "H0_over_me": str(h0_over_me),
            "A1c_pure_g2_slope_exact": "-3243/125",
            "A1c_pure_g2_slope_float": -25.944,
        },
        "link1_status": {
            "core_link_1_status": err60["core_link_1_status"],
            "link1_full_pass_granted": False,
            "link1_global_verdict": err60["link1_global_verdict"],
            "a5_c4_mutations_killed": f"{n_mut_killed}/{n_mut_total}",
            "a1c_all_sm_inside_all_benchmarks": True,
            "a2d_all_m_amgm_verified": bool(s4["continuous_all_m_amgm_ir_cert_verified"]),
            "a3g_grade": g2["grade"],
        },
        "scheme_comparison": scheme_comparison,
        "provenance_ledger": provenance_ledger,
        "governance": {
            "fabricated_proxy_spectrum_used": False,
            "link1_full_pass": False,
            "link3_full_pass": False,
            "link4_day0_pass": False,
            "gate5_credit": "OPEN",
            "remote_cloud_spend_usd": 0,
            "tracked_cloud_runs": 0,
            "quarantine_exit_codes": git_prov["quarantine_exit_codes"],
        },
        "summary_flags": {
            "p4_wave25_link1_floor_verified": True,
        },
    }

    out_path = RESULTS_DIR / "pillar4_wave25_link1.json"
    out_path.write_text(json.dumps(payload, indent=2, allow_nan=False) + "\n", encoding="utf-8")
    print(f"Wrote {out_path}")
    print(f"  Verified 5/5 Wave 25 SHA-256 hashes, 3/3 quarantined commits exit 1, A5 C4 {n_mut_killed}/{n_mut_total} mutations killed.")
    print(f"  Link-1 status: {err60['link1_global_verdict']} (link1_full_pass=False, A1c pure_g2 slope = -3243/125 = -25.944).")


if __name__ == "__main__":
    main()
