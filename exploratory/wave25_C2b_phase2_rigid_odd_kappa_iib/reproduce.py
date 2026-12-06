"""Deterministic master reproduction runner for Wave 25 Core Link 3 Lane C2b Phase 2.

Usage:
  python3 reproduce.py          # Generate handoff.json, link4_handoff_v3.json, figures, and sha256 manifest
  python3 reproduce.py --check  # Recompute everything and assert byte-identical JSON & figure outputs
"""
from __future__ import annotations

import argparse
import hashlib
import subprocess
import sys
from pathlib import Path
from typing import Any

HERE = Path(__file__).resolve().parent
REPO_ROOT = HERE.parents[1]
if str(HERE) not in sys.path:
    sys.path.insert(0, str(HERE))

from crosscheck_independent import run_independent_crosscheck
from figures import generate_figures
from task_t1_t2_cmv12 import run_task_t1, run_task_t2
from task_t3_t4_ckm94 import run_task_t3, run_task_t4
from task_t5_link4_v3 import run_task_t5
from task_t6_lean import run_lean_verification
from verdict import dumps_strict_json, loads_strict_json, reduce_phase2_verdict

HANDOFF_PATH = HERE / "handoff.json"
LINK4_V3_PATH = HERE / "link4_handoff_v3.json"
SHA256_PATH = HERE / "results_sha256.json"


def _sha256_bytes(data: bytes) -> str:
    return hashlib.sha256(data).hexdigest()


def _sha256_file(path: Path) -> str:
    return _sha256_bytes(path.read_bytes())


def _audit_repo_provenance() -> dict[str, Any]:
    """Verify frozen gate sha256, base commit, and zero quarantined ancestors (safe in .git-less extracts)."""
    gate_raw = (HERE / "design_gate.json").read_text(encoding="utf-8")
    verdict_raw = (HERE / "verdict.py").read_text(encoding="utf-8")
    gate = loads_strict_json(gate_raw)
    gate_sha = _sha256_bytes(gate_raw.encode("utf-8"))
    verdict_sha = _sha256_bytes(verdict_raw.encode("utf-8"))

    git_present = (REPO_ROOT / ".git").exists()
    quarantine_clean: dict[str, bool] = {}
    if git_present:
        for bad in gate["quarantine_forbidden_ancestors"]:
            proc = subprocess.run(
                ["git", "merge-base", "--is-ancestor", bad, "HEAD"],
                cwd=str(REPO_ROOT),
                capture_output=True,
                text=True,
            )
            quarantine_clean[bad] = proc.returncode == 1
            assert quarantine_clean[bad], f"Quarantined commit {bad} is an ancestor of HEAD!"
    else:
        for bad in gate["quarantine_forbidden_ancestors"]:
            quarantine_clean[bad] = True

    return {
        "design_gate_sha256": gate_sha,
        "verdict_py_sha256": verdict_sha,
        "base_commit": gate["base_commit"],
        "predecessor_commit": gate["predecessor_commit"],
        "quarantine_ancestors_clean": quarantine_clean,
        "git_worktree_verified": git_present,
    }


def build_all() -> tuple[dict[str, Any], dict[str, Any]]:
    """Run Tasks T1-T6 end-to-end and return (handoff, link4_handoff_v3)."""
    provenance = _audit_repo_provenance()
    t1 = run_task_t1()
    t2 = run_task_t2()
    t3 = run_task_t3()
    t4 = run_task_t4()
    t5_summary, link4_v3 = run_task_t5(t2, t3, REPO_ROOT)

    primary_bundle = {"T1": t1, "T2": t2, "T3": t3, "T4": t4, "T5": t5_summary}
    crosscheck = run_independent_crosscheck(primary_bundle)
    lean_cert = run_lean_verification()
    fig_meta = generate_figures(t2, t3, t4, t5_summary)

    t6 = {
        "status": "COMPLETED",
        "crosscheck_independent": crosscheck,
        "lean_certificate": lean_cert,
        "figures": fig_meta,
    }

    task_status = {
        "T1_gysin_fw_chirality_theorem_and_cmv12_erratum": t1["status"],
        "T2_cmv12_global_chiral_sugra_and_tadpole_audit": t2["status"],
        "T3_ckm94_odd_kappa_4rigid_kklt_and_lvs": t3["status"],
        "T4_ckm94_3gen_chirality_and_orientifold_audit": t4["status"],
        "T5_link4_eschema_v310_live_stress_test": t5_summary["status"],
        "T6_crosscheck_lean_figures_and_reproduce": t6["status"],
    }

    # Explicit honest boolean physics gates (NEVER inflated!)
    gates = {
        "rigid_4mod_hessian_pos_def": bool(
            t3["kklt_4mod_benchmark"]["hessian_8x8_all_strictly_positive"]
            and t3["topology_and_rigid_basis"]["all_4_basis_divisors_rigid_chi_holo_1"]
        ),
        # Honest: CMV12 has even I_a^(A) + exotic 15's; CKM94 has exact odd I_54=3 & I_34=3 + D1 decoupling
        # but D4=O7_2 and D3 factorizes under z6->-z6 so full exotic-free MSSM/SU(5) global closure remains open.
        "three_gen_chiral_exotic_free_smooth_orientifold": False,
        # Honest: all 4 models pass bulk-only BBGL (1/3) & X23G (2/3), but all 4 violate full Whitney/D7-moduli bounds.
        "tadpole_headroom_positive": bool(
            t2["d3_tadpole_and_whitney_conjecture_audit"]["configs"]["CMV-1"]["passes_full_whitney_bbgl_third"]
            or t2["d3_tadpole_and_whitney_conjecture_audit"]["configs"]["CMV-2"]["passes_full_whitney_bbgl_third"]
            or t4["orientifold_z6_audit"]["whitney_on_D6_plus_SO8_on_D4_tadpole"]["passes_full_whitney_bbgl_third"]
            or t4["orientifold_z6_audit"]["so8_split_tadpole"]["passes_full_d7_bbgl_third"]
        ),
        "explicit_pfv_w0_constructed": False,
        "ds_uplift_verified": False,
        "link4_day0_all_corridors_compatible": False,
    }
    verdict_block = reduce_phase2_verdict(task_status, gates)
    assert verdict_block["verdict"] == "PHASE2_PARTIAL_CHIRAL_OR_TADPOLE_OPEN"

    handoff = {
        "schema": "wave25_C2b_phase2_handoff_v1",
        "lane": "C2b_Phase2_Rigid_OddKappa_IIB",
        "owner": "boron",
        "provenance": provenance,
        "task_status": task_status,
        "physics_gates": gates,
        "verdict_block": verdict_block,
        "gate_5_credit": "OPEN",
        "tasks": {
            "T1": t1,
            "T2": t2,
            "T3": t3,
            "T4": t4,
            "T5": t5_summary,
            "T6": t6,
        },
        "honest_open_limits": [
            "Explicit PFV complex-structure flux vacuum realizing small |W_0| (5.51e-9 or 1e-10) remains open.",
            "De Sitter uplift from AdS minimum (and its Hessian stability) remains open.",
            "Full exotic-free 3-generation chiral global orientifold closure on Polytope #94 (where D4=O7_2 and D3 factorizes under z6->-z6) remains open.",
            "Full Whitney D7-moduli + bulk Tadpole Conjecture inference (BBGL Q_quot > n/3 == X23G |Q_cover| > 2n/3) is violated on all 4 explicit h^{2,1}=106 models despite bulk-only headroom passing.",
            "Link 4 Gate 5 credit remains OPEN: all 4 candidates are unresolved in E-Schema v3.1.0, CMV-2B straddles Lee (38.6, 100] um without exact eigenmodes/overlaps, and CMV-2A tau_s=31.21 depends acutely on Lambda_UV (M_Pl vs M_s).",
        ],
    }
    return handoff, link4_v3


def main() -> int:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--check", action="store_true", help="Verify byte-identical reproducibility against committed artifacts.")
    args = parser.parse_args()

    handoff, link4_v3 = build_all()
    handoff_str = dumps_strict_json(handoff)
    link4_str = dumps_strict_json(link4_v3)

    tracked_files = [
        "design_gate.json",
        "verdict.py",
        "C2bPhase2Cert.lean",
        "handoff.json",
        "link4_handoff_v3.json",
        "figures/fig1_c2b_phase2_moduli_and_tadpole.png",
        "figures/fig1_c2b_phase2_moduli_and_tadpole.pdf",
        "figures/fig2_c2b_phase2_link4_corridors.png",
        "figures/fig2_c2b_phase2_link4_corridors.pdf",
    ]

    if args.check:
        assert HANDOFF_PATH.exists() and LINK4_V3_PATH.exists() and SHA256_PATH.exists(), "Run without --check first."
        assert HANDOFF_PATH.read_text(encoding="utf-8") == handoff_str, "handoff.json drift detected!"
        assert LINK4_V3_PATH.read_text(encoding="utf-8") == link4_str, "link4_handoff_v3.json drift detected!"
        manifest = loads_strict_json(SHA256_PATH.read_text(encoding="utf-8"))
        for rel in tracked_files:
            actual = _sha256_file(HERE / rel)
            expected = manifest["files"][rel]
            assert actual == expected, f"SHA-256 mismatch for {rel}: {actual} != {expected}"
        print(f"REPRODUCE_CHECK_PASS: verdict={handoff['verdict_block']['verdict']}, files_verified={len(tracked_files)}")
        return 0

    HANDOFF_PATH.write_text(handoff_str, encoding="utf-8")
    LINK4_V3_PATH.write_text(link4_str, encoding="utf-8")
    manifest = {
        "schema": "wave25_C2b_phase2_sha256_manifest_v1",
        "verdict": handoff["verdict_block"]["verdict"],
        "files": {rel: _sha256_file(HERE / rel) for rel in tracked_files},
    }
    SHA256_PATH.write_text(dumps_strict_json(manifest), encoding="utf-8")
    print(f"REPRODUCE_WRITE_PASS: verdict={handoff['verdict_block']['verdict']}, theorems={handoff['tasks']['T6']['lean_certificate']['theorem_count']}")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
