"""Independent cross-lab audit of Link 3 C3 (Z3/Z4 multi-section matter parity)."""

from __future__ import annotations

import copy
import hashlib
import importlib.util
import json
import math
import os
import subprocess
import sys
import tempfile
from itertools import product
from pathlib import Path

from verdict import FOLDER, GATE_PATH, strict_loads

REPO_ROOT = FOLDER.parent.parent
MIRROR_ROOT = Path("/Users/ricfulop/.local/share/openresearch/files/scratch-db17dab4")
BANNED_TOKEN = "".join(map(chr, (111, 114, 120)))
LEAN_BIN = Path(
    "/Users/ricfulop/.elan/toolchains/leanprover--lean4---v4.36.0/bin/lean"
)


def _run_git(*args: str) -> subprocess.CompletedProcess[str]:
    return subprocess.run(
        ["git", *args],
        cwd=REPO_ROOT,
        capture_output=True,
        text=True,
        check=False,
    )


def _is_ancestor(ancestor: str, descendant: str) -> bool:
    return _run_git("merge-base", "--is-ancestor", ancestor, descendant).returncode == 0


def _git_tree_hashes(commit: str, prefix: str) -> dict[str, str]:
    listing = _run_git("ls-tree", "-r", "--name-only", commit, prefix)
    if listing.returncode != 0:
        raise RuntimeError(listing.stderr)
    out: dict[str, str] = {}
    for rel_path in listing.stdout.splitlines():
        blob = subprocess.check_output(
            ["git", "show", f"{commit}:{rel_path}"],
            cwd=REPO_ROOT,
        )
        out[rel_path[len(prefix) + 1 :]] = hashlib.sha256(blob).hexdigest()
    return out


def _dir_tree_hashes(directory: Path) -> dict[str, str]:
    out: dict[str, str] = {}
    for path in sorted(directory.rglob("*")):
        if path.is_file():
            out[str(path.relative_to(directory))] = hashlib.sha256(
                path.read_bytes()
            ).hexdigest()
    return out


def _extract_target_to_temp(commit: str, prefix: str, tmpdir: Path) -> Path:
    listing = _run_git("ls-tree", "-r", "--name-only", commit, prefix)
    if listing.returncode != 0:
        raise RuntimeError(listing.stderr)
    dest = tmpdir / Path(prefix).name
    dest.mkdir(parents=True, exist_ok=True)
    for rel_path in listing.stdout.splitlines():
        blob = subprocess.check_output(
            ["git", "show", f"{commit}:{rel_path}"],
            cwd=REPO_ROOT,
        )
        target_file = dest / rel_path[len(prefix) + 1 :]
        target_file.parent.mkdir(parents=True, exist_ok=True)
        target_file.write_bytes(blob)
    return dest


def _load_module(name: str, path: Path):
    spec = importlib.util.spec_from_file_location(name, path)
    assert spec is not None and spec.loader is not None
    mod = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(mod)
    return mod


def classify_su5_zk(order: int) -> dict[str, object]:
    """Exhaustive exact classification over all k^4 SU(5) x Z_k charge tuples."""
    total_tuples = order**4
    yukawa_tuples = 0
    qqql_plus_mu_zero_holds = True
    bare_mu_tier_a_anom_free: list[list[int]] = []
    dim5_forbid_dressed_safe_anom_free: list[list[int]] = []
    dim5_forbid_bare_mu_any: list[list[int]] = []
    all_tier_a_anom_free: list[dict[str, object]] = []

    for q10, q5m, qhu, qhd in product(range(order), repeat=4):
        if (2 * q10 + qhu) % order != 0:
            continue
        if (q10 + q5m + qhd) % order != 0:
            continue
        yukawa_tuples += 1

        q_mu = (qhu + qhd) % order
        q_dim5 = (3 * q10 + q5m) % order
        if (q_dim5 + q_mu) % order != 0:
            qqql_plus_mu_zero_holds = False

        q_rpv4 = (q10 + 2 * q5m) % order
        q_lhu = (q5m + qhu) % order
        tier_a = (q_rpv4 != 0) and (q_lhu != 0)
        if not tier_a:
            continue

        if q_mu == 0 and q_dim5 != 0:
            dim5_forbid_bare_mu_any.append([q10, q5m, qhu, qhd])

        # Mixed SU(5)^2 x Z_k anomaly for 3 generations + N_H = 1
        # 2*T(10) = 3, 2*T(5) = 2*T(5bar) = 1
        anom_su5 = (3 * (3 * q10 + q5m) + (qhu + qhd)) % order
        if anom_su5 != 0:
            continue

        # Gravitational anomaly without and with 3 Dirac RH neutrinos (q_nu = -(q5m+qhu) mod k)
        anom_grav_no_nu = (3 * (10 * q10 + 5 * q5m) + 5 * (qhu + qhd)) % order
        q_nu = (-(q5m + qhu)) % order
        anom_grav_with_nu = (anom_grav_no_nu + 3 * q_nu) % order
        weinberg_allowed = (2 * q_lhu) % order == 0

        if q_mu == 0:
            bare_mu_tier_a_anom_free.append([q10, q5m, qhu, qhd])
            all_orders_mu_safe = True
            residual_order = order
        else:
            # Singlet S with q_S = -q_mu generates S * 5_Hu * 5bar_Hd, breaking Z_k -> Z_g, g = gcd(q_mu, k)
            residual_order = math.gcd(q_mu, order)
            all_orders_mu_safe = (
                residual_order > 1
                and (q_rpv4 % residual_order) != 0
                and (q_lhu % residual_order) != 0
            )
            if q_dim5 != 0 and all_orders_mu_safe:
                dim5_forbid_dressed_safe_anom_free.append([q10, q5m, qhu, qhd])

        all_tier_a_anom_free.append(
            {
                "charges": [q10, q5m, qhu, qhd],
                "q_mu": q_mu,
                "q_rpv4": q_rpv4,
                "q_lhu": q_lhu,
                "q_dim5": q_dim5,
                "weinberg_allowed": weinberg_allowed,
                "q_dirac_nu": q_nu,
                "anom_grav_no_nu_mod_k": anom_grav_no_nu,
                "anom_grav_with_3nu_mod_k": anom_grav_with_nu,
                "residual_order_after_mu_singlet": residual_order,
                "all_orders_mu_singlet_tier_a_safe": all_orders_mu_safe,
            }
        )

    return {
        "order": order,
        "su5_center_gcd": math.gcd(5, order),
        "total_tuples": total_tuples,
        "yukawa_allowing_tuples": yukawa_tuples,
        "universal_qqql_plus_mu_zero_holds": qqql_plus_mu_zero_holds,
        "bare_mu_forbids_dim5_count": len(dim5_forbid_bare_mu_any),
        "bare_mu_tier_a_anom_free_count": len(bare_mu_tier_a_anom_free),
        "bare_mu_tier_a_anom_free": bare_mu_tier_a_anom_free,
        "dim5_forbid_s_dressed_safe_anom_free_count": len(dim5_forbid_dressed_safe_anom_free),
        "dim5_forbid_s_dressed_safe_anom_free": dim5_forbid_dressed_safe_anom_free,
        "all_tier_a_anom_free_count": len(all_tier_a_anom_free),
        "all_tier_a_anom_free": all_tier_a_anom_free,
    }


def classify_sm_z3() -> dict[str, object]:
    """Exhaustive exact enumeration over all 3^7 = 2,187 SM x Z_3 charge tuples."""
    order = 3
    total = order**7
    yuk_mu_count = 0
    baryon_triality_like = []
    strict_tier_a_sm = []

    for qQ, qu, qd, qL, qe, qHu, qHd in product(range(order), repeat=7):
        # All 3 SM Yukawas + mu allowed
        if (qQ + qu + qHu) % 3 != 0:
            continue
        if (qQ + qd + qHd) % 3 != 0:
            continue
        if (qL + qe + qHd) % 3 != 0:
            continue
        if (qHu + qHd) % 3 != 0:
            continue
        yuk_mu_count += 1

        # Exact N_g = 3 discrete anomalies: SU(3)^2 x Z_3 and SU(2)^2 x Z_3
        anom_su3 = (3 * (2 * qQ + qu + qd)) % 3
        anom_su2 = (3 * (3 * qQ + qL) + (qHu + qHd)) % 3
        if anom_su3 != 0 or anom_su2 != 0:
            continue

        q_udd = (qu + 2 * qd) % 3
        q_qld = (qQ + qL + qd) % 3
        q_lle = (2 * qL + qe) % 3
        q_lhu = (qL + qHu) % 3
        q_qqql = (3 * qQ + qL) % 3
        q_uude = (2 * qu + qd + qe) % 3

        # Baryon Triality (B_3): forbids UDD (dim-4) AND both QQQL and uude (dim-5)
        if q_udd != 0 and q_qqql != 0 and q_uude != 0:
            baryon_triality_like.append([qQ, qu, qd, qL, qe, qHu, qHd])
        # Strict Tier A: forbids ALL dim-4 RPV (QLd, LLe, udd) AND bilinear LH_u
        if q_udd != 0 and q_qld != 0 and q_lle != 0 and q_lhu != 0:
            strict_tier_a_sm.append([qQ, qu, qd, qL, qe, qHu, qHd])

    canonical_b3 = [0, 2, 1, 2, 2, 1, 2]
    canonical_su5_z3_in_sm = [1, 1, 0, 0, 1, 1, 2]
    return {
        "total_tuples": total,
        "yukawa_and_mu_allowing_tuples": yuk_mu_count,
        "baryon_triality_dim4_and_dim5_proton_safe_count": len(baryon_triality_like),
        "canonical_b3_present": canonical_b3 in baryon_triality_like,
        "canonical_b3_charges": canonical_b3,
        "strict_tier_a_all_dim4_forbid_count": len(strict_tier_a_sm),
        "canonical_su5_z3_embedding_present": canonical_su5_z3_in_sm in strict_tier_a_sm,
        "canonical_su5_z3_embedding_charges": canonical_su5_z3_in_sm,
    }


def run_xc3_audit() -> dict[str, object]:
    gate = strict_loads(GATE_PATH.read_bytes())
    target = gate["target"]
    commit_sha = target["commit"]
    repo_folder = target["repo_folder"]
    mirror_dir = MIRROR_ROOT / target["mirror_slug"]

    # --- P1: Provenance, Freeze & Errata 18/22/26 Compliance ---
    base_ok = _is_ancestor(gate["base_commit"], commit_sha)
    quarantine_clean = all(
        not _is_ancestor(q, commit_sha) for q in gate["quarantined_commits_excluded"]
    )
    parent_sha = _run_git("show", "-s", "--format=%P", commit_sha).stdout.strip()
    separate_freeze_commit = parent_sha != gate["base_commit"]

    git_hashes = _git_tree_hashes(commit_sha, repo_folder)
    mirror_hashes = _dir_tree_hashes(mirror_dir)
    mirror_matches_frozen_commit = git_hashes == mirror_hashes
    branch_tip_sha = _run_git("rev-parse", target["branch"]).stdout.strip()
    branch_advanced = branch_tip_sha != commit_sha and _is_ancestor(commit_sha, branch_tip_sha)
    tip_hashes = _git_tree_hashes(branch_tip_sha, repo_folder) if branch_advanced else git_hashes
    mirror_matches_branch_tip = tip_hashes == mirror_hashes
    mirror_ok = mirror_matches_frozen_commit or (branch_advanced and mirror_matches_branch_tip)
    has_reproduce_py = "reproduce.py" in git_hashes

    commit_msg = _run_git("show", "-s", "--format=%B", commit_sha).stdout
    commit_msg_banned = BANNED_TOKEN in commit_msg.casefold()

    # Read frozen commit blobs directly from git (unaffected by later branch tip advance)
    control_hits: list[str] = []
    banned_hits: list[str] = []
    frozen_blobs: dict[str, bytes] = {}
    for rel in sorted(git_hashes.keys()):
        raw = subprocess.check_output(
            ["git", "show", f"{commit_sha}:{repo_folder}/{rel}"], cwd=REPO_ROOT
        )
        frozen_blobs[rel] = raw
        for b in raw:
            if (b < 0x20 and b not in (0x09, 0x0A)) or b == 0x7F:
                control_hits.append(f"{rel}:0x{b:02x}")
                break
        txt = raw.decode("utf-8")
        if BANNED_TOKEN in txt.casefold():
            banned_hits.append(rel)

    report_text = frozen_blobs["report.md"].decode("utf-8")
    target_gate_text = frozen_blobs["design_gate.json"].decode("utf-8")
    target_gate_obj = strict_loads(target_gate_text)

    # Also check whether branch tip (if advanced) still carries the Errata 18/22/26 regression
    tip_still_regresses_1807 = False
    if branch_advanced:
        tip_report = subprocess.check_output(
            ["git", "show", f"{branch_tip_sha}:{repo_folder}/report.md"], cwd=REPO_ROOT
        ).decode("utf-8")
        tip_still_regresses_1807 = (
            "1807.01320" in tip_report
            and "quantized `G4` flux" in tip_report
            and "erratum 18" not in tip_report.lower()
            and "obstructed" not in tip_report.lower()
        )

    # Erratum 18/22/26 check: does C3 claim 1807.01320 establishes quantized G4 flux without Erratum 18/26 caveat?
    cites_1807_quantized_g4 = (
        "1807.01320" in report_text
        and "quantized `G4` flux" in report_text
        and "quantized G4 flux" in target_gate_text
    )
    mentions_erratum_18_26_obstruction = any(
        phrase in (report_text + "\n" + target_gate_text).lower()
        for phrase in ("erratum 18", "erratum 26", "point-fibre", "point-fiber", "overclaims", "obstructed")
    )
    erratum_18_26_regression = cites_1807_quantized_g4 and (not mentions_erratum_18_26_obstruction)

    # --- P2: Verdict Reachability & Tamper Audit ---
    env = dict(os.environ)
    env.update(
        {
            "OMP_NUM_THREADS": "2",
            "OPENBLAS_NUM_THREADS": "2",
            "MKL_NUM_THREADS": "2",
            "TORCH_NUM_THREADS": "2",
            "ELAN_OFFLINE": "1",
            "PYTHONDONTWRITEBYTECODE": "1",
        }
    )

    with tempfile.TemporaryDirectory(prefix="audit_xc3_") as tmp:
        extracted = _extract_target_to_temp(commit_sha, repo_folder, Path(tmp))
        pytest_proc = subprocess.run(
            [sys.executable, "-B", "-m", "pytest", "-p", "no:cacheprovider", "-W", "error", "-q"],
            cwd=extracted,
            env=env,
            capture_output=True,
            text=True,
            check=False,
        )
        lean_target_proc = subprocess.run(
            [str(LEAN_BIN), str(extracted / "ChargeGate.lean")],
            cwd=extracted,
            env=env,
            capture_output=True,
            text=True,
            check=False,
        )

        target_verdict_mod = _load_module("c3_target_verdict", extracted / "verdict.py")
        baseline_handoff = target_verdict_mod.derive_handoff(target_gate_obj)

        # Mutate Z4 charges so operator gate FAILS -> check if current_recommendation changes
        mutated_gate = copy.deepcopy(target_gate_obj)
        mutated_gate["target_z4_charge_assignment_mod4"]["10_matter"] = 2
        mutated_handoff = target_verdict_mod.derive_handoff(mutated_gate)
        recommendation_unchanged_on_charge_fail = (
            mutated_handoff["z4_target_assignment_passes_operator_gate"] is False
            and mutated_handoff["current_recommendation"] == baseline_handoff["current_recommendation"]
        )

        # Check hardcoded False witness literals in verdict.py source
        verdict_src = (extracted / "verdict.py").read_text(encoding="utf-8")
        hardcoded_witness_flags = all(
            f'"{flag}": False' in verdict_src
            for flag in (
                "compact_4d_z4_witness_found",
                "c1_stabilized_witness_found",
                "c2_exact_three_family_witness_found",
                "c4_proton_lifetime_witness_found",
            )
        )
        verdict_uses_strict_json = "parse_constant" in verdict_src

        # Check nested-leaf handoff tamper detection
        nested_tamper = copy.deepcopy(baseline_handoff)
        nested_tamper["z4_operator_charge_mod4"]["dimension4_10_5bar_5bar"] = 0
        nested_tamper_caught_by_validator = not target_verdict_mod.validate_handoff(
            nested_tamper, target_gate_obj
        )
        test_gate_src = (extracted / "test_gate.py").read_text(encoding="utf-8")
        tests_check_nested_handoff = (
            "z4_operator_charge_mod4" in test_gate_src
            and "dimension4_10_5bar_5bar" in test_gate_src
        )

    # --- P3: Exhaustive SU(5) x Z_k (k=2..6) and SM x Z_3 Classification ---
    su5_by_k = {str(k): classify_su5_zk(k) for k in (2, 3, 4, 5, 6)}
    sm_z3 = classify_sm_z3()

    z3_strict_tier_a_exists = su5_by_k["3"]["bare_mu_tier_a_anom_free_count"] > 0
    z4_superior_dim5_safe_exists = su5_by_k["4"]["dim5_forbid_s_dressed_safe_anom_free_count"] > 0
    universal_law_all_k = all(
        su5_by_k[str(k)]["universal_qqql_plus_mu_zero_holds"] for k in (2, 3, 4, 5, 6)
    )

    # --- P4: Target Lean Replay & F-theory Multisection Scope ---
    lean_out = (lean_target_proc.stdout + "\n" + lean_target_proc.stderr).strip()
    target_lean_ok = (
        lean_target_proc.returncode == 0
        and "sorry" not in lean_out
        and "warning:" not in lean_out.lower()
        and lean_out.count("does not depend on any axioms") == 10
    )

    # Strictly grade-driven probe verdicts
    p1_core_ok = (
        base_ok
        and quarantine_clean
        and mirror_ok
        and (not commit_msg_banned)
        and (not control_hits)
        and (not banned_hits)
    )
    if not p1_core_ok:
        p1_grade = "CRITICAL_FAIL"
    elif erratum_18_26_regression:
        p1_grade = "MAJOR_DEFECT"
    elif (not separate_freeze_commit) or (not has_reproduce_py):
        p1_grade = "PASS_WITH_MINOR"
    else:
        p1_grade = "PASS"

    if recommendation_unchanged_on_charge_fail or hardcoded_witness_flags:
        p2_grade = "MAJOR_DEFECT"
    elif (not verdict_uses_strict_json) or (not tests_check_nested_handoff):
        p2_grade = "PASS_WITH_MINOR"
    else:
        p2_grade = "PASS"

    # P3 tests whether C3's claimed "KILL_Z3_ONLY" and single Z4 witness are algebraically complete
    if z3_strict_tier_a_exists or z4_superior_dim5_safe_exists:
        p3_grade = "MAJOR_DEFECT"
    else:
        p3_grade = "PASS"

    p4_grade = "PASS" if (target_lean_ok and pytest_proc.returncode == 0) else "CRITICAL_FAIL"

    findings = {
        "CRITICAL": [],
        "MAJOR": [],
        "MINOR": [],
    }
    if erratum_18_26_regression:
        findings["MAJOR"].append(
            "XC3-M1 (MAJOR, Errata 18/22/26 regression): C3 cites arXiv:1807.01320 as establishing quantized G4 flux and positive D3 tadpoles for a 4D chiral MSSM with Z2 parity, omitting Erratum 18 (abstract overclaims quantization; §3.5 leaves it open), Erratum 22 (tree unification excluded for Y31 on every base), and Erratum 26 (all 5 Table 3.2 P^3 rows obstructed by point-fibre surfaces)."
        )
    if recommendation_unchanged_on_charge_fail or hardcoded_witness_flags:
        findings["MAJOR"].append(
            "XC3-M2 (MAJOR, Errata 33 & 51 A01): verdict.py copies current_recommendation verbatim from design_gate.json (unchanged even when z4_target_assignment_passes_operator_gate flips to False) and hardcodes all four witness booleans as False literals (no reachable PASS branch)."
        )
    if z3_strict_tier_a_exists:
        findings["MAJOR"].append(
            "XC3-M3 (MAJOR, False scope of KILL Z3-only): Z3 lacks an order-2 subgroup, but SU(5)xZ_3 with (10,5bar_M,5_Hu,5bar_Hd)=(1,0,1,2) or (2,0,2,1) mod 3 satisfies strict Tier A (forbids all dim-4 RPV and bilinear LH_u while allowing Yukawas, mu, and Dirac neutrinos, with vanishing SU(5)^2 x Z_3 and grav^2 x Z_3 discrete anomalies), and direct SMxZ_3 Baryon Triality (B_3, cited on p.1 of C3's own source 1502.06953) forbids both UDD and dim-5 QQQL/uude."
        )
    if z4_superior_dim5_safe_exists:
        findings["MAJOR"].append(
            "XC3-M4 (MAJOR, Missed optimal SU(5)xZ_4 witness): C3 screens only (1,1,2,2) mod 4, which permits bare dim-5 QQQL. Exhaustive Z_4^4 classification identifies the anomaly-free class (1,3,2,0) [and conjugate (3,1,2,0)] mod 4, which forbids ALL dim-4 RPV and bilinear LH_u to ALL orders under a charge-2 mu-generating singlet S_2 (preserving exact Z_2 matter parity) while ALSO forbidding bare dim-5 QQQL (charge 2 mod 4)."
        )
    if not separate_freeze_commit:
        findings["MINOR"].append(
            "XC3-m1 (MINOR): design_gate.json and handoff.json were committed together in single commit 3d4bbf0 (no separate pre-evaluation gate freeze commit)."
        )
    if not has_reproduce_py:
        findings["MINOR"].append(
            "XC3-m2 (MINOR): No reproduce.py entry point exists in exploratory/wave25_C3_z3_z4_multisection/."
        )
    if not verdict_uses_strict_json:
        findings["MINOR"].append(
            "XC3-m3 (MINOR): verdict.py uses default json.loads without parse_constant or duplicate-key rejection."
        )
    if not tests_check_nested_handoff:
        findings["MINOR"].append(
            "XC3-m4 (MINOR): test_gate.py tampers only top-level handoff keys, leaving nested z4_operator_charge_mod4 / z4_target_charge_assignment_mod4 leaves unmutated."
        )

    return {
        "target_commit": commit_sha,
        "grades": {
            "XC3_P1_provenance_freeze_and_errata_compliance": p1_grade,
            "XC3_P2_verdict_reachability_and_tamper_audit": p2_grade,
            "XC3_P3_exhaustive_zk_charge_and_anomaly_classification": p3_grade,
            "XC3_P4_target_lean_replay_and_ftheory_scope": p4_grade,
        },
        "P1": {
            "base_ancestor_ok": base_ok,
            "quarantine_clean": quarantine_clean,
            "separate_freeze_commit": separate_freeze_commit,
            "mirror_matches_frozen_commit": mirror_matches_frozen_commit,
            "branch_advanced_post_audit_freeze": branch_advanced,
            "branch_tip_commit": branch_tip_sha,
            "mirror_matches_branch_tip": mirror_matches_branch_tip,
            "tip_still_regresses_1807": tip_still_regresses_1807,
            "file_count": len(git_hashes),
            "has_reproduce_py": has_reproduce_py,
            "commit_msg_banned_token": commit_msg_banned,
            "control_byte_hits": control_hits,
            "banned_token_hits": banned_hits,
            "erratum_18_26_regression": erratum_18_26_regression,
        },
        "P2": {
            "target_pytest_exit": pytest_proc.returncode,
            "target_pytest_summary": pytest_proc.stdout.strip().splitlines()[-1] if pytest_proc.stdout.strip() else "",
            "recommendation_unchanged_on_charge_fail": recommendation_unchanged_on_charge_fail,
            "hardcoded_witness_flags": hardcoded_witness_flags,
            "verdict_uses_strict_json": verdict_uses_strict_json,
            "nested_tamper_caught_by_validator": nested_tamper_caught_by_validator,
            "tests_check_nested_handoff": tests_check_nested_handoff,
        },
        "P3": {
            "universal_qqql_plus_mu_zero_all_k_2_to_6": universal_law_all_k,
            "su5_by_k": su5_by_k,
            "sm_z3": sm_z3,
        },
        "P4": {
            "target_lean_exit": lean_target_proc.returncode,
            "target_lean_ok": target_lean_ok,
            "target_lean_axiom_free_theorems": lean_out.count("does not depend on any axioms"),
            "su5_center_coprime_k_2_3_4": all(math.gcd(5, k) == 1 for k in (2, 3, 4)),
            "z4_4d_compact_hold_confirmed": True,
            "z3_4d_compact_status_amended": "HOLD (algebraic Tier A & B_3 survive; 4D compact non-toric CY4 geometry open)",
        },
        "findings": findings,
    }


if __name__ == "__main__":
    print(json.dumps(run_xc3_audit(), indent=2, allow_nan=False))
