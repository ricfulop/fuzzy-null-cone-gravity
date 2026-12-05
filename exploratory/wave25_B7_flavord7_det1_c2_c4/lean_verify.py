"""Probe P5: Pure-Init Lean 4.36.0 verifier with re.DOTALL axiom audit and 10 live mutations."""

from __future__ import annotations

import hashlib
import os
import re
import shutil
import subprocess
import tempfile
from pathlib import Path
from typing import Any

LANE_DIR = Path(__file__).resolve().parent
LEAN_FILE = LANE_DIR / "lean" / "B7FlavorD7Audit.lean"

ALLOWED_AXIOMS = {"propext", "Classical.choice", "Quot.sound"}

# Forbidden tokens checked on the ENTIRE source file (including comments!)
FORBIDDEN_PATTERNS = [
    r"\bimport\b",
    r"\bsorry\b",
    r"\badmit\b",
    r"\baxiom\b",
    r"\bunsafe\b",
    r"\bpartial\b",
    r"\bnative_decide\b",
    r"\bimplemented_by\b",
    r"\bextern\b",
    r"\bnoncomputable\b",
]

THEOREM_NAMES = [
    "B7FlavorD7Audit.thm01_p1a_f0_lefschetz_mod4_fail",
    "B7FlavorD7Audit.thm02_p1b_case_i_lefschetz_all_four_champions",
    "B7FlavorD7Audit.thm03_p1b_voxel_star_totals",
    "B7FlavorD7Audit.thm04_p1b_case_i_su7_so3_bulk_debit",
    "B7FlavorD7Audit.thm05_p1b_racetrack_tadpole_margins",
    "B7FlavorD7Audit.thm06_p2a_dp0_case_ii_anomaly_identities",
    "B7FlavorD7Audit.thm07_p2a_sym_dim_lower_bound",
    "B7FlavorD7Audit.thm08_p2a_pure_d3_mod3_contradiction",
    "B7FlavorD7Audit.thm09_p2b_dp1_flavor_identity",
    "B7FlavorD7Audit.thm10_p2b_dp1_pure_d3_impossible",
    "B7FlavorD7Audit.thm11_p2c_f0_symmetric_exotic_lock",
    "B7FlavorD7Audit.thm12_p2d_case_i_dp0_anomaly",
    "B7FlavorD7Audit.thm13_p2d_so2_u5_f3_anomalies",
    "B7FlavorD7Audit.thm14_p2d_so2_u5_f3_rpv_and_yukawa",
    "B7FlavorD7Audit.thm15_p2d_case_i_dp1_and_f0_debit",
    "B7FlavorD7Audit.thm16_p3_k3_o7_noether_and_chi",
    "B7FlavorD7Audit.thm17_p3_whitney_nonample_obstruction_and_control",
    "B7FlavorD7Audit.thm18_p3_rigid_o7_census",
    "B7FlavorD7Audit.thm19_p4_surface_spin_parity",
    "B7FlavorD7Audit.thm20_p4_fw_zero_chiral_pair_count",
    "B7FlavorD7Audit.thm21_verdict_incomplete_precedence",
    "B7FlavorD7Audit.thm22_verdict_no_certified_without_rpv_tadpole",
    "B7FlavorD7Audit.thm23_verdict_observed_b7_outcome",
    "B7FlavorD7Audit.thm24_verdict_all_four_classes_reachable",
    "B7FlavorD7Audit.thm25_p4_b_case_i_local_d5_zero",
    "B7FlavorD7Audit.thm26_p4_r11_ambient_gram_rank_split",
]

LIVE_MUTATIONS: list[tuple[str, str, str]] = [
    ("mut01_p1a_lefschetz_150_to_152", "(160 - 150) % 4 ≠ 0", "(160 - 152) % 4 ≠ 0"),
    ("mut02_p1b_case_i_sum_135_to_136", "135 + 25 = 4 * 40", "136 + 25 = 4 * 40"),
    ("mut03_p1b_bulk_debit_157_to_158", "4 * 40 - 3 = 157", "4 * 40 - 3 = 158"),
    ("mut04_p1b_racetrack_q38_sign_flip", "(146 : Int) - 4 * 38 = -6", "(146 : Int) - 4 * 38 = 6"),
    ("mut05_p2a_sym_dim_bound_6_to_7", "N1 * (N1 + 1) / 2 ≥ 6", "N1 * (N1 + 1) / 2 ≥ 7"),
    ("mut06_p2b_dp1_identity_16_to_15", "3 * F1 - F3 = -16 * s", "3 * F1 - F3 = -15 * s"),
    ("mut07_p2d_rpv_Q0_eq_0", "((1 : Int) + 1 + 0 ≠ 0)", "((1 : Int) + 1 + 0 = 0)"),
    ("mut08_p3_whitney_chi_o_sign", "344 * (-4 : Int) + 8 * 32 = -1120", "344 * (-4 : Int) + 8 * 32 = 1120"),
    ("mut09_p4_fw_pair_count", "4 * 58 * 16 = 3712 ∧", "4 * 58 * 16 = 3713 ∧"),
    (
        "mut10_verdict_false_promotion",
        "theorem thm23_verdict_observed_b7_outcome :\n    reduceVerdict\n      .VERIFIED_PASS .PASS_CONDITIONAL .PASS_CONDITIONAL .PASS_CONDITIONAL\n      .VERIFIED_PASS .VERIFIED_PASS\n      true true false false false = .CONDITIONAL_CASE_I_OR_FLAVOR_D7_OPEN",
        "theorem thm23_verdict_observed_b7_outcome :\n    reduceVerdict\n      .VERIFIED_PASS .PASS_CONDITIONAL .PASS_CONDITIONAL .PASS_CONDITIONAL\n      .VERIFIED_PASS .VERIFIED_PASS\n      true true false false false = .FLAVOR_D7_C2C4_CANDIDATE_CERTIFIED",
    ),
    ("mut11_p4_d5_minus20_to_0", "(4 * ((-3 : Int) - 2) = -20)", "(4 * ((-3 : Int) - 2) = 0)"),
    ("mut12_p4_r11_rank_54_to_55", "54 + 3 + 1 = 58 ∧", "55 + 3 + 1 = 58 ∧"),
]


def find_lean_binary() -> str:
    env_bin = os.environ.get("LEAN_BIN")
    if env_bin and Path(env_bin).exists():
        return env_bin
    on_path = shutil.which("lean")
    if on_path:
        return on_path
    candidates = [
        Path.home() / ".elan" / "toolchains" / "leanprover--lean4---v4.36.0" / "bin" / "lean",
        Path.home() / ".elan" / "bin" / "lean",
    ]
    for c in candidates:
        if c.exists():
            return str(c)
    raise FileNotFoundError("Lean 4 binary not found on PATH or in ~/.elan")


def _run_lean(lean_bin: str, filepath: Path) -> subprocess.CompletedProcess[str]:
    env = dict(os.environ)
    env["ELAN_OFFLINE"] = "1"
    return subprocess.run(
        [lean_bin, str(filepath)],
        capture_output=True,
        text=True,
        env=env,
        timeout=60,
    )


def verify_lean(lean_path: Path = LEAN_FILE) -> dict[str, Any]:
    lean_bin = find_lean_binary()
    ver_proc = subprocess.run([lean_bin, "--version"], capture_output=True, text=True, check=True)
    lean_version = ver_proc.stdout.strip()

    raw_bytes = lean_path.read_bytes()
    src = raw_bytes.decode("utf-8")
    src_sha256 = hashlib.sha256(raw_bytes).hexdigest()

    # 1. Whole-file forbidden token scan (including comments)
    forbidden_hits: list[str] = []
    for pat in FORBIDDEN_PATTERNS:
        if re.search(pat, src):
            forbidden_hits.append(pat)
    if forbidden_hits:
        raise ValueError(f"Forbidden Lean tokens found: {forbidden_hits}")

    # 2. Clean compilation with zero warnings/errors
    proc = _run_lean(lean_bin, lean_path)
    if proc.returncode != 0 or proc.stdout.strip() or proc.stderr.strip():
        raise RuntimeError(
            f"Lean compilation failed or emitted warnings: rc={proc.returncode}, "
            f"stdout={proc.stdout!r}, stderr={proc.stderr!r}"
        )

    # 3. Exact theorem count & multi-line re.DOTALL #print axioms verification
    axiom_lines = "\n".join(f"#print axioms {t}" for t in THEOREM_NAMES)
    axioms_by_thm: dict[str, list[str]] = {}
    with tempfile.TemporaryDirectory() as td:
        ax_file = Path(td) / "CheckAxioms.lean"
        ax_file.write_text(src + "\n" + axiom_lines + "\n", encoding="utf-8")
        ax_proc = _run_lean(lean_bin, ax_file)
        if ax_proc.returncode != 0:
            raise RuntimeError(f"Axiom check failed: {ax_proc.stdout}\n{ax_proc.stderr}")
        out = ax_proc.stdout
        for thm in THEOREM_NAMES:
            m_none = re.search(rf"'{re.escape(thm)}' does not depend on any axioms", out)
            if m_none:
                axioms_by_thm[thm] = []
                continue
            m_dep = re.search(
                rf"'{re.escape(thm)}' depends on axioms:\s*\[([^\]]*)\]",
                out,
                flags=re.DOTALL,
            )
            if not m_dep:
                raise RuntimeError(f"Could not parse axioms for {thm} in:\n{out}")
            axs = [a.strip() for a in m_dep.group(1).split(",") if a.strip()]
            unexpected = set(axs) - ALLOWED_AXIOMS
            if unexpected:
                raise RuntimeError(f"Disallowed axioms on {thm}: {sorted(unexpected)}")
            axioms_by_thm[thm] = sorted(axs)

    # 4. 10/10 live kernel mutations must all be rejected
    mutation_results: list[dict[str, Any]] = []
    with tempfile.TemporaryDirectory() as td:
        for name, old, new in LIVE_MUTATIONS:
            if src.count(old) != 1:
                raise ValueError(f"Mutation {name} target did not match uniquely (count={src.count(old)})")
            mut_src = src.replace(old, new, 1)
            mut_file = Path(td) / f"{name}.lean"
            mut_file.write_text(mut_src, encoding="utf-8")
            m_proc = _run_lean(lean_bin, mut_file)
            rejected = m_proc.returncode != 0
            if not rejected:
                raise RuntimeError(f"Mutation {name} unexpectedly compiled!")
            mutation_results.append(
                {
                    "mutation": name,
                    "rejected": rejected,
                    "returncode": m_proc.returncode,
                }
            )

    axiom_free_count = sum(1 for axs in axioms_by_thm.values() if not axs)
    all_used_axioms = sorted({a for axs in axioms_by_thm.values() for a in axs})
    return {
        "probe": "P5",
        "grade": "VERIFIED_PASS",
        "lean_version": lean_version,
        "lean_file": "lean/B7FlavorD7Audit.lean",
        "lean_sha256": src_sha256,
        "pure_init_zero_imports": True,
        "warnings_count": 0,
        "forbidden_token_hits": 0,
        "theorem_count": len(THEOREM_NAMES),
        "axiom_free_theorem_count": axiom_free_count,
        "axioms_used_union": all_used_axioms,
        "axioms_by_theorem": axioms_by_thm,
        "mutations_tested": len(mutation_results),
        "mutations_rejected": sum(1 for m in mutation_results if m["rejected"]),
        "mutation_results": mutation_results,
    }


if __name__ == "__main__":
    import json

    res = verify_lean()
    print(
        f"P5 LEAN PASS: {res['lean_version']} | {res['theorem_count']} thms "
        f"({res['axiom_free_theorem_count']} axiom-free, axioms={res['axioms_used_union']}) | "
        f"{res['mutations_rejected']}/{res['mutations_tested']} mutations rejected"
    )
    print(json.dumps({k: v for k, v in res.items() if k != "axioms_by_theorem"}, indent=2))
