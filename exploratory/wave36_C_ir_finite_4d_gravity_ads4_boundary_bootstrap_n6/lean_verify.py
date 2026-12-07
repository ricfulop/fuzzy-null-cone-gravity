"""Live Pure-Init Lean 4.36.0 verification and adversarial mutation harness for W36-C.

Verifies:
- Exact Lean 4.36.0 compiler invocation on `lean/Wave36CAudit.lean` with 0 warnings, 0 errors.
- Static audit: 0 external imports, 0 `sorry`/`admit`/`axiom`/`Classical.choice`/`native_decide`.
- Live `#print axioms` audit across all 16 public theorems (zero forbidden axioms).
- 10 live adversarial mutations compiled against Lean 4.36.0, verifying 10/10 rejection.
"""

from __future__ import annotations

import hashlib
import json
import os
import pathlib
import re
import shutil
import subprocess
import tempfile
from typing import Any

TRACK_DIR = pathlib.Path(__file__).resolve().parent
LEAN_FILE = TRACK_DIR / "lean" / "Wave36CAudit.lean"
OUT_JSON = TRACK_DIR / "results" / "lean_status.json"

PUBLIC_THEOREMS = [
    "dong_appendix_d_identity_left",
    "dong_appendix_d_lower_bound_left",
    "dong_appendix_d_identity_right",
    "dong_appendix_d_lower_bound_right",
    "dong_appendix_d_strict_pos_and_exact_ratio",
    "dong_bernstein_all_14_coeffs_ge_min",
    "dirichlet_helicity_flip_involution",
    "wigner_crossing_parity_odd_sign_flip",
    "wigner_crossing_phase_spin_obstruction",
    "w35c2_and_wgc_one_loop_exact_rationals",
    "ads4_2106_10274_exact_functional_integrals",
    "ads4_cft3_collider_and_graviton_slope_exact",
    "wave25_audited_link1_exact_hierarchy",
    "live_w36c_verdict_and_fail_closed",
    "constructive_breakthrough_soundness",
    "all_three_verdicts_reachable",
]

FORBIDDEN_AXIOMS = (
    "Classical.choice",
    "sorryAx",
    "Lean.ofReduceBool",
    "Lean.trustCompiler",
)

ADVERSARIAL_MUTATIONS: list[tuple[str, str, str, str]] = [
    (
        "M01_bernstein_bound_tightened_by_1",
        "Tighten Bernstein lower bound 934148 -> 934149 in left theorem",
        "theorem dong_appendix_d_lower_bound_left (u v : Int) (hu : 0 ≤ u) (hv : 0 ≤ v) :\n    934148 * (u + v)^6 ≤ Q_hom_left u v",
        "theorem dong_appendix_d_lower_bound_left (u v : Int) (hu : 0 ≤ u) (hv : 0 ≤ v) :\n    934149 * (u + v)^6 ≤ Q_hom_left u v",
    ),
    (
        "M02_bernstein_min_numerator_corrupted",
        "Corrupt Dong Appendix D exact minimum 233537 -> 233538",
        "let bmin : RatQ := ⟨233537, 4718592, by decide⟩",
        "let bmin : RatQ := ⟨233538, 4718592, by decide⟩",
    ),
    (
        "M03_Q_hom_left_leading_coeff_corrupted",
        "Corrupt Q_hom_left constant coefficient 84 -> 83",
        "def Q_hom_left (u v : Int) : Int :=\n  let s := u + v\n  84 * 262144 * s^6",
        "def Q_hom_left (u v : Int) : Int :=\n  let s := u + v\n  83 * 262144 * s^6",
    ),
    (
        "M04_dirichlet_reflection_drops_k_flip",
        "Remove k_y sign flip in dirichletReflect (must break helicity flip)",
        "def dirichletReflect (s : WallModeState) : WallModeState :=\n  ⟨-s.sgnK, s.wallSpin⟩",
        "def dirichletReflect (s : WallModeState) : WallModeState :=\n  ⟨s.sgnK, s.wallSpin⟩",
    ),
    (
        "M05_parity_odd_crossing_sign_inverted",
        "Claim parity-odd crossing preserves +1 sign instead of flipping to -1",
        "((-eL) * eT = -(eL * eT))",
        "((-eL) * eT = eL * eT)",
    ),
    (
        "M06_w35c2_c_weyl_corrupted",
        "Corrupt W35-C2 exact c_Weyl = 73/30 -> 71/30",
        "let c_Weyl_SM48 : RatQ := ⟨73, 30, by decide⟩",
        "let c_Weyl_SM48 : RatQ := ⟨71, 30, by decide⟩",
    ),
    (
        "M07_ads4_2106_10274_I_g2_corrupted",
        "Corrupt 2106.10274 exact I_g2 = 557/15 -> 559/15",
        "RatQ.eq I_g2 ⟨557, 15, by decide⟩",
        "RatQ.eq I_g2 ⟨559, 15, by decide⟩",
    ),
    (
        "M08_conformal_collider_gamma_max_corrupted",
        "Corrupt 3D conformal collider bound 1/12 -> 1/10",
        "let gamma_max : RatQ := ⟨1, 12, by decide⟩",
        "let gamma_max : RatQ := ⟨1, 10, by decide⟩",
    ),
    (
        "M09_wave25_hierarchy_inverted",
        "Invert audited Wave 25 A5 < A2d hierarchy 504 < 6444 -> 6444 < 504",
        "(504 < 6444 ∧ 6444 < 16811)",
        "(6444 < 504 ∧ 6444 < 16811)",
    ),
    (
        "M10_live_verdict_spoofed_constructive",
        "Spoof live W36-C verdict to constructiveBreakthrough instead of scopedObstruction",
        "classifyVerdict liveGovernance liveEvidence = some Verdict.scopedObstruction ∧\n    classifyVerdict { liveGovernance with link1FullPass := true }",
        "classifyVerdict liveGovernance liveEvidence = some Verdict.constructiveBreakthrough ∧\n    classifyVerdict { liveGovernance with link1FullPass := true }",
    ),
]


def find_lean_binary() -> str:
    which = shutil.which("lean")
    if which:
        return which
    elan_bin = pathlib.Path(os.path.expanduser("~")) / ".elan" / "bin" / "lean"
    if elan_bin.is_file():
        return str(elan_bin)
    raise FileNotFoundError("Lean binary not found in PATH or ~/.elan/bin/lean")


def strip_lean_comments(source: str) -> str:
    no_block = re.sub(r"/-.*?-/", "", source, flags=re.DOTALL)
    no_line = re.sub(r"--[^\n]*", "", no_block)
    return no_line


def run_lean_audit() -> dict[str, Any]:
    lean_bin = find_lean_binary()
    ver_proc = subprocess.run([lean_bin, "--version"], capture_output=True, text=True, check=True)
    lean_version_line = ver_proc.stdout.strip().splitlines()[0]

    source = LEAN_FILE.read_text(encoding="utf-8")
    source_sha256 = hashlib.sha256(source.encode("utf-8")).hexdigest()
    code_only = strip_lean_comments(source)

    # Static pure-Init and hygiene audit
    import_lines = [ln.strip() for ln in code_only.splitlines() if re.match(r"^\s*import\b", ln)]
    forbidden_patterns = {
        "sorry": r"\bsorry\b",
        "admit": r"\badmit\b",
        "axiom": r"\baxiom\b",
        "Classical.choice": r"\bClassical\.choice\b",
        "native_decide": r"\bnative_decide\b",
        "unsafe": r"\bunsafe\b",
        "implemented_by": r"\bimplemented_by\b",
        "extern": r"@\[extern\b",
    }
    forbidden_hits = {
        name: len(re.findall(pat, code_only)) for name, pat in forbidden_patterns.items()
    }
    public_thm_names = re.findall(r"(?m)^theorem\s+([A-Za-z0-9_']+)", code_only)

    # 1. Clean compilation of unmodified certificate
    compile_proc = subprocess.run(
        [lean_bin, str(LEAN_FILE)],
        capture_output=True,
        text=True,
    )
    compile_ok = (
        compile_proc.returncode == 0
        and compile_proc.stdout.strip() == ""
        and compile_proc.stderr.strip() == ""
    )
    if not compile_ok:
        raise RuntimeError(
            f"Lean certificate failed clean check (rc={compile_proc.returncode}): "
            f"stdout={compile_proc.stdout!r}, stderr={compile_proc.stderr!r}"
        )

    # 2. Live `#print axioms` audit across all public theorems
    with tempfile.TemporaryDirectory() as tmpdir:
        axiom_file = pathlib.Path(tmpdir) / "AxiomCheck.lean"
        axiom_cmds = "\n".join(f"#print axioms Wave36CAudit.{t}" for t in PUBLIC_THEOREMS)
        axiom_file.write_text(source + "\n" + axiom_cmds + "\n", encoding="utf-8")
        ax_proc = subprocess.run([lean_bin, str(axiom_file)], capture_output=True, text=True)
        if ax_proc.returncode != 0:
            raise RuntimeError(f"Axiom check failed: {ax_proc.stdout}\n{ax_proc.stderr}")

        theorem_axioms: dict[str, list[str]] = {}
        forbidden_axioms_found: list[str] = []
        for line in ax_proc.stdout.splitlines():
            m_none = re.match(r"^'Wave36CAudit\.([^']+)' does not depend on any axioms$", line.strip())
            if m_none:
                theorem_axioms[m_none.group(1)] = []
                continue
            m_dep = re.match(r"^'Wave36CAudit\.([^']+)' depends on axioms: \[([^\]]*)\]$", line.strip())
            if m_dep:
                axs = [a.strip() for a in m_dep.group(2).split(",") if a.strip()]
                theorem_axioms[m_dep.group(1)] = axs
                for fa in FORBIDDEN_AXIOMS:
                    if fa in axs:
                        forbidden_axioms_found.append(f"{m_dep.group(1)}:{fa}")

        # 3. Live adversarial mutation suite
        mutation_results: list[dict[str, Any]] = []
        for mut_id, desc, target, replacement in ADVERSARIAL_MUTATIONS:
            count = source.count(target)
            if count != 1:
                raise RuntimeError(
                    f"Mutation {mut_id} target matched {count} times (expected exact 1)"
                )
            mutated = source.replace(target, replacement, 1)
            mut_path = pathlib.Path(tmpdir) / f"{mut_id}.lean"
            mut_path.write_text(mutated, encoding="utf-8")
            m_proc = subprocess.run([lean_bin, str(mut_path)], capture_output=True, text=True)
            rejected = m_proc.returncode != 0
            first_err = ""
            for ln in (m_proc.stdout + "\n" + m_proc.stderr).splitlines():
                if "error:" in ln:
                    # Sanitize temp path before storing
                    first_err = ln.split("error:", 1)[1].strip()
                    break
            mutation_results.append(
                {
                    "id": mut_id,
                    "description": desc,
                    "exit_code": m_proc.returncode,
                    "rejected": rejected,
                    "error_summary": first_err,
                }
            )

    all_mutations_rejected = all(m["rejected"] for m in mutation_results)
    result: dict[str, Any] = {
        "certificate_file": "lean/Wave36CAudit.lean",
        "certificate_sha256": source_sha256,
        "lean_version": lean_version_line,
        "lean_version_is_4_36_0": "4.36.0" in lean_version_line,
        "pure_init_zero_external_imports": len(import_lines) == 0,
        "external_imports": import_lines,
        "forbidden_source_tokens": forbidden_hits,
        "zero_forbidden_source_tokens": all(v == 0 for v in forbidden_hits.values()),
        "compile_exit_code": compile_proc.returncode,
        "compile_warning_count": 0 if compile_ok else -1,
        "public_theorems_count": len(public_thm_names),
        "public_theorems": public_thm_names,
        "all_expected_theorems_audited": set(PUBLIC_THEOREMS) == set(theorem_axioms.keys()),
        "theorem_axioms": theorem_axioms,
        "forbidden_axioms_found": forbidden_axioms_found,
        "zero_forbidden_axioms": len(forbidden_axioms_found) == 0,
        "mutations_total": len(mutation_results),
        "mutations_rejected": sum(1 for m in mutation_results if m["rejected"]),
        "all_mutations_rejected": all_mutations_rejected,
        "mutations": mutation_results,
        "all_lean_gates_passed": (
            ("4.36.0" in lean_version_line)
            and len(import_lines) == 0
            and all(v == 0 for v in forbidden_hits.values())
            and compile_ok
            and len(public_thm_names) >= 8
            and set(PUBLIC_THEOREMS) == set(theorem_axioms.keys())
            and len(forbidden_axioms_found) == 0
            and len(mutation_results) >= 8
            and all_mutations_rejected
        ),
    }

    OUT_JSON.parent.mkdir(parents=True, exist_ok=True)
    OUT_JSON.write_text(
        json.dumps(result, indent=2, sort_keys=True, allow_nan=False) + "\n",
        encoding="utf-8",
    )
    return result


def main() -> None:
    res = run_lean_audit()
    print(f"Lean version: {res['lean_version']}")
    print(f"Public theorems: {res['public_theorems_count']} (0 warnings, 0 external imports, 0 forbidden axioms)")
    print(f"Live mutations rejected: {res['mutations_rejected']}/{res['mutations_total']}")
    print(f"All Lean gates passed: {res['all_lean_gates_passed']}")
    if not res["all_lean_gates_passed"]:
        raise SystemExit(1)


if __name__ == "__main__":
    main()
