"""Pure-Init Lean 4 build, axiom audit, and live adversarial mutation verifier
for Wave 31 Track W31-A."""

from __future__ import annotations

import hashlib
import json
import os
import re
import shutil
import subprocess
import tempfile
from pathlib import Path
from typing import Any, Dict, List, Tuple


def _find_lean_binary() -> str:
    env_path = os.environ.get("PATH", "")
    elan_bin = str(Path.home() / ".elan" / "bin")
    search_path = f"{elan_bin}:{env_path}" if elan_bin not in env_path else env_path
    found = shutil.which("lean", path=search_path)
    if not found:
        raise RuntimeError("Lean 4 binary not found in PATH or ~/.elan/bin")
    return found


def _run_lean(lean_bin: str, lean_file: Path) -> Tuple[int, str, str]:
    proc = subprocess.run(
        [lean_bin, str(lean_file)],
        capture_output=True,
        text=True,
        check=False,
        timeout=120,
    )
    return proc.returncode, proc.stdout, proc.stderr


def run_lean_verification() -> Dict[str, Any]:
    track_dir = Path(__file__).resolve().parent
    lean_file = track_dir / "lean" / "Wave31TrackA.lean"
    source = lean_file.read_text(encoding="utf-8")
    lean_bin = _find_lean_binary()

    ver_proc = subprocess.run(
        [lean_bin, "--version"], capture_output=True, text=True, check=True
    )
    lean_version = ver_proc.stdout.strip()

    # Static source audits
    import_lines = [
        ln.strip()
        for ln in source.splitlines()
        if re.match(r"^\s*import\s+", ln)
    ]
    sorry_hits = len(re.findall(r"\bsorry\b|\badmit\b", source))
    native_decide_hits = len(re.findall(r"\bnative_decide\b", source))
    theorem_names = re.findall(r"^\s*theorem\s+([A-Za-z0-9_']+)", source, flags=re.M)

    # Live clean build
    rc, stdout, stderr = _run_lean(lean_bin, lean_file)
    warnings = len(re.findall(r"warning:", stdout + stderr, flags=re.I))

    # Parse `#print axioms` output
    axioms_by_thm: Dict[str, List[str]] = {}
    all_axioms: set[str] = set()
    for line in stdout.splitlines():
        m_none = re.match(r"^'([^']+)' does not depend on any axioms$", line.strip())
        if m_none:
            axioms_by_thm[m_none.group(1)] = []
            continue
        m_dep = re.match(r"^'([^']+)' depends on axioms:\s*\[([^\]]+)\]$", line.strip())
        if m_dep:
            axs = [a.strip() for a in m_dep.group(2).split(",") if a.strip()]
            axioms_by_thm[m_dep.group(1)] = axs
            all_axioms.update(axs)

    classical_choice_used = "Classical.choice" in all_axioms
    sorry_ax_used = "sorryAx" in all_axioms
    zero_axiom_count = sum(1 for v in axioms_by_thm.values() if len(v) == 0)

    # 10 Live Adversarial Kernel Mutations (each MUST fail Lean verification with rc != 0)
    mutations: List[Tuple[str, str, str]] = [
        (
            "M01_kp13_wrong_cancellation",
            "4 * tau_local - tau_trace := by",
            "4 * tau_local + tau_trace := by",
        ),
        (
            "M02_clp19_wrong_w_coeff",
            "= 8 * (1 + 3 * w) := by",
            "= 8 * (1 + 2 * w) := by",
        ),
        (
            "M03_kps16_seesaw_wrong_rhs",
            "= qm * qp * (qp + qm) := by",
            "= qm * qm * (qp + qm) := by",
        ),
        (
            "M04_kps16_linear_stable_claim",
            "12 * ((1 : Int) - 2) = -12 ∧ 12 * ((1 : Int) - 2) < 0",
            "12 * ((1 : Int) - 2) = -12 ∧ 12 * ((1 : Int) - 2) > 0",
        ),
        (
            "M05_lpp23_wgc_relax_N2",
            "(N : Nat) (hN : N ≥ 3) :",
            "(N : Nat) (hN : N ≥ 2) :",
        ),
        (
            "M06_aghm15_wrong_r2_coeff",
            "(-359 + 5 * 22 = -3 * (83 : Int))",
            "(-359 + 5 * 22 = -3 * (82 : Int))",
        ),
        (
            "M07_hvsg20_zero_split_claim",
            "= -45 * xi ∧",
            "= 0 * xi ∧",
        ),
        (
            "M08_w28_b2_positive_rem_claim",
            "((360 : Int) - (334 + 28) = -2)",
            "((360 : Int) - (334 + 28) = 2)",
        ),
        (
            "M09_w29_g_cqsv22_positive_tc",
            "(3 * (3332 : Int) - 13288 = -3292 ∧ 3 * (3332 : Int) - 13288 < 0)",
            "(3 * (3332 : Int) - 13288 = -3292 ∧ 3 * (3332 : Int) - 13288 > 0)",
        ),
        (
            "M10_verdict_allow_overclaim_obstruction",
            "evalVerdict s = Verdict.HOLD_EXACT_OPEN_GAP := by\n  unfold evalVerdict",
            "evalVerdict s = Verdict.SCOPED_OBSTRUCTION_SEQUESTERED_UNIMODULAR := by\n  unfold evalVerdict",
        ),
    ]

    mutation_results: List[Dict[str, Any]] = []
    with tempfile.TemporaryDirectory(prefix="w31a_lean_mut_") as tmpdir:
        for mname, target, repl in mutations:
            if target not in source:
                raise RuntimeError(f"Mutation target not found for {mname}")
            mutated = source.replace(target, repl, 1)
            mpath = Path(tmpdir) / f"{mname}.lean"
            mpath.write_text(mutated, encoding="utf-8")
            mrc, _, _ = _run_lean(lean_bin, mpath)
            mutation_results.append(
                {
                    "mutation_id": mname,
                    "exit_code": mrc,
                    "rejected_by_kernel": bool(mrc != 0),
                }
            )

    mutations_rejected = sum(1 for m in mutation_results if m["rejected_by_kernel"])
    mutations_escaped = len(mutation_results) - mutations_rejected

    build_ok = bool(
        rc == 0
        and warnings == 0
        and len(import_lines) == 0
        and sorry_hits == 0
        and not sorry_ax_used
        and native_decide_hits == 0
        and not classical_choice_used
        and mutations_escaped == 0
        and len(theorem_names) == len(axioms_by_thm)
    )

    return {
        "build_ok": build_ok,
        "lean_version": lean_version,
        "lean_file": "lean/Wave31TrackA.lean",
        "lean_file_sha256": hashlib.sha256(lean_file.read_bytes()).hexdigest(),
        "pure_init_no_mathlib": len(import_lines) == 0,
        "external_imports": import_lines,
        "warnings": warnings,
        "sorry_count": sorry_hits,
        "native_decide_count": native_decide_hits,
        "classical_choice_used": classical_choice_used,
        "observed_axioms_union": sorted(all_axioms),
        "theorem_count": len(theorem_names),
        "zero_axiom_theorem_count": zero_axiom_count,
        "axioms_by_theorem": axioms_by_thm,
        "mutations_total": len(mutation_results),
        "mutations_rejected": mutations_rejected,
        "mutations_escaped": mutations_escaped,
        "mutation_results": mutation_results,
        "clean_exit_code": rc,
    }


def main() -> None:
    out_dir = Path(__file__).resolve().parent / "results"
    out_dir.mkdir(parents=True, exist_ok=True)
    res = run_lean_verification()
    out_path = out_dir / "lean_status.json"
    out_path.write_text(
        json.dumps(res, indent=2, sort_keys=True, allow_nan=False) + "\n",
        encoding="utf-8",
    )
    print(
        f"Wrote {out_path} (build_ok={res['build_ok']}, theorems={res['theorem_count']}, "
        f"zero_axiom={res['zero_axiom_theorem_count']}, "
        f"mutations={res['mutations_rejected']}/{res['mutations_total']}, "
        f"axioms={res['observed_axioms_union']})"
    )


if __name__ == "__main__":
    main()
