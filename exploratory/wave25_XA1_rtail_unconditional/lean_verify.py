"""Pure-Init Lean 4.36.0 verifier and live mutation suite for AuditRtailUnconditional.lean."""
from __future__ import annotations

import json
import os
import re
import shutil
import subprocess
import tempfile
from pathlib import Path

HERE = Path(__file__).resolve().parent
RESULTS = HERE / "results"
RESULTS.mkdir(parents=True, exist_ok=True)
LEAN_FILE = HERE / "AuditRtailUnconditional.lean"
ALLOWED_AXIOMS = {"Classical.choice", "Quot.sound", "propext"}


def _find_lean() -> str:
    cand = shutil.which("lean")
    if cand:
        return cand
    elan_lean = Path.home() / ".elan" / "bin" / "lean"
    if elan_lean.exists():
        return str(elan_lean)
    raise RuntimeError("Lean executable not found on PATH or in ~/.elan/bin/lean")


def _run_lean(path: Path, lean_bin: str) -> subprocess.CompletedProcess[str]:
    env = os.environ.copy()
    env["ELAN_OFFLINE"] = "1"
    return subprocess.run(
        [lean_bin, str(path)],
        capture_output=True,
        text=True,
        env=env,
        check=False,
    )


def main() -> None:
    lean_bin = _find_lean()
    ver_out = subprocess.run([lean_bin, "--version"], capture_output=True, text=True, check=True).stdout.strip()
    m_ver = re.search(r"version\s+([0-9.]+)", ver_out)
    lean_version = m_ver.group(1) if m_ver else ver_out

    source = LEAN_FILE.read_text(encoding="utf-8")
    proc = _run_lean(LEAN_FILE, lean_bin)
    combined = proc.stdout + "\n" + proc.stderr

    # Count theorems, sorry, native_decide, warnings, axioms
    theorems = re.findall(r"^\s*theorem\s+([A-Za-z0-9_]+)", source, flags=re.MULTILINE)
    # Strip comments before counting sorry/native_decide
    code_only = re.sub(r"/-.*?-/", "", source, flags=re.DOTALL)
    code_only = re.sub(r"--.*", "", code_only)
    sorry_count = len(re.findall(r"\bsorry\b", code_only))
    nd_count = len(re.findall(r"\bnative_decide\b", code_only))
    warnings = len(re.findall(r"\bwarning:", combined))

    used_axioms: set[str] = set()
    for line in combined.splitlines():
        m = re.search(r"depends on axioms:\s*\[([^\]]*)\]", line)
        if m:
            for ax in m.group(1).split(","):
                ax_s = ax.strip()
                if ax_s:
                    used_axioms.add(ax_s)

    # 8 live compilation-breaking mutations targeting exact definitions/theorems
    mutations = [
        (
            "M1_wrong_mu_factorization_coeff",
            "15 * (j - 1) * ((c1 - 84) * j - 84)",
            "15 * (j - 1) * ((c1 - 83) * j - 84)",
        ),
        (
            "M2_relax_lemma_a_c1_past_84",
            "theorem lemma_a_universal_all_j_ge_2_c1_le_84 (c1 j : Int) (hc : c1 ≤ 84) (hj : j ≥ 2) :",
            "theorem lemma_a_universal_all_j_ge_2_c1_le_84 (c1 j : Int) (hc : c1 ≤ 85) (hj : j ≥ 2) :",
        ),
        (
            "M3_wrong_jacobi_step3_bdy",
            "h3_p6_8 c1 1 = 8 * (-15 * (c1 - 84))",
            "h3_p6_8 c1 1 = 8 * (-15 * (c1 - 80))",
        ),
        (
            "M4_wrong_H4_p2_vanishing_point",
            "+ 75 * (c1 - 28) * p * p)",
            "+ 75 * (c1 - 29) * p * p)",
        ),
        (
            "M5_wrong_W1_double_zero_slope",
            "W1_64 c1 1 = 0 ∧ W1p_64 c1 1 = 0",
            "W1_64 c1 1 = 0 ∧ W1p_64 c1 1 = 1",
        ),
        (
            "M6_wrong_W2_boundary_slope",
            "W2_64 c1 1 = 0 ∧ W2p_64 c1 1 = 240 * (c1 - 84)",
            "W2_64 c1 1 = 0 ∧ W2p_64 c1 1 = 240 * (c1 - 80)",
        ),
        (
            "M7_relax_convexity_lam_upper",
            "theorem linear_in_inv_nu2_convexity (A B D lam lam_max : Int)\n    (hlam0 : 0 ≤ lam) (hlam1 : lam ≤ lam_max)",
            "theorem linear_in_inv_nu2_convexity (A B D lam lam_max : Int)\n    (hlam0 : 0 ≤ lam) (hlam1 : lam ≤ lam_max + 1)",
        ),
        (
            "M8_relax_t2_ig2_l_floor",
            "theorem t2_ig2_D_l_monotonicity_universal (l : Int) (hl : l ≥ 201) :",
            "theorem t2_ig2_D_l_monotonicity_universal (l : Int) (hl : l ≥ 200) :",
        ),
        (
            "M9_relax_quadratic_discriminant_to_3AD",
            "(hA : A > 0) (hdisc : 4 * A * D > B * B) :",
            "(hA : A > 0) (hdisc : 3 * A * D > B * B) :",
        ),
        (
            "M10_relax_convex_sum_zero",
            "(hwa : wa ≥ 0) (hwb : wb ≥ 0) (hsum : wa + wb > 0) :",
            "(hwa : wa ≥ 0) (hwb : wb ≥ 0) (hsum : wa + wb ≥ 0) :",
        ),
    ]

    mut_results = []
    with tempfile.TemporaryDirectory() as td:
        for mid, old, new in mutations:
            count = source.count(old)
            assert count == 1, f"Mutation {mid} matched {count} times (expected exactly 1)"
            mutated = source.replace(old, new, 1)
            mp_path = Path(td) / f"{mid}.lean"
            mp_path.write_text(mutated, encoding="utf-8")
            mproc = _run_lean(mp_path, lean_bin)
            mut_results.append({
                "id": mid,
                "rejected": mproc.returncode != 0,
                "returncode": mproc.returncode,
            })

    status = {
        "lean_version": lean_version,
        "imports": ["Init"],
        "file": LEAN_FILE.name,
        "returncode": proc.returncode,
        "warnings": warnings,
        "sorry_count": sorry_count,
        "native_decide_count": nd_count,
        "theorem_count": len(theorems),
        "theorems": theorems,
        "used_axioms": sorted(used_axioms),
        "axioms_subset_allowed": used_axioms.issubset(ALLOWED_AXIOMS),
        "mutations_total": len(mut_results),
        "mutations_rejected": sum(1 for r in mut_results if r["rejected"]),
        "mutations": mut_results,
    }
    out_path = RESULTS / "lean_status.json"
    out_path.write_text(json.dumps(status, indent=2, allow_nan=False) + "\n", encoding="utf-8")
    print(
        f"LEAN STATUS: rc={proc.returncode} thms={len(theorems)} warn={warnings} "
        f"sorry={sorry_count} nd={nd_count} mut={status['mutations_rejected']}/{status['mutations_total']} "
        f"axioms={status['used_axioms']}"
    )
    if proc.returncode != 0:
        print(combined)
        raise SystemExit(1)
    assert warnings == 0 and sorry_count == 0 and nd_count == 0
    assert status["axioms_subset_allowed"]
    assert status["mutations_rejected"] == status["mutations_total"]


if __name__ == "__main__":
    main()
