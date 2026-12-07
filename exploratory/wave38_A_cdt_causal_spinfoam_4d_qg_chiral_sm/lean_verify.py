"""Lean 4.36.0 Pure-Init certificate verifier and live adversarial mutation harness for W38-A."""

from __future__ import annotations

import json
import os
import pathlib
import re
import shutil
import subprocess
import tempfile
from typing import Any

TRACK_DIR = pathlib.Path(__file__).resolve().parent
LEAN_FILE = TRACK_DIR / "lean" / "Wave38ACdtSpinfoamCert.lean"
RESULTS_DIR = TRACK_DIR / "results"

THEOREMS = (
    "cdt_minisuperspace_delta0_omega0_identity",
    "cdt_2408_eq23_vs_eh_exact_ratio",
    "cdt_2408_uv_scaling_boundary",
    "cdt_spectral_dim_monotonic_and_uv_bracket",
    "spinfoam_4simplex_wedge_partition_1024",
    "spinfoam_causal_vs_cocausal_triangle_parity",
    "spinfoam_causal_cocausal_disjoint",
    "spinfoam_zero_five_timelike_closure_impossible",
    "spinfoam_melon_degenerate_rank_drop_and_power",
    "nielsen_ninomiya_3d_and_4d_net_chirality_zero",
    "sm48_invariants_and_w34b_boost_constants",
    "wave25_link1_exact_hierarchy_and_w35c2_gate",
)

FORBIDDEN_PATTERNS = (
    (r"^\s*import\b", "external_import"),
    (r"\bsorry\b", "sorry"),
    (r"\badmit\b", "admit"),
    (r"^\s*axiom\b", "axiom"),
    (r"\bClassical\.choice\b", "Classical.choice"),
    (r"\bnative_decide\b", "native_decide"),
)

# 10 live adversarial statement mutations (each must fail Lean 4.36.0 type-checking)
ADVERSARIAL_MUTATIONS: list[tuple[str, str, str]] = [
    (
        "M01_cdt_delta0_omega0_wrong_factor",
        "(9 ^ 3) * (2 ^ 2) * (3 ^ 2) * 16 = (8 ^ 2) * (9 ^ 3) * (3 ^ 2)",
        "(9 ^ 3) * (2 ^ 2) * (3 ^ 2) * 17 = (8 ^ 2) * (9 ^ 3) * (3 ^ 2)",
    ),
    (
        "M02_cdt_2408_wrong_eh_ratio",
        "(3 ^ 4 = 9 * (3 ^ 2)) ∧ (6 * (2 * 2 * 6) = 9 * (4 * 4))",
        "(3 ^ 4 = 9 * (3 ^ 2)) ∧ (6 * (2 * 2 * 6) = 8 * (4 * 4))",
    ),
    (
        "M03_cdt_uv_eta_t_false_margin",
        "(¬ (4 * 25 < 100)) ∧ (4 * 24 < 100)",
        "(4 * 25 < 100) ∧ (4 * 24 < 100)",
    ),
    (
        "M04_cdt_spectral_dim_uv_wrong_bracket",
        "54 * 180 < 54 * 402 - 11900 ∧ 54 * 402 - 11900 < 54 * 182",
        "54 * 183 < 54 * 402 - 11900 ∧ 54 * 402 - 11900 < 54 * 185",
    ),
    (
        "M05_spinfoam_wrong_noncausal_count",
        "(16 + 16 + 992 = 1024)",
        "(16 + 16 + 990 = 1024)",
    ),
    (
        "M06_spinfoam_cocausal_wrong_triangle_parity",
        "((-(signVal a * signVal b)) * (-(signVal b * signVal c)) * (-(signVal a * signVal c)) = -1)",
        "((-(signVal a * signVal b)) * (-(signVal b * signVal c)) * (-(signVal a * signVal c)) = 1)",
    ),
    (
        "M07_spinfoam_zero_five_closure_false_zero",
        "v1 + v2 + v3 + v4 + v5 ≠ 0",
        "v1 + v2 + v3 + v4 + v5 = 0",
    ),
    (
        "M08_melon_wrong_rank_drop",
        "(-(((8 : Int) - 2) * 2 - 4 * 1) = -8)",
        "(-(((8 : Int) - 2) * 2 - 4 * 1) = -6)",
    ),
    (
        "M09_nielsen_ninomiya_nonzero_chirality",
        "sum3 = 0 ∧ sum4 = 0",
        "sum3 = 2 ∧ sum4 = 0",
    ),
    (
        "M10_sm48_wrong_str_a0",
        "((4 : Int) + 2 * 12 - 2 * 48 = -68)",
        "((4 : Int) + 2 * 12 - 2 * 48 = 0)",
    ),
]


def _find_lean_binary() -> str:
    env_lean = os.environ.get("LEAN_BIN")
    if env_lean and pathlib.Path(env_lean).exists():
        return env_lean
    which_lean = shutil.which("lean")
    if which_lean:
        return which_lean
    elan_lean = pathlib.Path.home() / ".elan" / "bin" / "lean"
    if elan_lean.exists():
        return str(elan_lean)
    raise FileNotFoundError("Lean 4 binary not found in PATH or ~/.elan/bin/lean")


def _strict_json_dump(data: Any, path: pathlib.Path) -> None:
    path.parent.mkdir(parents=True, exist_ok=True)
    text = json.dumps(data, indent=2, sort_keys=True, allow_nan=False) + "\n"
    path.write_text(text, encoding="utf-8")


def verify_lean_certificate(write_output: bool = True) -> dict[str, Any]:
    lean_bin = _find_lean_binary()
    ver_proc = subprocess.run([lean_bin, "--version"], capture_output=True, text=True, check=True)
    version_line = ver_proc.stdout.strip().splitlines()[0]
    assert "4.36.0" in version_line, f"Expected Lean 4.36.0, got: {version_line}"

    source = LEAN_FILE.read_text(encoding="utf-8")

    # 1. Static hygiene audit
    forbidden_hits: list[str] = []
    for pat, label in FORBIDDEN_PATTERNS:
        if re.search(pat, source, flags=re.MULTILINE):
            forbidden_hits.append(label)
    assert not forbidden_hits, f"Forbidden Lean constructs found: {forbidden_hits}"

    declared_theorems = re.findall(r"^\s*theorem\s+([A-Za-z0-9_']+)", source, flags=re.MULTILINE)
    assert tuple(declared_theorems) == THEOREMS, (
        f"Theorem list mismatch: expected {THEOREMS}, got {tuple(declared_theorems)}"
    )

    # 2. Live compile check with zero warnings
    proc = subprocess.run([lean_bin, str(LEAN_FILE)], capture_output=True, text=True, check=False)
    compile_ok = proc.returncode == 0
    warnings_count = len(proc.stdout.strip().splitlines()) + len(proc.stderr.strip().splitlines())
    assert compile_ok, f"Lean compile failed:\nSTDOUT:\n{proc.stdout}\nSTDERR:\n{proc.stderr}"
    assert warnings_count == 0, f"Lean emitted warnings:\nSTDOUT:\n{proc.stdout}\nSTDERR:\n{proc.stderr}"

    # 3. Kernel axiom audit (#print axioms on every theorem in a temp copy)
    axiom_check_lines = [source, ""]
    for thm in THEOREMS:
        axiom_check_lines.append(f"#print axioms Wave38ACdtSpinfoamCert.{thm}")
    axiom_src = "\n".join(axiom_check_lines) + "\n"

    with tempfile.TemporaryDirectory() as tmpdir:
        ax_path = pathlib.Path(tmpdir) / "axiom_audit.lean"
        ax_path.write_text(axiom_src, encoding="utf-8")
        ax_proc = subprocess.run([lean_bin, str(ax_path)], capture_output=True, text=True, check=True)
        ax_out = ax_proc.stdout
        has_classical = "Classical.choice" in ax_out
        has_sorry_ax = "sorryAx" in ax_out
        has_native = "Lean.ofReduceBool" in ax_out or "Lean.trustCompiler" in ax_out
        assert not has_classical, f"Classical.choice leaked into axioms:\n{ax_out}"
        assert not has_sorry_ax, f"sorryAx leaked into axioms:\n{ax_out}"
        assert not has_native, f"native_decide/trustCompiler leaked into axioms:\n{ax_out}"

        # 4. Live adversarial mutation battery
        mutation_results = []
        rejected_count = 0
        for mid, target, replacement in ADVERSARIAL_MUTATIONS:
            assert target in source, f"Mutation target not found for {mid}"
            mutated = source.replace(target, replacement, 1)
            assert mutated != source, f"Mutation had no effect for {mid}"
            mpath = pathlib.Path(tmpdir) / f"{mid}.lean"
            mpath.write_text(mutated, encoding="utf-8")
            mproc = subprocess.run([lean_bin, str(mpath)], capture_output=True, text=True, check=False)
            rejected = mproc.returncode != 0
            if rejected:
                rejected_count += 1
            mutation_results.append(
                {
                    "id": mid,
                    "returncode": int(mproc.returncode),
                    "rejected": rejected,
                }
            )

    assert rejected_count == len(ADVERSARIAL_MUTATIONS)

    payload = {
        "schema_version": "w38a-lean-verify-v1",
        "track": "W38-A",
        "lean_version": version_line,
        "certificate_file": "exploratory/wave38_A_cdt_causal_spinfoam_4d_qg_chiral_sm/lean/Wave38ACdtSpinfoamCert.lean",
        "pure_init_only": True,
        "external_imports_count": 0,
        "forbidden_hits": forbidden_hits,
        "compile_ok": compile_ok,
        "warnings_count": warnings_count,
        "theorem_count": len(THEOREMS),
        "theorems": list(THEOREMS),
        "axiom_audit": {
            "classical_choice_used": has_classical,
            "sorry_ax_used": has_sorry_ax,
            "native_decide_used": has_native,
            "clean_pure_init_kernel": (not has_classical) and (not has_sorry_ax) and (not has_native),
        },
        "mutations_total": len(ADVERSARIAL_MUTATIONS),
        "mutations_rejected": rejected_count,
        "all_mutations_rejected": rejected_count == len(ADVERSARIAL_MUTATIONS),
        "mutations": mutation_results,
    }
    if write_output:
        _strict_json_dump(payload, RESULTS_DIR / "lean_verification.json")
    return payload


if __name__ == "__main__":
    res = verify_lean_certificate(write_output=True)
    print(
        json.dumps(
            {
                "lean_version": res["lean_version"],
                "theorem_count": res["theorem_count"],
                "warnings_count": res["warnings_count"],
                "clean_pure_init_kernel": res["axiom_audit"]["clean_pure_init_kernel"],
                "mutations_rejected": f"{res['mutations_rejected']}/{res['mutations_total']}",
            },
            indent=2,
        )
    )
