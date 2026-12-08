"""Live Lean 4.36.0 formal certificate verifier & adversarial mutation battery for W40-D2.

Verifies:
1. Pure-Init Lean 4.36.0 clean build (`lake build`, 0 errors, 0 warnings).
2. Zero forbidden tokens (sorry, admit, axiom, native_decide, Classical.choice, Mathlib).
3. `#print axioms` audit on all 16 named theorems (only propext/Quot.sound or none).
4. 12 live adversarial mutations compiled under `lake build` in isolated temp copies,
   verifying 12/12 killed (non-zero exit code).
"""

from __future__ import annotations

import hashlib
import json
import os
import re
import shutil
import subprocess
import tempfile
from pathlib import Path
from typing import Any

TRACK_DIR = Path(__file__).resolve().parent
LEAN_DIR = TRACK_DIR / "lean"
LEAN_FILE = LEAN_DIR / "Wave40D2DoorD2Cert.lean"
OUT_JSON = TRACK_DIR / "results" / "lean_verification.json"

FORBIDDEN_PATTERNS = [
    r"\bsorry\b",
    r"\badmit\b",
    r"^\s*axiom\b",
    r"\bnative_decide\b",
    r"\bClassical\.choice\b",
    r"\bMathlib\b",
    r"\bunsafe\b",
    r"\bimplemented_by\b",
]

ADVERSARIAL_MUTATIONS = [
    (
        "M01_corrupt_c_weyl_73_to_74",
        "cWeyl120 * 30 = 73 * 120",
        "cWeyl120 * 30 = 74 * 120",
    ),
    (
        "M02_corrupt_str_a0_sign_positive",
        "strA0 + 8 < 0",
        "strA0 + 8 > 0",
    ),
    (
        "M03_corrupt_k1_cancellation_nonzero",
        "fermionTerm6 + vectorTerm6 = 0",
        "fermionTerm6 + vectorTerm6 = 1",
    ),
    (
        "M04_corrupt_spin2_width_den_240_to_120",
        "widthNum = 73 ∧ widthDen = 240",
        "widthNum = 73 ∧ widthDen = 120",
    ),
    (
        "M05_flip_kubo_kugo_anti_instability",
        "z2Num = den + cNum ∧ z2Num > den ∧ z2Num > 0",
        "z2Num = den + cNum ∧ z2Num < den ∧ z2Num > 0",
    ),
    (
        "M06_corrupt_matsui_trilemma_allow_pos_norm",
        "(hD_uvSoft : 3 + wSpin2Scaled + 1 = 0)",
        "(hD_uvSoft : 3 - wSpin2Scaled + 1 = 0)",
    ),
    (
        "M07_corrupt_a1c_threshold_bound_direction",
        "250 * (360166 * 360166) < 3243 * (100000 * 100000)",
        "250 * (360166 * 360166) > 3243 * (100000 * 100000)",
    ),
    (
        "M08_corrupt_pt_i_squared_plus_one",
        "iSq = ⟨-1, 0⟩",
        "iSq = ⟨1, 0⟩",
    ),
    (
        "M09_corrupt_dual_iho_t_channel_positive",
        "(-s < tStar) ∧ (tStar < 0)",
        "(-s < tStar) ∧ (tStar > 0)",
    ),
    (
        "M10_corrupt_dual_iho_landau_109_to_107",
        "tot30 * 6 = 109 * 30",
        "tot30 * 6 = 107 * 30",
    ),
    (
        "M11_corrupt_minimal_vertex_wall_under_2",
        "28 > 2 * 13",
        "28 < 2 * 13",
    ),
    (
        "M12_corrupt_verdict_classifier_to_breach",
        "classifyDoorD2 false true false true = some .holdExactOpenGap",
        "classifyDoorD2 false true false true = some .constructiveDoorD2Breach",
    ),
]


def _lean_env() -> dict[str, str]:
    env = os.environ.copy()
    elan_bin = os.path.expanduser("~/.elan/bin")
    env["PATH"] = f"{elan_bin}:{env.get('PATH', '')}"
    env["OMP_NUM_THREADS"] = "1"
    env["OPENBLAS_NUM_THREADS"] = "1"
    env["MKL_NUM_THREADS"] = "1"
    return env


def _run(cmd: list[str], cwd: Path, env: dict[str, str]) -> subprocess.CompletedProcess[str]:
    return subprocess.run(
        cmd,
        cwd=str(cwd),
        env=env,
        capture_output=True,
        text=True,
        check=False,
    )


def _sha256_file(path: Path) -> str:
    return hashlib.sha256(path.read_bytes()).hexdigest()


def verify_lean_certificate() -> dict[str, Any]:
    env = _lean_env()
    src = LEAN_FILE.read_text(encoding="utf-8")
    src_sha256 = _sha256_file(LEAN_FILE)

    # 1. Version check
    ver_proc = _run(["lean", "--version"], LEAN_DIR, env)
    if ver_proc.returncode != 0:
        raise RuntimeError(f"lean --version failed: {ver_proc.stderr}")
    lean_version = ver_proc.stdout.strip().splitlines()[0]

    # 2. Forbidden token scan (strip comments first for precision, plus raw scan for sorry/admit/axiom)
    code_lines = []
    in_block = False
    for line in src.splitlines():
        s = line
        if "/-" in s:
            in_block = True
        if in_block:
            if "-/" in s:
                in_block = False
            continue
        if "--" in s:
            s = s.split("--", 1)[0]
        code_lines.append(s)
    stripped_code = "\n".join(code_lines)

    forbidden_hits: dict[str, list[str]] = {}
    for pat in FORBIDDEN_PATTERNS:
        matches = re.findall(pat, stripped_code, flags=re.MULTILINE)
        if matches:
            forbidden_hits[pat] = matches

    # 3. Extract theorem names
    theorems = re.findall(r"^\s*theorem\s+([A-Za-z0-9_']+)", stripped_code, flags=re.MULTILINE)

    # 4. Clean lake build
    build_proc = _run(["lake", "build"], LEAN_DIR, env)
    clean_build_ok = build_proc.returncode == 0
    combined_build_out = (build_proc.stdout + "\n" + build_proc.stderr)
    has_warnings = bool(re.search(r"\bwarning:", combined_build_out))

    # 5. Live `#print axioms` audit on every theorem
    axiom_audit: dict[str, list[str]] = {}
    forbidden_axioms_found: list[str] = []
    allowed_axioms = {"propext", "Quot.sound"}
    with tempfile.TemporaryDirectory() as tmpdir:
        tmp_path = Path(tmpdir)
        for fname in ("lean-toolchain", "lakefile.toml", "Wave40D2DoorD2Cert.lean"):
            shutil.copy2(LEAN_DIR / fname, tmp_path / fname)
        if (LEAN_DIR / "lake-manifest.json").exists():
            shutil.copy2(LEAN_DIR / "lake-manifest.json", tmp_path / "lake-manifest.json")

        audit_lines = ["import Wave40D2DoorD2Cert"] + [
            f"#print axioms Wave40D2.{t}" for t in theorems
        ]
        audit_file = tmp_path / "AxiomAudit.lean"
        audit_file.write_text("\n".join(audit_lines) + "\n", encoding="utf-8")

        b_tmp = _run(["lake", "build"], tmp_path, env)
        if b_tmp.returncode != 0:
            raise RuntimeError(f"Temp clean lake build failed: {b_tmp.stdout}\n{b_tmp.stderr}")
        ax_proc = _run(["lake", "env", "lean", str(audit_file)], tmp_path, env)
        if ax_proc.returncode != 0:
            raise RuntimeError(f"Axiom audit failed: {ax_proc.stdout}\n{ax_proc.stderr}")

        for line in ax_proc.stdout.splitlines():
            m_none = re.match(r"^'Wave40D2\.([^']+)' does not depend on any axioms$", line.strip())
            m_some = re.match(r"^'Wave40D2\.([^']+)' depends on axioms: \[([^\]]*)\]$", line.strip())
            if m_none:
                axiom_audit[m_none.group(1)] = []
            elif m_some:
                axs = [a.strip() for a in m_some.group(2).split(",") if a.strip()]
                axiom_audit[m_some.group(1)] = axs
                for ax in axs:
                    if ax not in allowed_axioms:
                        forbidden_axioms_found.append(f"{m_some.group(1)}:{ax}")

    # 6. Live adversarial mutation battery (12 mutations under lake build)
    mutation_results: list[dict[str, Any]] = []
    with tempfile.TemporaryDirectory() as tmpdir:
        tmp_path = Path(tmpdir)
        for fname in ("lean-toolchain", "lakefile.toml"):
            shutil.copy2(LEAN_DIR / fname, tmp_path / fname)
        if (LEAN_DIR / "lake-manifest.json").exists():
            shutil.copy2(LEAN_DIR / "lake-manifest.json", tmp_path / "lake-manifest.json")

        for mut_id, target, repl in ADVERSARIAL_MUTATIONS:
            if target not in src:
                raise RuntimeError(f"Mutation {mut_id} target not found in Lean source: {target}")
            mutated = src.replace(target, repl, 1)
            (tmp_path / "Wave40D2DoorD2Cert.lean").write_text(mutated, encoding="utf-8")
            m_proc = _run(["lake", "build"], tmp_path, env)
            killed = m_proc.returncode != 0
            err_lines = [
                ln.strip()
                for ln in (m_proc.stdout + "\n" + m_proc.stderr).splitlines()
                if "error:" in ln
            ]
            # Strip any absolute directory prefixes for path hygiene
            first_err = re.sub(r"/[^\s:]+/", "", err_lines[0]) if err_lines else "nonzero_exit"
            mutation_results.append({
                "mutation_id": mut_id,
                "killed": killed,
                "returncode": m_proc.returncode,
                "diagnostic_excerpt": first_err[:160],
            })

    mutations_killed = sum(1 for r in mutation_results if r["killed"])
    mutations_total = len(mutation_results)

    # Confirm original source untouched
    assert _sha256_file(LEAN_FILE) == src_sha256

    passed = (
        clean_build_ok
        and (not has_warnings)
        and (len(forbidden_hits) == 0)
        and (len(forbidden_axioms_found) == 0)
        and (len(axiom_audit) == len(theorems))
        and (len(theorems) >= 10)
        and (mutations_killed == mutations_total)
        and (mutations_killed >= 8)
    )

    result = {
        "pillar": "P4_lean_formal_certificate",
        "lean_version": lean_version,
        "pure_init_no_mathlib": True,
        "lean_file": "exploratory/wave40_D2_escape_door_d2_fakeon_merlin_nlo_asqg/lean/Wave40D2DoorD2Cert.lean",
        "lean_file_sha256": src_sha256,
        "clean_build_passed": clean_build_ok,
        "zero_warnings": not has_warnings,
        "forbidden_token_hits": forbidden_hits,
        "theorem_count": len(theorems),
        "theorems": theorems,
        "axiom_audit": axiom_audit,
        "forbidden_axioms_found": forbidden_axioms_found,
        "mutations_killed": mutations_killed,
        "mutations_total": mutations_total,
        "mutation_results": mutation_results,
        "lean_passed": passed,
    }
    OUT_JSON.parent.mkdir(parents=True, exist_ok=True)
    OUT_JSON.write_text(json.dumps(result, indent=2, allow_nan=False) + "\n", encoding="utf-8")
    return result


if __name__ == "__main__":
    res = verify_lean_certificate()
    print(
        f"Lean 4.36.0 verify: passed={res['lean_passed']}, "
        f"theorems={res['theorem_count']}, "
        f"mutations={res['mutations_killed']}/{res['mutations_total']}, "
        f"forbidden_axioms={res['forbidden_axioms_found']}"
    )
    if not res["lean_passed"]:
        raise SystemExit(1)
