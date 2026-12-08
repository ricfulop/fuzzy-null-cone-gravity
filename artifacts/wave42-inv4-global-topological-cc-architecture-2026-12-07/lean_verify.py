"""Pure-Init Lean 4.36.0 compiler verifier, axiom auditor, and live mutation battery for W42-INV4.

Runs:
  1. Single-threaded `lean -j1 -DwarningAsError=true` directly on `lean/Wave42Inv4Certificate.lean`
     AND a full `lake build` in an isolated temporary directory (so no `.lake/` cache pollutes
     the tracked workspace or breaks byte-identical artifact mirroring).
  2. Static forbidden-token scan (zero sorry, admit, axiom, native_decide, Classical.choice,
     import Mathlib, external imports).
  3. Live `#print axioms` audit on every named theorem (`0` Classical.choice, `0` custom axioms).
  4. 12 live adversarial mutations piped into `lean -j1 --stdin` and confirmed to FAIL (exit != 0).
"""

from __future__ import annotations

import os
import re
import shutil
import subprocess
import tempfile
from pathlib import Path
from typing import Any

from common import RESULTS_DIR, TRACK_DIR, sha256_file, write_strict_json

LEAN_DIR = TRACK_DIR / "lean"
LEAN_FILE = LEAN_DIR / "Wave42Inv4Certificate.lean"
ALLOWED_AXIOMS = {"propext", "Quot.sound"}

FORBIDDEN_TOKENS = (
    "sorry",
    "admit",
    "axiom ",
    "native_decide",
    "Classical.choice",
    "import Mathlib",
)

LIVE_MUTATIONS: list[tuple[str, str, str]] = [
    (
        "M01_break_bianchi_constancy",
        "L_rh = L_iplus ∧ L_ew = L_0 := by",
        "L_rh = L_iplus + 1 ∧ L_ew = L_0 := by",
    ),
    (
        "M02_invert_causal_ads_crunch",
        "(rho_uv - dv_ew) + Lambda_g < 0 := by",
        "0 < (rho_uv - dv_ew) + Lambda_g := by",
    ),
    (
        "M03_corrupt_pretuning_sum",
        "rho_uv + Lambda_g = rho_obs + dv_ew + dv_qcd ∧",
        "rho_uv + Lambda_g = rho_obs + dv_ew ∧",
    ),
    (
        "M04_break_elasticity_scaling",
        "Q.mul (Q.divPos C (s * rho) (Nat.mul_pos hs hr)) ⟨(s : Int), 1, by decide⟩",
        "Q.mul (Q.divPos C (s * rho) (Nat.mul_pos hs hr)) ⟨(s + 1 : Int), 1, by decide⟩",
    ),
    (
        "M05_corrupt_retrocausal_overshoot",
        "(K + 1) * rho_obs ≤ rho_uv + Lambda_g ∧ 0 < rho_uv + Lambda_g := by",
        "(K + 2) * rho_obs ≤ rho_uv + Lambda_g ∧ 0 < rho_uv + Lambda_g := by",
    ),
    (
        "M06_invert_kpsz15_1TeV_overshoot",
        "(3 : Nat) * 2 * 25 * 25 * (10 : Nat) ^ 34 * (10 : Nat) ^ 27 <",
        "(3 : Nat) * 2 * 25 * 25 * (10 : Nat) ^ 34 * (10 : Nat) ^ 27 >",
    ),
    (
        "M07_corrupt_omnia_efold_floor",
        "3 * 92 * (1000000 : Nat) < 120 * 2302585 ∧",
        "3 * 93 * (1000000 : Nat) < 120 * 2302585 ∧",
    ),
    (
        "M08_invert_hubble_hde_bbn",
        "43 * 6847 > 13 * 7 * (10000 - 6847) ∧",
        "43 * 6847 < 13 * 7 * (10000 - 6847) ∧",
    ),
    (
        "M09_invert_lorentzian_bousso_uv",
        "dS_large - S_large < dS_small - S_small := by",
        "dS_small - S_small < dS_large - S_large := by",
    ),
    (
        "M10_break_flt_ell_threshold",
        "theorem thm13_flt_perturbation_morse_positive_all_l_ge_2\n    (ell : Nat) (h : 2 ≤ ell) :",
        "theorem thm13_flt_perturbation_morse_positive_all_l_ge_2\n    (ell : Nat) (h : 1 ≤ ell) :",
    ),
    (
        "M11_corrupt_uqsl2_rad_slope",
        "0 < radSlope12 2 1 ∧",
        "radSlope12 2 1 < 0 ∧",
    ),
    (
        "M12_forge_wall_broken_verdict",
        "classifyInv4 auditedW42Inv4Architectures = .GLOBAL_CC_NOGO_PROVED := by",
        "classifyInv4 auditedW42Inv4Architectures = .WALL_BROKEN_CONSTRUCTIVE := by",
    ),
]


def _lean_env() -> dict[str, str]:
    env = dict(os.environ)
    elan_bin = str(Path.home() / ".elan" / "bin")
    env["PATH"] = f"{elan_bin}:{env.get('PATH', '')}"
    env["ELAN_OFFLINE"] = "1"
    return env


def _strip_comments(text: str) -> str:
    text = re.sub(r"/-.*?-/", "", text, flags=re.S)
    return re.sub(r"--[^\n]*", "", text)


def _run_lean_stdin(source: str, env: dict[str, str]) -> tuple[int, str]:
    proc = subprocess.run(
        ["lean", "-j1", "-DwarningAsError=true", "--stdin"],
        input=source,
        capture_output=True,
        text=True,
        env=env,
        cwd=str(LEAN_DIR),
        check=False,
    )
    return int(proc.returncode), proc.stdout + proc.stderr


def run_lean_verification() -> dict[str, Any]:
    env = _lean_env()
    source = LEAN_FILE.read_text(encoding="utf-8")
    body = _strip_comments(source)

    # 1. Lean version check
    ver_proc = subprocess.run(
        ["lean", "--version"], capture_output=True, text=True, env=env, check=True
    )
    lean_version_line = ver_proc.stdout.strip().splitlines()[0]
    assert "4.36.0" in lean_version_line, f"Expected Lean 4.36.0, got: {lean_version_line}"

    # 2. Static forbidden-token & pure-Init check
    forbidden_hits = {tok: body.count(tok) for tok in FORBIDDEN_TOKENS if tok in body}
    import_lines = re.findall(r"^\s*import\s+.*$", body, flags=re.M)
    theorems = re.findall(r"^theorem\s+(\S+)", body, flags=re.M)

    # 3. Direct single-threaded lean -j1 -DwarningAsError=true build
    direct_rc, direct_out = _run_lean_stdin(source, env)
    assert direct_rc == 0, f"lean -j1 failed (rc={direct_rc}):\n{direct_out}"

    # 4. Isolated temporary `lake build` check (zero .lake pollution in tracked repo)
    with tempfile.TemporaryDirectory(prefix="w42inv4_lake_") as tmp:
        tmp_lean = Path(tmp) / "lean"
        shutil.copytree(LEAN_DIR, tmp_lean)
        lake_proc = subprocess.run(
            ["lake", "build"],
            cwd=str(tmp_lean),
            env=env,
            capture_output=True,
            text=True,
            check=False,
        )
        lake_rc = int(lake_proc.returncode)
        lake_out = lake_proc.stdout + lake_proc.stderr
        assert lake_rc == 0, f"lake build failed (rc={lake_rc}):\n{lake_out}"

    # 5. Live `#print axioms` audit on every theorem
    axiom_cmd = "\n".join(f"#print axioms Wave42Inv4.{t}" for t in theorems)
    ax_rc, ax_out = _run_lean_stdin(source + "\n\n" + axiom_cmd + "\n", env)
    assert ax_rc == 0, f"Axiom print failed:\n{ax_out}"

    theorem_axioms: dict[str, list[str]] = {}
    zero_axiom_count = 0
    disallowed_axiom_hits: dict[str, list[str]] = {}
    for line in ax_out.splitlines():
        m_none = re.match(r"^'(\S+)' does not depend on any axioms$", line.strip())
        if m_none:
            tname = m_none.group(1).split(".")[-1]
            theorem_axioms[tname] = []
            zero_axiom_count += 1
            continue
        m_dep = re.match(r"^'(\S+)' depends on axioms: \[(.*)\]$", line.strip())
        if m_dep:
            tname = m_dep.group(1).split(".")[-1]
            axs = [a.strip() for a in m_dep.group(2).split(",") if a.strip()]
            theorem_axioms[tname] = axs
            bad = [a for a in axs if a not in ALLOWED_AXIOMS]
            if bad:
                disallowed_axiom_hits[tname] = bad

    assert len(theorem_axioms) == len(theorems), (
        f"Axiom audit missed theorems: expected {len(theorems)}, got {len(theorem_axioms)}"
    )
    assert len(disallowed_axiom_hits) == 0, f"Disallowed axioms found: {disallowed_axiom_hits}"

    # 6. Live adversarial mutation kill battery (every mutation MUST fail compilation!)
    mutation_records: list[dict[str, Any]] = []
    for mid, target, replacement in LIVE_MUTATIONS:
        assert target in source, f"Mutation {mid} target not found in Lean file"
        mutated = source.replace(target, replacement, 1)
        assert mutated != source
        mrc, mout = _run_lean_stdin(mutated, env)
        killed = mrc != 0
        first_err = next((ln.strip() for ln in mout.splitlines() if "error:" in ln), mout.strip()[:160])
        mutation_records.append(
            {
                "id": mid,
                "exit_code": mrc,
                "killed": killed,
                "error_excerpt": first_err,
            }
        )

    killed_count = sum(1 for m in mutation_records if m["killed"])
    all_mutations_killed = killed_count == len(LIVE_MUTATIONS)

    payload = {
        "schema_version": "w42inv4-lean-v1",
        "lean_version": lean_version_line,
        "lean_file": "lean/Wave42Inv4Certificate.lean",
        "lean_file_sha256": sha256_file(LEAN_FILE),
        "pure_init_zero_imports": len(import_lines) == 0,
        "forbidden_token_hits": forbidden_hits,
        "direct_lean_exit_code": direct_rc,
        "lake_build_exit_code": lake_rc,
        "warnings_count": direct_out.lower().count("warning:") + lake_out.lower().count("warning:"),
        "theorem_count": len(theorems),
        "zero_axiom_theorem_count": zero_axiom_count,
        "classical_choice_count": sum(1 for axs in theorem_axioms.values() if "Classical.choice" in axs),
        "disallowed_axiom_hits": disallowed_axiom_hits,
        "theorem_axioms": theorem_axioms,
        "mutations_killed": killed_count,
        "mutations_total": len(LIVE_MUTATIONS),
        "all_mutations_killed": all_mutations_killed,
        "mutations": mutation_records,
        "p4_lean_nogo_verified": bool(
            direct_rc == 0
            and lake_rc == 0
            and len(import_lines) == 0
            and len(forbidden_hits) == 0
            and len(disallowed_axiom_hits) == 0
            and all_mutations_killed
            and len(theorems) >= 16
            and killed_count >= 12
        ),
    }
    write_strict_json(RESULTS_DIR / "lean_verification.json", payload)
    return payload


if __name__ == "__main__":
    res = run_lean_verification()
    print(
        f"Lean {res['lean_version']} | theorems={res['theorem_count']} "
        f"(zero_axiom={res['zero_axiom_theorem_count']}, Classical.choice={res['classical_choice_count']}) | "
        f"warnings={res['warnings_count']} | lake_rc={res['lake_build_exit_code']} | "
        f"mutations={res['mutations_killed']}/{res['mutations_total']} | "
        f"verified={res['p4_lean_nogo_verified']}"
    )
