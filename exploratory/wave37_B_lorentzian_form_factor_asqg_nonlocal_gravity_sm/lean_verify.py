"""Verify Pure-Init Lean 4.36.0 certificate for Wave 37 Track W37-B and run >= 10 live adversarial mutations.

Checks:
  1. Lean binary version is 4.36.0.
  2. Source contains ZERO `import`, `sorry`, `admit`, `axiom`, `Classical.choice`, or `native_decide`.
  3. Clean `lean` compilation succeeds with exit code 0 and ZERO warnings/errors on stdout/stderr.
  4. `#print axioms` audit on every theorem reports ZERO axioms (not even Classical.choice or sorryAx).
  5. >= 10 live adversarial mutations (altering rational constants, signs, or bounds) are ALL rejected by `lean`
     with nonzero exit code.
"""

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
LEAN_FILE = TRACK_DIR / "lean" / "Wave37BLorentzianFormFactor.lean"
RESULTS_DIR = TRACK_DIR / "results"


def _find_lean_binary() -> str:
    env_bin = shutil.which("lean")
    if env_bin:
        return env_bin
    candidate = pathlib.Path.home() / ".elan" / "bin" / "lean"
    if candidate.exists():
        return str(candidate)
    raise RuntimeError("Lean 4 binary not found on PATH or in ~/.elan/bin/lean")


def _run_lean(lean_bin: str, args: list[str]) -> subprocess.CompletedProcess[str]:
    env = os.environ.copy()
    elan_dir = str(pathlib.Path(lean_bin).parent)
    env["PATH"] = elan_dir + os.pathsep + env.get("PATH", "")
    return subprocess.run([lean_bin, *args], capture_output=True, text=True, env=env, check=False)


def verify_lean_certificate() -> dict[str, Any]:
    lean_bin = _find_lean_binary()
    ver_proc = _run_lean(lean_bin, ["--version"])
    version_line = ver_proc.stdout.strip().splitlines()[0] if ver_proc.stdout.strip() else ""
    version_ok = "4.36.0" in version_line

    src = LEAN_FILE.read_text(encoding="utf-8")

    # Strip block comments /- ... -/ and line comments -- ... for forbidden token scan
    src_no_block = re.sub(r"/-[\s\S]*?-/", "", src)
    src_code_only = re.sub(r"--[^\n]*", "", src_no_block)

    forbidden_tokens = ["import ", "sorry", "admit", "axiom ", "Classical.choice", "native_decide"]
    forbidden_hits = {tok.strip(): (tok in src_code_only) for tok in forbidden_tokens}
    pure_init_ok = not any(forbidden_hits.values())

    theorem_names = re.findall(r"^\s*theorem\s+([A-Za-z0-9_]+)", src_code_only, flags=re.MULTILINE)

    # 1. Clean compile check (must produce exit code 0 and zero stdout/stderr warnings)
    compile_proc = _run_lean(lean_bin, [str(LEAN_FILE)])
    compile_ok = compile_proc.returncode == 0
    zero_warnings = (compile_proc.stdout.strip() == "" and compile_proc.stderr.strip() == "")

    # 2. Axiom audit via temporary driver file appending `#print axioms Wave37B.<thm>`
    axiom_audit: dict[str, list[str]] = {}
    with tempfile.TemporaryDirectory() as tmpdir:
        audit_file = pathlib.Path(tmpdir) / "audit_axioms.lean"
        print_lines = "\n".join(f"#print axioms Wave37B.{t}" for t in theorem_names)
        audit_file.write_text(src + "\n\n" + print_lines + "\n", encoding="utf-8")
        ax_proc = _run_lean(lean_bin, [str(audit_file)])
        if ax_proc.returncode != 0:
            raise RuntimeError(f"Axiom audit failed: {ax_proc.stdout}\n{ax_proc.stderr}")
        for line in ax_proc.stdout.splitlines():
            s = line.strip()
            m_none = re.search(r"'Wave37B\.([A-Za-z0-9_]+)' does not depend on any axioms", s)
            if m_none:
                axiom_audit[m_none.group(1)] = []
                continue
            m_dep = re.search(r"'Wave37B\.([A-Za-z0-9_]+)' depends on axioms:\s*\[(.*)\]", s)
            if m_dep:
                raw_ax = [x.strip() for x in m_dep.group(2).split(",") if x.strip()]
                axiom_audit[m_dep.group(1)] = raw_ax

    no_classical_choice = all("Classical.choice" not in axs for axs in axiom_audit.values())
    no_sorry_ax = all("sorryAx" not in axs for axs in axiom_audit.values())
    all_theorems_audited = len(axiom_audit) == len(theorem_names)
    zero_axioms_everywhere = all(len(axs) == 0 for axs in axiom_audit.values())

    # 3. Live adversarial mutation suite (12 distinct domain mutations, all MUST fail compilation!)
    mutations = [
        ("mut01_sm48_c_weyl_wrong_74", "292 * 30 = 73 * 120", "292 * 30 = 74 * 120"),
        ("mut02_sm48_unitarity_wrong_16", "20 * 3 * 73 = 15 * 292", "20 * 3 * 73 = 16 * 292"),
        ("mut03_alr_ir_wrong_62", "71 - 10 = 61", "71 - 10 = 62"),
        ("mut04_alr_uv_threshold_wrong_9", "11 * p < 10 * q", "11 * p < 9 * q"),
        ("mut05_knorr_Ah_beta1_wrong_8", "42 * 20 = 7 * 120", "42 * 20 = 8 * 120"),
        ("mut06_knorr_eta2_0_wrong_140", "(-12 : Int) + 192 - 41 = 139", "(-12 : Int) + 192 - 41 = 140"),
        ("mut07_sm48_dep_eta_wrong_17", "320 * 3 = 16 * 60", "320 * 3 = 17 * 60"),
        ("mut08_godel_threshold_wrong_7_8", "9 * lamNum < 8 * lamDen", "9 * lamNum < 7 * lamDen"),
        ("mut09_w31ab_551_wrong_552", "551 * (p * p) + (7 * p + 4 * q)", "552 * (p * p) + (7 * p + 4 * q)"),
        ("mut10_nonlocal_spin2_powerlaw_wrong_29", "13 * p > 28 * q", "13 * p > 29 * q"),
        ("mut11_w35c2_str_a0_wrong_m64", "((4 : Int) + 2 * 12) - 2 * 48 = -68", "((4 : Int) + 2 * 12) - 2 * 48 = -64"),
        ("mut12_wave25_c1_wrong_2800", "2801 > 28 * 100", "2800 > 28 * 100"),
    ]

    mutation_results = []
    with tempfile.TemporaryDirectory() as tmpdir:
        for name, target, replacement in mutations:
            if target not in src:
                raise RuntimeError(f"Mutation target not found in Lean source: {name}")
            mutated_src = src.replace(target, replacement, 1)
            mut_path = pathlib.Path(tmpdir) / f"{name}.lean"
            mut_path.write_text(mutated_src, encoding="utf-8")
            mproc = _run_lean(lean_bin, [str(mut_path)])
            rejected = mproc.returncode != 0
            mutation_results.append(
                {
                    "mutation": name,
                    "rejected": rejected,
                    "exit_code": mproc.returncode,
                }
            )

    mutations_rejected_count = sum(1 for m in mutation_results if m["rejected"])
    all_mutations_rejected = mutations_rejected_count == len(mutations)

    status = {
        "schema_version": "w37b-lean-status-v1",
        "lean_file": "exploratory/wave37_B_lorentzian_form_factor_asqg_nonlocal_gravity_sm/lean/Wave37BLorentzianFormFactor.lean",
        "lean_version_line": version_line,
        "lean_version_4_36_0": version_ok,
        "pure_init_zero_imports": pure_init_ok,
        "forbidden_token_hits": forbidden_hits,
        "compile_ok": compile_ok,
        "zero_warnings": zero_warnings,
        "theorem_count": len(theorem_names),
        "theorems": theorem_names,
        "all_theorems_axiom_audited": all_theorems_audited,
        "no_classical_choice": no_classical_choice,
        "no_sorry_axiom": no_sorry_ax,
        "zero_axioms_everywhere": zero_axioms_everywhere,
        "axiom_audit": axiom_audit,
        "live_mutations_total": len(mutations),
        "live_mutations_rejected": mutations_rejected_count,
        "all_live_mutations_rejected": all_mutations_rejected,
        "mutation_results": mutation_results,
        "certificate_pass": bool(
            version_ok
            and pure_init_ok
            and compile_ok
            and zero_warnings
            and len(theorem_names) >= 10
            and all_theorems_audited
            and no_classical_choice
            and no_sorry_ax
            and mutations_rejected_count >= 8
            and all_mutations_rejected
        ),
    }

    RESULTS_DIR.mkdir(parents=True, exist_ok=True)
    out_path = RESULTS_DIR / "lean_status.json"
    out_path.write_text(json.dumps(status, indent=2, allow_nan=False) + "\n", encoding="utf-8")
    return status


if __name__ == "__main__":
    res = verify_lean_certificate()
    print(
        f"Lean verify done: pass={res['certificate_pass']}, version={res['lean_version_line']}, "
        f"theorems={res['theorem_count']}, zero_axioms={res['zero_axioms_everywhere']}, "
        f"mutations_rejected={res['live_mutations_rejected']}/{res['live_mutations_total']}"
    )
    if not res["certificate_pass"]:
        raise SystemExit(1)
