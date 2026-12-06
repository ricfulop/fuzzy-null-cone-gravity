"""Wave 25 A4b M5: Pure-Init Lean 4.36.0 compiler, axiom auditor, and live mutation runner."""
from __future__ import annotations

import json
import os
from pathlib import Path
import re
import subprocess
import tempfile

HERE = Path(__file__).resolve().parent
LEAN_FILE = HERE / "lean" / "A4bSMMatching.lean"
RESULTS_DIR = HERE / "results"
LEAN_BIN = Path("/Users/ricfulop/.elan/toolchains/leanprover--lean4---v4.36.0/bin/lean")
ALLOWED_AXIOMS = {"propext", "Classical.choice", "Quot.sound"}


def _run_lean(path: Path) -> subprocess.CompletedProcess:
    env = dict(os.environ)
    env["ELAN_OFFLINE"] = "1"
    return subprocess.run(
        [str(LEAN_BIN), str(path)],
        capture_output=True,
        text=True,
        env=env,
        timeout=120,
    )


def run_m5() -> dict:
    assert LEAN_BIN.exists(), f"Lean 4.36.0 binary not found at {LEAN_BIN}"
    src = LEAN_FILE.read_text(encoding="utf-8")

    # Remove the placeholder trivial theorem if present? Check theorem names directly!
    theorems = re.findall(r"^theorem\s+([A-Za-z0-9_']+)", src, flags=re.MULTILINE)
    # Strip block comments /- ... -/ and line comments -- ... before scanning for sorry/native_decide
    no_blocks = re.sub(r"/-.*?-/", "", src, flags=re.DOTALL)
    code_lines = [ln.split("--", 1)[0] for ln in no_blocks.splitlines()]
    code_text = "\n".join(code_lines)
    sorry_hits = len(re.findall(r"\bsorry\b", code_text))
    native_decide_hits = len(re.findall(r"\bnative_decide\b", code_text))

    # 1. Clean compile of primary Lean file
    cp = _run_lean(LEAN_FILE)
    compiled_ok = cp.returncode == 0
    combined_out = (cp.stdout + cp.stderr).strip()
    warnings = len(re.findall(r"\bwarning:", combined_out, flags=re.IGNORECASE))

    # 2. Axiom audit via temporary wrapper appending #print axioms for EVERY theorem
    axioms_used = set()
    if compiled_ok:
        with tempfile.TemporaryDirectory() as td:
            audit_file = Path(td) / "audit.lean"
            prints = "\n".join(f"#print axioms Wave25A4b.{t}" for t in theorems)
            audit_file.write_text(src + "\n" + prints + "\n", encoding="utf-8")
            cp_ax = _run_lean(audit_file)
            assert cp_ax.returncode == 0, f"Axiom audit failed:\n{cp_ax.stdout}\n{cp_ax.stderr}"
            for line in cp_ax.stdout.splitlines():
                m = re.search(r"depends on axioms:\s*\[([^\]]*)\]", line)
                if m:
                    for ax in m.group(1).split(","):
                        ax_s = ax.strip()
                        if ax_s:
                            axioms_used.add(ax_s)

    # 3. Five independent live failing mutations (every one MUST fail Lean compilation!)
    mutations = [
        (
            "M1_corrupt_W_boson_EH_g2",
            "16 * 261 = 4032 + 144",
            "16 * 261 = 4030 + 144",
        ),
        (
            "M2_corrupt_W_boson_SUSY_beta_3_to_2",
            "beta_w = 3 ∧",
            "beta_w = 2 ∧",
        ),
        (
            "M3_corrupt_hmrv_g0a_normalization",
            "= 8 * 420 := by",
            "= 8 * 421 := by",
        ),
        (
            "M4_corrupt_hmrv_b3_threshold_28_to_27",
            "75 * (c1 - 28)",
            "75 * (c1 - 27)",
        ),
        (
            "M5_weaken_erratum60_missing_W_fail_closed",
            "evalLink1 A4bVerdict.certifiedSM r = Link1Verdict.conditional",
            "evalLink1 A4bVerdict.certifiedSM r = Link1Verdict.pass",
        ),
        (
            "M6_corrupt_nonreduced_pole_8_to_0",
            "(c_pole = 8 ↔ c_pole - 8 = 0)",
            "(c_pole = 0 ↔ c_pole - 8 = 0)",
        ),
    ]
    mut_results = []
    killed = 0
    escaped = 0
    with tempfile.TemporaryDirectory() as td:
        for mid, target, repl in mutations:
            assert target in src, f"Mutation target not found for {mid}: {target}"
            mut_src = src.replace(target, repl, 1)
            mut_path = Path(td) / f"{mid}.lean"
            mut_path.write_text(mut_src, encoding="utf-8")
            cp_m = _run_lean(mut_path)
            is_killed = cp_m.returncode != 0
            if is_killed:
                killed += 1
            else:
                escaped += 1
            mut_results.append({
                "mutation_id": mid,
                "killed": is_killed,
                "returncode": cp_m.returncode,
            })

    result = {
        "schema": "wave25-a4b-m5-lean/v1",
        "lean_version": "4.36.0",
        "lean_file": "lean/A4bSMMatching.lean",
        "compiled_ok": compiled_ok,
        "compiler_output": combined_out,
        "warnings": warnings,
        "sorry_count": sorry_hits,
        "native_decide_count": native_decide_hits,
        "theorem_count": len(theorems),
        "theorems": theorems,
        "axioms_used": sorted(axioms_used),
        "axioms_allowed_only": axioms_used.issubset(ALLOWED_AXIOMS),
        "live_mutations_killed": killed,
        "live_mutations_escaped": escaped,
        "mutations": mut_results,
    }
    RESULTS_DIR.mkdir(parents=True, exist_ok=True)
    out_path = RESULTS_DIR / "m5_lean_status.json"
    out_path.write_text(json.dumps(result, indent=2, sort_keys=True, allow_nan=False) + "\n", encoding="utf-8")
    return result


if __name__ == "__main__":
    res = run_m5()
    print(
        f"M5 LEAN COMPLETE: compiled_ok={res['compiled_ok']}, warnings={res['warnings']}, "
        f"sorry={res['sorry_count']}, native_decide={res['native_decide_count']}, "
        f"theorems={res['theorem_count']}, axioms={res['axioms_used']}, "
        f"mutations={res['live_mutations_killed']}/{res['live_mutations_killed']+res['live_mutations_escaped']} killed"
    )
    if not res["compiled_ok"]:
        print(res["compiler_output"])
