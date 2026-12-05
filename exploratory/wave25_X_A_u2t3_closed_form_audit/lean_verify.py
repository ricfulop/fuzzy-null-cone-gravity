"""Offline Pure-Init Lean 4.36.0 verifier and 6-mutation harness for X25-A-U2T3."""

from __future__ import annotations

import json
import os
import re
import subprocess
import tempfile
from pathlib import Path

ROOT = Path(__file__).resolve().parent
LEAN_FILE = ROOT / "U2T3ClosedFormAudit.lean"
LEAN_BIN = Path("/Users/ricfulop/.elan/toolchains/leanprover--lean4---v4.36.0/bin/lean")
ALLOWED_AXIOMS = {"propext", "Classical.choice", "Quot.sound"}

MUTATIONS = [
    (
        "mut01_wrong_centrifugal_barrier",
        "2 * lSame + 1 = 3 ∧ 2 * lOpp + 1 = 5",
        "2 * lSame + 1 = 1 ∧ 2 * lOpp + 1 = 5",
    ),
    (
        "mut02_wrong_uv_opp_limit",
        "3 * sOppNum12 = 2 * 12",
        "3 * sOppNum12 = 1 * 12",
    ),
    (
        "mut03_wrong_n2_sum_rule",
        "m2SameNum * 6300 = 13 * 16 * m2Den",
        "m2SameNum * 6300 = 14 * 16 * m2Den",
    ),
    (
        "mut04_wrong_trace_weyl_breaking",
        "4 - d = 0 ∧ 1 - d = -3 ∧ (4 - d) + (1 - d) ≠ 0",
        "4 - d = 0 ∧ 1 - d = 0 ∧ (4 - d) + (1 - d) = 0",
    ),
    (
        "mut05_wrong_0p8_exact_equality",
        "5 * num53 - 4 * den53 = 1 ∧ 5 * num53 ≠ 4 * den53",
        "5 * num53 - 4 * den53 = 0 ∧ 5 * num53 = 4 * den53",
    ),
    (
        "mut06_wrong_verdict_precedence",
        "reduceAuditVerdict 0 0 2 = AuditVerdict.confirmedWithMinorNotes",
        "reduceAuditVerdict 0 0 2 = AuditVerdict.confirmedExact",
    ),
]


def _run_lean(path: Path) -> subprocess.CompletedProcess[str]:
    env = os.environ.copy()
    env["ELAN_OFFLINE"] = "1"
    return subprocess.run(
        [str(LEAN_BIN), str(path)],
        capture_output=True,
        text=True,
        env=env,
        timeout=120,
    )


def verify_lean(run_mutations: bool = True) -> dict:
    if not LEAN_BIN.exists():
        raise FileNotFoundError(f"Lean 4.36.0 binary not found at {LEAN_BIN}")
    source = LEAN_FILE.read_text(encoding="utf-8")

    code_only = re.sub(r"/-.*?-/", "", source, flags=re.S)
    code_only = re.sub(r"--.*", "", code_only)
    import_lines = [ln for ln in code_only.splitlines() if re.match(r"^\s*import\b", ln)]
    sorry_count = len(re.findall(r"\bsorry\b", code_only))
    admit_count = len(re.findall(r"\badmit\b", code_only))
    native_decide_count = len(re.findall(r"\bnative_decide\b", code_only))
    theorem_names = re.findall(r"^\s*theorem\s+(thm\d+_[A-Za-z0-9_]+)", code_only, flags=re.M)

    proc = _run_lean(LEAN_FILE)
    combined = (proc.stdout or "") + "\n" + (proc.stderr or "")
    warning_count = len(re.findall(r": warning:", combined))

    axioms_used: set[str] = set()
    for m in re.finditer(r"depends on axioms:\s*\[([^\]]*)\]", combined):
        for ax in m.group(1).split(","):
            tok = ax.strip()
            if tok:
                axioms_used.add(tok)

    mutations_detail = []
    mutations_killed = 0
    if run_mutations:
        with tempfile.TemporaryDirectory(prefix="lean_u2t3_mut_") as td:
            for name, old, new in MUTATIONS:
                assert old in source, f"Mutation target missing: {name}"
                mut_path = Path(td) / f"{name}.lean"
                mut_path.write_text(source.replace(old, new, 1), encoding="utf-8")
                mproc = _run_lean(mut_path)
                killed = mproc.returncode != 0
                if killed:
                    mutations_killed += 1
                mutations_detail.append({"name": name, "killed": killed, "returncode": mproc.returncode})

    ok = (
        proc.returncode == 0
        and len(import_lines) == 0
        and sorry_count == 0
        and admit_count == 0
        and native_decide_count == 0
        and warning_count == 0
        and len(theorem_names) == 18
        and axioms_used.issubset(ALLOWED_AXIOMS)
        and (not run_mutations or mutations_killed == len(MUTATIONS))
    )

    return {
        "status": "PASS" if ok else "FAIL",
        "lean_version": "4.36.0",
        "pure_init": len(import_lines) == 0,
        "theorem_count": len(theorem_names),
        "theorems": theorem_names,
        "warnings": warning_count,
        "sorry_count": sorry_count,
        "admit_count": admit_count,
        "native_decide_count": native_decide_count,
        "axioms_used": sorted(axioms_used),
        "mutations_tested": len(MUTATIONS) if run_mutations else 0,
        "mutations_killed": mutations_killed,
        "mutations_detail": mutations_detail,
        "returncode": proc.returncode,
        "stderr": proc.stderr.strip(),
    }


if __name__ == "__main__":
    print(json.dumps(verify_lean(run_mutations=True), indent=2, sort_keys=True))
