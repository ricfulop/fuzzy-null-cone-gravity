"""Offline Lean 4.36.0 compiler and live-mutation verifier for Wave 25 Lane B1b."""

from __future__ import annotations

import hashlib
import json
import os
import re
import shutil
import subprocess
import tempfile
from pathlib import Path

HERE = Path(__file__).resolve().parent
LEAN_FILE = HERE / "TrilayerCert.lean"
STATUS_FILE = HERE / "lean_status.json"
PERMITTED_AXIOMS = {"propext", "Classical.choice", "Quot.sound"}


def _lean_bin() -> str:
    found = shutil.which("lean")
    if found:
        return found
    fallback = Path.home() / ".elan" / "bin" / "lean"
    if fallback.exists():
        return str(fallback)
    raise FileNotFoundError("lean binary not found on PATH or ~/.elan/bin/lean")


def _run_lean(path: Path) -> subprocess.CompletedProcess[str]:
    env = dict(os.environ)
    env["ELAN_OFFLINE"] = "1"
    return subprocess.run(
        [_lean_bin(), str(path)],
        capture_output=True,
        text=True,
        env=env,
        timeout=120,
        check=False,
    )


def verify_lean(write_status: bool = False) -> dict[str, object]:
    src = LEAN_FILE.read_text(encoding="utf-8")
    sorry_hits = len(re.findall(r"\bsorry\b", src))
    admit_hits = len(re.findall(r"\badmit\b", src))
    native_decide_hits = len(re.findall(r"\bnative_decide\b", src))
    theorems = re.findall(r"^theorem\s+([A-Za-z0-9_']+)", src, flags=re.MULTILINE)

    proc = _run_lean(LEAN_FILE)
    combined = (proc.stdout + "\n" + proc.stderr).strip()
    warnings = len(re.findall(r"\bwarning:", combined))

    axioms_used: set[str] = set()
    for line in combined.splitlines():
        m = re.search(r"depends on axioms:\s*\[([^\]]*)\]", line)
        if m:
            for ax in m.group(1).split(","):
                tok = ax.strip()
                if tok:
                    axioms_used.add(tok)

    disallowed_axioms = sorted(axioms_used - PERMITTED_AXIOMS)

    mutations = [
        ("M1_f0_wrong_c2", "cy3C2Dot f0Chi f0Cube = -4", "cy3C2Dot f0Chi f0Cube = 4"),
        ("M2_f0_odd_self_int", "(2 * a * b) % 2 = 0", "(2 * a * b) % 2 = 1"),
        ("M3_dp2_claim_admissible", "mukaiAdmissible (dpRank n) (dpChi n) ↔ n ≤ 1", "mukaiAdmissible (dpRank n) (dpChi n) ↔ n ≤ 2"),
        ("M4_moritz_wrong_h21_zero", "h21_plus = 0", "h21_plus = 1"),
        ("M5_ks58_wrong_even_count", ").length = 1 ∧", ").length = 2 ∧"),
        ("M6_verdict_drop_fail_dom", "reduceB1b g0 g1 g2 g3 g4 = Verdict.FAIL", "reduceB1b g0 g1 g2 g3 g4 = Verdict.OPEN"),
    ]
    mutation_results = []
    with tempfile.TemporaryDirectory() as tmpdir:
        for name, target, repl in mutations:
            assert target in src, f"Mutation target missing for {name}"
            mut_path = Path(tmpdir) / f"{name}.lean"
            mut_path.write_text(src.replace(target, repl, 1), encoding="utf-8")
            mproc = _run_lean(mut_path)
            mutation_results.append({"name": name, "rejected": mproc.returncode != 0})

    ver_proc = subprocess.run([_lean_bin(), "--version"], capture_output=True, text=True, check=False)
    status = {
        "lean_version": ver_proc.stdout.strip().splitlines()[0] if ver_proc.stdout.strip() else "unknown",
        "file": LEAN_FILE.name,
        "sha256": hashlib.sha256(src.encode("utf-8")).hexdigest(),
        "compiled": proc.returncode == 0,
        "returncode": proc.returncode,
        "warnings": warnings,
        "sorry": sorry_hits,
        "admit": admit_hits,
        "native_decide": native_decide_hits,
        "theorems_count": len(theorems),
        "theorems": theorems,
        "axioms_used": sorted(axioms_used),
        "disallowed_axioms": disallowed_axioms,
        "mutations_tested": len(mutation_results),
        "mutations_rejected": sum(1 for m in mutation_results if m["rejected"]),
        "mutation_results": mutation_results,
    }
    if write_status:
        STATUS_FILE.write_text(json.dumps(status, indent=2, sort_keys=True, allow_nan=False) + "\n", encoding="utf-8")
    return status


if __name__ == "__main__":
    st = verify_lean(write_status=True)
    print(json.dumps(st, indent=2, sort_keys=True, allow_nan=False))
    if not (
        st["compiled"]
        and st["warnings"] == 0
        and st["sorry"] == 0
        and st["admit"] == 0
        and st["native_decide"] == 0
        and not st["disallowed_axioms"]
        and st["mutations_rejected"] == st["mutations_tested"]
    ):
        raise SystemExit(1)
