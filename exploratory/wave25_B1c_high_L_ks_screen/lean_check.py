"""Offline Lean 4.36.0 verifier and live mutation harness for Wave 25 Lane B1c."""

from __future__ import annotations

import hashlib
import os
import re
import subprocess
import sys
import tempfile
from pathlib import Path
from typing import Any

HERE = Path(__file__).resolve().parent
if str(HERE) not in sys.path:
    sys.path.insert(0, str(HERE))

import verdict as V

LEAN_FILE = HERE / "lean" / "HighLKSCert.lean"
STATUS_FILE = HERE / "lean_status.json"

MUTATIONS: list[tuple[str, str, str]] = [
    ("M1_corrupt_case1_quarter_debit", "4 * L_all - 14", "4 * L_all - 13"),
    ("M2_corrupt_ks76_div6", "m0 % 6 = 0", "m0 % 12 = 0"),
    ("M3_corrupt_ks76_lefschetz_sum", "4 * 16", "4 * 17"),
    ("M4_corrupt_ks106_moritz_fi", "(-1, 0, 0, 0)", "(-2, 0, 0, 0)"),
    ("M5_corrupt_ks106_rank_82", "82 + 23 = 106 - 1", "81 + 23 = 106 - 1"),
    ("M6_corrupt_w72_all_even_K", "let K : Vec4 := (2, 4, -6, 2)", "let K : Vec4 := (2, 4, -5, 2)"),
    ("M7_corrupt_w4_headroom_gain", "77 - 51 = 26", "77 - 51 = 27"),
    ("M8_corrupt_census_total", "32 + 150 + 580 = 762", "32 + 150 + 580 = 763"),
]


def _find_lean() -> str:
    candidates = [
        Path.home() / ".elan" / "bin" / "lean",
        Path("/usr/local/bin/lean"),
        Path("/opt/homebrew/bin/lean"),
    ]
    for c in candidates:
        if c.exists():
            return str(c)
    return "lean"


def _run_lean(path: Path) -> subprocess.CompletedProcess[str]:
    env = dict(os.environ)
    env["ELAN_OFFLINE"] = "1"
    lean_bin = _find_lean()
    return subprocess.run(
        [lean_bin, str(path)],
        capture_output=True,
        text=True,
        env=env,
        timeout=120,
        check=False,
    )


def verify_lean(write_status: bool = True) -> dict[str, Any]:
    src = LEAN_FILE.read_text(encoding="utf-8")
    assert "sorry" not in src, "Found sorry in Lean source"
    assert "native_decide" not in src, "Found native_decide in Lean source"
    assert "axiom " not in src, "Found custom axiom in Lean source"

    lean_bin = _find_lean()
    ver = subprocess.check_output([lean_bin, "--version"], text=True).strip()
    proc = _run_lean(LEAN_FILE)
    if proc.returncode != 0:
        raise RuntimeError(f"Lean check failed:\nSTDOUT:\n{proc.stdout}\nSTDERR:\n{proc.stderr}")
    if proc.stderr.strip():
        raise RuntimeError(f"Lean emitted warnings/stderr:\n{proc.stderr}")

    theorems = re.findall(r"^theorem\s+([A-Za-z0-9_]+)", src, flags=re.M)
    axioms_used: set[str] = set()
    for line in proc.stdout.splitlines():
        m = re.search(r"depends on axioms:\s*\[([^\]]*)\]", line)
        if m:
            for tok in m.group(1).split(","):
                t = tok.strip()
                if t:
                    axioms_used.add(t)

    if "Classical.choice" in axioms_used:
        raise RuntimeError(f"Unexpected Classical.choice dependency: {sorted(axioms_used)}")

    # Run all live mutations in a temp file and verify every one fails Lean kernel checking!
    mut_results = []
    with tempfile.TemporaryDirectory() as td:
        for name, target, repl in MUTATIONS:
            assert target in src, f"Mutation target missing for {name}: {target!r}"
            mut_src = src.replace(target, repl, 1)
            mp = Path(td) / f"{name}.lean"
            mp.write_text(mut_src, encoding="utf-8")
            mproc = _run_lean(mp)
            killed = mproc.returncode != 0
            mut_results.append({"name": name, "killed": killed, "returncode": mproc.returncode})
            if not killed:
                raise RuntimeError(f"Live Lean mutation {name} unexpectedly PASSED!")

    status = {
        "schema_version": "wave25-B1c-lean-status-v1",
        "lean_version": ver,
        "lean_file": "lean/HighLKSCert.lean",
        "lean_sha256": hashlib.sha256(src.encode("utf-8")).hexdigest(),
        "theorem_count": len(theorems),
        "theorems": theorems,
        "axioms_used": sorted(axioms_used),
        "zero_classical_choice": "Classical.choice" not in axioms_used,
        "zero_sorry": True,
        "zero_native_decide": True,
        "zero_warnings": True,
        "mutations_total": len(mut_results),
        "mutations_killed": sum(1 for m in mut_results if m["killed"]),
        "mutations": mut_results,
        "pass": True,
    }
    if write_status:
        STATUS_FILE.write_text(V.dump_strict_json(status), encoding="utf-8")
    return status


if __name__ == "__main__":
    st = verify_lean(write_status=True)
    print(
        f"LEAN PASS: {st['theorem_count']} theorems, axioms={st['axioms_used']}, "
        f"zero_Classical_choice={st['zero_classical_choice']}, "
        f"mutations={st['mutations_killed']}/{st['mutations_total']} killed, "
        f"sha256={st['lean_sha256'][:16]}..."
    )
