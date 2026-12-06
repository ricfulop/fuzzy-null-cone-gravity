"""Lean 4.36.0 pure-Init verifier and live kernel mutation harness for Wave 26 Track W26-3E."""
from __future__ import annotations

import os
from pathlib import Path
import re
import shutil
import subprocess
import tempfile
from typing import Any

LANE_DIR = Path(__file__).resolve().parent
LEAN_FILE = LANE_DIR / "lean" / "Wave26W3ECert.lean"
REQUIRED_VERSION = "4.36.0"
ALLOWED_AXIOMS = {"propext", "Quot.sound"}

FORBIDDEN_PATTERNS: tuple[tuple[str, str], ...] = (
    ("import_stmt", r"(?m)^\s*import\b"),
    ("sorry", r"\bsorry\b"),
    ("admit", r"\badmit\b"),
    ("axiom_decl", r"(?m)^\s*axiom\b"),
    ("native_decide", r"\bnative_decide\b"),
    ("unsafe", r"\bunsafe\b"),
    ("implemented_by", r"\bimplemented_by\b"),
    ("extern", r"@\[.*extern"),
    ("partial", r"(?m)^\s*partial\b"),
    ("opaque", r"(?m)^\s*opaque\b"),
)

# 12 live kernel mutations: every single mutation MUST fail Lean typechecking (rc != 0)!
LIVE_MUTATIONS: tuple[tuple[str, str, str], ...] = (
    ("mut01_hrr_B7_corrupted", "3 * 1208 = 2184 + 1440", "3 * 1208 = 2185 + 1440"),
    ("mut02_c2_mod8_B0_corrupted", "1578 % 8 = 2", "1578 % 8 = 0"),
    ("mut03_wu_hrr_shift_corrupted", "3 * c2_sq = 24 * (-60 - m) :=", "3 * c2_sq = 24 * (-59 - m) :="),
    ("mut04_g4_alg_B7_corrupted", "91 * 77 - 180 = 6827", "91 * 77 - 180 = 6828"),
    ("mut05_hypercharge_c2_corrupted", "dp4Dot c c = -2", "dp4Dot c c = -4"),
    ("mut06_cartan_wY_corrupted", "(-4 + 2 * 6 - 3 = 5)", "(-4 + 2 * 6 - 3 = 4)"),
    ("mut07_triplet_charge_corrupted", "w4 * 0 = -2)", "w4 * 0 = -3)"),
    ("mut08_theta_c2_parity_corrupted", "(-36 : Int) = 2 * (-18)", "(-36 : Int) = 2 * (-19)"),
    ("mut09_universal_mod5_corrupted", "(chi_num + 2 * k) % 5 = 0", "(chi_num + 3 * k) % 5 = 0"),
    ("mut10_five_divides_k_corrupted", "k % 5 = 0", "k % 5 = 1"),
    ("mut11_b7_k0_nd3_corrupted", "91 - 148 / 2 = 17", "91 - 148 / 2 = 18"),
    ("mut12_verdict_sound_corrupted", 'reduceVerdict 0 0 0 0 true = "SCOPED_OBSTRUCTION"', 'reduceVerdict 0 0 0 0 true = "GEOMETRIC_FLUX_REALIZED_PASS"'),
)


def find_lean_binary() -> Path:
    env_bin = shutil.which("lean")
    if env_bin:
        return Path(env_bin)
    elan_bin = Path.home() / ".elan" / "bin" / "lean"
    if elan_bin.exists():
        return elan_bin
    raise FileNotFoundError("Lean binary not found in PATH or ~/.elan/bin/lean")


def _lean_env() -> dict[str, str]:
    env = dict(os.environ)
    for k in ("OMP_NUM_THREADS", "OPENBLAS_NUM_THREADS", "MKL_NUM_THREADS", "VECLIB_MAXIMUM_THREADS", "NUMEXPR_NUM_THREADS"):
        env[k] = "1"
    return env


def verify_lean_certificate(lean_file: Path = LEAN_FILE) -> dict[str, Any]:
    lean_bin = find_lean_binary()
    ver_proc = subprocess.run(
        [str(lean_bin), "--version"],
        capture_output=True,
        text=True,
        check=True,
        env=_lean_env(),
    )
    ver_out = ver_proc.stdout.strip()
    m_ver = re.search(r"version\s+(\d+\.\d+\.\d+)", ver_out)
    lean_version = m_ver.group(1) if m_ver else ver_out
    if lean_version != REQUIRED_VERSION:
        raise AssertionError(f"Expected Lean {REQUIRED_VERSION}, got {lean_version!r}")

    src = lean_file.read_text(encoding="utf-8")
    # Strip block comments /- ... -/ and line comments -- ... before token scanning
    stripped = re.sub(r"/-.*?-/", "", src, flags=re.S)
    stripped = re.sub(r"--.*", "", stripped)

    forbidden_found: list[str] = []
    for label, pat in FORBIDDEN_PATTERNS:
        if re.search(pat, stripped):
            forbidden_found.append(label)

    theorems = re.findall(r"(?m)^\s*theorem\s+([A-Za-z0-9_']+)", stripped)
    print_axioms = re.findall(r"(?m)^\s*#print\s+axioms\s+Wave26W3ECert\.([A-Za-z0-9_']+)", stripped)
    if set(theorems) != set(print_axioms):
        missing = sorted(set(theorems) - set(print_axioms))
        raise AssertionError(f"Missing #print axioms for theorems: {missing}")

    # Live kernel compile of original file
    proc = subprocess.run(
        [str(lean_bin), str(lean_file)],
        capture_output=True,
        text=True,
        env=_lean_env(),
    )
    if proc.returncode != 0:
        raise AssertionError(f"Lean typecheck failed (rc={proc.returncode}):\n{proc.stdout}\n{proc.stderr}")

    # Parse every #print axioms line
    axioms_used: set[str] = set()
    for line in proc.stdout.splitlines():
        m_ax = re.search(r"depends on axioms:\s*\[([^\]]*)\]", line)
        if m_ax:
            raw = m_ax.group(1).strip()
            if raw:
                for tok in raw.split(","):
                    t = tok.strip()
                    if t:
                        axioms_used.add(t)

    disallowed_axioms = sorted(axioms_used - ALLOWED_AXIOMS)
    if disallowed_axioms:
        raise AssertionError(f"Disallowed Lean axioms used: {disallowed_axioms}")

    # Run all 12 live kernel mutations in temporary files; every mutation MUST fail!
    mutation_results: list[dict[str, Any]] = []
    killed = 0
    with tempfile.TemporaryDirectory(prefix="w26_3E_lean_mut_") as tmpdir:
        for mid, old_s, new_s in LIVE_MUTATIONS:
            if old_s not in src:
                raise AssertionError(f"Mutation target not found in {lean_file.name}: {mid} ({old_s!r})")
            mut_src = src.replace(old_s, new_s, 1)
            mut_path = Path(tmpdir) / f"{mid}.lean"
            mut_path.write_text(mut_src, encoding="utf-8")
            mproc = subprocess.run(
                [str(lean_bin), str(mut_path)],
                capture_output=True,
                text=True,
                env=_lean_env(),
            )
            is_killed = mproc.returncode != 0
            if is_killed:
                killed += 1
            mutation_results.append({"mutation_id": mid, "killed": is_killed, "returncode": mproc.returncode})

    if killed != len(LIVE_MUTATIONS):
        survived = [r["mutation_id"] for r in mutation_results if not r["killed"]]
        raise AssertionError(f"Live Lean mutations survived: {survived}")

    return {
        "lean_version": lean_version,
        "lean_file": "lean/Wave26W3ECert.lean",
        "zero_imports": "import_stmt" not in forbidden_found,
        "zero_sorry_and_forbidden_tokens": len(forbidden_found) == 0,
        "zero_custom_axioms": len(disallowed_axioms) == 0,
        "theorem_count": len(theorems),
        "theorems": theorems,
        "axioms_used": sorted(axioms_used),
        "live_mutations_total": len(LIVE_MUTATIONS),
        "live_mutations_killed": killed,
        "mutation_results": mutation_results,
    }


if __name__ == "__main__":
    res = verify_lean_certificate()
    print(
        f"Lean {res['lean_version']} PASS: theorems={res['theorem_count']}, "
        f"axioms={res['axioms_used']}, mutations_killed={res['live_mutations_killed']}/{res['live_mutations_total']}"
    )
