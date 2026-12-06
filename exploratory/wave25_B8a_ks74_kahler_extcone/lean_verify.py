"""Probe K5: Offline Pure-Init Lean 4.36.0 verifier and live mutation harness for Lane B8a."""

from __future__ import annotations

import os
import re
import shutil
import subprocess
import tempfile
from pathlib import Path
from typing import Any

import pin_loader as pl

LANE_DIR = Path(__file__).resolve().parent
LEAN_FILE = LANE_DIR / "lean" / "B8aKahlerExtCone.lean"
ALLOWED_AXIOMS = frozenset({"propext", "Classical.choice", "Quot.sound"})
FORBIDDEN_TOKENS = (
    "sorry",
    "admit",
    "axiom ",
    "unsafe ",
    "implemented_by",
    "native_decide",
    "import ",
)

MUTATIONS: list[tuple[str, str, str]] = [
    ("mut01_wrong_chi_140", "2 * ((74 : Int) - 4) = 140", "2 * ((74 : Int) - 4) = 138"),
    ("mut02_wrong_chi_112", "2 * ((59 : Int) - 3) = 112", "2 * ((59 : Int) - 3) = 110"),
    ("mut03_wrong_bbhl_sign", "-(chi * zeta3Num) < 0", "-(chi * zeta3Num) > 0"),
    ("mut04_wrong_tS_sign", "(hStretch : -3 * tS ≥ 1) : tS < 0", "(hStretch : -3 * tS ≥ 1) : tS > 0"),
    ("mut05_wrong_index6", "(6 : Nat) = 3 * 2", "(6 : Nat) = 3 * 3"),
    ("mut06_wrong_ks74_partition", "(1 : Nat) + 3 + 1 + 15 + 58 = 78", "(1 : Nat) + 3 + 1 + 15 + 58 = 77"),
    ("mut07_wrong_101_over_3", "3 * tauMax ≥ 101 * tauMin", "3 * tauMax ≥ 102 * tauMin"),
    ("mut08_wrong_pigeonhole", "(78 : Nat) - 5 = 73 ∧ 73 < 74", "(78 : Nat) - 5 = 74 ∧ 74 < 74"),
    ("mut09_wrong_r69_107_39", "(107 : Int) > 39", "(39 : Int) > 107"),
    ("mut10_wrong_fluxless_ranks", "(15 : Nat) + 55 = 70", "(15 : Nat) + 55 = 71"),
    ("mut11_wrong_bf_bound", "(4 * (-2 : Int) > -9)", "(4 * (-2 : Int) > -8)"),
    ("mut12_wrong_pins_verdict", "reduceVerdict k1 k2 k3 k4 k5 k6 false aligned stretched extObs = .INCOMPLETE",
     "reduceVerdict k1 k2 k3 k4 k5 k6 false aligned stretched extObs = .OBSTRUCTED_SCOPED_KAHLER_ALIGNMENT"),
]


def _find_lean_bin() -> str:
    found = shutil.which("lean")
    if found:
        return found
    elan = Path.home() / ".elan" / "bin" / "lean"
    if elan.is_file():
        return str(elan)
    raise FileNotFoundError("Lean 4 binary not found on PATH or ~/.elan/bin/lean")


def _parse_axioms(stdout: str) -> dict[str, list[str]]:
    """Parse multiline #print axioms output using re.DOTALL."""
    out: dict[str, list[str]] = {}
    for m in re.finditer(
        r"'([^']+)'\s+depends on axioms:\s*\[([^\]]*)\]",
        stdout,
        flags=re.DOTALL,
    ):
        thm = m.group(1).strip()
        raw = m.group(2).strip()
        axs = [tok.strip() for tok in raw.split(",") if tok.strip()] if raw else []
        out[thm] = axs
    for m in re.finditer(r"'([^']+)'\s+does not depend on any axioms", stdout):
        out[m.group(1).strip()] = []
    return out


def verify_lean(lane_dir: Path = LANE_DIR, write_output: bool = True) -> dict[str, Any]:
    lean_bin = _find_lean_bin()
    ver_out = subprocess.check_output([lean_bin, "--version"], text=True).strip()
    lean_path = lane_dir / "lean" / "B8aKahlerExtCone.lean"
    src = lean_path.read_text(encoding="utf-8")

    # Forbidden tokens check across ENTIRE file (including comments!)
    hits = [tok for tok in FORBIDDEN_TOKENS if tok in src]
    if hits:
        raise ValueError(f"Forbidden Lean tokens found: {hits}")

    # Run Lean with zero warnings and strict exit code 0
    proc = subprocess.run([lean_bin, str(lean_path)], capture_output=True, text=True, check=False)
    if proc.returncode != 0:
        raise RuntimeError(f"Lean check failed (rc={proc.returncode}):\n{proc.stdout}\n{proc.stderr}")
    combined = proc.stdout + "\n" + proc.stderr
    if "warning:" in combined.lower():
        raise RuntimeError(f"Lean emitted warnings:\n{combined}")

    theorems_declared = re.findall(r"^\s*theorem\s+(thm\d+_[A-Za-z0-9_]+)", src, flags=re.MULTILINE)
    ax_map = _parse_axioms(proc.stdout)
    if len(theorems_declared) < 20:
        raise RuntimeError(f"Expected >= 20 theorems, found {len(theorems_declared)}")
    if len(ax_map) != len(theorems_declared):
        raise RuntimeError(f"Axiom map count {len(ax_map)} != declared theorems {len(theorems_declared)}")

    all_used_axioms: set[str] = set()
    axiom_free_count = 0
    for thm, axs in ax_map.items():
        if not set(axs).issubset(ALLOWED_AXIOMS):
            raise RuntimeError(f"Disallowed axioms on {thm}: {axs}")
        all_used_axioms.update(axs)
        if not axs:
            axiom_free_count += 1

    # Run all 12 live kernel mutations in temporary files (verify every one is rejected!)
    mut_results: list[dict[str, Any]] = []
    with tempfile.TemporaryDirectory() as td:
        for mname, old, new in MUTATIONS:
            if old not in src:
                raise RuntimeError(f"Mutation target not found for {mname}: {old!r}")
            mut_src = src.replace(old, new, 1)
            mp = Path(td) / f"{mname}.lean"
            mp.write_text(mut_src, encoding="utf-8")
            mproc = subprocess.run([lean_bin, str(mp)], capture_output=True, text=True, check=False)
            rejected = mproc.returncode != 0
            mut_results.append({"mutation": mname, "returncode": mproc.returncode, "rejected": rejected})
            if not rejected:
                raise RuntimeError(f"Mutation {mname} unexpectedly PASSED Lean!")

    res = {
        "schema_version": "wave25-B8a-probe-k5-lean-v1",
        "probe": "K5",
        "lean_version": ver_out,
        "lean_file_relpath": "lean/B8aKahlerExtCone.lean",
        "lean_file_sha256": pl.sha256_bytes(src.encode("utf-8")),
        "pure_init_zero_imports": True,
        "zero_warnings": True,
        "zero_forbidden_tokens": True,
        "theorems_count": len(theorems_declared),
        "axiom_free_theorems_count": axiom_free_count,
        "used_axioms": sorted(all_used_axioms),
        "uses_classical_choice": "Classical.choice" in all_used_axioms,
        "mutations_total": len(mut_results),
        "mutations_rejected": sum(1 for m in mut_results if m["rejected"]),
        "all_mutations_rejected": all(m["rejected"] for m in mut_results),
        "mutations": mut_results,
        "grade": "VERIFIED_PASS",
    }
    if write_output:
        res_dir = lane_dir / "results"
        res_dir.mkdir(parents=True, exist_ok=True)
        (res_dir / "k5_lean_verification.json").write_text(pl.strict_json_dumps(res), encoding="utf-8")
    return res


if __name__ == "__main__":
    r = verify_lean()
    print(
        f"K5 Lean PASS: {r['theorems_count']} thms ({r['axiom_free_theorems_count']} axiom-free, "
        f"axioms={r['used_axioms']}), {r['mutations_rejected']}/{r['mutations_total']} muts rejected"
    )
