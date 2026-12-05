"""Lean 4.36.0 pure-Init verification and live mutation harness for Lane B2."""

from __future__ import annotations

import json
import os
import re
import subprocess
import tempfile
from hashlib import sha256
from pathlib import Path
from typing import Any

ROOT = Path(__file__).resolve().parent
LEAN_BIN = Path("/Users/ricfulop/.elan/toolchains/leanprover--lean4---v4.36.0/bin/lean")
LEAN_FILE = ROOT / "B2Certify.lean"
ALLOWED_AXIOMS = {"propext", "Classical.choice", "Quot.sound"}


MUTATIONS = [
    (
        "mut1_mukai_fi_allow_dP2",
        "↔ n ≤ 1",
        "↔ n ≤ 2",
    ),
    (
        "mut2_dP0_cyclic_four",
        "dP0_inter16 dP0_F1 dP0_F0 = 48",
        "dP0_inter16 dP0_F1 dP0_F0 = 64",
    ),
    (
        "mut3_dP0_SO_charge_wrong",
        "(2 * (7 : Int) - 3 = 11)",
        "(2 * (7 : Int) - 3 = 12)",
    ),
    (
        "mut4_dP1_thirds_wrong",
        "((7 : Int) + 2 = 3 * 3)",
        "((7 : Int) + 2 = 3 * 4)",
    ),
    (
        "mut5_ks_h60_4_wrong_Q",
        "(-(m0*k0 + m1*k1 + m2*k2 + m3*k3) = 12)",
        "(-(m0*k0 + m1*k1 + m2*k2 + m3*k3) = 14)",
    ),
    (
        "mut6_ks_h60_4_all_even_wrong_margin",
        "(4 * 33 - (4 * 12 + 11) = 73)",
        "(4 * 33 - (4 * 12 + 11) = 74)",
    ),
    (
        "mut7_moritz_eq465_wrong_L_true",
        "(97 + 31 = 4 * 32)",
        "(97 + 31 = 4 * 33)",
    ),
    (
        "mut8_moritz_zero_facet_wrong_bound",
        "countEven t ((0, 0, 0, 0) :: rest) ≥ 1",
        "countEven t ((0, 0, 0, 0) :: rest) ≥ 2",
    ),
    (
        "mut9_moritz_h58_wrong_facet_int_count",
        "(countOdd p0_58 ks_h58_4_facet_int = 1)",
        "(countOdd p0_58 ks_h58_4_facet_int = 2)",
    ),
    (
        "mut10_ks_h59_3_wrong_all_even_margin",
        "(4 * 32 - (4 * 12 + 11) = 69)",
        "(4 * 32 - (4 * 12 + 11) = 70)",
    ),
    (
        "mut11_ks_h75_3_wrong_net_margin",
        "(4 * 40 - (4 * 36 + 11) = 5)",
        "(4 * 40 - (4 * 36 + 11) = 6)",
    ),
    (
        "mut12_f0_bifund_allow_three",
        "(f0BifundPairing r1 a1 b1 r2 a2 b2 ≠ 3)",
        "(f0BifundPairing r1 a1 b1 r2 a2 b2 ≠ 2)",
    ),
    (
        "mut13_f0_thirds_wrong",
        "((10 : Int) + 2 = 3 * 4)",
        "((10 : Int) + 2 = 3 * 5)",
    ),
    (
        "mut14_h74_all_even_margin_wrong",
        "(4 * 40 - (4 * 14 + 11) = 93)",
        "(4 * 40 - (4 * 14 + 11) = 94)",
    ),
    (
        "mut15_h58_evenM_margin_wrong",
        "(4 * 32 - (4 * 15 + 11) = 57)",
        "(4 * 32 - (4 * 15 + 11) = 58)",
    ),
    (
        "mut16_case_i_so8_replacement_wrong",
        "(157 - 11 = 2 * 73)",
        "(157 - 11 = 2 * 74)",
    ),
]


def _run_lean(path: Path) -> subprocess.CompletedProcess[str]:
    env = dict(os.environ)
    env["ELAN_OFFLINE"] = "1"
    return subprocess.run(
        [str(LEAN_BIN), str(path)],
        capture_output=True,
        text=True,
        env=env,
        check=False,
    )


def verify_lean() -> dict[str, Any]:
    src = LEAN_FILE.read_text(encoding="utf-8")
    assert "sorry" not in src
    assert "native_decide" not in src
    assert "import " not in src

    proc = _run_lean(LEAN_FILE)
    combined = (proc.stdout + "\n" + proc.stderr).strip()
    if proc.returncode != 0:
        raise RuntimeError(f"Lean compilation failed:\n{combined}")
    if "warning:" in combined.lower():
        raise RuntimeError(f"Lean emitted warnings:\n{combined}")

    # Parse #print axioms output (handles multiline bracket wrapping for long theorem names)
    axiom_map: dict[str, list[str]] = {}
    for m in re.finditer(r"'(\S+)' depends on axioms: \[([^\]]*)\]", proc.stdout, flags=re.S):
        thm = m.group(1)
        axs = [a.strip() for a in m.group(2).split(",") if a.strip()]
        axiom_map[thm] = axs
    for m0 in re.finditer(r"'(\S+)' does not depend on any axioms", proc.stdout):
        axiom_map[m0.group(1)] = []

    all_used = sorted({ax for axs in axiom_map.values() for ax in axs})
    disallowed = sorted(set(all_used) - ALLOWED_AXIOMS)
    if disallowed:
        raise RuntimeError(f"Disallowed axioms detected: {disallowed}")

    # Run all 5 live mutations in temp dir and confirm every single one FAILS compilation
    mut_results: list[dict[str, Any]] = []
    with tempfile.TemporaryDirectory() as tmpdir:
        for mid, target, repl in MUTATIONS:
            if target not in src:
                raise RuntimeError(f"Mutation target not found for {mid}: {target}")
            mut_src = src.replace(target, repl, 1)
            mut_path = Path(tmpdir) / f"{mid}.lean"
            mut_path.write_text(mut_src, encoding="utf-8")
            mproc = _run_lean(mut_path)
            mut_results.append(
                {
                    "mutation_id": mid,
                    "returncode": mproc.returncode,
                    "rejected": (mproc.returncode != 0),
                }
            )
            if mproc.returncode == 0:
                raise RuntimeError(f"Live mutation {mid} unexpectedly compiled!")

    status = {
        "lean_version": "4.36.0",
        "file": "B2Certify.lean",
        "sha256": sha256(LEAN_FILE.read_bytes()).hexdigest(),
        "pure_init_only": True,
        "returncode": proc.returncode,
        "warnings": 0,
        "sorry_count": 0,
        "native_decide_count": 0,
        "theorem_count": len(axiom_map),
        "theorems": sorted(axiom_map.keys()),
        "axioms_used": all_used,
        "axioms_within_allowed": (len(disallowed) == 0),
        "mutations_tested": len(mut_results),
        "mutations_rejected": sum(1 for m in mut_results if m["rejected"]),
        "mutation_details": mut_results,
    }
    (ROOT / "lean_status.json").write_text(
        json.dumps(status, indent=2, allow_nan=False) + "\n", encoding="utf-8"
    )
    print(
        f"LEAN PASS: {status['theorem_count']} theorems, 0 warnings, 0 sorry, "
        f"axioms={status['axioms_used']}, mutations={status['mutations_rejected']}/{status['mutations_tested']} rejected",
        flush=True,
    )
    return status


if __name__ == "__main__":
    verify_lean()
