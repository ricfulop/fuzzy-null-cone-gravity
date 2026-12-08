"""Standalone Pure-Init Lean 4.36.0 verifier and 10-mutation live kill battery for W30-Q.

Portable Lean binary resolution (zero hardcoded user-home paths).
"""

from __future__ import annotations

import hashlib
import json
import os
import re
import shutil
import subprocess
import sys
import tempfile
from pathlib import Path
from typing import Any

sys.dont_write_bytecode = True

HERE = Path(__file__).resolve().parent
LEAN_FILE = HERE / "lean" / "Wave30TrackQStringQuintessence.lean"
RESULTS_DIR = HERE / "results"


def resolve_lean_bin() -> str:
    found = shutil.which("lean")
    if found:
        return found
    elan_candidate = Path.home() / ".elan" / "bin" / "lean"
    if elan_candidate.exists():
        return str(elan_candidate)
    raise FileNotFoundError("Lean 4 binary not found on PATH or in ~/.elan/bin/lean")


MUTATIONS: list[tuple[str, str, str]] = [
    ("M01_tcc_reversed_inequality", "2 * 20 * 20 < 3 * 17 * 17", "2 * 20 * 20 > 3 * 17 * 17"),
    ("M02_fibre_kk2_false_upper_bound_110", "4 * 100 * 100 < 3 * 133 * 133", "4 * 100 * 100 < 3 * 110 * 110"),
    ("M03_iia_false_ebao_cap_210", "54 * 100 * 100 > 13 * 144 * 144", "54 * 100 * 100 > 13 * 210 * 210"),
    ("M04_iib_post_dilaton_allow_a_eq_0", "(ha : a ≥ 1)", "(ha : a ≥ 0)"),
    ("M05_hyperbolic_false_accel_k2_ge_k1", "3 * k2 ≥ k2 + 2 * k1", "3 * k2 > k2 + 2 * k1"),
    ("M06_microscope_dg_relaxed_140", "(hdg : dg_num ≥ 145)", "(hdg : dg_num ≥ 140)"),
    ("M07_cassini_weyl_overclaim_40000", "6 * 1000000 > 7 * 23 * 37000", "6 * 1000000 > 7 * 23 * 40000"),
    ("M08_atomic_clock_beta_alpha_relaxed_19", "(hba : ba_num ≥ 21)", "(hba : ba_num ≥ 19)"),
    ("M09_axion_wgc_false_S_ge_150", "(hS : S ≥ 205)", "(hS : S ≥ 150)"),
    ("M10_multi_axion_hydra_overclaim_na_ge_1", "(hna : na ≥ 2)", "(hna : na ≥ 1)"),
]


def _run_lean(lean_bin: str, path: Path) -> subprocess.CompletedProcess[str]:
    env = dict(os.environ)
    env["ELAN_OFFLINE"] = "1"
    return subprocess.run(
        [lean_bin, "-j1", str(path)],
        capture_output=True,
        text=True,
        env=env,
    )


def verify_lean() -> dict[str, Any]:
    lean_bin = resolve_lean_bin()
    ver_proc = subprocess.run([lean_bin, "--version"], capture_output=True, text=True, check=True)
    lean_version = ver_proc.stdout.strip()

    source = LEAN_FILE.read_text(encoding="utf-8")
    lean_sha = hashlib.sha256(LEAN_FILE.read_bytes()).hexdigest()

    import_lines = [l.strip() for l in source.splitlines() if re.match(r"^\s*import\s+", l)]
    sorry_hits = re.findall(r"\b(sorry|admit)\b", source)
    native_decide_hits = re.findall(r"\bnative_decide\b", source)
    theorem_names = re.findall(r"^theorem\s+([A-Za-z0-9_]+)", source, flags=re.M)

    proc = _run_lean(lean_bin, LEAN_FILE)
    combined = (proc.stdout + "\n" + proc.stderr).strip()
    warning_lines = [l for l in combined.splitlines() if "warning:" in l.lower()]
    axiom_lines = [
        l.strip()
        for l in proc.stdout.splitlines()
        if "depends on axioms" in l or "does not depend on any axioms" in l
    ]
    classical_hits = [l for l in axiom_lines if "Classical.choice" in l]
    forbidden_axioms = [
        l
        for l in axiom_lines
        if any(bad in l for bad in ("sorryAx", "Classical.choice", "Lean.ofReduceBool", "Lean.trustCompiler"))
    ]
    zero_axiom_count = sum(1 for l in axiom_lines if "does not depend on any axioms" in l)

    mutation_results = []
    killed = 0
    escaped = 0
    with tempfile.TemporaryDirectory() as tmpdir:
        for mname, old, new in MUTATIONS:
            if old not in source:
                raise RuntimeError(f"Mutation target not found in Lean source: {mname} -> {old!r}")
            mut_src = source.replace(old, new, 1)
            mut_path = Path(tmpdir) / f"{mname}.lean"
            mut_path.write_text(mut_src, encoding="utf-8")
            mproc = _run_lean(lean_bin, mut_path)
            is_killed = mproc.returncode != 0
            if is_killed:
                killed += 1
            else:
                escaped += 1
            mutation_results.append(
                {
                    "mutation_id": mname,
                    "returncode": mproc.returncode,
                    "killed": is_killed,
                }
            )

    out = {
        "schema_version": "wave30-Q-lean-status-v1",
        "lean_file": "lean/Wave30TrackQStringQuintessence.lean",
        "lean_file_sha256": lean_sha,
        "lean_version": lean_version,
        "build_succeeded": proc.returncode == 0,
        "external_import_count": len(import_lines),
        "external_imports": import_lines,
        "sorry_count": len(sorry_hits),
        "native_decide_count": len(native_decide_hits),
        "classical_choice_count": len(classical_hits),
        "forbidden_axiom_count": len(forbidden_axioms),
        "warning_count": len(warning_lines),
        "theorem_count": len(theorem_names),
        "axiom_free_theorem_count": zero_axiom_count,
        "axiom_audit_lines": axiom_lines,
        "mutations_total": len(MUTATIONS),
        "mutations_killed": killed,
        "mutations_escaped": escaped,
        "mutation_results": mutation_results,
    }
    RESULTS_DIR.mkdir(parents=True, exist_ok=True)
    (RESULTS_DIR / "v1b_lean_status.json").write_text(
        json.dumps(out, indent=2, sort_keys=True) + "\n", encoding="utf-8"
    )
    return out


if __name__ == "__main__":
    res = verify_lean()
    print(
        f"Lean build={res['build_succeeded']} | version={res['lean_version']} | "
        f"thms={res['theorem_count']} (axiom-free={res['axiom_free_theorem_count']}) | "
        f"imports={res['external_import_count']} | classical={res['classical_choice_count']} | "
        f"warnings={res['warning_count']} | mutations={res['mutations_killed']}/{res['mutations_total']}"
    )
    if not res["build_succeeded"] or res["mutations_escaped"] > 0 or res["forbidden_axiom_count"] > 0:
        sys.exit(1)
