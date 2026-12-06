"""Probe P5: Compile pure-Init Lean 4.36.0 certificate, check axioms/warnings, and execute 6 live breaking mutations."""
from __future__ import annotations

import pathlib
import re
import shutil
import subprocess
import sys
import tempfile
from typing import Any

AUDIT_DIR = pathlib.Path(__file__).resolve().parent
LEAN_FILE = AUDIT_DIR / "AuditA1b4U2T2.lean"


def _find_lean() -> str:
    found = shutil.which("lean")
    if found:
        return found
    elan = pathlib.Path.home() / ".elan" / "bin" / "lean"
    if elan.is_file():
        return str(elan)
    raise FileNotFoundError("lean executable not found in PATH or ~/.elan/bin/lean")

if str(AUDIT_DIR) not in sys.path:
    sys.path.insert(0, str(AUDIT_DIR))

import verdict as V  # noqa: E402

ALLOWED_AXIOMS = frozenset({"propext", "Classical.choice", "Quot.sound"})

LIVE_MUTATIONS: list[tuple[str, str, str]] = [
    (
        "mut1_hmrv_ig_wrong_beta2_coeff",
        "(-12 : Int) = 3 * (-4 : Int)",
        "(-12 : Int) = 3 * (-2 : Int)",
    ),
    (
        "mut2_riemann_weyl_f_ratio_wrong",
        "12 * 5 = 10 * 6",
        "12 * 5 = 10 * 5",
    ),
    (
        "mut3_double_sign_claims_minus_one",
        "sV * sW = 1 ∧ sW * sW = 1",
        "sV * sW = -1 ∧ sW * sW = 1",
    ),
    (
        "mut4_u2t2_threshold_linear_beta",
        "(1 : Nat) + 2 + 0 = 3",
        "(1 : Nat) + 2 + 0 = 1",
    ),
    (
        "mut5_u2t2_I2_ratio_wrong",
        "8 * 7 = 14 * 4",
        "8 * 7 = 14 * 5",
    ),
    (
        "mut6_reducer_critical_maps_to_pass",
        "reduceVerdict true nCrit nMajor nMinor = AuditVerdict.refutedCritical",
        "reduceVerdict true nCrit nMajor nMinor = AuditVerdict.verifiedPass",
    ),
]


def _run_lean(path: pathlib.Path) -> subprocess.CompletedProcess[str]:
    return subprocess.run(
        [_find_lean(), str(path)],
        capture_output=True,
        text=True,
        check=False,
    )


def run_p5() -> dict[str, Any]:
    ver_proc = subprocess.run([_find_lean(), "--version"], capture_output=True, text=True, check=True)
    lean_version = ver_proc.stdout.strip().splitlines()[0]

    src = LEAN_FILE.read_text(encoding="utf-8")
    theorem_names = re.findall(r"^theorem\s+([A-Za-z0-9_']+)", src, flags=re.MULTILINE)
    has_sorry = bool(re.search(r"\bsorry\b", src))
    has_native_decide = "native_decide" in src
    has_import = bool(re.search(r"^import\s+", src, flags=re.MULTILINE))

    proc = _run_lean(LEAN_FILE)
    combined = (proc.stdout + "\n" + proc.stderr).strip()
    has_warning = "warning:" in combined.lower()
    has_error = "error:" in combined.lower()

    # Parse #print axioms outputs
    axioms_found: dict[str, list[str]] = {}
    all_axioms_used: set[str] = set()
    for line in proc.stdout.splitlines():
        m_no = re.match(r"'([^']+)' does not depend on any axioms", line.strip())
        if m_no:
            axioms_found[m_no.group(1)] = []
            continue
        m_dep = re.match(r"'([^']+)' depends on axioms:\s*\[([^\]]*)\]", line.strip())
        if m_dep:
            ax = [a.strip() for a in m_dep.group(2).split(",") if a.strip()]
            axioms_found[m_dep.group(1)] = ax
            all_axioms_used.update(ax)

    axioms_allowed = all_axioms_used.issubset(ALLOWED_AXIOMS)

    # Execute all 6 live breaking mutations in a temporary directory
    mut_results: list[dict[str, Any]] = []
    with tempfile.TemporaryDirectory(prefix="xa_lean_mut_") as tmp:
        tdir = pathlib.Path(tmp)
        for name, target, repl in LIVE_MUTATIONS:
            assert target in src, f"Mutation target missing: {name}"
            mut_src = src.replace(target, repl, 1)
            assert mut_src != src, f"Mutation had no effect: {name}"
            mpath = tdir / f"{name}.lean"
            mpath.write_text(mut_src, encoding="utf-8")
            mproc = _run_lean(mpath)
            mut_results.append({
                "name": name,
                "rejected_by_lean": mproc.returncode != 0,
                "returncode": mproc.returncode,
            })

    all_mutations_rejected = all(r["rejected_by_lean"] for r in mut_results)
    compile_clean = (
        proc.returncode == 0
        and not has_warning
        and not has_error
        and not has_sorry
        and not has_native_decide
        and not has_import
        and axioms_allowed
        and len(theorem_names) >= 20
        and all_mutations_rejected
    )

    return {
        "probe": "P5_pure_init_lean_formalization",
        "status": "COMPLETED" if compile_clean else "FAILED",
        "lean_version": lean_version,
        "pure_init_no_imports": not has_import,
        "theorem_count": len(theorem_names),
        "theorems": theorem_names,
        "returncode": proc.returncode,
        "zero_warnings": not has_warning,
        "zero_sorry": not has_sorry,
        "zero_native_decide": not has_native_decide,
        "axioms_by_theorem": axioms_found,
        "all_axioms_used": sorted(all_axioms_used),
        "axioms_subset_allowed": axioms_allowed,
        "live_mutations": mut_results,
        "mutations_rejected_count": sum(1 for r in mut_results if r["rejected_by_lean"]),
        "mutations_total_count": len(mut_results),
        "all_mutations_rejected": all_mutations_rejected,
    }


if __name__ == "__main__":
    print(V.dumps_strict_json(run_p5()))
