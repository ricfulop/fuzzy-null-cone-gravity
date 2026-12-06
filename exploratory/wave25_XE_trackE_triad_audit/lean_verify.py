"""Pure-Init Lean 4.36.0 verification and live-mutation runner for TrackETriadAudit.lean."""

from __future__ import annotations

import hashlib
import json
import os
from pathlib import Path
import re
import shutil
import subprocess
import tempfile

ROOT = Path(__file__).resolve().parent
LEAN_FILE = ROOT / "TrackETriadAudit.lean"
OUT_PATH = ROOT / "lean_status.json"
ALLOWED_AXIOMS = {"propext", "Classical.choice", "Quot.sound"}

LIVE_MUTATIONS = [
    (
        "M1_thermal_6_above_0p17",
        "signalCube 6 100 < limitCube 427 1 17 ∧ limitCube 427 1 17 < signalCube 7 100",
        "limitCube 427 1 17 < signalCube 6 100 ∧ limitCube 427 1 17 < signalCube 7 100",
    ),
    (
        "M2_ew_crossover_410_above",
        "limitCube 406 1 17 < signalCube 6 100 ∧ signalCube 6 100 < limitCube 410 1 17",
        "limitCube 406 1 17 < signalCube 6 100 ∧ limitCube 410 1 17 < signalCube 6 100",
    ),
    (
        "M3_e1a_equals_e1b_boundary",
        "classifyE1a L L L ≠ classifyE1b L L L",
        "classifyE1a L L L = classifyE1b L L L",
    ),
    (
        "M4_dune_true_crosses",
        "classifyDuneRange 61 100 130 130 = DuneClass.strictlyBelow",
        "classifyDuneRange 61 100 130 130 = DuneClass.crossesOrWithin",
    ),
    (
        "M5_yoo_helicity_zero",
        "((1 : Int) * 1 + (-1) * (-1) = 2 ∧ (1 + (-1 : Int)) * (1 + (-1)) = 0)",
        "((1 : Int) * 1 + (-1) * (-1) = 0 ∧ (1 + (-1 : Int)) * (1 + (-1)) = 0)",
    ),
    (
        "M6_kk_reverse_triangle_bad_budget",
        "(hB : W ≤ R - T)",
        "(hB : W ≤ R + T)",
    ),
    (
        "M7_verdict_fail_confirmed",
        "reduceVerdict [g1, ProbeGrade.fail, g2, g3, g4] = .refuted",
        "reduceVerdict [g1, ProbeGrade.fail, g2, g3, g4] = .confirmed",
    ),
]


def _find_lean() -> str:
    found = shutil.which("lean")
    if found:
        return found
    candidate = Path.home() / ".elan" / "bin" / "lean"
    if candidate.exists():
        return str(candidate)
    raise FileNotFoundError("lean binary not found")


def _run_lean(lean_bin: str, path: Path) -> subprocess.CompletedProcess[str]:
    env = dict(os.environ)
    env["ELAN_OFFLINE"] = "1"
    env["PATH"] = f"{Path.home() / '.elan' / 'bin'}:{env.get('PATH', '')}"
    return subprocess.run(
        [lean_bin, str(path)],
        cwd=path.parent,
        env=env,
        capture_output=True,
        text=True,
        check=False,
    )


def run_lean_verification() -> dict:
    lean_bin = _find_lean()
    ver_proc = subprocess.run(
        [lean_bin, "--version"],
        capture_output=True,
        text=True,
        check=True,
    )
    lean_version = ver_proc.stdout.strip().splitlines()[0]

    src = LEAN_FILE.read_text(encoding="utf-8")
    imports = re.findall(r"^\s*import\s+(.+)$", src, flags=re.MULTILINE)
    sorry_count = len(re.findall(r"\bsorry\b", src))
    native_decide_count = len(re.findall(r"\bnative_decide\b", src))
    public_theorems = re.findall(r"^theorem\s+([A-Za-z0-9_]+)", src, flags=re.MULTILINE)

    main_proc = _run_lean(lean_bin, LEAN_FILE)
    combined_out = main_proc.stdout + "\n" + main_proc.stderr
    warning_lines = [ln for ln in combined_out.splitlines() if "warning:" in ln.lower()]
    error_lines = [ln for ln in combined_out.splitlines() if "error:" in ln.lower()]

    # Parse #print axioms lines
    axioms_by_thm: dict[str, list[str]] = {}
    all_axioms: set[str] = set()
    for ln in main_proc.stdout.splitlines():
        m_dep = re.match(r"^'([^']+)' depends on axioms: \[([^\]]*)\]", ln.strip())
        m_none = re.match(r"^'([^']+)' does not depend on any axioms", ln.strip())
        if m_dep:
            name = m_dep.group(1)
            ax = [x.strip() for x in m_dep.group(2).split(",") if x.strip()]
            axioms_by_thm[name] = ax
            all_axioms.update(ax)
        elif m_none:
            axioms_by_thm[m_none.group(1)] = []

    axioms_subset_ok = all_axioms.issubset(ALLOWED_AXIOMS)

    # Run all 7 live failing mutations in temp dir
    mutations_out = []
    with tempfile.TemporaryDirectory() as tmp:
        tmp_dir = Path(tmp)
        for m_id, target, replacement in LIVE_MUTATIONS:
            assert target in src, f"mutation target missing: {m_id}"
            mutated_src = src.replace(target, replacement, 1)
            mut_file = tmp_dir / f"{m_id}.lean"
            mut_file.write_text(mutated_src, encoding="utf-8")
            m_proc = _run_lean(lean_bin, mut_file)
            mutations_out.append(
                {
                    "id": m_id,
                    "exit_code": m_proc.returncode,
                    "rejected": m_proc.returncode != 0,
                }
            )

    all_mutations_rejected = all(m["rejected"] for m in mutations_out)
    passed = (
        main_proc.returncode == 0
        and len(warning_lines) == 0
        and len(error_lines) == 0
        and len(imports) == 0
        and sorry_count == 0
        and native_decide_count == 0
        and len(public_theorems) >= 20
        and len(axioms_by_thm) == len(public_theorems)
        and axioms_subset_ok
        and all_mutations_rejected
    )

    status = {
        "probe": "P4_lean_formalization",
        "probe_grade": "VERIFIED_PASS" if passed else "FAIL",
        "lean_file": LEAN_FILE.name,
        "lean_file_sha256": hashlib.sha256(LEAN_FILE.read_bytes()).hexdigest(),
        "lean_version": lean_version,
        "pure_init": len(imports) == 0,
        "imports": imports,
        "exit_code": main_proc.returncode,
        "warnings_count": len(warning_lines),
        "warnings": warning_lines,
        "errors_count": len(error_lines),
        "sorry_count": sorry_count,
        "native_decide_count": native_decide_count,
        "theorem_count": len(public_theorems),
        "theorems": public_theorems,
        "axioms_used": sorted(all_axioms),
        "axioms_subset_allowed": axioms_subset_ok,
        "mutations_total": len(mutations_out),
        "mutations_rejected": sum(1 for m in mutations_out if m["rejected"]),
        "mutations": mutations_out,
        "pass": passed,
    }
    OUT_PATH.write_text(json.dumps(status, indent=2, sort_keys=True, allow_nan=False) + "\n", encoding="utf-8")
    return status


if __name__ == "__main__":
    st = run_lean_verification()
    print(
        f"Lean pass={st['pass']} | thms={st['theorem_count']} | warn={st['warnings_count']} | "
        f"axioms={st['axioms_used']} | mut={st['mutations_rejected']}/{st['mutations_total']}"
    )
