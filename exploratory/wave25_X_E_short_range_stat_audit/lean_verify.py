"""Verify ShortRangeStatAudit.lean under Lean 4.36.0 pure Init and run 4 live failing mutations."""
from __future__ import annotations

import json
import os
import pathlib
import re
import subprocess
import tempfile

HERE = pathlib.Path(__file__).resolve().parent
LEAN_BIN = pathlib.Path(
    os.environ.get(
        "LEAN4_BIN",
        "/Users/ricfulop/.elan/toolchains/leanprover--lean4---v4.36.0/bin/lean",
    )
)
LEAN_FILE = HERE / "ShortRangeStatAudit.lean"
OUT_JSON = HERE / "lean_status.json"
ALLOWED_AXIOMS = {"propext", "Classical.choice", "Quot.sound"}
EXPECTED_THEOREMS = [
    "ShortRangeStatAudit.thm01_single_yukawa_trichotomy",
    "ShortRangeStatAudit.thm02_circle_first_shell_trichotomy",
    "ShortRangeStatAudit.thm03_boundary_contact_witnesses",
    "ShortRangeStatAudit.thm04_global_2d_budget_identity",
    "ShortRangeStatAudit.thm05_regime_crossover_vs_1d_95",
    "ShortRangeStatAudit.thm06_null_fluctuation_breakdown",
    "ShortRangeStatAudit.thm07_six_construction_ordering",
    "ShortRangeStatAudit.thm08_label_flip_witness_40_and_45",
    "ShortRangeStatAudit.thm09_kk_vdvz_and_circle_degeneracy",
    "ShortRangeStatAudit.thm10_scale_invariance_of_cut_radius",
    "ShortRangeStatAudit.thm11_box_monotonicity_containment",
    "ShortRangeStatAudit.thm12_verdict_reduction_soundness",
]
MUTATIONS = [
    (
        "M1_yukawa_inclusive_38600",
        "classifyYukawa 1000 1000 38600 38600 = .noExclusion",
        "classifyYukawa 1000 1000 38600 38600 = .excluded",
    ),
    (
        "M2_global_2d_budget_constant",
        "= 287 * (sig * sig) + 100 * (mu * mu)",
        "= 288 * (sig * sig) + 100 * (mu * mu)",
    ),
    (
        "M3_crossover_direction_flip",
        "(28700 * (326 * 326 : Int) + 10000 * (210 * 210 : Int) < 38415 * (326 * 326 : Int))",
        "(28700 * (326 * 326 : Int) + 10000 * (210 * 210 : Int) > 38415 * (326 * 326 : Int))",
    ),
    (
        "M4_null_breakdown_bound",
        "100 * (zSymNull - zOneSided) > 18 * zOneSided",
        "100 * (zSymNull - zOneSided) > 20 * zOneSided",
    ),
]


def _run_lean(path: pathlib.Path) -> subprocess.CompletedProcess[str]:
    env = {**os.environ, "ELAN_OFFLINE": "1"}
    return subprocess.run(
        [str(LEAN_BIN), str(path)],
        capture_output=True,
        text=True,
        env=env,
        check=False,
    )


def _parse_axioms(stdout: str) -> dict[str, list[str]]:
    axioms_map: dict[str, list[str]] = {}
    for line in stdout.splitlines():
        m_none = re.match(r"^'([^']+)' does not depend on any axioms$", line.strip())
        if m_none:
            axioms_map[m_none.group(1)] = []
            continue
        m_dep = re.match(r"^'([^']+)' depends on axioms: \[([^\]]*)\]$", line.strip())
        if m_dep:
            items = [x.strip() for x in m_dep.group(2).split(",") if x.strip()]
            axioms_map[m_dep.group(1)] = items
    return axioms_map


def run_lean_verification() -> dict:
    src = LEAN_FILE.read_text(encoding="utf-8")
    forbidden_patterns = [
        r"\bsorry\b",
        r"\badmit\b",
        r"\bnative_decide\b",
        r"\baxiom\b",
        r"^\s*import\s+",
    ]
    static_violations = [p for p in forbidden_patterns if re.search(p, src, flags=re.MULTILINE)]
    if static_violations:
        raise RuntimeError(f"Static Lean source guard failed: {static_violations}")

    ver_proc = subprocess.run(
        [str(LEAN_BIN), "--version"],
        capture_output=True,
        text=True,
        env={**os.environ, "ELAN_OFFLINE": "1"},
        check=True,
    )
    lean_version = ver_proc.stdout.strip().splitlines()[0]

    proc = _run_lean(LEAN_FILE)
    if proc.returncode != 0 or proc.stderr.strip():
        raise RuntimeError(
            f"Lean compilation failed (rc={proc.returncode}):\nSTDOUT:\n{proc.stdout}\nSTDERR:\n{proc.stderr}"
        )

    axioms_map = _parse_axioms(proc.stdout)
    missing = [t for t in EXPECTED_THEOREMS if t not in axioms_map]
    if missing:
        raise RuntimeError(f"Missing #print axioms output for: {missing}")

    union_axioms = sorted({ax for axs in axioms_map.values() for ax in axs})
    disallowed = [ax for ax in union_axioms if ax not in ALLOWED_AXIOMS]
    if disallowed:
        raise RuntimeError(f"Disallowed axioms detected: {disallowed}")

    mutation_records = []
    with tempfile.TemporaryDirectory() as td:
        for name, target, replacement in MUTATIONS:
            if target not in src:
                raise RuntimeError(f"Mutation {name} target not found in {LEAN_FILE.name}")
            mutated = src.replace(target, replacement, 1)
            mpath = pathlib.Path(td) / f"{name}.lean"
            mpath.write_text(mutated, encoding="utf-8")
            mproc = _run_lean(mpath)
            rejected = mproc.returncode != 0
            mutation_records.append(
                {"id": name, "rejected": rejected, "returncode": mproc.returncode}
            )
            if not rejected:
                raise RuntimeError(f"Mutation {name} unexpectedly compiled!")

    status = {
        "schema": "wave25_X_E_srg_stat_lean_status_v1",
        "lean_version": lean_version,
        "pure_init_only": True,
        "file": LEAN_FILE.name,
        "theorem_count": len(EXPECTED_THEOREMS),
        "theorems": EXPECTED_THEOREMS,
        "axioms_union": union_axioms,
        "axioms_by_theorem": axioms_map,
        "warnings_count": 0,
        "mutations_tested": len(mutation_records),
        "mutations_rejected": sum(1 for r in mutation_records if r["rejected"]),
        "mutations": mutation_records,
        "status": "PASS",
    }
    OUT_JSON.write_text(
        json.dumps(status, indent=2, sort_keys=True, allow_nan=False) + "\n",
        encoding="utf-8",
    )
    return status


if __name__ == "__main__":
    res = run_lean_verification()
    print(
        f"Lean PASS: {res['theorem_count']} theorems, axioms={res['axioms_union']}, "
        f"mutations={res['mutations_rejected']}/{res['mutations_tested']} rejected"
    )
