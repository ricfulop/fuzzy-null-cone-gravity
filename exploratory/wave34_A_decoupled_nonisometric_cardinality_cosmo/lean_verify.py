"""Pure-Init Lean 4.36.0 verification and live adversarial mutation harness for Wave 34-A."""

from __future__ import annotations

import hashlib
import json
import os
import re
import subprocess
import tempfile
from pathlib import Path
from typing import Any

TRACK_DIR = Path(__file__).resolve().parent
LEAN_FILE = TRACK_DIR / "lean" / "Wave34TrackA.lean"
RESULTS_DIR = TRACK_DIR / "results"


def _find_lean() -> str:
    candidates = [
        Path.home() / ".elan" / "bin" / "lean",
        Path("/usr/local/bin/lean"),
        Path("/opt/homebrew/bin/lean"),
    ]
    for cand in candidates:
        if cand.is_file() and os.access(cand, os.X_OK):
            return str(cand)
    return "lean"


def _sha256_file(path: Path) -> str:
    h = hashlib.sha256()
    with path.open("rb") as fh:
        for chunk in iter(lambda: fh.read(65536), b""):
            h.update(chunk)
    return h.hexdigest()


# 10 live adversarial mutations targeting Pillar 1-4 bounds and 3-way verdict soundness
LIVE_MUTATIONS: list[tuple[str, str, str]] = [
    (
        "M01_p1_break_compression_cancellation",
        "N_f * (4 * N_e * Lam2) = N_e * (4 * N_f * Lam2)",
        "N_f * (4 * N_e * Lam2) = N_e * (5 * N_f * Lam2)",
    ),
    (
        "M02_p1_forge_low_critical_elasticity",
        "eta_RG > 8 * 10 ^ 52",
        "eta_RG > 9 * 10 ^ 52",
    ),
    (
        "M03_p1_break_r1b_monotonicity_direction",
        "rho_new > rho :=",
        "rho_new < rho :=",
    ),
    (
        "M04_p1_break_w33b_stretched_norm",
        "50 * 50 + 15 * 15 = 2725",
        "50 * 50 + 15 * 15 = 2726",
    ),
    (
        "M05_p2_allow_bh_k1_phantom_divide",
        "(3 * w - 1) = 2 * (2 * w) ∧ (2 : Nat) > 1",
        "(3 * w - 1) = 1 * (2 * w) ∧ (2 : Nat) > 1",
    ),
    (
        "M06_p2_forge_desi_z1_allows_bh_k1",
        "qLt k_bh k_min",
        "qLt k_min k_bh",
    ),
    (
        "M07_p2_forge_bare_lambda0_below_90pct",
        "qLt ckn_upper tenth",
        "qLt tenth ckn_upper",
    ),
    (
        "M08_p3_collapse_blinov_draper_disjointness",
        "qLe n ⟨103, 100, by decide⟩",
        "qLe n ⟨150, 100, by decide⟩",
    ),
    (
        "M09_p4_forge_wave25_2x2_positive_det",
        "⟨-95, 256, by decide⟩",
        "⟨95, 256, by decide⟩",
    ),
    (
        "M10_gate_allow_forged_link1_viable",
        "evalGate g = Verdict.HOLD_EXACT_OPEN_GAP :=",
        "evalGate g = Verdict.CONSTRUCTIVE_DECOUPLED_CARDINAL_VIABLE :=",
    ),
]


def run_lean_verification() -> dict[str, Any]:
    lean_bin = _find_lean()
    ver_proc = subprocess.run([lean_bin, "--version"], capture_output=True, text=True, check=True)
    lean_version = ver_proc.stdout.strip()

    source_text = LEAN_FILE.read_text(encoding="utf-8")
    # Static hygiene checks
    has_import = bool(re.search(r"^\s*import\s+", source_text, flags=re.MULTILINE))
    sorry_count = len(re.findall(r"\bsorry\b", source_text))
    native_decide_count = len(re.findall(r"\bnative_decide\b", source_text))
    theorem_names = re.findall(r"^\s*theorem\s+([A-Za-z0-9_']+)", source_text, flags=re.MULTILINE)

    # Compile original file cleanly
    compile_proc = subprocess.run(
        [lean_bin, str(LEAN_FILE)],
        capture_output=True,
        text=True,
        check=False,
    )
    compile_ok = compile_proc.returncode == 0
    warnings_text = (compile_proc.stdout + compile_proc.stderr).strip()
    warning_count = len(re.findall(r"\bwarning:", warnings_text))

    # Axiom audit via temporary wrapper invoking #print axioms for every theorem
    axioms_used: set[str] = set()
    zero_axiom_theorems: list[str] = []
    per_theorem_axioms: dict[str, list[str]] = {}
    with tempfile.TemporaryDirectory() as tmpdir:
        audit_file = Path(tmpdir) / "AxiomAudit.lean"
        audit_lines = [source_text, ""]
        for tname in theorem_names:
            audit_lines.append(f"#print axioms Wave34TrackA.{tname}")
        audit_file.write_text("\n".join(audit_lines) + "\n", encoding="utf-8")
        ax_proc = subprocess.run(
            [lean_bin, str(audit_file)],
            capture_output=True,
            text=True,
            check=False,
        )
        ax_out = ax_proc.stdout + "\n" + ax_proc.stderr
        for line in ax_out.splitlines():
            m_none = re.match(r"^'Wave34TrackA\.([^']+)' does not depend on any axioms", line.strip())
            if m_none:
                zero_axiom_theorems.append(m_none.group(1))
                per_theorem_axioms[m_none.group(1)] = []
                continue
            m_dep = re.match(r"^'Wave34TrackA\.([^']+)' depends on axioms: \[([^\]]*)\]", line.strip())
            if m_dep:
                tname = m_dep.group(1)
                ax_list = [a.strip() for a in m_dep.group(2).split(",") if a.strip()]
                per_theorem_axioms[tname] = ax_list
                axioms_used.update(ax_list)

        # Live adversarial mutations
        mutation_results: list[dict[str, Any]] = []
        rejected = 0
        escaped = 0
        for mid, target, replacement in LIVE_MUTATIONS:
            assert target in source_text, f"Mutation {mid} target not found in Lean source!"
            mutated = source_text.replace(target, replacement, 1)
            mut_file = Path(tmpdir) / f"{mid}.lean"
            mut_file.write_text(mutated, encoding="utf-8")
            m_proc = subprocess.run(
                [lean_bin, str(mut_file)],
                capture_output=True,
                text=True,
                check=False,
            )
            was_rejected = m_proc.returncode != 0
            if was_rejected:
                rejected += 1
            else:
                escaped += 1
            mutation_results.append(
                {
                    "id": mid,
                    "rejected": was_rejected,
                    "returncode": int(m_proc.returncode),
                }
            )

    classical_choice_used = "Classical.choice" in axioms_used
    sorry_axiom_used = "sorryAx" in axioms_used
    passed = bool(
        compile_ok
        and warning_count == 0
        and not has_import
        and sorry_count == 0
        and native_decide_count == 0
        and not sorry_axiom_used
        and len(theorem_names) >= 12
        and rejected == len(LIVE_MUTATIONS)
        and escaped == 0
    )

    status = {
        "schema_version": "wave34-A-lean-status-v1",
        "lean_version": lean_version,
        "lean_file": "lean/Wave34TrackA.lean",
        "lean_file_sha256": _sha256_file(LEAN_FILE),
        "pure_init_zero_imports": not has_import,
        "compile_ok": compile_ok,
        "warning_count": warning_count,
        "sorry_count": sorry_count,
        "native_decide_count": native_decide_count,
        "theorem_count": len(theorem_names),
        "theorem_names": theorem_names,
        "zero_axiom_theorem_count": len(zero_axiom_theorems),
        "axioms_used": sorted(axioms_used),
        "classical_choice_used": classical_choice_used,
        "per_theorem_axioms": per_theorem_axioms,
        "live_mutations_total": len(LIVE_MUTATIONS),
        "live_mutations_rejected": rejected,
        "live_mutations_escaped": escaped,
        "mutation_results": mutation_results,
        "bounded_scope": (
            "Lean 4.36.0 (Pure Init) kernel-verifies exact integer/rational algebraic identities: "
            "compression cancellation of N_eff, screening Sigma identity, R1b quadratic monotonicity, "
            "critical elasticity lower bound (>8e52), CKN elasticity halving, nullspace dominance, "
            "W33-B transfer invariants, 2608.10495v2 GSL phantom-divide k=2 and DESI z=1 exclusion of BH k=1, "
            "2504.15332v1 bare Lambda_0 > 90% floor, tracker-vs-acceleration disjointness, Blinov-Draper "
            "UV tail factors and CC-vs-Higgs disjointness, Compton-box mode hierarchy, Wave 25 3/3 negative "
            "controls, electron QED clearance, and 3-way gate soundness. Continuum 120-digit integrals and "
            "cosmological ODE trajectories are verified in Python/SymPy and an independent cross-checker."
        ),
        "passed": passed,
    }

    RESULTS_DIR.mkdir(parents=True, exist_ok=True)
    (RESULTS_DIR / "lean_status.json").write_text(
        json.dumps(status, indent=2, sort_keys=True, allow_nan=False) + "\n",
        encoding="utf-8",
    )
    return status


if __name__ == "__main__":
    out = run_lean_verification()
    print(
        f"Lean passed={out['passed']}, theorems={out['theorem_count']}, "
        f"zero_axiom={out['zero_axiom_theorem_count']}, axioms={out['axioms_used']}, "
        f"mutations={out['live_mutations_rejected']}/{out['live_mutations_total']} rejected"
    )
