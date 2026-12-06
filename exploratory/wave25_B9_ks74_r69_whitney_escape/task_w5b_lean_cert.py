"""Task W5b: Pure-Init Lean 4.36.0 compiler check, #print axioms audit, and 12-mutant live kill harness."""

from __future__ import annotations

import hashlib
import re
import subprocess
import tempfile
from pathlib import Path
from typing import Any

from b9_common import LANE_DIR, strict_dump_json

LEAN_BIN = "/Users/ricfulop/.elan/bin/lean"
LEAN_FILE = LANE_DIR / "lean/B9Cert.lean"

# 12 targeted mathematical mutations across W1, W2, W3, W4 (each MUST fail Lean compilation!)
MUTATIONS: list[tuple[str, str, str]] = [
    ("M01_W1_d96_chi_wrong", "(-4 : Int) + 32 = 28", "(-4 : Int) + 32 = 24"),
    ("M02_W1_sym_k_extra_section", "[2, 3, 4, 5, 7, 9]", "[2, 3, 4, 5, 7, 10]"),
    ("M03_W1_naive_whitney_tadpole", "28 / 4 + 7 * (-4 : Int) = -21", "28 / 4 + 7 * (-4 : Int) = 7"),
    ("M04_W2_blowup_81_count", "== 81", "== 80"),
    ("M05_W2_discriminant_iso_count", "uniqueIsotropicCount = 1", "uniqueIsotropicCount = 2"),
    ("M06_W2_tadpole_margin_bound", "2 * (2 * 10) > (35 : Nat)", "2 * (2 * 10) <= (35 : Nat)"),
    ("M07_W3_lefschetz_odd_e3", "2 + 8 - 8 = 2 * (1 : Nat)", "2 + 8 - 8 = 2 * (2 : Nat)"),
    ("M08_W3_wu_parity_even", "(-7 : Int) + (-1) = 2 * (-4)", "(-7 : Int) + (-1) = 2 * (-3)"),
    ("M09_W3_action_barrier_reversed", "314159 * 1000000 * 1000 > (8043 : Nat) * 2 * 119450 * 100000", "314159 * 1000000 * 1000 < (8043 : Nat) * 2 * 119450 * 100000"),
    ("M10_W4_r_star_bound", "(107 : Nat) > 2 * 39", "(107 : Nat) < 2 * 39"),
    ("M11_W4_e93_farkas_sum", "e93BaseWeights.foldl (· + ·) 0 = 19", "e93BaseWeights.foldl (· + ·) 0 = 18"),
    ("M12_W4_log10_wall_456", "20 * 628318 * 1000000 > (456 : Nat) * 230259 * 119450", "20 * 628318 * 1000000 > (460 : Nat) * 230259 * 119450"),
]


def _run_lean(path: Path) -> subprocess.CompletedProcess[str]:
    return subprocess.run(
        [LEAN_BIN, str(path)],
        capture_output=True,
        text=True,
        timeout=60,
        check=False,
    )


def run_w5b() -> dict[str, Any]:
    ver_proc = subprocess.run([LEAN_BIN, "--version"], capture_output=True, text=True, timeout=15, check=True)
    lean_version = ver_proc.stdout.strip()

    src = LEAN_FILE.read_text(encoding="utf-8")
    src_sha = hashlib.sha256(src.encode("utf-8")).hexdigest()

    # 1. Static source hygiene checks (Pure-Init, zero sorry/admit/axiom/native_decide/import)
    banned_patterns = {
        "import": re.compile(r"^\s*import\b", re.MULTILINE),
        "sorry": re.compile(r"\bsorry\b"),
        "admit": re.compile(r"\badmit\b"),
        "axiom": re.compile(r"^\s*axiom\b", re.MULTILINE),
        "native_decide": re.compile(r"\bnative_decide\b"),
        "implemented_by": re.compile(r"\bimplemented_by\b"),
        "extern": re.compile(r"@\[extern\b"),
    }
    hygiene_violations = [name for name, pat in banned_patterns.items() if pat.search(src)]
    if hygiene_violations:
        raise AssertionError(f"Lean source hygiene violations: {hygiene_violations}")

    # Extract namespace and all theorem names
    ns_match = re.search(r"^\s*namespace\s+([A-Za-z0-9_.]+)", src, re.MULTILINE)
    ns_prefix = f"{ns_match.group(1)}." if ns_match else ""
    theorems = re.findall(r"^\s*theorem\s+([A-Za-z0-9_]+)\b", src, re.MULTILINE)
    if len(theorems) < 20:
        raise AssertionError(f"Expected >= 20 theorems, found {len(theorems)}")

    # 2. Direct compilation check (must succeed with rc == 0 and zero warnings/errors)
    comp = _run_lean(LEAN_FILE)
    if comp.returncode != 0 or comp.stdout.strip() or comp.stderr.strip():
        raise RuntimeError(
            f"Lean check failed rc={comp.returncode}\nSTDOUT:\n{comp.stdout}\nSTDERR:\n{comp.stderr}"
        )

    # 3. Exhaustive #print axioms audit for EVERY theorem
    with tempfile.TemporaryDirectory() as td:
        ax_path = Path(td) / "B9CertAxioms.lean"
        print_lines = "\n".join(f"#print axioms {ns_prefix}{t}" for t in theorems)
        ax_path.write_text(src + "\n\n" + print_lines + "\n", encoding="utf-8")
        ax_proc = _run_lean(ax_path)
        if ax_proc.returncode != 0:
            raise RuntimeError(f"Axiom print failed:\n{ax_proc.stdout}\n{ax_proc.stderr}")
        ax_out = ax_proc.stdout
        axiom_map: dict[str, list[str]] = {}
        forbidden_axioms_found: list[str] = []
        for t in theorems:
            full_t = f"{ns_prefix}{t}"
            m_none = re.search(rf"'{re.escape(full_t)}' does not depend on any axioms", ax_out)
            m_dep = re.search(rf"'{re.escape(full_t)}' depends on axioms: \[([^\]]*)\]", ax_out)
            if m_none:
                axs: list[str] = []
            elif m_dep:
                axs = [a.strip() for a in m_dep.group(1).split(",") if a.strip()]
            else:
                raise RuntimeError(f"Could not parse axioms for {full_t} in:\n{ax_out}")
            axiom_map[t] = axs
            for a in axs:
                if a in ("Classical.choice", "sorryAx", "Lean.ofReduceBool", "Lean.trustCompiler"):
                    forbidden_axioms_found.append(f"{t}:{a}")

        if forbidden_axioms_found:
            raise AssertionError(f"Forbidden Lean axioms detected: {forbidden_axioms_found}")

        # 4. Live 12-mutant kill harness
        mutant_results = []
        killed = 0
        for mid, old, new in MUTATIONS:
            if old not in src:
                raise ValueError(f"Mutant {mid} target snippet not found in B9Cert.lean: {old!r}")
            mut_src = src.replace(old, new, 1)
            mut_path = Path(td) / f"{mid}.lean"
            mut_path.write_text(mut_src, encoding="utf-8")
            m_proc = _run_lean(mut_path)
            is_killed = m_proc.returncode != 0
            if is_killed:
                killed += 1
            mutant_results.append({
                "mutant_id": mid,
                "killed": is_killed,
                "returncode": m_proc.returncode,
            })

    if killed != len(MUTATIONS):
        raise AssertionError(f"Not all mutants killed: {killed}/{len(MUTATIONS)}")

    all_zero_axioms = all(len(v) == 0 for v in axiom_map.values())
    uses_classical = any("Classical.choice" in v for v in axiom_map.values())

    result: dict[str, Any] = {
        "schema_version": "wave25_b9_w5b_lean_status_v1",
        "lean_version": lean_version,
        "lean_file": "lean/B9Cert.lean",
        "lean_file_sha256": src_sha,
        "pure_init_zero_imports": True,
        "hygiene_violations": hygiene_violations,
        "compile_returncode": comp.returncode,
        "compile_zero_warnings": True,
        "theorem_count": len(theorems),
        "theorems": theorems,
        "axiom_map": axiom_map,
        "all_theorems_zero_axioms": all_zero_axioms,
        "uses_classical_choice": uses_classical,
        "mutants_total": len(MUTATIONS),
        "mutants_killed": killed,
        "mutant_results": mutant_results,
        "w5b_lean_pure_init_pass": (
            comp.returncode == 0
            and not hygiene_violations
            and not uses_classical
            and len(theorems) >= 20
            and killed == len(MUTATIONS)
        ),
    }

    out_path = LANE_DIR / "results/w5b_lean_status.json"
    sha = strict_dump_json(out_path, result)
    print(
        f"[W5b] Wrote {out_path.name} sha256={sha[:16]}... thms={len(theorems)} "
        f"zero_axioms={all_zero_axioms} classical={uses_classical} mutants={killed}/{len(MUTATIONS)}"
    )
    return result


if __name__ == "__main__":
    run_w5b()
