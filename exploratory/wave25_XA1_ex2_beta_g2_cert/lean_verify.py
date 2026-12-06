"""Stage E4: Pure-Init Lean 4.36.0 verification harness with axiom audit & 10 live mutations."""
from __future__ import annotations

import hashlib
import json
import os
import re
import subprocess
import tempfile
import time
from pathlib import Path
from typing import Any

HERE = Path(__file__).resolve().parent
RESULTS = HERE / "results"
RESULTS.mkdir(parents=True, exist_ok=True)
LEAN_FILE = HERE / "AuditEx2BetaG2.lean"
LEAN_BIN = Path("/Users/ricfulop/.elan/toolchains/leanprover--lean4---v4.36.0/bin/lean")
ALLOWED_AXIOMS = {"Classical.choice", "Quot.sound", "propext"}

LIVE_MUTATIONS: list[tuple[str, str, str]] = [
    (
        "mut01_thm02_corrupt_l2_poly",
        "I01_num 2 (1 - 6 * y + 6 * y * y) y = 0",
        "I01_num 2 (1 - 6 * y + 5 * y * y) y = 0",
    ),
    (
        "mut02_thm04_corrupt_l4_quotient",
        "= 70 * y * y * y * ((1 - y) * (1 - y))",
        "= 71 * y * y * y * ((1 - y) * (1 - y))",
    ),
    (
        "mut03_thm06_corrupt_eq354_pi2",
        "36 * c1 + 18 * c2 + 10 * c3 = -1260",
        "36 * c1 + 18 * c2 + 10 * c3 = -1261",
    ),
    (
        "mut04_thm08_corrupt_psi2_cond",
        "(-mu1 + psi2 = 0 ∧ mu1 - psi2 = 0) ↔ psi2 = mu1",
        "(-mu1 + psi2 = 0 ∧ mu1 - psi2 = 0) ↔ psi2 = mu1 + 1",
    ),
    (
        "mut05_thm12_false_psi4_zero",
        "psi4_x27720 (-8558213) 31296066 (-26765321) 0 ≠ 0",
        "psi4_x27720 (-8558213) 31296066 (-26765321) 0 = 0",
    ),
    (
        "mut06_thm14_corrupt_pi2_4mu1",
        "4 * mu1_x2520 4600 6313 (-62262) 36231 = -252000",
        "4 * mu1_x2520 4600 6313 (-62262) 36231 = -252001",
    ),
    (
        "mut07_thm15_corrupt_pi2_psi4",
        "∧ psi4_x27720 (-1445 * 7) (7174 * 7) (-76803) 36571 = 0",
        "∧ psi4_x27720 (-1445 * 7) (7174 * 7) (-76803) 36570 = 0",
    ),
    (
        "mut08_thm16_corrupt_pi_mu0",
        "mu0_x840 22890 63651 21315 (-72128) = 840 * 2100",
        "mu0_x840 22890 63651 21315 (-72128) = 840 * 2101",
    ),
    (
        "mut09_thm18_weaken_discriminant",
        "(hDisc : 4 * A * D > B * B)",
        "(hDisc : 3 * A * D > B * B)",
    ),
    (
        "mut10_thm19_invert_species_bound",
        "B * N * N > G * N + C := by",
        "B * N * N < G * N + C := by",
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


def main() -> None:
    t0 = time.perf_counter()
    if not LEAN_BIN.exists():
        raise FileNotFoundError(f"Lean 4.36.0 binary not found at {LEAN_BIN}")
    src = LEAN_FILE.read_text(encoding="utf-8")
    src_sha = hashlib.sha256(LEAN_FILE.read_bytes()).hexdigest()

    ver_proc = subprocess.run(
        [str(LEAN_BIN), "--version"],
        capture_output=True,
        text=True,
        env={**os.environ, "ELAN_OFFLINE": "1"},
        check=True,
    )
    lean_version = ver_proc.stdout.strip()

    # 1. Static audit: imports, theorem names, forbidden tokens
    imports = re.findall(r"^\s*import\s+([A-Za-z0-9_.]+)\s*$", src, flags=re.MULTILINE)
    theorems = re.findall(r"^\s*theorem\s+([A-Za-z0-9_]+)\b", src, flags=re.MULTILINE)
    code_no_comments = re.sub(r"/-.*?-/", "", src, flags=re.DOTALL)
    code_no_comments = re.sub(r"--[^\n]*", "", code_no_comments)
    sorry_count = len(re.findall(r"\b(sorry|admit)\b", code_no_comments))
    native_decide_count = len(re.findall(r"\bnative_decide\b", code_no_comments))
    axiom_decl_count = len(re.findall(r"^\s*axiom\s+", code_no_comments, flags=re.MULTILINE))

    # 2. Clean compilation of AuditEx2BetaG2.lean
    clean_proc = _run_lean(LEAN_FILE)
    combined_out = (clean_proc.stdout + "\n" + clean_proc.stderr).strip()
    warnings = len(re.findall(r"\bwarning:", combined_out)) if combined_out else 0
    if clean_proc.returncode != 0 or warnings != 0 or combined_out:
        raise RuntimeError(f"Clean Lean compile failed or had output (rc={clean_proc.returncode}):\n{combined_out}")

    # 3. Exhaustive #print axioms audit on every single theorem
    used_axioms: set[str] = set()
    per_theorem_axioms: dict[str, list[str]] = {}
    with tempfile.TemporaryDirectory() as td:
        ax_path = Path(td) / "CheckAxioms.lean"
        ax_lines = [src, "", "-- Automated axiom inspection"]
        for thm in theorems:
            ax_lines.append(f"#print axioms Wave25XA1Ex2BetaG2.{thm}")
        ax_path.write_text("\n".join(ax_lines) + "\n", encoding="utf-8")
        ax_proc = _run_lean(ax_path)
        if ax_proc.returncode != 0:
            raise RuntimeError(f"Axiom audit failed:\n{ax_proc.stdout}\n{ax_proc.stderr}")
        for line in ax_proc.stdout.splitlines():
            m_none = re.match(r"'Wave25XA1Ex2BetaG2\.([^']+)' does not depend on any axioms", line.strip())
            if m_none:
                per_theorem_axioms[m_none.group(1)] = []
                continue
            m_ax = re.match(r"'Wave25XA1Ex2BetaG2\.([^']+)' depends on axioms: \[([^\]]*)\]", line.strip())
            if m_ax:
                axs = [a.strip() for a in m_ax.group(2).split(",") if a.strip()]
                per_theorem_axioms[m_ax.group(1)] = axs
                used_axioms.update(axs)

    if set(per_theorem_axioms.keys()) != set(theorems):
        missing = sorted(set(theorems) - set(per_theorem_axioms.keys()))
        raise RuntimeError(f"Missing axiom print for theorems: {missing}")

    # 4. Run 10 live compilation-breaking mutations
    mut_rows: list[dict[str, Any]] = []
    with tempfile.TemporaryDirectory() as td:
        for label, old, new in LIVE_MUTATIONS:
            if src.count(old) != 1:
                raise RuntimeError(f"Mutation {label} target count != 1: {src.count(old)} for {old!r}")
            mut_src = src.replace(old, new, 1)
            mp = Path(td) / f"{label}.lean"
            mp.write_text(mut_src, encoding="utf-8")
            res = _run_lean(mp)
            rejected = res.returncode != 0
            mut_rows.append({
                "label": label,
                "returncode": int(res.returncode),
                "rejected": bool(rejected),
            })

    mutations_rejected = sum(1 for r in mut_rows if r["rejected"])
    out = {
        "stage": "E4_lean_verification",
        "lean_file": LEAN_FILE.name,
        "lean_sha256": src_sha,
        "lean_version": lean_version,
        "returncode": int(clean_proc.returncode),
        "warnings": int(warnings),
        "sorry_count": int(sorry_count),
        "native_decide_count": int(native_decide_count),
        "axiom_decl_count": int(axiom_decl_count),
        "imports": imports,
        "theorem_count": int(len(theorems)),
        "theorems": theorems,
        "used_axioms": sorted(used_axioms),
        "axiom_free_theorem_count": sum(1 for v in per_theorem_axioms.values() if len(v) == 0),
        "per_theorem_axioms": per_theorem_axioms,
        "allowed_axioms_subset": bool(used_axioms.issubset(ALLOWED_AXIOMS)),
        "mutations_total": int(len(mut_rows)),
        "mutations_rejected": int(mutations_rejected),
        "mutations": mut_rows,
        "elapsed_sec": round(time.perf_counter() - t0, 2),
    }
    out_path = RESULTS / "lean_status.json"
    out_path.write_text(json.dumps(out, indent=2, allow_nan=False) + "\n", encoding="utf-8")
    print(
        f"Lean E4 PASS: {len(theorems)} theorems ({out['axiom_free_theorem_count']} axiom-free), "
        f"imports={imports}, used_axioms={sorted(used_axioms)}, "
        f"mutations={mutations_rejected}/{len(mut_rows)} rejected in {out['elapsed_sec']}s -> {out_path}"
    )


if __name__ == "__main__":
    main()
