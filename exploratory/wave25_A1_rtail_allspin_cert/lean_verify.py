"""Wave 25 A1-Rtail-AllSpin T5: Pure-Init Lean 4.36.0 compiler, axiom audit, and 6-mutation live harness."""
from __future__ import annotations

import hashlib
import json
import os
from pathlib import Path
import re
import subprocess
import tempfile

HERE = Path(__file__).resolve().parent
LEAN_FILE = HERE / "lean" / "RtailAllSpin.lean"
RESULTS_DIR = HERE / "results"
LEAN_BIN = Path("/Users/ricfulop/.elan/toolchains/leanprover--lean4---v4.36.0/bin/lean")
ALLOWED_AXIOMS = {"propext", "Classical.choice", "Quot.sound"}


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


def _extract_theorems(src: str) -> list[str]:
    return re.findall(r"^\s*theorem\s+([A-Za-z0-9_]+)\b", src, flags=re.MULTILINE)


def run_t5() -> dict:
    assert LEAN_BIN.exists(), f"Lean 4.36.0 binary missing: {LEAN_BIN}"
    src = LEAN_FILE.read_text(encoding="utf-8")
    lean_sha = hashlib.sha256(src.encode("utf-8")).hexdigest()
    theorems = _extract_theorems(src)

    # Static banned-proof-escape scans (strip comments first for accurate count)
    no_line_comments = re.sub(r"--[^\n]*", "", src)
    no_comments = re.sub(r"/-.*?-/", "", no_line_comments, flags=re.DOTALL)
    sorry_count = len(re.findall(r"\bsorry\b", no_comments)) + len(re.findall(r"\badmit\b", no_comments))
    native_decide_count = len(re.findall(r"\bnative_decide\b", no_comments))

    # 1. Compile clean Lean file directly
    res_clean = _run_lean(LEAN_FILE)
    compiled_ok = res_clean.returncode == 0
    combined_out = (res_clean.stdout + "\n" + res_clean.stderr).strip()
    warnings = len(re.findall(r"\bwarning:", combined_out, flags=re.IGNORECASE))

    # 2. Extract exact axioms for EVERY theorem via `#print axioms` in an ephemeral temp file
    axioms_used: set[str] = set()
    per_theorem_axioms: dict[str, list[str]] = {}
    if compiled_ok:
        probe_lines = [src, "", "-- Axiom audit probe"]
        for thm in theorems:
            probe_lines.append(f"#print axioms Wave25A1RtailAllSpin.{thm}")
        with tempfile.TemporaryDirectory() as td:
            probe_path = Path(td) / "probe_axioms.lean"
            probe_path.write_text("\n".join(probe_lines) + "\n", encoding="utf-8")
            res_ax = _run_lean(probe_path)
            assert res_ax.returncode == 0, f"Axiom probe failed: {res_ax.stdout}\n{res_ax.stderr}"
            for m_dep in re.finditer(
                r"'Wave25A1RtailAllSpin\.([A-Za-z0-9_]+)' depends on axioms: \[([^\]]*)\]",
                res_ax.stdout,
                flags=re.DOTALL,
            ):
                ax_list = [a.strip() for a in m_dep.group(2).split(",") if a.strip()]
                per_theorem_axioms[m_dep.group(1)] = ax_list
                axioms_used.update(ax_list)
            for m_none in re.finditer(
                r"'Wave25A1RtailAllSpin\.([A-Za-z0-9_]+)' does not depend on any axioms",
                res_ax.stdout,
            ):
                per_theorem_axioms[m_none.group(1)] = []
        assert len(per_theorem_axioms) == len(theorems), (
            f"Axiom probe matched {len(per_theorem_axioms)}/{len(theorems)} theorems"
        )

    # 3. 7 live kernel mutations (each MUST fail Lean 4.36.0 type-checking with non-zero exit!)
    mutations = [
        (
            "mut1_mu_j_wrong_sign_bound",
            "theorem mu_j_num_neg_for_all_j_ge_2 (j p q : Int) (hj : j ≥ 2) (hq : q > 0) (hc : p ≤ 84 * q) :\n    muNum j p q < 0 := by",
            "theorem mu_j_num_neg_for_all_j_ge_2 (j p q : Int) (hj : j ≥ 2) (hq : q > 0) (hc : p ≤ 85 * q) :\n    muNum j p q < 0 := by",
        ),
        (
            "mut2_mu_2_wrong_fraction",
            "(-muNum 2 2801 100) * 277200 = 9799 * (100 * muDen 2)",
            "(-muNum 2 2801 100) * 277200 = 9798 * (100 * muDen 2)",
        ),
        (
            "mut3_ig2_5term_wrong_weight",
            "def c5Num0 (l : Int) : Int := 6 * (l - 1) * (l + 2) * (2 * l + 1)",
            "def c5Num0 (l : Int) : Int := 5 * (l - 1) * (l + 2) * (2 * l + 1)",
        ),
        (
            "mut4_bessel_3ibp_wrong_coeff",
            "bessel3IbpCoeff 4 = -9",
            "bessel3IbpCoeff 4 = -8",
        ),
        (
            "mut5_md_square_bound_violated",
            "theorem md_monotone_elementary_square_bound (a b : Int) (ha : a > 0) (hb : b > 0) (hub : 5 * a ≤ b) :",
            "theorem md_monotone_elementary_square_bound (a b : Int) (ha : a > 0) (hb : b > 0) (hub : 3 * a ≤ b) :",
        ),
        (
            "mut6_am_gm_too_strong",
            "(a * t * t + d) * (a * t * t + d) ≥ 4 * a * d * t * t",
            "(a * t * t + d) * (a * t * t + d) ≥ 5 * a * d * t * t",
        ),
        (
            "mut7_verdict_drop_obstructed_precedence",
            "if gs.any (· == GateGrade.obstructed) then\n    ⟨.obstructed, .fail, .link1Conditional⟩\n  else if gs.any (· == GateGrade.incomplete) then\n    ⟨.incomplete, .openStatus, .link1Conditional⟩",
            "if gs.any (· == GateGrade.incomplete) then\n    ⟨.incomplete, .openStatus, .link1Conditional⟩\n  else if gs.any (· == GateGrade.obstructed) then\n    ⟨.obstructed, .fail, .link1Conditional⟩",
        ),
    ]

    mutation_results = []
    killed = 0
    escaped = 0
    with tempfile.TemporaryDirectory() as td:
        for name, target, replacement in mutations:
            assert target in src, f"Mutation target not found for {name}"
            mut_src = src.replace(target, replacement, 1)
            mut_path = Path(td) / f"{name}.lean"
            mut_path.write_text(mut_src, encoding="utf-8")
            r_mut = _run_lean(mut_path)
            is_killed = r_mut.returncode != 0
            if is_killed:
                killed += 1
            else:
                escaped += 1
            mutation_results.append({"name": name, "killed": is_killed, "exit_code": r_mut.returncode})

    result = {
        "schema": "wave25-a1-rtail-t5/v1",
        "lean_version": "4.36.0",
        "lean_file": "lean/RtailAllSpin.lean",
        "lean_file_sha256": lean_sha,
        "compiled_ok": compiled_ok,
        "warnings": warnings,
        "sorry_count": sorry_count,
        "native_decide_count": native_decide_count,
        "theorem_count": len(theorems),
        "theorems": theorems,
        "axioms_used": sorted(axioms_used),
        "axioms_subset_allowed": axioms_used.issubset(ALLOWED_AXIOMS),
        "axiom_free_theorem_count": sum(1 for v in per_theorem_axioms.values() if not v),
        "live_mutations_total": len(mutations),
        "live_mutations_killed": killed,
        "live_mutations_escaped": escaped,
        "mutation_results": mutation_results,
    }
    if not compiled_ok:
        result["compiler_error"] = combined_out
    RESULTS_DIR.mkdir(parents=True, exist_ok=True)
    (RESULTS_DIR / "t5_lean_status.json").write_text(
        json.dumps(result, indent=2, sort_keys=True, allow_nan=False) + "\n", encoding="utf-8"
    )
    return result


if __name__ == "__main__":
    res = run_t5()
    print(
        f"T5 LEAN 4.36.0: compiled_ok={res['compiled_ok']} warnings={res['warnings']} "
        f"theorems={res['theorem_count']} axiom_free={res['axiom_free_theorem_count']} "
        f"axioms={res['axioms_used']} mutations={res['live_mutations_killed']}/{res['live_mutations_total']} killed"
    )
    if not res["compiled_ok"]:
        print(res.get("compiler_error", ""))
        raise SystemExit(1)
