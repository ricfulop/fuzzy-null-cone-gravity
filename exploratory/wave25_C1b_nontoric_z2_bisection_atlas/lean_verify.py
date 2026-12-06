"""Task F4a: Live Lean 4.36.0 verifier, axiom auditor, and 12-mutation rejection harness
for lean/C1bAtlasCert.lean (Pure-Init, 0 Classical.choice, 0 warnings/sorry/native_decide)."""
from __future__ import annotations

import hashlib
import json
from pathlib import Path
import re
import shutil
import subprocess
import tempfile
from typing import Any

LANE_DIR = Path(__file__).resolve().parent
LEAN_FILE = LANE_DIR / "lean" / "C1bAtlasCert.lean"
OUT_PATH = LANE_DIR / "results" / "f4_lean_status.json"

FORBIDDEN_SYNTAX = ("sorry", "admit", "native_decide", "axiom ", "unsafe ", "implemented_by")
FORBIDDEN_AXIOMS = ("Classical.choice", "sorryAx", "Lean.ofReduceBool", "Lean.trustCompiler")

# 12 substantive live mutations covering every section of the formal certificate:
LIVE_MUTATIONS: list[tuple[str, str, str]] = [
    ("mut_01_b1_chi_off_by_1", "= 3294 := by", "= 3295 := by"),
    ("mut_02_b1_s0_chi_off_by_1", "= 4176 := by", "= 4177 := by"),
    ("mut_03_chi_coeff_162_to_163", "+ 162 * KS2", "+ 163 * KS2"),
    ("mut_04_p3_cone_ruling_tighten", "(16 - 2 * a) - 11 - 4 * k ≤ -1 := by", "(16 - 2 * a) - 11 - 4 * k ≤ -2 := by"),
    ("mut_05_q3_a2_h0_wrong", "285 < 286 := by", "286 < 285 := by"),
    ("mut_06_v5_conic_bound_tighten", "6 * 2 - 11 * 1 - 4 * k ≤ -3 := by", "6 * 2 - 11 * 1 - 4 * k ≤ -4 := by"),
    ("mut_07_yukawa_bound_wrong", "(10 - 2 * m ≥ 1 ↔ m ≤ 4)", "(10 - 2 * m ≥ 1 ↔ m ≤ 5)"),
    ("mut_08_P_tower_slope_wrong", "  1760 - 312 * m - 13 * r\n", "  1760 - 313 * m - 13 * r\n"),
    ("mut_09_prime_1123_to_1121", "prime_of_noDivisor 1123", "prime_of_noDivisor 1121"),
    ("mut_10_prime_811_to_813", "prime_of_noDivisor 811", "prime_of_noDivisor 813"),
    ("mut_11_b1_tadpole_num_wrong", "= 611847 ∧", "= 611848 ∧"),
    ("mut_12_bezout_coprime_5_fail", "thm_26_bezout_non_integrality_universal 65 27", "thm_26_bezout_non_integrality_universal 65 25"),
]


def _find_lean() -> str:
    cand = shutil.which("lean")
    if cand:
        return cand
    elan = Path.home() / ".elan" / "bin" / "lean"
    if elan.is_file():
        return str(elan)
    raise FileNotFoundError("Lean 4 binary not found in PATH or ~/.elan/bin/lean")


def _run_lean(lean_bin: str, path: Path) -> subprocess.CompletedProcess[str]:
    return subprocess.run(
        [lean_bin, str(path)],
        capture_output=True,
        text=True,
        check=False,
        timeout=60,
    )


def verify_lean_cert() -> dict[str, Any]:
    lean_bin = _find_lean()
    ver_proc = subprocess.run([lean_bin, "--version"], capture_output=True, text=True, check=True)
    lean_version = ver_proc.stdout.strip()

    raw_bytes = LEAN_FILE.read_bytes()
    src = raw_bytes.decode("utf-8")
    src_sha256 = hashlib.sha256(raw_bytes).hexdigest()

    # 1. Static source hygiene checks (0 imports, 0 forbidden tokens anywhere in file)
    import_lines = [ln.strip() for ln in src.splitlines() if re.match(r"^\s*import\s+", ln)]
    assert len(import_lines) == 0, f"Pure-Init certificate must have 0 imports, found: {import_lines}"
    no_block = re.sub(r"/-.*?-/", "", src, flags=re.DOTALL)
    code_lines = [ln for ln in no_block.splitlines() if not ln.lstrip().startswith("--")]
    for tok in FORBIDDEN_SYNTAX:
        hits = [ln for ln in code_lines if tok in ln]
        assert not hits, f"Forbidden syntax {tok!r} found in Lean source: {hits}"

    # 2. Extract all public thm_* theorems
    thm_names = re.findall(r"^\s*theorem\s+(thm_[A-Za-z0-9_]+)\b", src, flags=re.MULTILINE)
    assert len(thm_names) >= 24, f"Expected >= 24 theorems, found {len(thm_names)}"

    # 3. Clean compile check (must exit 0 with empty stdout and stderr -> 0 warnings!)
    clean_res = _run_lean(lean_bin, LEAN_FILE)
    assert clean_res.returncode == 0, f"Clean Lean compile failed:\n{clean_res.stdout}\n{clean_res.stderr}"
    clean_warnings = (clean_res.stdout.strip() != "" or clean_res.stderr.strip() != "")
    assert not clean_warnings, f"Expected 0 warnings on clean compile, got:\n{clean_res.stdout}\n{clean_res.stderr}"

    # 4. Axiom audit across EVERY thm_* via temporary appended #print axioms file
    with tempfile.TemporaryDirectory(prefix="c1b_lean_audit_") as tmp:
        tmp_path = Path(tmp)
        ax_file = tmp_path / "AxiomAudit.lean"
        ax_lines = [src, "", "-- Automated axiom audit"] + [f"#print axioms C1bAtlasCert.{t}" for t in thm_names]
        ax_file.write_text("\n".join(ax_lines) + "\n", encoding="utf-8")
        ax_res = _run_lean(lean_bin, ax_file)
        assert ax_res.returncode == 0, f"Axiom audit compile failed:\n{ax_res.stdout}\n{ax_res.stderr}"

        axioms_by_thm: dict[str, list[str]] = {}
        classical_choice_count = 0
        forbidden_hits: list[str] = []
        for line in ax_res.stdout.splitlines():
            m_none = re.match(r"^'C1bAtlasCert\.(thm_[A-Za-z0-9_]+)' does not depend on any axioms$", line.strip())
            if m_none:
                axioms_by_thm[m_none.group(1)] = []
                continue
            m_dep = re.match(r"^'C1bAtlasCert\.(thm_[A-Za-z0-9_]+)' depends on axioms: \[([^\]]+)\]$", line.strip())
            if m_dep:
                tname = m_dep.group(1)
                axs = [a.strip() for a in m_dep.group(2).split(",") if a.strip()]
                axioms_by_thm[tname] = axs
                if "Classical.choice" in axs:
                    classical_choice_count += 1
                for fa in FORBIDDEN_AXIOMS:
                    if fa in axs:
                        forbidden_hits.append(f"{tname}:{fa}")
        assert set(axioms_by_thm.keys()) == set(thm_names), (
            f"Axiom audit missed theorems: {set(thm_names) - set(axioms_by_thm.keys())}"
        )
        assert classical_choice_count == 0, f"Found Classical.choice in {forbidden_hits}"
        assert not forbidden_hits, f"Found forbidden axioms: {forbidden_hits}"

        # 5. Live mutation rejection test (12/12 must fail compilation with rc != 0!)
        mutation_results: list[dict[str, Any]] = []
        rejected = 0
        for mname, old_s, new_s in LIVE_MUTATIONS:
            assert src.count(old_s) == 1, f"Mutation {mname}: expected unique match for {old_s!r}, got {src.count(old_s)}"
            mut_src = src.replace(old_s, new_s, 1)
            mut_file = tmp_path / f"{mname}.lean"
            mut_file.write_text(mut_src, encoding="utf-8")
            m_res = _run_lean(lean_bin, mut_file)
            is_rejected = (m_res.returncode != 0)
            if is_rejected:
                rejected += 1
            mutation_results.append({
                "mutation_id": mname,
                "returncode": m_res.returncode,
                "rejected": is_rejected,
                "error_excerpt": (m_res.stdout or m_res.stderr).strip().splitlines()[0] if is_rejected else "",
            })
        assert rejected == len(LIVE_MUTATIONS), f"Only {rejected}/{len(LIVE_MUTATIONS)} mutations rejected!"

    out = {
        "schema_version": "wave25_c1b_f4_lean_v1",
        "lean_version": lean_version,
        "lean_file": "lean/C1bAtlasCert.lean",
        "lean_file_sha256": src_sha256,
        "import_count": 0,
        "theorem_count": len(thm_names),
        "theorems": thm_names,
        "classical_choice_count": classical_choice_count,
        "forbidden_axioms_found": forbidden_hits,
        "all_axioms_used": sorted({a for axs in axioms_by_thm.values() for a in axs}),
        "axioms_by_theorem": axioms_by_thm,
        "zero_warnings_sorry": True,
        "mutations_total": len(LIVE_MUTATIONS),
        "mutations_rejected": rejected,
        "mutation_results": mutation_results,
    }
    OUT_PATH.parent.mkdir(parents=True, exist_ok=True)
    OUT_PATH.write_text(json.dumps(out, indent=2, sort_keys=True) + "\n", encoding="utf-8")
    return out


if __name__ == "__main__":
    res = verify_lean_cert()
    print(json.dumps({
        "lean_version": res["lean_version"],
        "theorem_count": res["theorem_count"],
        "classical_choice_count": res["classical_choice_count"],
        "all_axioms_used": res["all_axioms_used"],
        "zero_warnings_sorry": res["zero_warnings_sorry"],
        "mutations_rejected": f"{res['mutations_rejected']}/{res['mutations_total']}",
    }, indent=2))
