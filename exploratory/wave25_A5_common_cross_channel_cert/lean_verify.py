"""C5: Pure-Init Lean 4.36.0 Verification & Live Mutation Battery for Wave 25 A5.

Compiles `lean/CommonCrossChannel.lean` with Lean 4.36.0 (`ELAN_OFFLINE=1`), verifies:
  - exit code 0, 0 warnings, 0 sorry/admit, 0 native_decide
  - >= 26 public theorems, every theorem has a matching `#print axioms` output
  - all axioms in {propext, Classical.choice, Quot.sound}
  - 8/8 live failing kernel mutations rejected by Lean 4.36.0 (0 escaped)
Writes `results/c5_lean_status.json` and grades via `verdict_guarded.grade_c5_guarded`.
"""
from __future__ import annotations

import hashlib
import os
from pathlib import Path
import re
import shutil
import subprocess
import sys
import tempfile

HERE = Path(__file__).resolve().parent
if str(HERE) not in sys.path:
    sys.path.insert(0, str(HERE))

import verdict_guarded as vg


def _resolve_lean_bin() -> Path:
    if "LEAN_BIN" in os.environ:
        return Path(os.environ["LEAN_BIN"])
    default_elan = Path.home() / ".elan" / "toolchains" / "leanprover--lean4---v4.36.0" / "bin" / "lean"
    if default_elan.is_file():
        return default_elan
    found = shutil.which("lean")
    return Path(found) if found else default_elan


LEAN_BIN = _resolve_lean_bin()
LEAN_FILE = HERE / "lean" / "CommonCrossChannel.lean"
RESULTS_DIR = HERE / "results"
ALLOWED_AXIOMS = {"propext", "Classical.choice", "Quot.sound"}

# 9 substantive live mutations that MUST fail Lean type-checking!
LIVE_MUTATIONS: list[tuple[str, str, str]] = [
    (
        "mut01_pumice_1702_false_psd_claim",
        "Msep.det = -95 ∧ ¬ Msep.isPSD",
        "Msep.det = -95 ∧ Msep.isPSD",
    ),
    (
        "mut02_pumice_2819_false_3x3_pos_det",
        "det3 = -98 ∧ det3 < 0",
        "det3 = -98 ∧ 0 < det3",
    ),
    (
        "mut03_scalar_cs_ratio_wrong",
        "162 * (M.a * M.d) = 175 * (M.b * M.b)",
        "163 * (M.a * M.d) = 175 * (M.b * M.b)",
    ),
    (
        "mut04_dirac_cs_ratio_wrong",
        "14283 * (M.a * M.d) = 16660 * (M.b * M.b)",
        "14284 * (M.a * M.d) = 16660 * (M.b * M.b)",
    ),
    (
        "mut05_w_boson_cs_ratio_wrong",
        "111556 * (M.a * M.d) = 164045 * (M.b * M.b)",
        "111557 * (M.a * M.d) = 164045 * (M.b * M.b)",
    ),
    (
        "mut06_flip_kernel_crossing_even_false",
        "(2 * s + t) + (2 * u + t) = 0",
        "(2 * s + t) - (2 * u + t) = 0",
    ),
    (
        "mut07_coord_factor_lumen_exceeds_vertex",
        "f_bind = f_l ∧ 0 < f_bind ∧ f_bind < f_v",
        "f_bind = f_v ∧ 0 < f_bind ∧ f_v < f_l",
    ),
    (
        "mut08_erratum60_forge_full_pass_true",
        "link1FullPassGrantedOf g = false",
        "link1FullPassGrantedOf g = true",
    ),
    (
        "mut09_pumice_3185_false_J0_4_positive",
        "s8_num = -39407 ∧ s8_num < 0",
        "s8_num = -39407 ∧ 0 < s8_num",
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


def run_c5() -> dict:
    src = LEAN_FILE.read_text(encoding="utf-8")
    lean_sha = hashlib.sha256(src.encode("utf-8")).hexdigest()

    # Strip line/block comments before scanning for sorry/admit/native_decide/theorem count
    no_block = re.sub(r"/-.*?-/", "", src, flags=re.S)
    no_comments = re.sub(r"--[^\n]*", "", no_block)

    sorry_hits = len(re.findall(r"\b(?:sorry|admit)\b", no_comments))
    native_decide_hits = len(re.findall(r"\bnative_decide\b", no_comments))
    pub_theorems = re.findall(r"(?m)^theorem\s+(thm\d+_[A-Za-z0-9_]+)\b", no_comments)

    proc = _run_lean(LEAN_FILE)
    combined = proc.stdout + "\n" + proc.stderr
    warnings = len(re.findall(r"(?m)^.*:\d+:\d+:\s*warning:", combined))

    # Parse `#print axioms` lines
    axioms_by_thm: dict[str, list[str]] = {}
    all_axioms: set[str] = set()
    axiom_free_count = 0
    for line in proc.stdout.splitlines():
        m_dep = re.match(r"^'Wave25A5\.([^']+)' depends on axioms: \[([^\]]*)\]$", line.strip())
        m_none = re.match(r"^'Wave25A5\.([^']+)' does not depend on any axioms$", line.strip())
        if m_dep:
            ax = [x.strip() for x in m_dep.group(2).split(",") if x.strip()]
            axioms_by_thm[m_dep.group(1)] = ax
            all_axioms.update(ax)
        elif m_none:
            axioms_by_thm[m_none.group(1)] = []
            axiom_free_count += 1

    # Verify every public theorem was checked by `#print axioms`
    missing_axiom_prints = sorted(set(pub_theorems) - set(axioms_by_thm.keys()))
    assert not missing_axiom_prints, f"Missing #print axioms for: {missing_axiom_prints}"
    assert proc.returncode == 0, f"Lean compile failed:\n{combined}"
    assert warnings == 0, f"Lean warnings detected:\n{combined}"
    assert sorry_hits == 0 and native_decide_hits == 0
    assert all_axioms.issubset(ALLOWED_AXIOMS), f"Disallowed axioms: {all_axioms - ALLOWED_AXIOMS}"

    # Run all 8 live mutations in temporary files
    mut_results = []
    killed = 0
    escaped = 0
    with tempfile.TemporaryDirectory(prefix="a5_lean_mut_") as tmpdir:
        for mid, old, new in LIVE_MUTATIONS:
            assert old in src, f"Mutation target not found for {mid}: {old!r}"
            mut_src = src.replace(old, new, 1)
            mut_path = Path(tmpdir) / f"{mid}.lean"
            mut_path.write_text(mut_src, encoding="utf-8")
            mproc = _run_lean(mut_path)
            is_killed = mproc.returncode != 0
            if is_killed:
                killed += 1
            else:
                escaped += 1
            mut_results.append({
                "id": mid,
                "returncode": mproc.returncode,
                "killed": is_killed,
            })

    assert escaped == 0 and killed == len(LIVE_MUTATIONS)

    ver_proc = subprocess.run([str(LEAN_BIN), "--version"], capture_output=True, text=True, check=True)
    lean_version = ver_proc.stdout.strip().splitlines()[0]

    out = {
        "schema_version": "wave25-a5-c5-lean-v1",
        "gate": "C5",
        "lean_file": "lean/CommonCrossChannel.lean",
        "lean_file_sha256": lean_sha,
        "lean_version": lean_version,
        "compiled_ok": proc.returncode == 0,
        "warnings": warnings,
        "sorry_count": sorry_hits,
        "native_decide_count": native_decide_hits,
        "theorem_count": len(pub_theorems),
        "axiom_free_theorem_count": axiom_free_count,
        "axioms_used": sorted(all_axioms),
        "live_mutations_killed": killed,
        "live_mutations_escaped": escaped,
        "live_mutations_total": len(LIVE_MUTATIONS),
        "pumice_counterexample_formalized": (
            "thm05_pumice_1702_separate_weights_counterexample" in axioms_by_thm
            and "thm06_pumice_2819_3x3_pairwise_insufficient" in axioms_by_thm
        ),
        "single_weight_psd_cone_formalized": (
            "thm03_psd2_cone_additivity" in axioms_by_thm
            and "thm04_single_common_weight_two_node_psd" in axioms_by_thm
        ),
        "theorems": pub_theorems,
        "mutations": mut_results,
    }
    out["guarded_grade"] = vg.grade_c5_guarded(out)
    return out


def main() -> int:
    RESULTS_DIR.mkdir(parents=True, exist_ok=True)
    res = run_c5()
    out_path = RESULTS_DIR / "c5_lean_status.json"
    out_path.write_text(vg.dumps_json_strict(res, indent=2, sort_keys=True), encoding="utf-8")
    print(f"C5 grade = {res['guarded_grade']['grade']} | {res['guarded_grade']['reason']}")
    print(f"  theorems={res['theorem_count']} (axiom-free={res['axiom_free_theorem_count']}), "
          f"axioms={res['axioms_used']}, warnings={res['warnings']}, mutations={res['live_mutations_killed']}/{res['live_mutations_total']}")
    print(f"Wrote {out_path} ({out_path.stat().st_size} bytes)")
    return 0 if res["guarded_grade"]["grade"] == "CERTIFIED" else 1


if __name__ == "__main__":
    raise SystemExit(main())
