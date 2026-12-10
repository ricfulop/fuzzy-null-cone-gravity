"""Compile the Track 10 Lean certificate and kill every live semantic mutation.

Writes results/parts/lean.json with the eight pre-registered I_lean_* measurements.
Lean is located through the LEAN environment variable, then PATH, then the elan
toolchain directory under the home folder; only a 4.36.0 binary is accepted.
"""
from __future__ import annotations

from concurrent.futures import ThreadPoolExecutor
import json
import os
from pathlib import Path
import re
import shutil
import subprocess
import tempfile

LANE = Path(__file__).resolve().parent
SOURCE = LANE / "lean" / "Audit.lean"
OUT = LANE / "results" / "parts" / "lean.json"
BASELINE = "13da79c2f7c572b31acecbc4225a4e1188e9d71d"
VERSION = "4.36.0"
STANDARD_AXIOMS = {"propext", "Classical.choice", "Quot.sound"}
TOOLCHAIN = "leanprover--lean4---v4.36.0"

# (id, target theorem, before, after): each changes one numeral, comparison or case so
# that the stated theorem becomes false; each `before` must occur exactly once.
MUTATIONS = [
    ("m01_sm_b1", "oneLoop_SM",
     "bvec Phase.SM = (1476, -38, -84)", "bvec Phase.SM = (1477, -38, -84)"),
    ("m02_phi1_b2", "oneLoop_SM_S_Phi1",
     "bvec Phase.SM_S_Phi1 = (1512, -36, -84)", "bvec Phase.SM_S_Phi1 = (1512, -38, -84)"),
    ("m03_2d_b3", "oneLoop_SM_S_2D",
     "bvec Phase.SM_S_2D = (1668, -38, -68)", "bvec Phase.SM_S_2D = (1668, -38, -84)"),
    ("m04_full_uv_b2_sign", "oneLoop_FULL_UV",
     "bvec Phase.FULL_UV = (1836, 14, -36)", "bvec Phase.FULL_UV = (1836, -14, -36)"),
    ("m05_vld_hypercharge", "oneLoop_SM_S_2D",
     "def twoD : Fld := weyl 3 1 (-2) 4", "def twoD : Fld := weyl 3 1 (-4) 4"),
    ("m06_phi2_b1", "oneLoop_SM_S_2D_Phi1_Phi2",
     "bvec Phase.SM_S_2D_Phi1_Phi2 = (1740, -34, -68)",
     "bvec Phase.SM_S_2D_Phi1_Phi2 = (1704, -34, -68)"),
    ("m07_sm_b11", "twoLoop_SM",
     "[[28656, 19440, 63360]", "[[28657, 19440, 63360]"),
    ("m08_full_uv_b22", "twoLoop_FULL_UV",
     "[12240, 426000, 201600]", "[12240, 42600, 201600]"),
    ("m09_sm_b33", "twoLoop_SM",
     "[7920, 32400, -187200]", "[7920, 32400, -187201]"),
    ("m10_threshold_phi1_d", "thresholdOrdering",
     "(200000000 : Nat) < 229400000", "(200000000 : Nat) > 229400000"),
    ("m11_threshold_q_pq", "thresholdOrdering",
     "(2753000000 : Nat) < 85000000000", "(2753000000 : Nat) > 85000000000"),
    ("m12_frag_factor", "fragEnergyMargin",
     "(88 : Nat) * 20000 ^ 4 < 61382 ^ 4", "(89 : Nat) * 20000 ^ 4 < 61382 ^ 4"),
    ("m13_monotone_direction", "dNeff_monotone",
     "(hg : g0 ≤ g)", "(hg : g ≤ g0)"),
    ("m14_transfer_direction", "dNeff_bound_transfer",
     "(hle : g0 ≤ g)", "(hle : g ≤ g0)"),
    ("m15_neff_cap_017", "dNeff_lt_017",
     "< 17 ^ 3 * (4 * 10675) ^ 4 := by decide", "< 14 ^ 3 * (4 * 10675) ^ 4 := by decide"),
    ("m16_neff_cap_028", "dNeff_lt_028",
     "< 28 ^ 3 * (4 * 10675) ^ 4 := by decide", "< 14 ^ 3 * (4 * 10675) ^ 4 := by decide"),
    ("m17_neff_bracket_10775", "dNeff_brackets",
     "1388 ^ 3 * (4 * 10775) ^ 4", "1389 ^ 3 * (4 * 10775) ^ 4"),
    ("m18_wall_ten", "wallRatioAboveTen",
     "(10 : Nat) * 206090 < 105214000", "(10 : Nat) * 206090 > 105214000"),
    ("m19_wall_bracket", "wallRatioBracket",
     "(510 : Nat) * 206090 < 105214000", "(511 : Nat) * 206090 < 105214000"),
    ("m20_integrity_case", "integrityDominates",
     "if integrity then Label.INVALID_AUDIT_FAIL_CLOSED", "if integrity then Label.REFUTED"),
    ("m21_core_case", "coreDominatesNoncore",
     "else if core then Label.REFUTED", "else if core then Label.AMENDED"),
    ("m22_noncore_case", "noncoreOnlyAmends",
     "else if noncore then Label.AMENDED", "else if noncore then Label.VERIFIED"),
    ("m23_clean_case", "cleanVerifies",
     "  else Label.VERIFIED", "  else Label.AMENDED"),
]


def strip_comments(text: str) -> str:
    """Remove Lean block comments (nesting aware) and line comments."""
    out, i, depth = [], 0, 0
    while i < len(text):
        two = text[i:i + 2]
        if two == "/-":
            depth += 1
            i += 2
        elif two == "-/" and depth:
            depth -= 1
            i += 2
        elif depth:
            i += 1
        elif two == "--":
            j = text.find("\n", i)
            i = len(text) if j < 0 else j
        else:
            out.append(text[i])
            i += 1
    return "".join(out)


def theorem_names(text: str) -> list[str]:
    return re.findall(r"(?m)^\s*theorem\s+([A-Za-z_][A-Za-z0-9_']*)", strip_comments(text))


def count_sorry(text: str) -> int:
    return len(re.findall(r"\bsorry\b", strip_comments(text)))


def count_imports(text: str) -> int:
    return len(re.findall(r"(?m)^\s*import\s", strip_comments(text)))


def apply_mutation(source: str, before: str, after: str) -> tuple[str | None, int]:
    """Return (mutant, target count); mutant is None unless the target is unique and changes."""
    count = source.count(before)
    if count != 1 or before == after:
        return None, count
    mutant = source.replace(before, after)
    return (mutant if mutant != source else None), count


def find_lean() -> str | None:
    candidates = []
    if os.environ.get("LEAN"):
        candidates.append(os.environ["LEAN"])
    on_path = shutil.which("lean")
    if on_path:
        candidates.append(on_path)
    candidates.append(str(Path.home() / ".elan" / "toolchains" / TOOLCHAIN / "bin" / "lean"))
    for cand in candidates:
        if not Path(cand).exists():
            continue
        try:
            out = subprocess.run([cand, "--version"], env=lean_env(), text=True,
                                 capture_output=True, timeout=60).stdout
        except (OSError, subprocess.SubprocessError):
            continue
        if f"version {VERSION}" in out:
            return cand
    return None


def lean_env() -> dict:
    env = os.environ.copy()
    env.pop("LEAN_PATH", None)
    env["ELAN_OFFLINE"] = "1"
    return env


def compile_file(lean: str, path: Path) -> tuple[int, str]:
    proc = subprocess.run([lean, "-j1", str(path)], env=lean_env(), text=True,
                          capture_output=True, timeout=300)
    return proc.returncode, proc.stdout + proc.stderr


def parse_axioms(output: str, names: list[str]) -> tuple[dict, int]:
    """Map each theorem to its reported axioms; count nonstandard axioms (missing report = 1)."""
    report: dict[str, list[str] | None] = {name: None for name in names}
    for line in output.splitlines():
        m = re.match(r"^'([^']+)' depends on axioms: \[(.*)\]$", line.strip())
        if m and m.group(1) in report:
            report[m.group(1)] = sorted(a.strip() for a in m.group(2).split(",") if a.strip())
            continue
        m = re.match(r"^'([^']+)' does not depend on any axioms$", line.strip())
        if m and m.group(1) in report:
            report[m.group(1)] = []
    nonstandard = set()
    missing = 0
    for name, axioms in report.items():
        if axioms is None:
            missing += 1
        else:
            nonstandard.update(a for a in axioms if a not in STANDARD_AXIOMS)
    return report, len(nonstandard) + missing


def run_mutation(lean: str, source: str, before: str, after: str, workdir: Path, tag: str) -> dict:
    mutant, count = apply_mutation(source, before, after)
    row = {"target_count": count, "applied": mutant is not None}
    if mutant is None:
        row.update({"compiled": None, "killed": False})
        return row
    path = workdir / f"Mutant_{tag}.lean"
    path.write_text(mutant)
    code, output = compile_file(lean, path)
    compiled = code == 0 and "error:" not in output
    row.update({"compiled": compiled, "killed": not compiled,
                "error_lines": sum(1 for ln in output.splitlines() if "error:" in ln)})
    return row


def check() -> dict:
    source = SOURCE.read_text()
    names = theorem_names(source)
    diagnostics = {
        "lean_version": VERSION,
        "source": "exploratory/wave51_audit_x_unified_desert_cosmo_r4/lean/Audit.lean",
        "theorems": names,
        "standard_axioms": sorted(STANDARD_AXIOMS),
        "readings": {
            "I_lean_theorems": "declarations introduced by `theorem` after stripping comments",
            "I_lean_sorry": "occurrences of the word sorry after stripping comments",
            "I_lean_warnings": "compiler output lines containing 'warning:'",
            "I_lean_imports": "lines starting with import after stripping comments",
            "I_lean_nonstandard_axioms": "distinct axioms outside propext, Classical.choice, "
                                         "Quot.sound over all theorems, plus one per theorem "
                                         "without a #print axioms report",
            "I_lean_mutations_survived": "mutations that were not applied (target not unique) or "
                                         "whose mutant compiled without error",
        },
        "forbidden_tactics_present": sorted(
            t for t in ("native_decide", "admit") if re.search(rf"\b{t}\b", strip_comments(source))),
    }
    lean = find_lean()
    if lean is None:
        diagnostics["lean_found"] = False
        meas = {
            "I_lean_compiled": False, "I_lean_theorems": len(names),
            "I_lean_sorry": count_sorry(source), "I_lean_warnings": 0,
            "I_lean_imports": count_imports(source),
            "I_lean_nonstandard_axioms": len(names),
            "I_lean_mutations_total": len(MUTATIONS),
            "I_lean_mutations_survived": len(MUTATIONS),
        }
        return {"measurements": meas, "diagnostics": diagnostics}
    diagnostics["lean_found"] = True
    code, output = compile_file(lean, SOURCE)
    compiled = code == 0 and "error:" not in output
    warnings = sum(1 for ln in output.splitlines() if "warning:" in ln)
    axioms, nonstandard = parse_axioms(output, names)
    if diagnostics["forbidden_tactics_present"]:
        nonstandard += len(diagnostics["forbidden_tactics_present"])
    diagnostics["axioms"] = axioms

    table = []
    with tempfile.TemporaryDirectory(prefix="w51-track10-lean-") as tmp:
        workdir = Path(tmp)
        with ThreadPoolExecutor(max_workers=3) as pool:
            futures = [pool.submit(run_mutation, lean, source, before, after, workdir, mid)
                       for mid, _, before, after in MUTATIONS]
            results = [f.result() for f in futures]
    for (mid, thm, before, after), row in zip(MUTATIONS, results):
        row.update({"id": mid, "theorem": thm, "before": before, "after": after,
                    "theorem_declared": thm in names})
        if not row["theorem_declared"]:
            row["killed"] = False
        table.append(row)
    diagnostics["mutations"] = table
    meas = {
        "I_lean_compiled": bool(compiled),
        "I_lean_theorems": len(names),
        "I_lean_sorry": count_sorry(source),
        "I_lean_warnings": warnings,
        "I_lean_imports": count_imports(source),
        "I_lean_nonstandard_axioms": nonstandard,
        "I_lean_mutations_total": len(MUTATIONS),
        "I_lean_mutations_survived": sum(1 for row in table if not row["killed"]),
    }
    return {"measurements": meas, "diagnostics": diagnostics}


def main() -> None:
    res = check()
    doc = {"schema": 1, "baseline": BASELINE, "producer": "lean_check.py",
           "measurements": res["measurements"], "diagnostics": res["diagnostics"]}
    OUT.parent.mkdir(parents=True, exist_ok=True)
    OUT.write_text(json.dumps(doc, indent=2, sort_keys=True, allow_nan=False) + "\n")
    print(json.dumps(res["measurements"], sort_keys=True))


if __name__ == "__main__":
    main()
