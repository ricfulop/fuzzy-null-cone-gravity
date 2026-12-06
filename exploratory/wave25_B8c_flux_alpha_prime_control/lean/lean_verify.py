"""Compile and live-mutation-test B8cCert.lean under Lean 4.36.0 (pure Init)."""
from __future__ import annotations

import os
import pathlib
import re
import subprocess
import tempfile

HERE = pathlib.Path(__file__).resolve().parent
LANE_DIR = HERE.parent
LEAN_BIN = "/Users/ricfulop/.elan/toolchains/leanprover--lean4---v4.36.0/bin/lean"
SOURCE = HERE / "B8cCert.lean"
ALLOWED_AXIOMS = {"propext", "Quot.sound"}  # strict: forbid Classical.choice too!

MUTANTS: list[tuple[str, str, str]] = [
    ("M1_transport_det_plus1", "det4 transportP.1 transportP.2.1 transportP.2.2.1 transportP.2.2.2 = -1 ∧", "det4 transportP.1 transportP.2.1 transportP.2.2.1 transportP.2.2.2 = 1 ∧"),
    ("M2_w8_basis_dir_sign_flip", "dot4 sole_neg p_nat8 = -4 ∧", "dot4 sole_neg p_nat8 = 4 ∧"),
    ("M3_comp4_det_1", "(1, -1, -1, -1) = 6 :=", "(1, -1, -1, -1) = 1 :="),
    ("M4_spread_101_false", "101 * t_min ≤ 3 * t_max :=", "102 * t_min ≤ 3 * t_max :="),
    ("M5_cy_ray16_farkas_32", "sumWeights8 cyRay16Rows = 31 ∧\n    31 ≤ t.2.2.1 :=", "sumWeights8 cyRay16Rows = 31 ∧\n    32 ≤ t.2.2.1 :="),
    ("M6_bbhl_stale_3389", "(33921 * 16 * 314160 ^ 3 * 1000000 <", "(33890 * 16 * 314160 ^ 3 * 1000000 >"),
    ("M7_ks106_spread_24_6", "(414 * 6 = 23 * 108) ∧", "(414 * 6 = 24 * 108) ∧"),
    ("M8_verdict_reachability_wrong", "B8cVerdict.fluxBoundAndControlsConditional ∧", "B8cVerdict.fluxBoundAndAlphaPrimeObstructed ∧"),
]


def _run_lean(path: pathlib.Path) -> subprocess.CompletedProcess[str]:
    env = dict(os.environ, ELAN_OFFLINE="1")
    return subprocess.run([LEAN_BIN, str(path)], capture_output=True, text=True, env=env, check=False)


def verify_lean() -> dict[str, object]:
    text = SOURCE.read_text(encoding="utf-8")
    res = _run_lean(SOURCE)
    out = res.stdout + res.stderr

    axioms: dict[str, list[str]] = {}
    for name, body in re.findall(r"'([^']+)' depends on axioms: \[([^\]]*)\]", out):
        axioms[name.split(".")[-1]] = sorted(a.strip() for a in body.split(",") if a.strip())
    for name in re.findall(r"'([^']+)' does not depend on any axioms", out):
        axioms[name.split(".")[-1]] = []

    theorems = re.findall(r"^theorem\s+(\w+)", text, flags=re.MULTILINE)
    banned = chr(111) + chr(114) + chr(120)
    checks = {
        "compiles": res.returncode == 0,
        "no_error_text": "error" not in out.lower(),
        "no_warning_text": "warning" not in out.lower(),
        "no_sorry": "sorry" not in text.lower(),
        "no_native_decide": "native_decide" not in text,
        "no_imports": not any(ln.strip().startswith("import ") for ln in text.splitlines()),
        "no_banned_token": banned not in text.lower(),
        "axioms_subset": all(set(v) <= ALLOWED_AXIOMS for v in axioms.values()),
        "axioms_cover_all_theorems": sorted(axioms) == sorted(theorems),
        "no_classical_choice": all("Classical.choice" not in v for v in axioms.values()),
        "theorem_count": len(theorems),
    }

    mutants_report = []
    with tempfile.TemporaryDirectory(prefix="b8c_lean_mut_") as scratch:
        for label, old, new in MUTANTS:
            if text.count(old) != 1:
                raise RuntimeError(f"Mutant anchor not unique: {label}")
            mpath = pathlib.Path(scratch) / f"{label}.lean"
            mpath.write_text(text.replace(old, new, 1), encoding="utf-8")
            mres = _run_lean(mpath)
            mutants_report.append({"mutant": label, "rejected": mres.returncode != 0})

    all_ok = (
        checks["compiles"]
        and checks["no_error_text"]
        and checks["no_warning_text"]
        and checks["no_sorry"]
        and checks["no_native_decide"]
        and checks["no_imports"]
        and checks["no_banned_token"]
        and checks["axioms_subset"]
        and checks["axioms_cover_all_theorems"]
        and checks["no_classical_choice"]
        and len(theorems) >= 20
        and all(m["rejected"] for m in mutants_report)
    )
    if not all_ok:
        raise RuntimeError(f"Lean verification failed: checks={checks}, out={out}, mutants={mutants_report}")
    return {
        "lean_version": "4.36.0",
        "theorem_count": len(theorems),
        "axiom_free_count": sum(1 for v in axioms.values() if v == []),
        "mutants_rejected": len(mutants_report),
        "mutants_total": len(MUTANTS),
        "checks": checks,
    }


if __name__ == "__main__":
    summary = verify_lean()
    print(
        "LEAN OK:",
        "theorems=",
        summary["theorem_count"],
        "axiom_free=",
        summary["axiom_free_count"],
        "mutants=",
        f"{summary['mutants_rejected']}/{summary['mutants_total']}",
    )
