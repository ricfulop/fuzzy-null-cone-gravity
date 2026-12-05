"""Verify XA1Verify.lean with Lean 4.36.0 pure Init and run >= 4 live breaking mutations."""
from __future__ import annotations

import json
import os
from pathlib import Path
import re
import subprocess
import tempfile

HERE = Path(__file__).resolve().parent
LEAN_BIN = Path("/Users/ricfulop/.elan/toolchains/leanprover--lean4---v4.36.0/bin/lean")
LEAN_FILE = HERE / "lean" / "XA1Verify.lean"
ALLOWED_AXIOMS = {"propext", "Classical.choice", "Quot.sound"}

MUTATIONS = {
    "M1_schouten_sign": (
        "ang a b * ang c d + ang a c * ang d b + ang a d * ang b c = 0",
        "ang a b * ang c d + ang a c * ang d b - ang a d * ang b c = 0",
    ),
    "M2_dim2_contact": (
        "(h_lg : w1 + w2 + w3 + w4 ≤ 2 * D) : D ≥ 6",
        "(h_lg : w1 + w2 + w3 + w4 ≤ 2 * D) : D ≥ 7",
    ),
    "M3_hmrv_factor16": (
        "(176 : Int) * 45 = 16 * (11 * 45)",
        "(176 : Int) * 45 = 8 * (11 * 45)",
    ),
    "M4_bernstein_coeff": (
        "evalBern x y [10296000, 30888000, 5408858, 2456165]",
        "evalBern x y [10296000, 30888000, 5408858, -1]",
    ),
    "M5_verdict_fail_flip": (
        "reduceVerdict [.open, .fail, .pass, .pass, .pass, .pass] = .refutedOrFail",
        "reduceVerdict [.open, .fail, .pass, .pass, .pass, .pass] = .incomplete",
    ),
}


def run_lean(path: Path):
    env = dict(os.environ)
    env["ELAN_OFFLINE"] = "1"
    return subprocess.run([str(LEAN_BIN), str(path)], capture_output=True, text=True, env=env)


def check_lean(write_status: bool = True) -> dict:
    ver = subprocess.run([str(LEAN_BIN), "--version"], capture_output=True, text=True)
    assert ver.returncode == 0 and "4.36.0" in ver.stdout, ver.stdout

    src = LEAN_FILE.read_text(encoding="utf-8")
    assert re.search(r"\b(sorry|native_decide)\b", src) is None, "Banned sorry/native_decide found"

    base = run_lean(LEAN_FILE)
    assert base.returncode == 0, f"Lean compile failed:\n{base.stdout}\n{base.stderr}"
    combined = base.stdout + base.stderr
    assert "warning:" not in combined, f"Lean warning found:\n{combined}"

    axioms = set()
    for grp in re.findall(r"depends on axioms: \[([^\]]+)\]", base.stdout):
        axioms.update(x.strip() for x in grp.split(","))
    assert axioms <= ALLOWED_AXIOMS, f"Disallowed axioms: {axioms}"

    theorems = re.findall(r"^theorem\s+([A-Za-z0-9_']+)", src, re.M)

    mut_results = {}
    with tempfile.TemporaryDirectory(dir=HERE) as tmp:
        for name, (old, new) in MUTATIONS.items():
            assert src.count(old) == 1, f"Mutation {name} pattern count != 1"
            mpath = Path(tmp) / f"{name}.lean"
            mpath.write_text(src.replace(old, new), encoding="utf-8")
            mres = run_lean(mpath)
            assert mres.returncode != 0, f"Mutation {name} unexpectedly compiled!"
            err_line = next(
                (ln for ln in (mres.stdout + "\n" + mres.stderr).splitlines() if "error:" in ln),
                "nonzero_exit",
            )
            mut_results[name] = {"returncode": mres.returncode, "diagnostic": err_line}

    status = {
        "lean_version": ver.stdout.strip(),
        "theorem_count": len(theorems),
        "theorems": theorems,
        "warnings": 0,
        "sorry": 0,
        "native_decide": 0,
        "axioms": sorted(axioms),
        "mutations_total": len(MUTATIONS),
        "mutations_rejected": len(mut_results),
        "mutations": mut_results,
    }
    if write_status:
        (HERE / "lean" / "lean_status.json").write_text(
            json.dumps(status, indent=2, allow_nan=False) + "\n", encoding="utf-8"
        )
    return status


if __name__ == "__main__":
    st = check_lean(write_status=True)
    print(json.dumps({k: v for k, v in st.items() if k != "mutations"}, indent=2))
    print("Mutations rejected:", st["mutations_rejected"], "/", st["mutations_total"])
