"""Compile and mutation-test Certify.lean with Lean 4.36.0 pure Init."""

from __future__ import annotations

import json
import os
import re
import subprocess
import tempfile
from pathlib import Path

HERE = Path(__file__).resolve().parent
LEAN_BIN = Path("/Users/ricfulop/.elan/toolchains/leanprover--lean4---v4.36.0/bin/lean")
ALLOWED_AXIOMS = {"propext", "Classical.choice", "Quot.sound"}

# Six live mutations that must fail compilation.
MUTATIONS = [
    (
        "m1_false_dp2_admissible",
        "theorem orientifold_fi_iff_dp0_or_dp1 (n : Nat) :\n    orientifoldFIAdmissible n ↔ (n = 0 ∨ n = 1) := by",
        "theorem orientifold_fi_iff_dp0_or_dp1 (n : Nat) :\n    orientifoldFIAdmissible n ↔ (n = 0 ∨ n = 1 ∨ n = 2) := by",
    ),
    (
        "m2_false_dp2_trace",
        "mukaiTrace 2 = -1",
        "mukaiTrace 2 = 0",
    ),
    (
        "m3_false_strict_deficit",
        "d_disj + maxUnitaryPairs 0 = h11 ↔ d_disj = h11 - 1",
        "d_disj + maxUnitaryPairs 0 = h11 ↔ d_disj = h11 - 2",
    ),
    (
        "m4_false_orome_lefschetz",
        "34 + 166 = 2 * (2 + 93 + 5)",
        "34 + 165 = 2 * (2 + 93 + 5)",
    ),
    (
        "m5_false_c2_p2_adjunction",
        "cy3C2DotDp 0 = -6",
        "cy3C2DotDp 0 = 3",
    ),
    (
        "m6_false_minimal_dual_h21_plus_zero",
        "h21 + 6 ≤ l_M",
        "h21 + 7 ≤ l_M",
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


def verify_lean(write_status: bool = False) -> dict[str, object]:
    lean_file = HERE / "Certify.lean"
    source = lean_file.read_text(encoding="utf-8")

    if re.search(r"\bsorry\b", source):
        raise RuntimeError("Certify.lean contains 'sorry'")
    if "native_decide" in source:
        raise RuntimeError("Certify.lean contains 'native_decide'")
    if re.search(r"^\s*import\s+", source, re.MULTILINE):
        raise RuntimeError("Certify.lean must use pure Init with no imports")

    res = _run_lean(lean_file)
    if res.returncode != 0:
        raise RuntimeError(f"Lean compilation failed:\n{res.stdout}\n{res.stderr}")
    if "warning:" in res.stdout.lower() or "warning:" in res.stderr.lower():
        raise RuntimeError(f"Lean emitted warnings:\n{res.stdout}\n{res.stderr}")

    axioms_found: set[str] = set()
    for line in res.stdout.splitlines():
        m = re.match(r"^'[^']+' depends on axioms: \[(.*)\]$", line.strip())
        if m:
            for ax in m.group(1).split(","):
                tok = ax.strip()
                if tok:
                    axioms_found.add(tok)
    disallowed = axioms_found - ALLOWED_AXIOMS
    if disallowed:
        raise RuntimeError(f"Disallowed axioms used: {sorted(disallowed)}")

    theorems = re.findall(r"^\s*theorem\s+([A-Za-z0-9_]+)", source, re.MULTILINE)

    mutation_results: dict[str, dict[str, object]] = {}
    with tempfile.TemporaryDirectory() as tmp:
        for name, target, replacement in MUTATIONS:
            if target not in source:
                raise RuntimeError(f"Mutation target not found for {name}")
            mutated = source.replace(target, replacement, 1)
            mpath = Path(tmp) / f"{name}.lean"
            mpath.write_text(mutated, encoding="utf-8")
            mres = _run_lean(mpath)
            rejected = mres.returncode != 0
            first_err = next(
                (ln.strip() for ln in (mres.stdout + "\n" + mres.stderr).splitlines() if "error" in ln.lower()),
                "",
            )
            mutation_results[name] = {"rejected": rejected, "error_excerpt": first_err[:180]}
            if not rejected:
                raise RuntimeError(f"Lean mutation {name} unexpectedly compiled!")

    status = {
        "lean_binary": str(LEAN_BIN),
        "pure_init": True,
        "compiled": True,
        "warnings": 0,
        "sorry": 0,
        "native_decide": 0,
        "theorems_count": len(theorems),
        "theorems": theorems,
        "axioms": sorted(axioms_found),
        "mutations_tested": len(MUTATIONS),
        "mutations_rejected": sum(1 for v in mutation_results.values() if v["rejected"]),
        "mutations": mutation_results,
    }
    if write_status:
        (HERE / "lean_status.json").write_text(
            json.dumps(status, indent=2, sort_keys=True, allow_nan=False) + "\n",
            encoding="utf-8",
        )
    return status


if __name__ == "__main__":
    st = verify_lean(write_status=True)
    print(json.dumps({k: v for k, v in st.items() if k != "mutations"}, indent=2, sort_keys=True))
