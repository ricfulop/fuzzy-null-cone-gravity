"""Verify IKKTHolomorphicFlow.lean with Lean 4.36.0 pure Init and >=4 live mutations."""
from __future__ import annotations

import json
import os
import re
import subprocess
import tempfile
from pathlib import Path

ROOT = Path(__file__).resolve().parent
LEAN_BIN = "/Users/ricfulop/.elan/toolchains/leanprover--lean4---v4.36.0/bin/lean"
LEAN_FILE = ROOT / "IKKTHolomorphicFlow.lean"

MUTATIONS = {
    "wrong_su5_ward_target": ("wardTarget 5 = 432", "wardTarget 5 = 430"),
    "wrong_flow_conjugation_sign": ("gr * (alpha * (-gi))", "gr * (alpha * gi)"),
    "wrong_cubic_ratio": ("27 * (phaseDim 3", "25 * (phaseDim 3"),
    "wrong_velocity_bound_sense": ("u * g0sq < g0sq * (g0sq + u)", "g0sq * (g0sq + u) < u * g0sq"),
}


def run_lean(path: Path) -> subprocess.CompletedProcess[str]:
    env = dict(os.environ, ELAN_OFFLINE="1")
    return subprocess.run([LEAN_BIN, str(path)], capture_output=True, text=True, env=env)


def main() -> None:
    ver = subprocess.check_output([LEAN_BIN, "--version"], text=True).strip()
    source = LEAN_FILE.read_text()
    res = run_lean(LEAN_FILE)
    combined = (res.stdout + "\n" + res.stderr).strip()
    if res.returncode != 0:
        raise SystemExit(f"Lean check failed:\n{combined}")

    warnings = len(re.findall(r"\bwarning:", combined))
    sorry_count = len(re.findall(r"\bsorry\b", source))
    native_decide_count = len(re.findall(r"\bnative_decide\b", source))
    theorems = re.findall(r"^theorem\s+([A-Za-z0-9_']+)", source, re.M)

    axioms: set[str] = set()
    for line in combined.splitlines():
        m = re.search(r"depends on axioms:\s*\[([^\]]*)\]", line)
        if m:
            for item in m.group(1).split(","):
                item = item.strip()
                if item:
                    axioms.add(item)

    live_mutations: dict[str, dict[str, object]] = {}
    with tempfile.TemporaryDirectory() as tmp:
        for name, (old, new) in MUTATIONS.items():
            assert old in source, f"Mutation target missing: {name}"
            mut_path = Path(tmp) / f"{name}.lean"
            mut_path.write_text(source.replace(old, new, 1))
            mres = run_lean(mut_path)
            mcomb = (mres.stdout + "\n" + mres.stderr).strip()
            first_err = next((ln for ln in mcomb.splitlines() if "error:" in ln), mcomb[:200])
            live_mutations[name] = {
                "exit": mres.returncode,
                "first_error": first_err,
            }

    status = {
        "version": ver,
        "file": LEAN_FILE.name,
        "exit": res.returncode,
        "theorems": len(theorems),
        "theorem_names": theorems,
        "warnings": warnings,
        "sorry": sorry_count,
        "native_decide": native_decide_count,
        "axioms": sorted(axioms),
        "live_mutations": live_mutations,
    }
    (ROOT / "lean_status.json").write_text(
        json.dumps(status, indent=2, sort_keys=True, allow_nan=False) + "\n"
    )
    print(json.dumps(status, indent=2, allow_nan=False))


if __name__ == "__main__":
    main()
