"""Compile Audit.lean with Lean 4.36.0 and check that eight single-edit mutations fail.

Mutations are piped to `lean --stdin`, so no temporary file is written into this folder.
Usage: python3 verify_lean.py [--write]   (--write refreshes lean_verification.txt)
"""
import argparse
import os
import re
import subprocess
from pathlib import Path

HERE = Path(__file__).resolve().parent
LEAN = Path.home() / ".elan" / "toolchains" / "leanprover--lean4---v4.36.0" / "bin" / "lean"
SOURCE = HERE / "Audit.lean"
RECORD = HERE / "lean_verification.txt"
ALLOWED_AXIOMS = {"propext", "Classical.choice", "Quot.sound"}
THEOREMS = (
    "charge_identity", "d5_plus_mu_dvd", "mu_allowed_forces_d5_allowed", "twisted_deviation",
    "akkl_z4", "akkl_z6", "akkl_z6_residual_z2", "allowed_cyclic_orders", "barbuta_row27",
    "joyce_control",
)
MUTATIONS = (
    ("charge_identity", "(3 * s + t - r) = (2 * s + a - r)", "(3 * s + t - r) = (3 * s + a - r)"),
    ("twisted_deviation", "= 5 * (th10 - th5)", "= 6 * (th10 - th5)"),
    ("akkl_z4", "= [0, 0, 0, 1, 3, 2, 1]", "= [0, 0, 0, 1, 1, 2, 1]"),
    ("akkl_z6_residual_z2", "= [0, 0, 0, 0, 0, 1, 1]", "= [0, 0, 0, 0, 1, 1, 1]"),
    ("allowed_cyclic_orders", "= [2, 3, 4, 6]", "= [2, 3, 4, 5, 6]"),
    ("barbuta_row27", "monoCount 5 10 20 - 1 = 2", "monoCount 5 10 20 - 1 = 3"),
    ("barbuta_row27", "monoCount 4 10 20 - 1 = 1", "monoCount 4 10 20 - 1 = 2"),
    ("joyce_control", "7 + 12 * 3 = (43 : Nat)", "7 + 12 * 2 = (43 : Nat)"),
)


def lean_env():
    return os.environ | {"ELAN_OFFLINE": "1"}


def strip_comments(text):
    text = re.sub(r"/-.*?-/", "", text, flags=re.S)
    return re.sub(r"--[^\n]*", "", text)


def compile_text(text):
    return subprocess.run(
        [str(LEAN), "--stdin"], input=text, capture_output=True, text=True,
        env=lean_env(), check=False,
    )


def parse_axioms(stdout):
    found = {}
    for line in stdout.splitlines():
        match = re.fullmatch(r"'(\w+)' depends on axioms: \[(.*)\]", line.strip())
        if match:
            found[match.group(1)] = sorted(a.strip() for a in match.group(2).split(",") if a.strip())
            continue
        match = re.fullmatch(r"'(\w+)' does not depend on any axioms", line.strip())
        if match:
            found[match.group(1)] = []
    return found


def run():
    version = subprocess.run([str(LEAN), "--version"], capture_output=True, text=True,
                             env=lean_env(), check=True).stdout
    assert "version 4.36.0" in version, version
    with SOURCE.open(encoding="utf-8") as handle:
        original = handle.read()
    code = strip_comments(original)
    assert re.search(r"\b(?:sorry|native_decide|admit)\b", code) is None
    imports = [line.strip() for line in code.splitlines() if line.strip().startswith("import")]
    assert imports == ["import Init"], imports
    baseline = compile_text(original)
    diagnostics = baseline.stdout + baseline.stderr
    assert baseline.returncode == 0, diagnostics
    assert "warning" not in diagnostics.lower() and "error" not in diagnostics.lower(), diagnostics
    axioms = parse_axioms(baseline.stdout)
    assert tuple(axioms) == THEOREMS, axioms
    assert all(set(used) <= ALLOWED_AXIOMS for used in axioms.values()), axioms
    lines = [
        "Lean 4.36.0, pure Init: Audit.lean",
        f"theorems: {len(THEOREMS)}; warnings: 0; sorry: 0; native_decide: 0",
    ]
    for name in THEOREMS:
        used = ", ".join(axioms[name]) if axioms[name] else "none"
        lines.append(f"axioms {name}: {used}")
    rejected = 0
    for name, old, new in MUTATIONS:
        assert original.count(old) == 1, old
        result = compile_text(original.replace(old, new))
        output = result.stdout + result.stderr
        live = result.returncode != 0 and "error" in output
        assert live, (name, old, new, output)
        rejected += 1
        lines.append(f"mutation rejected [{name}]: {old} -> {new}")
    lines.append(f"live mutations rejected: {rejected}/{len(MUTATIONS)}")
    return "\n".join(lines) + "\n"


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--write", action="store_true")
    args = parser.parse_args()
    text = run()
    if args.write:
        with RECORD.open("w", encoding="utf-8") as handle:
            handle.write(text)
    print(text, end="")


if __name__ == "__main__":
    main()
