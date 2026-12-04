"""Compile the pinned Lean source, inventory all proofs, and reject mutations."""
import hashlib
import json
import os
from pathlib import Path
import re
import subprocess
import tempfile

HERE = Path(__file__).resolve().parent
PIN = "89cf71b102ab93445035fc9917d84d5a8a8e188f"
SOURCE = "exploratory/wave14_gate3_nonlinear_corner_regulator/wave14_gate3_theorems.lean"
LEAN = Path.home() / ".elan/toolchains/leanprover--lean4---v4.36.0/bin/lean"
ALLOWED = {"propext", "Classical.choice", "Quot.sound"}


def audit():
    source = subprocess.check_output(["git", "show", f"{PIN}:{SOURCE}"], cwd=HERE)
    body = source.decode()
    code = re.sub(r"/-.*?-/", "", body, flags=re.S)
    code = re.sub(r"--[^\n]*", "", code)
    declarations = re.findall(r"^theorem\s+([^\s(]+)", code, re.M)
    admissions = re.findall(r"\b(?:sorry|admit)\b|^\s*axiom\b", code, re.M)
    imports = re.findall(r"^import\s+(.+)", code, re.M)
    mutations = {
        "false_dimension_sum": ("= 12 := by", "= 11 := by"),
        "reverse_entropy_hypothesis": ("(h : 0 <= 9 * H * W)", "(h : 9 * H * W <= 0)"),
        "remove_positive_rate": ("(hG : 0 <= G) (hR", "(hG : G <= 0) (hR"),
    }
    env = dict(os.environ, ELAN_OFFLINE="1")

    def compile_source(folder, label, content):
        path = folder / f"{label}.lean"
        path.write_bytes(content)
        result = subprocess.run([LEAN, path], env=env, cwd=folder, capture_output=True, text=True, check=False)
        output = (result.stdout+result.stderr).replace(str(folder)+"/", "")
        return result.returncode, output

    with tempfile.TemporaryDirectory(prefix="gate3-lean-") as temp:
        directory = Path(temp)
        status, output = compile_source(directory, "baseline", source)
        axiom_map = {}
        for line in output.splitlines():
            match = re.match(r"'Wave14Gate3\.(\S+)' (.*)", line)
            if match and "axioms" in match[2]:
                axiom_map[match[1]] = (
                    match[2].split("[", 1)[1].split("]", 1)[0].split(", ")
                    if "[" in match[2] else []
                )
        changes = {}
        for name, (old, new) in mutations.items():
            assert body.count(old) == 1
            rc, diagnostics = compile_source(directory, name, body.replace(old, new).encode())
            changes[name] = {"exit_code": rc, "errors": [
                line for line in diagnostics.splitlines() if "error:" in line
            ]}
    union = set().union(*map(set, axiom_map.values()))
    return {
        "source_pin": PIN, "sha256": hashlib.sha256(source).hexdigest(),
        "version": subprocess.check_output([LEAN, "--version"], env=env, text=True).strip(),
        "exit_code": status, "theorem_count": len(declarations), "warnings": output.count("warning:"),
        "admissions": admissions, "explicit_imports": imports, "axioms": axiom_map,
        "all_declarations_printed": set(axiom_map) == set(declarations),
        "axiom_union": sorted(union), "axiom_union_within_allowlist": union <= ALLOWED,
        "mutations": changes,
    }


if __name__ == "__main__":
    with (HERE / "lean_results.json").open("w") as handle:
        json.dump(audit(), handle, indent=2, allow_nan=False)
        handle.write("\n")
