"""Check the pure-Init certificate and reject one mutation per checked claim."""
import os
import re
from pathlib import Path
import shutil
import subprocess

HERE = Path(__file__).resolve().parent
VERSION = "4.36.0"
MUTATIONS = {
    "saturation_square": ("8190720", "6241"),
    "doubled_order": ("9480 / 2 : Int) % 395 = 0", "9480 / 2 : Int) % 395 = 1"),
    "mod_395": ("% 790 = 2", "% 790 = 3"),
    "half_integral": ("8 * 13429 - 395 * k", "8 * 13430 - 395 * k"),
    "tadpole_upper": ("n ≤ 33", "n ≤ 32"),
    "tadpole_minimum": ("394 ≤ qNum", "395 ≤ qNum"),
    "joining_line": ("2 * (4 - 2 - 2) - n2 - n3 < 0", "2 * (5 - 2 - 2) - n2 - n3 < 0"),
    "bulk_axion": ("then small2 else 0) -", "then small2 else _bulk) -"),
    "rank_defect": ("(3 : Nat) - 2 = 1", "(3 : Nat) - 2 = 0"),
}


def lean_path():
    if os.environ.get("LEAN_BIN"):
        return os.environ["LEAN_BIN"]
    installed = Path.home() / ".elan/toolchains" / f"leanprover--lean4---v{VERSION}" / "bin/lean"
    return str(installed) if installed.is_file() else shutil.which("lean") or "lean"


def verify():
    binary = lean_path()
    version = subprocess.check_output([binary, "--version"], text=True)
    assert f"version {VERSION}," in version, version
    raw = (HERE / "Certificate.lean").read_text()
    assert not re.search(r"(?m)^\s*(?:import|prelude)\b|\b(?:sorry|admit|native_decide)\b|Classical\.choice", raw)
    theorems = re.findall(r"(?m)^theorem (\w+)", raw)
    axioms_query = "".join(f"\n#print axioms {theorem}" for theorem in theorems)

    def check(source):
        return subprocess.run([binary, "-j", "1", "--stdin"], input=source,
                              capture_output=True, text=True, check=False)

    valid = check(raw + axioms_query)
    assert valid.returncode == 0 and not valid.stderr and "warning" not in valid.stdout, valid
    axiom_names = set()
    for line in valid.stdout.splitlines():
        assert "depends on axioms:" in line or "does not depend on any axioms" in line, line
        if "depends on axioms:" in line:
            axiom_names.update(line.rsplit("[", 1)[-1].rstrip("]").split(", "))
    assert axiom_names <= {"propext", "Quot.sound"}, axiom_names
    for name, (old, new) in MUTATIONS.items():
        assert old in raw
        mutated = check(raw.replace(old, new))
        assert mutated.returncode != 0 and "error:" in mutated.stdout, (name, mutated)
    return len(theorems), len(MUTATIONS), sorted(axiom_names)


if __name__ == "__main__":
    count, killed, axioms = verify()
    print(f"Lean {VERSION}: {count} theorems, 0 warnings, {killed} live mutations killed, axioms {axioms}")
