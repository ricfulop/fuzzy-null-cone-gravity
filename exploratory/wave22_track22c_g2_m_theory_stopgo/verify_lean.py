"""Compile the exact checks and four deliberately invalid variations."""
import os
import re
import subprocess
from pathlib import Path
from tempfile import TemporaryDirectory

HERE = Path(__file__).resolve().parent
LEAN = (
    Path.home() / ".elan" / "toolchains" / "leanprover--lean4---v4.36.0" / "bin" / "lean"
)
MUTATIONS = (
    ("joyceResolution", "7 + 12 * 3", "7 + 12 * 2"),
    ("weightedA4", "Nat.gcd 5 10", "Nat.gcd 4 10"),
    ("localGUTIndex", "3 + 2 - 4", "3 + 2 - 5"),
    ("conditionalProtonCharges", "(5 * 1 - 3 : Int) % 2 = 0", "(5 * 1 - 3 : Int) % 2 = 1"),
)


def compile_file(path):
    return subprocess.run(
        [LEAN, path],
        capture_output=True,
        text=True,
        env=os.environ | {"ELAN_OFFLINE": "1"},
        check=False,
    )


def main():
    assert "version 4.36.0" in subprocess.check_output([LEAN, "--version"], text=True)
    source = HERE / "Arithmetic.lean"
    original = source.read_text(encoding="utf-8")
    assert re.search(r"\b(?:sorry|native_decide)\b", original) is None
    baseline = compile_file(source)
    assert baseline.returncode == 0 and not baseline.stderr, baseline
    expected = {f"'{name}' does not depend on any axioms" for name, _, _ in MUTATIONS}
    assert set(baseline.stdout.splitlines()) == expected, baseline.stdout
    print("Lean 4.36.0: 4 theorems, 0 warnings, 0 sorry, no axioms")
    with TemporaryDirectory(dir=HERE) as temp:
        for name, old, new in MUTATIONS:
            assert original.count(old) == 1
            variation = Path(temp) / "Mutation.lean"
            variation.write_text(original.replace(old, new), encoding="utf-8")
            result = compile_file(variation)
            diagnostic = result.stdout + result.stderr
            assert result.returncode != 0 and "decide" in diagnostic, diagnostic
            print(f"{name}: compilation rejected after {old} → {new}")


if __name__ == "__main__":
    main()
