"""Replay the pure-Init certificate and ensure independent mutations fail."""
import os
from pathlib import Path
import shutil
import subprocess

ROOT = Path(__file__).resolve().parent
TOOLCHAIN = "leanprover--lean4---v4.36.0"
MUTATIONS = [
    ("grade false false true = .hold", "grade false false true = .full"),
    ("grade true false true = .gemOnly", "grade true false true = .full"),
    ("grade false true true = .gravityOnly", "grade false true true = .full"),
    ("grade true true false = .both", "grade true true false = .full"),
    ("grade true true true = .full", "grade true true true = .both"),
    ("head? = some 0", "head? = some 1"),
    ("203316843", "203316842"),
    ("10 - 4 - 4 = 2", "10 - 4 - 4 = 3"),
    ("4 * 3 = 3 * 4", "4 * 3 = 3 * 5"),
]


def run():
    lean = os.environ.get("LEAN") or shutil.which("lean") or str(
        Path.home() / ".elan" / "toolchains" / TOOLCHAIN / "bin" / "lean"
    )
    version = subprocess.check_output([lean, "--version"], text=True)
    assert "version 4.36.0" in version, version
    source = (ROOT / "Certificate.lean").read_text()
    assert [line for line in source.splitlines() if line.startswith("import ")] == ["import Init"]
    assert not any(word in source for word in ("sorry", "Classical.choice", "native_decide"))

    def check(code):
        return subprocess.run([lean, "--stdin"], input=code, text=True, capture_output=True)

    result = check(source)
    assert result.returncode == 0 and not result.stdout and not result.stderr, result
    for old, new in MUTATIONS:
        assert source.count(old) == 1
        mutation = check(source.replace(old, new))
        message = mutation.stdout + mutation.stderr
        assert mutation.returncode != 0 and "decide" in message and "error:" in message, message
        assert "warning:" not in message, message
    return {"version": "4.36.0", "theorems": source.count("\ntheorem "),
            "live_failing_mutations": len(MUTATIONS), "warnings": 0,
            "non_init_imports": 0, "sorry": 0, "Classical.choice": 0, "native_decide": 0}


if __name__ == "__main__":
    print(run())
