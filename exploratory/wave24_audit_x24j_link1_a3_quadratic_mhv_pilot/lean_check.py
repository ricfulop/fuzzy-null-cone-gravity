"""Compile the audit lemmas and kill live, one-edit mutations."""
import re
import subprocess

from audit_io import HERE, LEAN, digest, guarded, write

MUTATIONS = {
    "wrong_R1": ("= 313 / 2500", "= 314 / 2500"),
    "wrong_null_sign": ("g - A*y", "g + A*y"),
    "drop_shift": ("(1 : Rat)/3 ≤ 0", "(0 : Rat)/3 ≤ 0"),
}


def lean(*args, stdin=None):
    return subprocess.run([LEAN, *args], cwd=HERE, input=stdin, text=True, capture_output=True,
                          check=False, timeout=30)


def check():
    path = HERE / "Audit.lean"
    source = path.read_text()
    process = lean("Audit.lean")
    if process.returncode:
        raise RuntimeError(process.stdout + process.stderr)
    axioms = {}
    for line in process.stdout.splitlines():
        theorem = re.match(r"'X24J\.(\w+)' (.*)", line)
        if theorem:
            names = re.search(r"\[([^\]]*)\]", theorem[2])
            axioms[theorem[1]] = names[1].split(", ") if names else []
    mutations = {}
    for name, (old, new) in MUTATIONS.items():
        if source.count(old) != 1:
            raise ValueError(f"unexpected mutation anchor count: {name}")
        result = lean("--stdin", stdin=source.replace(old, new))
        text = result.stdout + result.stderr
        mutations[name] = result.returncode != 0 and "error:" in text
    return {"version": lean("--version").stdout.strip(), "exit": process.returncode,
            "warnings": (process.stdout + process.stderr).count("warning:"),
            "sorry": len(re.findall(r"\bsorry\b", source)), "axioms_by_theorem": axioms,
            "theorems": len(re.findall(r"^theorem ", source, re.M)), "mutations": mutations,
            "sha256": digest(path.read_bytes())}


if __name__ == "__main__":
    write("lean_status.json", guarded("audit_lean", check))
