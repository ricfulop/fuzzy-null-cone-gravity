"""Live mutations of lean/X21B.lean: each mutated source is piped to `lean --stdin` and must fail
(nonzero exit code and an error message).  Also prints the axioms of the main theorems.
Usage: python3 lean_mutations.py [path/to/lean]  -> writes lean/mutations.json"""
import pathlib
import json
import os
import subprocess
import sys

HERE = os.path.dirname(os.path.abspath(__file__))
LEAN = sys.argv[1] if len(sys.argv) > 1 else \
    "/Users/ricfulop/.elan/toolchains/leanprover--lean4---v4.36.0/bin/lean"
SRC = os.path.join(HERE, "lean", "X21B.lean")

MUTATIONS = [
    ("survivor operator charges: IA d^c charge 4 -> -2",
     "def IA : Ch := ⟨-1, -2, 4, 3, 0, 3, -3⟩", "def IA : Ch := ⟨-1, -2, -2, 3, 0, 3, -3⟩"),
    ("survivor operator charges: III x B (0,-1/2) u^c charge -4 -> -10",
     "def IIIBb : Ch := ⟨4, -4, -4, -6, 6, 0, 0⟩", "def IIIBb : Ch := ⟨4, -10, -4, -6, 6, 0, 0⟩"),
    ("C04 argument: T3* charge 4 -> 10",
     "def dPool : List Int := [4, -2, -2]", "def dPool : List Int := [10, -2, -2]"),
    ("C04 argument: u^c (T4*) charge 4 -> 2",
     "def qu : Int := 4", "def qu : Int := 2"),
    ("9Z divisibility: S_Q . H*S0 = 9 -> 3",
     "[0, 0, 9, 9, 9, 0, 9, -18", "[0, 0, 3, 9, 9, 0, 9, -18"),
    ("S_Q/9 integrality: S_Q . S_Q = -18 -> -81",
     "def selfInt : Int := -18", "def selfInt : Int := -81"),
]

AXIOM_THEOREMS = ["X21B.ok_large", "X21B.Survivors.passing_IA", "X21B.Survivors.dim4_charged",
                  "X21B.C04.c04_no_escape", "X21B.P3row.gcd_is_nine", "X21B.P3row.quotient_not_integral"]


def run(src):
    env = dict(os.environ, ELAN_OFFLINE="1")
    p = subprocess.run([LEAN, "--stdin"], input=src.encode(), capture_output=True, env=env)
    return p.returncode, p.stdout.decode() + p.stderr.decode()


def main():
    src = pathlib.Path(SRC).read_text(encoding="utf-8")
    rc, out = run(src)
    base = {"exit": rc, "output": out.strip()}
    res = []
    for label, old, new in MUTATIONS:
        assert src.count(old) == 1, label
        rc, out = run(src.replace(old, new))
        res.append({"mutation": label, "exit": rc, "error_reported": "error" in out,
                    "caught": rc != 0 and "error" in out, "first_error": next((l for l in out.splitlines() if "error" in l), "")})
    ax_src = src + "\n" + "\n".join(f"#print axioms {t}" for t in AXIOM_THEOREMS) + "\n"
    rc, out = run(ax_src)
    axioms = [l for l in out.splitlines() if "depends on axioms" in l or "does not depend" in l]
    return {"baseline": base, "mutations": res, "all_caught": all(r["caught"] for r in res),
            "axiom_lines": axioms}


if __name__ == "__main__":
    r = main()
    with open(os.path.join(HERE, "lean", "mutations.json"), "w") as fh:
        json.dump(r, fh, indent=1, allow_nan=False)
    print(json.dumps(r, indent=1))
