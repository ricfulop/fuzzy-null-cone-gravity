"""Compile AuditX24D.lean (Lean 4.36.0, pure Init), print its axioms, and run live mutations.

    python3 -B verify_lean.py          # writes lean_results.json

Each mutation replaces one exact substring of the source and pipes the result to `lean --stdin`;
a mutation is live when Lean then exits non-zero with an error.  The 1-minute load is checked
inside this process before every Lean invocation (light-load rule), and Lean runs with -j2.
"""
import sys

sys.dont_write_bytecode = True

import os  # noqa: E402
import re  # noqa: E402
import subprocess  # noqa: E402

from common import ENV, HERE, load_guard, write_json  # noqa: E402

LEAN = "/Users/ricfulop/.elan/toolchains/leanprover--lean4---v4.36.0/bin/lean"
SRC = HERE / "AuditX24D.lean"
NAMESPACE = "AuditX24D"
ALLOWED_AXIOMS = {"propext", "Classical.choice", "Quot.sound"}

MUTATIONS = [
    ("triplet_character", "def chiT : Ch := (2, 2)", "def chiT : Ch := (1, 0)"),
    ("h1_wedge2_extra_mode", "def h1Wedge2 : List Ch := [(0,1), (0,2), (1,2), (2,1)]",
     "def h1Wedge2 : List Ch := [(0,1), (0,2), (1,2), (2,1), (1,1)]"),
    ("projection_WR", "def proj5 : List Int := [36, -36, 18, 18]", "def proj5 : List Int := [36, -36, 18, 19]"),
    ("single_pattern_demand", "(8821/250 : Rat) / (36/5) = 8821/1800", "(8821/250 : Rat) / (36/5) = 8822/1800"),
    ("triple_tau1_tau2_phi", "(if a = 1 ∧ b = 1 then 9 else 0)", "(if a = 1 ∧ b = 1 then 8 else 0)"),
    ("growth_cap_pi_bound", "(hp : pi < 355/113)", "(hp : pi < 7/2)"),
    ("XpYp_index", "def tXpYp : List Rat := [1/5, 3, 2]", "def tXpYp : List Rat := [2/5, 3, 2]"),
    ("split_gluino", "def wGluino : Int × Int := (0, 60)", "def wGluino : Int × Int := (0, 61)"),
]


def strip_comments(src):
    src = re.sub(r"/-.*?-/", "", src, flags=re.S)
    return re.sub(r"--[^\n]*", "", src)


def lean_run(args, text=None):
    load_guard()
    p = subprocess.run([LEAN, "-j2", *args], input=text, capture_output=True, text=True, cwd=HERE,
                       env=dict(os.environ, **ENV))
    return p.returncode, p.stdout + p.stderr


def check():
    src = SRC.read_text(encoding="utf-8")
    code = strip_comments(src)
    rc, out = lean_run([str(SRC)])
    theorems = re.findall(r"^theorem\s+(\S+)", src, flags=re.M)
    probe = src + "\n" + "\n".join(f"#print axioms {NAMESPACE}.{t}" for t in theorems) + "\n"
    rc_ax, out_ax = lean_run(["--stdin"], probe)
    axioms = {}
    for t in theorems:
        m = re.search(rf"'{NAMESPACE}\.{re.escape(t)}' depends on axioms: \[([^\]]*)\]", out_ax)
        if m:
            axioms[t] = sorted(a.strip() for a in m.group(1).split(",") if a.strip())
        elif re.search(rf"'{NAMESPACE}\.{re.escape(t)}' does not depend on any axioms", out_ax):
            axioms[t] = []
        else:
            axioms[t] = ["UNPARSED"]
    used = sorted({a for v in axioms.values() for a in v})
    muts = []
    for name, old, new in MUTATIONS:
        if src.count(old) != 1:
            muts.append({"name": name, "applied": False, "rejected": False})
            continue
        mrc, mout = lean_run(["--stdin"], src.replace(old, new))
        muts.append({"name": name, "applied": True, "rejected": mrc != 0 and "error" in mout})
    return {
        "lean_binary": LEAN, "file": SRC.name, "returncode": rc,
        "output_empty": out.strip() == "", "warnings": out.lower().count("warning"),
        "errors": out.lower().count("error"), "theorems": len(theorems), "theorem_names": theorems,
        "sorry": len(re.findall(r"\bsorry\b", code)), "native_decide": code.count("native_decide"),
        "imports": re.findall(r"^import\s+(\S+)", src, flags=re.M),
        "axioms_probe_returncode": rc_ax, "axioms_by_theorem": axioms, "axioms_used": used,
        "axioms_ok": set(used) <= ALLOWED_AXIOMS,
        "mutations": muts, "mutations_live": sum(m["rejected"] for m in muts),
    }


def main():
    r = check()
    write_json(HERE / "lean_results.json", r)
    print({k: r[k] for k in ("returncode", "warnings", "theorems", "sorry", "axioms_used", "mutations_live")})
    if r["returncode"] != 0:
        print(r)


if __name__ == "__main__":
    main()
