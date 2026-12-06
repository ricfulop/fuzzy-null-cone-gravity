"""Compile lean/Checks.lean (pure Init, Lean 4.36.0), print its axioms and run live mutations.

Each mutation edits one literal in the source and must fail compilation (exit code != 0 and
"error" in the output).  Mutations are piped to `lean --stdin`, so no temporary files are made.
Writes outputs/lean_status.json.
"""
import json
import os
import re
import subprocess
import sys
import time

sys.dont_write_bytecode = True
HERE = os.path.dirname(os.path.abspath(__file__))
LEAN = "/Users/ricfulop/.elan/toolchains/leanprover--lean4---v4.36.0/bin/lean"
SRC = os.path.join(HERE, "lean", "Checks.lean")
ALLOWED_AXIOMS = {"propext", "Classical.choice", "Quot.sound"}


def run(src):
    env = dict(os.environ)
    env["ELAN_OFFLINE"] = "1"
    t0 = time.time()
    p = subprocess.run([LEAN, "--stdin"], input=src, capture_output=True, text=True, env=env)
    return p.returncode, p.stdout + p.stderr, time.time() - t0


def mutations(src):
    """(label, old, new): each replaces exactly one occurrence."""
    out = []
    out.append(("count r0 28 -> 27", "def r0Count : Nat := 28", "def r0Count : Nat := 27"))
    m = re.search(r"def dressW019 : List Nat := \[([^\]]*)\]", src)
    vals = m.group(1).split(", ")
    k = next(i for i, v in enumerate(vals) if v == "3")       # phi12^3 -> phi12^2
    vals2 = list(vals)
    vals2[k] = "2"
    out.append(("W019 dressing phi12^3 -> phi12^2 (order-13 multiple)",
                "def dressW019phi12 : List Nat := [%s]" % re.search(
                    r"def dressW019phi12 : List Nat := \[([^\]]*)\]", src).group(1),
                "def dressW019phi12 : List Nat := [%s]" % ", ".join(
                    (str(int(v) - 1) if i == k else v)
                    for i, v in enumerate(re.search(r"def dressW019phi12 : List Nat := \[([^\]]*)\]",
                                                    src).group(1).split(", ")))))
    m0 = re.search(r"def dress0 : List Nat := \[([^\]]*)\]", src)
    v0 = m0.group(1).split(", ")
    j = next(i for i, v in enumerate(v0) if v != "0")
    v0b = list(v0)
    v0b[j] = str(int(v0[j]) + 1)
    out.append(("order-11 dressing 0: one extra factor", m0.group(0),
                "def dress0 : List Nat := [%s]" % ", ".join(v0b)))
    ma = re.search(r"def adjA : List \(List Int\) := \[\[\(([-0-9]+) : Int\)", src)
    old = ma.group(0)
    new = old.replace("(%s : Int)" % ma.group(1), "(%d : Int)" % (int(ma.group(1)) + 1))
    out.append(("adjugate entry +1 (rank lower bound)", old, new))
    out.append(("image rank 15 -> 14 (deficit)", "def imageRank : Nat := 15", "def imageRank : Nat := 14"))
    return out


def main():
    with open(SRC, encoding="utf-8") as fh:
        src = fh.read()
    rc, log, wall = run(src)
    warnings = len(re.findall(r"warning", log))
    errors = len(re.findall(r"error", log))
    names = re.findall(r"^theorem (\S+)", src, re.M)
    ax_src = src + "\n" + "\n".join("#print axioms %s" % n for n in names) + "\n"
    rc2, axlog, _ = run(ax_src)
    used = set()
    for ln in axlog.splitlines():
        m = re.search(r"depends on axioms: \[(.*)\]", ln)
        if m:
            used |= {a.strip() for a in m.group(1).split(",") if a.strip()}
    no_ax = len(re.findall(r"does not depend on any axioms", axlog))
    muts = []
    for label, old, new in mutations(src):
        assert src.count(old) == 1, label
        r, lg, _ = run(src.replace(old, new))
        muts.append({"mutation": label, "exit": r, "fails": r != 0 and "error" in lg})
    stripped = re.sub(r"/-.*?-/|--[^\n]*", "", src, flags=re.S)
    st = {"lean": LEAN, "exit": rc, "warnings": warnings, "errors": errors, "wall_s": round(wall, 1),
          "theorems": len(names), "sorry": "sorry" in stripped, "native_decide": "native_decide" in stripped,
          "axioms_used": sorted(used), "axioms_ok": used <= ALLOWED_AXIOMS, "theorems_without_axioms": no_ax,
          "mutations": muts, "live_mutations": sum(1 for m in muts if m["fails"]),
          "imports": re.findall(r"^import (\S+)", src, re.M)}
    os.makedirs(os.path.join(HERE, "outputs"), exist_ok=True)
    with open(os.path.join(HERE, "outputs", "lean_status.json"), "w", encoding="utf-8") as fh:
        json.dump(st, fh, indent=1, allow_nan=False)
    print(json.dumps(st, indent=1))
    if rc != 0:
        print(log[-3000:])
    return 0 if (rc == 0 and warnings == 0 and st["axioms_ok"] and st["live_mutations"] == len(muts)) else 1


if __name__ == "__main__":
    sys.exit(main())
