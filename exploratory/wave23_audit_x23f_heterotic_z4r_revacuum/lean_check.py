"""Compile X23FChecks.lean, record axioms and run live mutations through lean --stdin.

Writes outputs/lean_status.json. Every mutation edits exactly one exported datum
that a theorem depends on; a mutation counts as rejected when lean exits nonzero
and prints an error.
"""
import json
import os
import re
import subprocess

HERE = os.path.dirname(os.path.abspath(__file__))
LEAN = "/Users/ricfulop/.elan/toolchains/leanprover--lean4---v4.36.0/bin/lean"
SRC = os.path.join(HERE, "X23FChecks.lean")
ALLOWED = {"propext", "Classical.choice", "Quot.sound"}


def run_lean(text):
    env = dict(os.environ, ELAN_OFFLINE="1")
    p = subprocess.run([LEAN, "--stdin"], input=text, capture_output=True, text=True, env=env, cwd=HERE)
    return p.returncode, p.stdout + p.stderr


MUTATIONS = {
    # coefficient of the first row of the first contrast certificate (+1)
    "contrast_coefficient": (r"^(def z4r_8_x2_rows : List \(Int × List Int\) := \[\()(-?\d+)",
                             None),
    # the claimed quarter value of the first contrast
    "contrast_value": (r"^(theorem z4r_8_x2_value : .* = )(\d+)( := by decide)$", None),
    # first exponent of the D1 certificate (+1)
    "d1_exponent": (r"^(def d1_z4r10_rows : List \(Int × List Int\) := \[\()(\d+)", None),
    # a sign in the Pluecker identity
    "pluecker_sign": (r"det3 x1 x2 x4 \* det3 x1 x3 x5 - det3 x1 x2 x5", None),
    # first coordinate of the first forbidding element's lift (+1)
    "forbid_lift": (r"^(def el0_u : List Int := \[)(-?\d+)", None),
}


def apply_mutation(src, key):
    pat = MUTATIONS[key][0]
    if key == "pluecker_sign":
        return src.replace("det3 x1 x2 x4 * det3 x1 x3 x5 - det3 x1 x2 x5",
                           "det3 x1 x2 x4 * det3 x1 x3 x5 + det3 x1 x2 x5", 1)
    m = re.search(pat, src, flags=re.M)
    assert m is not None, key
    val = int(m.group(2))
    new = val + 1 if key != "contrast_value" else (val + 1) % 4
    return src[:m.start(2)] + str(new) + src[m.end(2):]


def check():
    with open(SRC, encoding="utf-8") as fh:
        src = fh.read()
    code, out = run_lean(src)
    warnings = len(re.findall(r"warning", out))
    errors = len(re.findall(r"error", out))
    body = re.sub(r"/-.*?-/", "", src, flags=re.S)
    body = re.sub(r"--[^\n]*", "", body)
    axioms = set()
    for m in re.finditer(r"depends on axioms: \[([^\]]*)\]", out):
        axioms |= {a.strip() for a in m.group(1).split(",") if a.strip()}
    thms = re.findall(r"^theorem (\S+)", src, flags=re.M)
    no_axiom = len(re.findall(r"does not depend on any axioms", out))
    status = {"lean": LEAN.split("/")[-3], "exit_code": code, "errors": errors, "warnings": warnings,
              "sorry": len(re.findall(r"\bsorry\b", body)), "native_decide": len(re.findall(r"native_decide", body)),
              "theorems": thms, "axioms": sorted(axioms), "axioms_ok": axioms <= ALLOWED,
              "theorems_without_axioms": no_axiom, "mutations": {}}
    for key in MUTATIONS:
        mut = apply_mutation(src, key)
        assert mut != src
        c2, o2 = run_lean(mut)
        status["mutations"][key] = {"rejected": c2 != 0 and "error" in o2}
    return status


if __name__ == "__main__":
    st = check()
    os.makedirs(os.path.join(HERE, "outputs"), exist_ok=True)
    with open(os.path.join(HERE, "outputs", "lean_status.json"), "w", encoding="utf-8") as fh:
        json.dump(st, fh, indent=1, sort_keys=True, allow_nan=False)
        fh.write("\n")
    print(json.dumps({k: v for k, v in st.items() if k != "theorems"}, sort_keys=True))
