"""Compile Track24L.lean, run the recorded live mutations, write lean_status.json."""
import os
import re
import subprocess
import common

LEAN = "/Users/ricfulop/.elan/toolchains/leanprover--lean4---v4.36.0/bin/lean"
SRC = common.path("Track24L.lean")
ALLOWED = {"propext", "Classical.choice", "Quot.sound"}

MUTATIONS = [
    {"id": "L1", "what": "b12: 4 -> 8 (negative control N1)",
     "old": "entries 16 (-4) 4 4 4 (-4) 4 4 4 (-4)", "new": "entries 16 (-4) 8 4 4 (-4) 4 4 4 (-4)"},
    {"id": "L2", "what": "stack a multiplicity 4 -> 5", "old": "[(4, 1, 0, 3, 1, 3, -1)", "new": "[(5, 1, 0, 3, 1, 3, -1)"},
    {"id": "L3", "what": "q = h - 2 -> h - 4 in tadpole0 (negative control N2)",
     "old": "3 * (16 * (h - 2))) - 32 = 0", "new": "3 * (16 * (h - 4))) - 32 = 0"},
    {"id": "L4", "what": "z0 last entry -4 -> -3", "old": "dot (Arow h 1) [1, -4, -4, -4] = 0", "new": "dot (Arow h 1) [1, -4, -4, -3] = 0"},
    {"id": "L5", "what": "mu1^2/R6 = 3/10 -> 4/10", "old": "192 * 10 = 640 * 3", "new": "192 * 10 = 640 * 4"},
    {"id": "L6", "what": "S3_1 (2,1)^3 -> (2,1)(2,1)(2,-1) claimed closed", "old": "closed cfiEntries 2 1 2 1 2 1 = true",
     "new": "closed cfiEntries 2 1 2 1 2 (-1) = true"},
]


def run(src_text):
    env = dict(os.environ, ELAN_OFFLINE="1")
    p = subprocess.run([LEAN, "--stdin"], input=src_text, capture_output=True, text=True, env=env, cwd=common.HERE)
    return p.returncode, p.stdout + p.stderr


def strip_comments(text):
    text = re.sub(r"/-.*?-/", "", text, flags=re.S)
    return "\n".join(line.split("--")[0] for line in text.splitlines())


def status():
    with open(SRC, encoding="utf-8") as f:
        src = f.read()
    code, out = run(src)
    axioms = set()
    for m in re.finditer(r"depends on axioms: \[([^\]]*)\]", out):
        axioms |= {a.strip() for a in m.group(1).split(",") if a.strip()}
    body = strip_comments(src)
    muts = []
    for mu in MUTATIONS:
        assert src.count(mu["old"]) == 1, mu["id"]
        c2, o2 = run(src.replace(mu["old"], mu["new"]))
        muts.append({"id": mu["id"], "what": mu["what"], "exit_code": c2, "breaks": c2 != 0 and "error" in o2})
    return {
        "lean": LEAN, "exit_code": code, "errors": out.count("error"), "warnings": out.count("warning"),
        "theorems": len(re.findall(r"^theorem ", src, flags=re.M)),
        "sorry": len(re.findall(r"\bsorry\b", body)), "native_decide": len(re.findall(r"native_decide", body)),
        "axioms": sorted(axioms), "axioms_ok": axioms <= ALLOWED,
        "mutations": muts, "live_mutations": sum(1 for m in muts if m["breaks"]),
        "covers": "tadpole brane sums and residuals for every h; 12 CFI Jacobi constraints, full Jacobi identity, unimodularity; "
                  "Q-even for every even h and Q-8 failure; ker A = z0 for every h, rank 3; H period over (2,1)^3; Stueckelberg "
                  "vectors of a, h1, h2 not in ker A; closure of a, h1 (fail) and (2,1)^3, b (hold); Laplacian Casimir values; "
                  "Milnor R6 t tau = 640; mu1^2/R6 = 3/10; KK constants 4 and 15/4 and the bound for lam0 < 1; DGKT multiplet masses; "
                  "axion multiplet {0,-2}; BF margin and 4 Delta(Delta-3) + 9 = (2 Delta - 3)^2.",
        "not_covered": "the irrational vacuum (root of the cubic), the 60-digit spectrum, the curvature calibration ratio -1/16.",
    }


if __name__ == "__main__":
    st = status()
    common.dump_json("lean_status.json", st)
    print({k: v for k, v in st.items() if k not in ("covers", "not_covered")})
