"""Compile AuditX24C.lean (Lean 4.36.0, pure Init), print its axioms, and run live mutations.

    python3 verify_lean.py          # writes lean_results.json

Each mutation replaces one exact substring of the source and pipes the result to `lean --stdin`;
a mutation is live when Lean then exits non-zero with an error.
"""
from __future__ import annotations

import os
import re
import subprocess
import sys
from pathlib import Path

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE))
from common import dump_json  # noqa: E402

LEAN = "/Users/ricfulop/.elan/toolchains/leanprover--lean4---v4.36.0/bin/lean"
SRC = HERE / "AuditX24C.lean"
ALLOWED_AXIOMS = {"propext", "Classical.choice", "Quot.sound"}

MUTATIONS = [
    ("beta_MSSM_b1", "def bMSSM : List Int := [198, 30, -90]", "def bMSSM : List Int := [199, 30, -90]"),
    ("x_charge_N", "def xBL  : List Int := [1, -1, -1, -3, 3, 3]", "def xBL  : List Int := [1, -1, -1, -3, 3, -3]"),
    ("trace_y6_x_value", "tr (List.zipWith (· * ·) y6 xBL) = 48", "tr (List.zipWith (· * ·) y6 xBL) = 49"),
    ("XY_T1_fifths", "def tXY  : List Int := [25, 15, 10]", "def tXY  : List Int := [24, 15, 10]"),
    ("farkas_bound_sharp", "    107431/18000 ≤ lXY := by", "    107432/18000 ≤ lXY := by"),
    ("nosplit_box_t2", "(h1 : t1 ≤ -5977/125) (h2 : t2 ≤ 583/40)", "(h1 : t1 ≤ -5977/125) (h2 : t2 ≤ 1583/40)"),
    ("m7_bundle_class", "[[0, 1, 1, -2], [0, 1, -2, 1], [0, -2, 1, 1]]", "[[0, 1, 1, -1], [0, 1, -2, 1], [0, -2, 1, 1]]"),
]


def env():
    e = dict(os.environ, ELAN_OFFLINE="1", OMP_NUM_THREADS="2", OPENBLAS_NUM_THREADS="2",
             MKL_NUM_THREADS="2", TORCH_NUM_THREADS="4", PYTHONDONTWRITEBYTECODE="1")
    return e


def strip_comments(src: str) -> str:
    src = re.sub(r"/-.*?-/", "", src, flags=re.S)
    return re.sub(r"--[^\n]*", "", src)


def lean_stdin(text: str):
    p = subprocess.run([LEAN, "--stdin"], input=text, capture_output=True, text=True, cwd=HERE, env=env())
    return p.returncode, p.stdout + p.stderr


def check() -> dict:
    src = SRC.read_text(encoding="utf-8")
    code = strip_comments(src)
    p = subprocess.run([LEAN, str(SRC)], capture_output=True, text=True, cwd=HERE, env=env())
    out = p.stdout + p.stderr
    theorems = re.findall(r"^theorem\s+(\S+)", src, flags=re.M)
    probe = src + "\n" + "\n".join(f"#print axioms AuditX24C.{t}" for t in theorems) + "\n"
    rc_ax, out_ax = lean_stdin(probe)
    axioms = {}
    for t in theorems:
        m = re.search(rf"'AuditX24C\.{re.escape(t)}' depends on axioms: \[([^\]]*)\]", out_ax)
        if m:
            axioms[t] = sorted(a.strip() for a in m.group(1).split(",") if a.strip())
        elif re.search(rf"'AuditX24C\.{re.escape(t)}' does not depend on any axioms", out_ax):
            axioms[t] = []
        else:
            axioms[t] = ["UNPARSED"]
    used = sorted({a for v in axioms.values() for a in v})
    muts = []
    for name, old, new in MUTATIONS:
        if src.count(old) != 1:
            muts.append({"name": name, "applied": False, "rejected": False})
            continue
        rc, mo = lean_stdin(src.replace(old, new))
        muts.append({"name": name, "applied": True, "rejected": rc != 0 and "error" in mo})
    return {
        "lean_binary": LEAN, "file": SRC.name, "returncode": p.returncode,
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
    dump_json(r, HERE / "lean_results.json")
    print({k: r[k] for k in ("returncode", "warnings", "theorems", "sorry", "axioms_used", "mutations_live")})


if __name__ == "__main__":
    main()
