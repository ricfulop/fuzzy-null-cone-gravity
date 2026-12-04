"""Compile lean/Track18E.lean (Lean 4.36.0, pure Init) and run live mutations via `lean --stdin`.

Writes data/lean_status.json: theorem count, warnings, sorry, native_decide, axioms and
the outcome of each mutation (each must be REJECTED, i.e. fail to compile).
"""

from __future__ import annotations

import json
import os
import re
import subprocess

HERE = os.path.dirname(os.path.abspath(__file__))
LEAN = "/Users/ricfulop/.elan/toolchains/leanprover--lean4---v4.36.0/bin/lean"
SRC = os.path.join(HERE, "lean", "Track18E.lean")
ALLOWED_AXIOMS = {"propext", "Classical.choice", "Quot.sound"}

MUTATIONS = [
    ("graviton gap 6k -> 7k (false at k = 2, j = 2)",
     "    6 * k ≤ 2 * k * k + (j - 1) * (j + 2) := by", "    7 * k ≤ 2 * k * k + (j - 1) * (j + 2) := by"),
    ("scalar gap 7k -> 8k (false at k = 2, j = 2)",
     "    7 * k ≤ 2 * k * k + j * (j + 1) := by", "    8 * k ≤ 2 * k * k + j * (j + 1) := by"),
    ("support lemma without the kernel half-width (nu <= B instead of nu + h <= B)",
     "(hnu : nu + h ≤ B)", "(hnu : nu ≤ B)"),
    ("gain screen with b >= 1 instead of b > 1",
     "theorem gain_screen_fails (b rw2 : Rat) (hb : 1 < b)", "theorem gain_screen_fails (b rw2 : Rat) (hb : 1 ≤ b)"),
    ("Ohmic window with b > 0 instead of b > 1",
     "theorem ohmic_window_excludes_zero (b gmin : Rat) (hb : 1 < b)",
     "theorem ohmic_window_excludes_zero (b gmin : Rat) (hb : 0 < b)"),
    ("lossless wall with Re Z = 1 instead of 0",
     "theorem lossless_wall (X : Rat) : nsq (1 - 0) (-X) = nsq (1 + 0) X", "theorem lossless_wall (X : Rat) : nsq (1 - 1) (-X) = nsq (1 + 1) X"),
]


def run(src_text: str) -> tuple[int, str]:
    env = dict(os.environ, ELAN_OFFLINE="1")
    p = subprocess.run([LEAN, "--stdin"], input=src_text, capture_output=True, text=True, env=env,
                       cwd=os.path.join(HERE, "lean"))
    return p.returncode, p.stdout + p.stderr


def main() -> dict:
    src = open(SRC, encoding="utf-8").read()
    code, outp = run(src)
    theorems = re.findall(r"^theorem\s+(\w+)", src, flags=re.M)
    axioms_lines = re.findall(r"depends on axioms: \[([^\]]*)\]", outp)
    axioms = sorted({a.strip() for line in axioms_lines for a in line.split(",") if a.strip()})
    status = {
        "lean_binary": LEAN,
        "file": "lean/Track18E.lean",
        "compile_exit": code,
        "theorems": theorems,
        "n_theorems": len(theorems),
        "n_print_axioms": len(axioms_lines),
        "warnings": outp.count("warning"),
        "errors": outp.count("error"),
        "sorry_in_source": "sorry" in src.replace("No sorry", ""),
        "native_decide_in_source": "native_decide" in src.replace("no native_decide", ""),
        "axioms": axioms,
        "axioms_subset_ok": set(axioms) <= ALLOWED_AXIOMS,
        "mutations": [],
    }
    for name, old, new in MUTATIONS:
        assert src.count(old) == 1, name
        mcode, mout = run(src.replace(old, new))
        status["mutations"].append({"name": name, "exit": mcode,
                                    "rejected": bool(mcode != 0 and "error" in mout)})
    status["n_mutations_rejected"] = sum(m["rejected"] for m in status["mutations"])
    with open(os.path.join(HERE, "data", "lean_status.json"), "w") as fh:
        json.dump(status, fh, indent=1, allow_nan=False)
    return status


if __name__ == "__main__":
    st = main()
    print(json.dumps({k: v for k, v in st.items() if k != "mutations"}, indent=1))
    for m in st["mutations"]:
        print(m)
