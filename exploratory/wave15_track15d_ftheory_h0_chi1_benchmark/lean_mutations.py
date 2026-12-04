"""Compile lean/Track15D.lean and verify that targeted mutations are rejected by Lean.

Mutations cover the quantisation, tadpole, anomaly, Yukawa-rank, Euler/Todd and 5-adic constraints.
Writes lean_status.json.
"""
from __future__ import annotations

import json
import os
import re
import subprocess
import tempfile
from pathlib import Path

HERE = Path(__file__).resolve().parent
LEAN = Path("/Users/ricfulop/.elan/toolchains/leanprover--lean4---v4.36.0/bin/lean")
SRC = HERE / "lean" / "Track15D.lean"
ALLOWED = {"propext", "Classical.choice", "Quot.sound"}
MUTATIONS = {
    "tadpole_hypercharge": ("45 - 15 - 2 * 30 < (0:Int)", "45 - 15 - 2 * 6 < (0:Int)"),
    "quantization_parity": ("(10 + 0) % 2 = (0:Int)", "(11 + 0) % 2 = (0:Int)"),
    "anomaly_coefficient": ("-a + (-3) * (3*a - 2*b) + 2 * (5*a - 3*b) = 0", "-a + (-3) * (3*a - 2*b) + 3 * (5*a - 3*b) = 0"),
    "yukawa_rank": ("det3 1 0 0 1 1 1 1 2 4 ≠ 0", "det3 1 0 0 1 1 1 2 2 2 ≠ 0"),
    "euler_characteristic": ("chiY4 16 9 2 0 24 = 540", "chiY4 16 9 2 0 24 = 541"),
    "todd_identity": ("chiY4 l3 l2s ls2 s3 24 = 1440", "chiY4 l3 l2s ls2 s3 24 = 1441"),
    "five_adic_lemma": ("(h : (12*m*m) % 5 = 0)", "(h : (10*m*m) % 5 = 0)"),
    "twisting_obstruction": ("(450 - 5*k - 24) % 20", "(450 - 5*k - 30) % 20"),
}


def run(path: Path):
    env = dict(os.environ, ELAN_OFFLINE="1")
    p = subprocess.run([str(LEAN), str(path)], capture_output=True, text=True, env=env)
    return p.returncode, p.stdout + p.stderr


def main():
    text = SRC.read_text()
    code, log = run(SRC)
    axioms = set()
    for line in log.splitlines():
        m = re.search(r"depends on axioms: \[(.*)\]", line)
        if m:
            axioms |= {a.strip() for a in m.group(1).split(",")}
    status = {"file": "lean/Track15D.lean", "lean": "4.36.0", "returncode": code,
              "warnings": sum(1 for l in log.splitlines() if "warning" in l),
              "errors": sum(1 for l in log.splitlines() if "error" in l),
              "theorems": len(re.findall(r"^theorem ", text, flags=re.M)),
              "sorry": len(re.findall(r"\bsorry\b", text)), "native_decide": text.count("native_decide"),
              "axioms": sorted(axioms), "axioms_allowed": axioms <= ALLOWED, "mutations": {}}
    with tempfile.TemporaryDirectory() as d:
        for name, (old, new) in MUTATIONS.items():
            assert text.count(old) == 1, name
            mp = Path(d) / f"Mut_{name}.lean"
            mp.write_text(text.replace(old, new))
            c, _ = run(mp)
            status["mutations"][name] = {"rejected": c != 0}
    status["all_mutations_rejected"] = all(v["rejected"] for v in status["mutations"].values())
    (HERE / "lean_status.json").write_text(json.dumps(status, indent=1, allow_nan=False) + "\n")
    print(json.dumps(status, indent=1))


if __name__ == "__main__":
    main()
