"""Compile lean/X21G.lean (pure Init, Lean 4.36.0) and run live mutations through --stdin.

Writes lean/status.json without timings so reruns are byte-identical.
"""
import os
from pathlib import Path
import re
import subprocess

from x21g_common import write_json

ROOT = Path(__file__).resolve().parent
LEAN = Path("/Users/ricfulop/.elan/toolchains/leanprover--lean4---v4.36.0/bin/lean")
SOURCE = ROOT / "lean" / "X21G.lean"
ALLOWED = {"propext", "Classical.choice", "Quot.sound"}

MUTATIONS = {
    "cf5 partial-fraction coefficient": ("q * s ^ 2 + s ^ 3) + s ^ 4 := by grind",
                                         "q * s ^ 2 + 2 * s ^ 3) + s ^ 4 := by grind"),
    "D18 sign": ("= -(q * s * (q - s)) := by grind", "= (q * s * (q - s)) := by grind"),
    "Farkas margin numerator": ("stressLo - supportUpper = 76426578523892705557 / 3584000000000000",
                                "stressLo - supportUpper = 76426578523892705558 / 3584000000000000"),
    "T6 witness cap direction": ("33 * (sourceHi + dot colHi t6) ≤ 1600", "33 * (sourceHi + dot colHi t6) ≥ 1600"),
    "S3-Beta22 floor 358 to 359": ("/ piHi > 358 ∧", "/ piHi > 359 ∧"),
    "H8 denominator": ("harmonic 8 = 761 / 280", "harmonic 8 = 761 / 281"),
}


def env():
    e = dict(os.environ)
    e["ELAN_OFFLINE"] = "1"
    return e


def compile_text(text):
    r = subprocess.run([str(LEAN), "--stdin"], input=text, capture_output=True, text=True, env=env(), cwd=ROOT)
    return r.returncode, r.stdout + r.stderr


def run():
    text = SOURCE.read_text()
    code, out = compile_text(text)
    axioms = {}
    for m in re.finditer(r"'([\w.]+)' depends on axioms: \[([^\]]*)\]", out):
        axioms[m.group(1)] = sorted(a.strip() for a in m.group(2).split(",") if a.strip())
    theorems = re.findall(r"^theorem (\w+)", text, flags=re.M)
    status = {
        "lean": "leanprover/lean4 v4.36.0, pure Init",
        "file": "lean/X21G.lean",
        "exit_code": code,
        "errors": out.count("error"),
        "warnings": out.count("warning"),
        "sorry_in_source": "sorry" in text,
        "native_decide_in_source": "native_decide" in text,
        "theorems": theorems,
        "axioms": axioms,
        "every_theorem_has_axiom_report": sorted(t.split(".")[-1] for t in axioms) == sorted(theorems),
        "axioms_within_standard_set": all(set(v) <= ALLOWED for v in axioms.values()),
        "mutations": {},
    }
    for name, (old, new) in MUTATIONS.items():
        assert text.count(old) == 1, name
        mcode, mout = compile_text(text.replace(old, new))
        status["mutations"][name] = {"rejected": mcode != 0 and "error" in mout, "exit_code_nonzero": mcode != 0}
    status["all_mutations_rejected"] = all(v["rejected"] for v in status["mutations"].values())
    return status


if __name__ == "__main__":
    st = run()
    write_json("lean/status.json", st)
    print({k: v for k, v in st.items() if k != "axioms"})
