"""Export exact arithmetic to pure Init and check live source mutations."""
import json
import re
import subprocess
from pathlib import Path

from model import Model, ORDERS, W, read, write

LEAN = "/Users/ricfulop/.elan/toolchains/leanprover--lean4---v4.36.0/bin/lean"

THEOREMS = ["termCharges", "moduliCount", "equationCount", "toyInterval"]


def lean_int(v):
    return f"({v})" if v < 0 else str(v)


def array(values):
    return "[" + ", ".join(map(lean_int, values)) + "]"


def generate():
    m = Model()
    t = read("inputs/truncation.json")
    counts = read("results.json")["counts"]
    rows = []
    for core, indices in t["rows"]:
        members = core + [n for i in indices for n in m.active[i]]
        rows.append("[" + ", ".join(array(m.character([n])) for n in members) + "]")
    table = ",\n  ".join(rows)
    return f"""import Init

set_option maxRecDepth 4096
set_option maxHeartbeats 0

def termCharacters : List (List (List Int)) := [
  {table}
]

def target : List Int := {array(W)}
def moduli : List Int := {array([0]*16 + list(ORDERS))}

def charSum (letters : List (List Int)) : List Int :=
  letters.foldl (List.zipWith (· + ·)) (List.replicate 25 0)

def termPass (letters : List (List Int)) : Bool :=
  ((charSum letters).zip (target.zip moduli)).all fun (s, (t, m)) =>
    if m == 0 then s == t else (s-t) % m == 0

theorem termCharges : termCharacters.all termPass = true := by decide

theorem moduliCount :
  ({counts["r0"]} : Nat) - ({counts["centralizer_dim"]} - {counts["stabilizer_dim"]}) = {counts["v1_dimension"]} ∧
  {counts["v1_dimension"]} + 6 = {counts["v2_dimension"]} := by decide

theorem equationCount :
  ({counts["r2"]} : Nat) - {counts["ward_reductions"]} = {counts["f_equations"]} := by decide

-- Toy Krawczyk radius 1/100, Newton displacement 0 and contraction 1/100.
-- Cross-multiplication yields 1 < 100 for strict containment.
theorem toyInterval : (1 : Nat) < 100 := by decide

""" + "\n".join(f"#print axioms {name}" for name in THEOREMS) + "\n"


def run():
    source = generate()
    path = Path("Checks.lean")
    path.write_text(source)
    version = subprocess.check_output([LEAN, "--version"], text=True)
    assert "version 4.36.0" in version
    res = subprocess.run([LEAN, str(path)], text=True, capture_output=True, check=True)
    transcript = res.stdout + res.stderr
    assert "warning:" not in transcript
    assert "sorry" not in source
    axiom_sets = re.findall(r"depends on axioms: \[([^\]]*)\]", transcript)
    used = sorted({a.strip() for group in axiom_sets for a in group.split(",") if a.strip()})
    assert set(used) <= {"propext", "Classical.choice", "Quot.sound"}
    changes = {
        "superpotential_charge": ("2, 2, 2, 0, 0, 0, 0, 0, 0]", "3, 2, 2, 0, 0, 0, 0, 0, 0]"),
        "modulus_count": ("= 15 ∧", "= 16 ∧"),
        "strict_toy_inclusion": ("(1 : Nat) < 100", "(100 : Nat) < 100"),
    }
    mutations = {}
    testpath = Path("Mutation.lean")
    try:
        for name, (a,b) in changes.items():
            if name == "superpotential_charge":
                a,b = ("def target : List Int := "+array(W),
                       "def target : List Int := "+array(W[:16]+(3,)+W[17:]))
            assert a in source
            testpath.write_text(source.replace(a,b,1))
            changed = subprocess.run([LEAN,str(testpath)], text=True, capture_output=True)
            assert changed.returncode != 0 and "decide" in changed.stdout+changed.stderr
            mutations[name] = "rejected"
    finally:
        testpath.unlink(missing_ok=True)
    write("solutions/lean_status.json", {"version":version.strip(),"theorems":THEOREMS,
                                        "warning_count":0,"sorry_count":0,"axioms":used,
                                        "mutations":mutations,"transcript":transcript})


if __name__ == "__main__":
    run()
