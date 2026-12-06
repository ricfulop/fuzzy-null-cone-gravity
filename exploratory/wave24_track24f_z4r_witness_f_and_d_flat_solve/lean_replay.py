"""Export exact arithmetic to pure Init and check live source mutations."""
import re
import subprocess
from pathlib import Path

from model import Model, ORDERS, W, read, write

LEAN = "/Users/ricfulop/.elan/toolchains/leanprover--lean4---v4.36.0/bin/lean"

def lean_int(v):
    return f"({v})" if v < 0 else str(v)


def generate():
    model = Model()
    truncation = read("inputs/truncation.json")
    counts = read("results.json")["counts"]
    lines = ["import Init", ""]
    names = []
    first_target = None
    for index, (core, indices) in enumerate(truncation["rows"], 1):
        members = core + [n for i in indices for n in model.active[i]]
        chars = [model.character([n]) for n in members]
        conditions = []
        for col, target in enumerate(W):
            values = [char[col] for char in chars if char[col]]
            if not values and not target:
                continue
            signed_sum = " + ".join(map(lean_int, values)) or "0"
            lhs = f"(({signed_sum}) : Int)"
            if col >= 16:
                lhs = f"({lhs} % {ORDERS[col-16]})"
            conditions.append(f"{lhs} = {target}")
        name = f"termW{index:03d}"
        names.append(name)
        if index == 1:
            first_target = conditions[0]
        lines.extend([f"theorem {name} :", "  " + " ∧\n  ".join(conditions) + " := by decide", ""])
    lines.extend([f"""theorem moduliCount :
  ({counts["r0"]} : Nat) - ({counts["centralizer_dim"]} - {counts["stabilizer_dim"]}) = {counts["v1_dimension"]} ∧
  {counts["v1_dimension"]} + 6 = {counts["v2_dimension"]} := by decide

theorem equationCount :
  ({counts["r2"]} : Nat) - {counts["ward_reductions"]} = {counts["f_equations"]} := by decide

-- Toy Krawczyk radius 1/100, displacement 0, and contraction 1/100.
-- Clearing the denominators yields 1 < 100 for strict containment.
theorem toyInterval : (1 : Nat) < 100 := by decide
"""])
    names += ["moduliCount", "equationCount", "toyInterval"]
    lines.extend(f"#print axioms {name}" for name in names)
    return "\n".join(lines) + "\n", names, first_target


def run():
    source, theorems, first_target = generate()
    path = Path("Checks.lean")
    path.write_text(source)
    version = subprocess.check_output([LEAN, "--version"], text=True)
    assert "version 4.36.0" in version
    res = subprocess.run([LEAN, str(path)], text=True, capture_output=True, check=True, timeout=50)
    transcript = res.stdout + res.stderr
    assert "warning:" not in transcript
    assert "sorry" not in source
    axiom_sets = re.findall(r"depends on axioms: \[([^\]]*)\]", transcript)
    used = sorted({a.strip() for group in axiom_sets for a in group.split(",") if a.strip()})
    assert set(used) <= {"propext", "Classical.choice", "Quot.sound"}
    changes = {
        "superpotential_charge": (first_target, first_target.rsplit("=", 1)[0] + "= 991"),
        "modulus_count": ("= 15 ∧", "= 16 ∧"),
        "strict_toy_inclusion": ("(1 : Nat) < 100", "(100 : Nat) < 100"),
    }
    mutations = {}
    testpath = Path("Mutation.lean")
    try:
        for name, (a,b) in changes.items():
            assert a in source
            testpath.write_text(source.replace(a,b,1))
            changed = subprocess.run([LEAN,str(testpath)], text=True, capture_output=True, timeout=50)
            assert changed.returncode != 0 and "decide" in changed.stdout+changed.stderr
            mutations[name] = "rejected"
    finally:
        testpath.unlink(missing_ok=True)
    write("solutions/lean_status.json", {"version":version.strip(),"theorems":theorems,
                                        "warning_count":0,"sorry_count":0,"axioms":used,
                                        "mutations":mutations,"transcript":transcript})


if __name__ == "__main__":
    run()
