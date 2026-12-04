"""Export the exact projected certificate to pure Init and exercise live mutations."""
from fractions import Fraction as Q
import json
from pathlib import Path
import re
import subprocess

ROOT = Path(__file__).resolve().parent
LEAN = Path("/Users/ricfulop/.elan/toolchains/leanprover--lean4---v4.36.0/bin/lean")


def rat(x):
    q = Q(x)
    return f"({q.numerator}/{q.denominator})"


def read(x):
    return json.loads((ROOT/x).read_text())


def source():
    src = (ROOT/"lean/Proof.lean").read_text()
    data = read("island.json")
    nominal = data["scans"]["4"]
    tested = nominal["lambda_scan"]["1/800"]["continuum"]
    rows = []
    for cell in nominal["mass_cells"]:
        lo, hi = cell["x"]
        hi = "none" if hi is None else f"some {rat(hi)}"
        rows.append(f"({rat(lo)}, {hi}, {cell['beta']}, " +
                    ", ".join(map(rat,cell["L1_x2_hi"]+cell["C_sqrt_x_hi"])) + ")")
    point = [Q(n)*10**6 for n in read("controls.json")["T6"]]
    pos_cols = [rat(v[0]) for v in tested["target_columns"]]
    src += "\ndef rows : List (Rat × Option Rat × Rat × Rat × Rat × Rat × Rat) := [\n  "
    src += ",\n  ".join(rows) + "]\n"
    src += f"""
def piLower : Rat := {rat("3141592653589793/1000000000000000")}
def lambda : Rat := 1/800
def supportUpper : Rat := {rat(tested["support_upper"])}
def controlTargetLower : Rat := {rat(tested["target_source"][0])} +
    {(' + '.join(f'{rat(g)} * {c}' for g,c in zip(point,pos_cols)))}

theorem firstCellArithmetic :
    supportMultiplier 4 1 {rat(nominal["mass_cells"][0]["L1_x2_hi"][1])}
      {rat(nominal["mass_cells"][0]["C_sqrt_x_hi"][0])}
      {rat(nominal["mass_cells"][0]["C_sqrt_x_hi"][1])}
      = {rat(nominal["mass_cells"][0]["support_prefactor"])} := by decide +kernel

theorem continuumSupportArithmetic :
    (rows.map piece).foldl (· + ·) 0 / (piLower * lambda) ≤ supportUpper := by decide +kernel

theorem controlFarkas : controlTargetLower > supportUpper := by decide +kernel

#print axioms tailStep
#print axioms telescope
#print axioms tailUpper
#print axioms firstCellArithmetic
#print axioms continuumSupportArithmetic
#print axioms controlFarkas
#print axioms syntheticRetains
#print axioms syntheticCancels

end SmoothReference
"""
    return src


def compile_lean(path):
    return subprocess.run([str(LEAN),str(path)], check=False, capture_output=True, text=True)


def main():
    path = ROOT/"lean/Certificate.lean"
    original = source()
    path.write_text(original)
    result = compile_lean(path)
    assert result.returncode == 0, result.stdout + result.stderr
    version = subprocess.check_output([str(LEAN),"--version"],text=True).strip()
    assert "version 4.36.0" in version
    log = result.stdout + result.stderr
    assert "warning" not in log.lower()
    axioms = sorted(set(a for listing in re.findall(r"depends on axioms: \[([^\]]*)\]",log)
                        for a in listing.split(", ")))
    assert set(axioms) <= {"propext","Classical.choice","Quot.sound"}
    mutation = ROOT/"lean/Mutation.lean"
    changes = [
        ("tail coefficient", "(2*j + 1)", "(2*j + 2)"),
        ("tail constant multiplier", "(k+1)^2 * (eqL1+oppL1)", "(k+2)^2 * (eqL1+oppL1)"),
        ("reachable PASS", "synthetic 8 = .pass", "synthetic 8 = .stop"),
        ("Farkas direction", "controlTargetLower > supportUpper", "controlTargetLower < supportUpper"),
    ]
    outcomes = {}
    try:
        for name, before, after in changes:
            assert original.count(before) == 1
            mutation.write_text(original.replace(before,after,1))
            altered = compile_lean(mutation)
            assert altered.returncode != 0, name
            outcomes[name] = next(line.split("error: ",1)[-1]
                                  for line in altered.stdout.splitlines() if "error:" in line)
    finally:
        mutation.unlink(missing_ok=True)
    (ROOT/"lean/status.json").write_text(json.dumps({
        "version": version, "warnings": 0, "sorry": 0, "axioms": axioms,
        "theorems": len(re.findall(r"^theorem ",original,re.M)), "mutations": outcomes,
    },indent=2,allow_nan=False)+"\n")
    print(log)


if __name__ == "__main__":
    main()
