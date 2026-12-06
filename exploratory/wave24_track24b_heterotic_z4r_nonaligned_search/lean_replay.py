"""Export representative exact certificate rows and run live Lean mutations."""
import json
import os
from pathlib import Path
import subprocess
from fractions import Fraction as F
from itertools import combinations
from math import lcm

from model24 import Model, HIGGS, phase4, add
from mass import Mass
from reproduce import ROOT, data, read

LEAN = Path("/Users/ricfulop/.elan/toolchains/leanprover--lean4---v4.36.0/bin/lean")


def lean_list(xs):
    return "[" + ", ".join(lean_list(x) if isinstance(x, (list, tuple)) else str(x) for x in xs) + "]"


def export():
    model = Model()
    runs = data()
    r = runs[0]["certificates"]
    face = next(row for row in r["projected_patterns"] if row["duals"])
    dual = face["duals"][0]["dual"]
    rows = [model.invariants[i].q for i in face["initial"]]
    dual_pair = sum(x * y for x, y in zip(dual, model.rhs))
    assert dual_pair <= 0
    first = r["fixed"][0]
    candidate = first["candidates"][0]
    u = tuple(map(F, candidate["u"]))
    i = r["projected_patterns"][candidate["pattern"]]["initial"][0]
    invariant = model.invariants[i]
    scale = lcm(4, *(x.denominator for x in u))
    u_int = [int(x * scale) for x in u]
    phase_int = phase4(first["e"], invariant.geo) * (scale // 4)
    active = tuple(r["controls"]["aligned_strata"][0]["active"])
    edges = [tuple(side.index(n) for side, n in zip(HIGGS, p))
             for p in Mass(model).upper(active) if p[0] in HIGGS[0]]
    cover = next((left, right) for k in range(5) for left in combinations(range(6), k)
                 for right in combinations(range(6), 4 - k)
                 if all(a in left or b in right for a, b in edges))
    pairs = "[" + ", ".join(f"({a}, {b})" for a, b in edges) + "]"
    raw = read("certificates/odd_candidate_0.json")
    checked = read("certificates/witness.json")
    powers = [int(a) for a in raw["FI"]]
    charges = [model.invariants[i].q for i in raw["active"]]
    columns = list(zip(*charges))
    from spectrum import MATTER, LIGHT_HIGGS
    e = checked["parity"]["e"]
    lift = tuple(map(F, checked["parity"]["u"]))
    den = lcm(4, *(v.denominator for v in lift))
    parity_u = [int(den * v) for v in lift]
    matter_rows = model.q
    matter_phase = [phase4(e, model.geo[n]) * (den // 4) for n in MATTER + LIGHT_HIGGS]
    desired = [den // 2] * len(MATTER) + [0] * len(LIGHT_HIGGS)
    mass = Mass(model)
    lower = []
    for block in raw["lower"]:
        for pair, powers_by_id in block.items():
            degree = add([tuple(p * x for x in mass.chars[int(i)]) for i, p in powers_by_id.items()], model.n + 9)
            target_degrees = mass.targets[tuple(pair.split("/"))]
            lower.append([x-y for x, y in zip(degree, target_degrees)])
    out = f"""import Init

def dot (a b : List Int) : Int :=
  (a.zip b).foldl (fun s p => s + p.1 * p.2) 0

def separator : List Int := {lean_list(dual)}
def initial : List (List Int) := {lean_list(rows)}
def target : List Int := {lean_list(model.rhs)}
def targetValue : Int := {dual_pair}

theorem farkas_data :
    (initial.all (fun r => decide (0 ≤ dot r separator))) = true ∧
    dot target separator = targetValue ∧ targetValue ≤ 0 := by decide

def numerator : List Int := {lean_list(u_int)}
def character : List Int := {lean_list(invariant.q)}
def geometric : Int := {phase_int}
def modulus : Int := {scale}

theorem neutral_phase :
    (dot numerator character + geometric) % modulus = 0 := by decide

def edges : List (Nat × Nat) := {pairs}
def left : List Nat := {lean_list(cover[0])}
def right : List Nat := {lean_list(cover[1])}
def bound : Nat := 4

theorem higgs_cover :
    edges.all (fun p => left.contains p.1 || right.contains p.2) = true ∧
    left.length + right.length = bound := by decide

def witnessPowers : List Int := {lean_list(powers)}
def witnessChargeColumns : List (List Int) := {lean_list(columns)}

theorem witness_fi :
    (witnessPowers.all (fun p => decide (0 < p))) = true ∧
    witnessChargeColumns.map (fun q => dot q witnessPowers) = target := by decide

def matterChargeRows : List (List Int) := {lean_list([matter_rows[n] for n in MATTER + LIGHT_HIGGS])}
def parityLift : List Int := {lean_list(parity_u)}
def matterPhase : List Int := {lean_list(matter_phase)}
def matterWanted : List Int := {lean_list(desired)}
def parityDen : Int := {den}

theorem witness_matter_parity :
    ((matterChargeRows.map (fun q => dot q parityLift)).zipWith
       (fun a b => (a + b) % parityDen) matterPhase) = matterWanted := by decide

def dressingResiduals : List (List Int) := {lean_list(lower)}
def dressingModuli : List Int := {lean_list([0] * model.n + [4,4,4,2,2,2,2,2,2])}

theorem witness_dressing_charges :
    dressingResiduals.length = 8 ∧ dressingResiduals.all (fun row =>
      (row.zip dressingModuli).all (fun p =>
        if p.2 = 0 then p.1 == 0 else p.1 % p.2 == 0)) = true := by decide

#print axioms witness_fi
#print axioms witness_matter_parity
#print axioms witness_dressing_charges
#print axioms farkas_data
#print axioms neutral_phase
#print axioms higgs_cover
"""
    return out, {
        "farkas_target": (f"def targetValue : Int := {dual_pair}", f"def targetValue : Int := {dual_pair + 1}"),
        "phase": (f"def geometric : Int := {phase_int}", f"def geometric : Int := {phase_int + 1}"),
        "rank_cover": ("def bound : Nat := 4", "def bound : Nat := 3"),
        "witness_fi": (f"def witnessPowers : List Int := {lean_list(powers)}",
                       f"def witnessPowers : List Int := {lean_list([powers[0] + 1] + powers[1:])}"),
        "witness_parity": (f"def matterWanted : List Int := {lean_list(desired)}",
                           f"def matterWanted : List Int := {lean_list([0] + desired[1:])}"),
    }


def run():
    source, edits = export()
    src = ROOT / "Checks.lean"
    src.write_text(source)
    invocation = [str(LEAN), "-j", "2"]
    version = subprocess.check_output([str(LEAN), "--version"], text=True).strip()
    assert "4.36.0" in version
    clean = subprocess.run(invocation + [src.name], cwd=ROOT, capture_output=True, text=True)
    assert clean.returncode == 0, clean.stdout + clean.stderr
    assert "warning" not in clean.stdout.lower() and not clean.stderr
    axioms = set()
    lines = clean.stdout.splitlines()
    assert len(lines) == 6
    for line in lines:
        if "does not depend on any axioms" not in line:
            threshold = "depends on axioms: ["
            assert threshold in line and line.endswith("]")
            axioms.update(line.split(threshold)[1][:-1].split(", "))
    assert axioms <= {"propext", "Classical.choice", "Quot.sound"}
    checks = {}
    temp = ROOT / "MutatedChecks.lean"
    try:
        for name, (a, b) in edits.items():
            assert source.count(a) == 1
            temp.write_text(source.replace(a, b))
            bad = subprocess.run(invocation + [temp.name], cwd=ROOT, capture_output=True, text=True)
            assert bad.returncode and "error" in bad.stdout
            checks[name] = next(line.strip() for line in bad.stdout.splitlines() if "error" in line)
    finally:
        temp.unlink(missing_ok=True)
    status = {"version": version, "theorems": 6, "warnings": 0, "sorry": 0,
              "axioms": sorted(axioms), "mutations": checks}
    (ROOT / "certificates/lean_status.json").write_text(json.dumps(status, indent=2, allow_nan=False) + "\n")
    print(json.dumps(status, indent=2, allow_nan=False))


if __name__ == "__main__":
    run()
