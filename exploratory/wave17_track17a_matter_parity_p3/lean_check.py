"""Build and mutate the pure-Init arithmetic certificate."""
import json
import re
import subprocess
import tempfile
from pathlib import Path

HERE = Path(__file__).resolve().parent
LEAN = Path.home()/".elan/toolchains/leanprover--lean4---v4.36.0/bin/lean"
THEOREMS = ("basis_generates", "smith_certificate", "invariant_factors",
            "family_chirality", "graph_obstruction", "tadpole")


def emit(data):
    text = """import Init

set_option maxRecDepth 10000
set_option maxHeartbeats 0

abbrev Mat := List (List Int)
def row (m : Mat) (i : Nat) : List Int := m[i]?.getD []
def dot (u v : List Int) : Int := (u.zipWith (· * ·) v).foldl (· + ·) 0
def transpose (m : Mat) : Mat :=
  (List.range (row m 0).length).map fun j => m.map fun r => r[j]?.getD 0
def mm (m n : Mat) : Mat := m.map fun r => (transpose n).map (dot r)
def diag (d : List Int) : Mat :=
  (List.range d.length).map fun i =>
    (List.range d.length).map fun j => if i = j then d[i]?.getD 0 else 0
def ident (n : Nat) : Mat := diag (List.replicate n 1)

"""
    for name, value in data.items():
        ty = "Mat" if isinstance(value, list) and isinstance(value[0], list) else (
            "List Int" if isinstance(value, list) else "Int")
        args = str(value).replace("'", '"')
        text += f"def {name} : {ty} := {args}\n"

    text += """
theorem basis_generates :
    mm (transpose relations) (mm basis_gram relations) = all_gram ∧
    [0, 1, 2, 3, 4, 5, 6, 7, 12, 13, 16].map
      (row (transpose relations)) = ident 11 := by decide

theorem smith_certificate :
    mm left left_inv = ident 11 ∧ mm right right_inv = ident 11 ∧
    mm (mm left basis_gram) right = diag smith_diagonal := by decide

theorem invariant_factors :
    smith_diagonal = [1,1,1,1,1,1,2,2,2,288,288] ∧
    smith_diagonal.foldl (· * ·) 1 = 663552 := by decide

theorem family_chirality :
    chiral_indices = [-3,0,3,0,3,0,-3,3,0] ∧
    mm conditions_scaled6 G48_in_basis =
      (List.replicate 6 [0]) ++ chiral_indices.map (fun z => [288*z]) := by decide

theorem graph_obstruction :
    mm graph_pairing_in_basis G48_in_basis = [[0]] ∧
    mm graph_pairing_in_basis c2_in_basis = [[1]] ∧
    (1 : Int) % 2 = 1 := by decide

theorem tadpole :
    mm (transpose G48_in_basis) (mm basis_gram G48_in_basis) = [[5760]] ∧
    chi = 1086 ∧ formal_tadpole = 44 ∧
    192*chi - 5760 = 4608*formal_tadpole := by decide

"""
    return text+"\n".join("#print axioms "+name for name in THEOREMS)+"\n"


def replay():
    data = json.loads((HERE/"arithmetic.json").read_text())
    source = emit(data)
    assert (HERE/"Arithmetic.lean").read_text() == source
    assert "version 4.36.0" in subprocess.check_output([LEAN, "--version"], text=True)
    original = subprocess.run([LEAN, HERE/"Arithmetic.lean"], capture_output=True, text=True, check=True)
    stdout = original.stdout+original.stderr
    assert "warning:" not in stdout and "sorry" not in source
    assert "native_decide" not in source
    axioms = set()
    for names in re.findall(r"depends on axioms: \[(.*?)\]", stdout):
        axioms.update(names.split(", "))
    assert axioms <= {"propext", "Classical.choice", "Quot.sound"}
    outcomes = {}
    for name, old, altered in (
        ("smith", "2, 2, 2, 288, 288]", "2, 2, 2, 288, 287]"),
        ("graph", "mm graph_pairing_in_basis c2_in_basis = [[1]]",
         "mm graph_pairing_in_basis c2_in_basis = [[2]]"),
        ("tadpole", "formal_tadpole = 44", "formal_tadpole = 43"),
        ("chirality", "chiral_indices = [-3,0,3,0,3,0,-3,3,0]",
         "chiral_indices = [-3,0,3,0,2,0,-3,3,0]"),
    ):
        assert source.count(old) == 1
        with tempfile.TemporaryDirectory() as temp:
            p = Path(temp)/"Mutation.lean"
            p.write_text(source.replace(old, altered))
            run = subprocess.run([LEAN, p], text=True, capture_output=True)
        outcomes[name] = {"rejected": run.returncode != 0,
                          "decide_rejected_false": "Tactic `decide` proved" in run.stdout+run.stderr}
        if not outcomes[name]["rejected"]:
            raise RuntimeError(f"Lean accepted mutation {name}")
        assert outcomes[name]["decide_rejected_false"]
    return {"theorems": list(THEOREMS), "warnings": 0, "sorry": 0, "axioms": sorted(axioms),
            "mutations": outcomes}


if __name__ == "__main__":
    data = json.loads((HERE/"arithmetic.json").read_text())
    (HERE/"Arithmetic.lean").write_text(emit(data))
    result = replay()
    (HERE/"lean_result.json").write_text(json.dumps(result, indent=2, allow_nan=False)+"\n")
