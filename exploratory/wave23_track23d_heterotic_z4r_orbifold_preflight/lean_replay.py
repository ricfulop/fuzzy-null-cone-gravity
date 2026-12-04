"""Generate and replay pure Init arithmetic certificates."""
from pathlib import Path
from subprocess import run
from tempfile import TemporaryDirectory

from marked_model import embedding
from spectrum_replay import ROOT
from vacuum_replay import OPERATORS


LEAN = Path("/Users/ricfulop/.elan/toolchains/leanprover--lean4---v4.36.0/bin/lean")


def lean_list(values):
    if isinstance(values, (tuple, list)):
        return "[" + ", ".join(map(lean_list, values)) + "]"
    return str(values)


def lean_source(spec, spectrum, vacuum):
    twists, shifts, wilsons, free = embedding(spec)
    fields = {f["label"]: f for f in spectrum["matter"]}

    def scaled(rows):
        return lean_list([[int(8 * v) for v in row] for row in rows])

    labels = ("q1", "ub1", "db1", "l1", "eb1", "hb1", "h1")
    role_index = {role: i for i, role in enumerate(("Q", "U", "D", "L", "E", "Hu", "Hd"))}
    operator_factors = [[role_index[s] for s in factors] for factors in OPERATORS.values()]
    representations = [(f["dimensions"], f["R_unlifted"]) for f in spectrum["matter"]]
    anomalies = [[*d, r] for d, r in representations]
    neutral = len(spectrum["neutral_multiplets"])
    support = [
        fields[name]["weights"][i - 1]
        for name, indices in spec["vev_components"].items() for i in indices
    ]
    unbroken = vacuum["unbroken"]
    return f"""import Init

-- All gauge and geometric vectors are scaled by eight.
set_option maxRecDepth 8192
set_option maxHeartbeats 5000000

def twists : List (List Int) := {scaled(twists)}
def shifts : List (List Int) := {scaled(shifts)}
def wilsons : List (List Int) := {scaled(wilsons)}
def freeLine : List Int := {scaled([free])[1:-1]}
def vevWeights : List (List Int) := {scaled(support)}
def extra : List Int := {lean_list(unbroken["extra_generator"])}
def traceP8 : List Int := {scaled([spectrum["anomalies"]["trace_vector"]])[1:-1]}
def matter : List (List Int) := {lean_list(anomalies)}
def visibleR : List Int := {lean_list([fields[n]["R_unlifted"] for n in labels])}
def operators : List (List Nat) := {lean_list(operator_factors)}

def ip (a b : List Int) : Int := ((a.zip b).map fun xy => xy.1 * xy.2).sum
def plus (a b : List Int) : List Int := (a.zip b).map fun (x,y) => x + y
def times (k : Int) (a : List Int) : List Int := a.map (k * ·)
def bitSums (n : Nat) (rows : List (List Int)) : List (List Int) :=
  rows.foldr (fun row rows' => rows' ++ rows'.map (plus row)) [List.replicate n 0]

theorem localLevelMatching :
    ((bitSums 16 shifts).zip (bitSums 3 twists)).all
      (fun (v,t) => (bitSums 16 wilsons).all fun w =>
         let u := plus v w
         let f := plus u freeLine
         (2 * (ip u u - ip t t)) % 128 == 0 &&
         (4 * (ip f f - ip t t)) % 128 == 0) = true := by decide

theorem mixedCongruences :
    ((bitSums 16 shifts).zip (bitSums 3 twists)).all
      (fun (v,t) => ((bitSums 16 shifts).zip (bitSums 3 twists)).all
        (fun (u,s) => (ip v u - ip t s) % 64 == 0) &&
        (List.range 6).all (fun i =>
          (t[i / 2]! % 8 != 0 || ip v wilsons[i]! % 64 == 0))) = true ∧
    (wilsons.all fun w => wilsons.all (fun u => ip w u % 64 == 0)
                   && ip freeLine w % 64 == 0) = true ∧
    (2 * ip freeLine freeLine) % 64 = 0 := by decide

def twiceAnomaly (factor : Nat) (adjoint : Int) : Int :=
  2 * adjoint + (matter.map fun row =>
    let dim : Int := row[factor]!
    if dim > 1 then
      (row.take 5).prod / dim * (row[5]! - 1)
    else 0).sum

def gravityAnomaly : Int :=
  -21 + {16 + len(spectrum["retained_roots"])} - {neutral} +
  (matter.map fun row => (row.take 5).prod * (row[5]! - 1)).sum

theorem anomalyCoefficients :
    twiceAnomaly 0 3 = 6 ∧ twiceAnomaly 1 2 = 2 ∧
    twiceAnomaly 2 3 = 14 ∧ twiceAnomaly 3 2 = 2 ∧ twiceAnomaly 4 2 = 6 ∧
    gravityAnomaly = 28 ∧ (gravityAnomaly - 24 * 3) % 2 = 0 := by decide

theorem operatorCharges :
    (operators.map fun term => (term.map fun i => visibleR[i]!).sum % 4) =
      [0, 1, 3, 3, 3, 0, 0, 2] := by decide

theorem survivingCartan :
    (vevWeights.all fun w => ip extra w == 0) = true ∧
    ip extra traceP8 = 0 ∧ 2 * ip extra extra = 140 := by decide

#print axioms localLevelMatching
#print axioms mixedCongruences
#print axioms anomalyCoefficients
#print axioms operatorCharges
#print axioms survivingCartan
"""


def verify_lean(path):
    invoke = lambda p: run([str(LEAN), str(p)], check=False, capture_output=True, text=True, timeout=55)
    result = invoke(path)
    out = result.stdout + result.stderr
    if result.returncode or "warning:" in out or "sorry" in out:
        raise RuntimeError(out)
    for line in out.splitlines():
        if "depends on axioms: [" in line:
            axioms = line.split("[", 1)[1].rstrip("]").split(", ")
            if not set(axioms) <= {"propext", "Classical.choice", "Quot.sound"}:
                raise RuntimeError(f"Unexpected axioms: {line}")
    stored = path.read_text()
    mutations = [
        ("nonmodular_shift", "def shifts : List (List Int) := [[-4, -4", "def shifts : List (List Int) := [[4, 0"),
        ("anomaly_coefficient", "gravityAnomaly = 28", "gravityAnomaly = 29"),
        ("operator_charge", "[0, 1, 3, 3, 3, 0, 0, 2] := by decide", "[2, 1, 3, 3, 3, 0, 0, 2] := by decide"),
        ("cartan_direction", "def extra : List Int := [0, 0, 0", "def extra : List Int := [1, 0, 0"),
    ]
    rows = []
    with TemporaryDirectory(prefix="lean_", dir=ROOT) as temp:
        for name, old, new in mutations:
            if stored.count(old) != 1:
                raise ValueError(f"Mutation target not unique for {name}")
            variant = Path(temp) / f"{name}.lean"
            variant.write_text(stored.replace(old, new, 1))
            mutated = invoke(variant)
            lines = (mutated.stdout + mutated.stderr).splitlines()
            errors = [line.split("error:", 1)[1].strip() for line in lines if "error:" in line]
            if mutated.returncode == 0 or not errors or not all("decide" in err for err in errors):
                raise RuntimeError(f"{name} did not break a proof by decide: {lines}")
            rows.append({"mutation": name, "failed": True, "errors": errors})
    return {
        "version": run([str(LEAN), "--version"], check=True, capture_output=True, text=True).stdout.strip(),
        "theorems": sum(line.startswith("theorem ") for line in stored.splitlines()),
        "warnings": 0, "sorry": 0, "axioms_output": out.splitlines(), "mutations": rows,
    }
