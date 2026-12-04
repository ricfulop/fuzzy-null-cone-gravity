"""Bind the Lean finite certificates to the model and charge witnesses."""
import json
import re
import subprocess
from tempfile import TemporaryDirectory

from fermions import LEFT_MASK, RIGHT_MASK, target
from inputs import ROOT

LEAN = "/Users/ricfulop/.elan/toolchains/leanprover--lean4---v4.36.0/bin/lean"


def render_list(seq):
    return "[" + ", ".join(render_list(el) if isinstance(el, (list,tuple)) else str(el) for el in seq) + "]"


def inputs_section():
    model = target()
    lattice = json.loads((ROOT/"breaking.json").read_text())
    phases = [[int(c=="-") for c in row] for row in model.phases]
    qq = lattice["dimension_six_charge_witnesses"]["QQQL"]["external_charges_times_2"]
    ud = lattice["dimension_six_charge_witnesses"]["UUDE"]["external_charges_times_2"]
    vevs = lattice["candidate_neutral_VEV_charges"]
    return "\n".join([
        f"def basis : List Nat := {render_list(model.basis)}",
        f"def phases : List (List Nat) := {render_list(phases)}",
        f"def leftMask : Nat := {LEFT_MASK}",
        f"def rightMask : Nat := {RIGHT_MASK}",
        f"def qqql : List (List Int) := {render_list(qq)}",
        f"def uude : List (List Int) := {render_list(ud)}",
        f"def vevs : List (List Int) := {render_list(vevs)}",
    ])


def repair_input_block(path):
    raw = path.read_text()
    pre, _, rest = raw.partition("-- BEGIN INPUT\n")
    _, sep, post = rest.partition("-- END INPUT")
    assert sep
    path.write_text(pre + "-- BEGIN INPUT\n" + inputs_section() + "\n-- END INPUT" + post)


def run_certificates():
    source = ROOT/"Track23B.lean"
    raw = source.read_text()
    assert raw.split("-- BEGIN INPUT\n")[1].split("\n-- END INPUT")[0] == inputs_section()
    mutations = []
    for label, prefix, change in (
        ("basis_bit_S", "def basis ", lambda line: line.replace(f", {target().basis[1]},",f", {target().basis[1]^1},",1)),
        ("GGSO_C_1_S", "def phases ", lambda line: line.replace("[1, 0, 1", "[1, 1, 1", 1)),
        ("QQQL_weight", "def qqql ", lambda line: line.replace("[[-1, -1, 1", "[[0, -1, 1", 1)),
    ):
        old = next(line for line in raw.splitlines() if line.startswith(prefix))
        new = change(old)
        assert new != old
        mutations.append((label, raw.replace(old,new,1)))
    good = subprocess.run([LEAN,"-j1",str(source)], capture_output=True,text=True, timeout=120, check=True)
    assert not good.stderr and "warning:" not in good.stdout
    assert good.stdout.count("depends on axioms:") == 7
    checks = []
    for line in good.stdout.splitlines():
        if "depends on axioms:" in line:
            used = set(re.search(r"\[(.*)\]", line)[1].split(", "))
            assert used <= {"propext","Classical.choice","Quot.sound"}
        if line:
            checks.append(line)
    with TemporaryDirectory(prefix="lean_live_",dir=ROOT) as temp:
        for label, mutant in mutations:
            work = ROOT/temp/"Mutant.lean"
            work.write_text(mutant)
            res = subprocess.run([LEAN,"-j1",str(work)],capture_output=True,text=True,timeout=120)
            assert res.returncode and "Tactic `decide` proved that the proposition" in res.stdout+res.stderr, (label,res.returncode,res.stdout,res.stderr)
            error = next(line for line in (res.stdout+res.stderr).splitlines() if "Tactic `decide` proved that the proposition" in line)
            checks.append(f"{label}: rejected by kernel check ({error.split('error: ',1)[-1]})")
    return checks


if __name__ == "__main__":
    print("\n".join(run_certificates()))
