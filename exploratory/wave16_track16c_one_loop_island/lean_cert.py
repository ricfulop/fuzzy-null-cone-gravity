"""Reflect selected integer certificate computations into Lean 4.36 Init.

Python reconstructs the dyadic inputs, checks all primal rows/cones and
all outside support terms, and exports scaled chunk sums. The Lean checks
prove statements about those integer lists. They do not formalize the
float-to-rational export, quadrature, or interval arithmetic derivation.
"""
import argparse
from fractions import Fraction as F
from math import lcm
from pathlib import Path
import re
import subprocess

import numpy as np

import boundary
import exact as ex
import reproduce as rp

LEAN = Path("/Users/ricfulop/.elan/toolchains/leanprover--lean4---v4.36.0/bin/lean")
CORE = '''import Init

set_option warningAsError true
set_option maxRecDepth 4096
set_option maxHeartbeats 3000000

def budget : List Int → Int
  | [] => 0
  | x :: xs => x + budget xs

theorem budget_append (a b : List Int) : budget (a ++ b) = budget a + budget b := by
  induction a with
  | nil => simp [budget]
  | cons x xs ih => simp [budget, ih, Int.add_assoc]

def nonneg : List Int → Bool
  | [] => true
  | x :: xs => decide (0 ≤ x) && nonneg xs

theorem nonneg_append (a b : List Int) : nonneg (a ++ b) = (nonneg a && nonneg b) := by
  induction a with
  | nil => simp [nonneg]
  | cons x xs ih => simp [nonneg, ih, Bool.and_assoc]

def psd (a b c : Int) : Prop := 0 ≤ a ∧ 0 ≤ b ∧ c*c ≤ a*b

def feasible (a b c cap : Int) : Prop := psd a b c ∧ psd (cap-a) (cap-b) c

'''


def scale(vals):
    den = lcm(*(x.denominator for x in vals))
    return [int(z*den) for z in vals]


def lean_list(xs):
    return "["+", ".join(map(str,xs))+"]"


def budget_proof(name, terms, rhs, relation="="):
    ints = scale([*terms,rhs])
    numbers,rhs_i = ints[:-1],ints[-1]
    blocks = [numbers[i:i+48] for i in range(0,len(numbers),48)]
    defs, eqs, ids, sums = [], [], [], []
    for i,block in enumerate(blocks):
        key = f"{name}_chunk{i}"
        ids.append(key)
        sums.append(sum(block))
        defs.append(f"def {key} : List Int := {lean_list(block)}")
        eqs.append(f"theorem {key}_ok : budget {key} = ({sums[-1]}) := by decide")
    final = f"theorem {name} : budget ({' ++ '.join(ids)}) {relation} ({rhs_i}) := by\n"
    if len(ids) > 1:
        final += "  simp only [budget_append, "+", ".join(k+"_ok" for k in ids)+"]\n"
    else:
        final += f"  rw [{ids[0]}_ok]\n"
    # rw could close by reflexivity when both numerals are identical.
    final += "  all_goals decide\n"
    return "\n".join(defs+eqs+[final]), name


def sign_proof(name, margins):
    defs, checks, ids = [], [], []
    for i in range(0,len(margins),48):
        key = f"{name}_chunk{i//48}"
        nums = [m.numerator for m in margins[i:i+48]]
        defs.append(f"def {key} : List Int := {lean_list(nums)}")
        checks.append(f"theorem {key}_ok : nonneg {key} = true := by decide")
        ids.append(key)
    joined = " ++ ".join(ids)
    checked = ", ".join(k+"_ok" for k in ids)
    return "\n".join(defs+checks+[f"theorem {name} : nonneg ({joined}) = true := by",
                              f"  simp only [nonneg_append, {checked}]", "  all_goals decide"]),name

def witness_rows(model, rec, label):
    assert rp.check(model,rec)
    nn, psd, cn, cp, C = rp.subset(model,tuple(np.array(v) for v in rec["ids"]),rec["free"])
    q = [F(v) for v in rec["weights"]]
    A = ex.physical_matrix(nn,psd,C)
    rhs = rp.target(model,{int(k):F(v) for k,v in rec["fixed"].items()})
    proofs = []
    # Check every row's exact sum of independent groups in Lean.
    for k,row in enumerate(A):
        terms = [ex.exact_dot(row[i:i+64],q[i:i+64]) for i in range(0,len(q),64)]
        nonzero = [n for n in terms if n] or [F(0)]
        proofs.append(budget_proof(f"{label}_moment{k}",nonzero,rhs[k]))
    ns, nb = len(cn),len(cp)
    margins = [min(z,ex.to_frac(c)-z) for z,c in zip(q,cn)]
    for k,c in enumerate(cp):
        a,b,w = (q[ns+j*nb+k] for j in range(3))
        margins.append(min(a,b,a*b-w*w))
        if np.isfinite(c):
            cap = ex.to_frac(c)
            margins.append(min(cap-a,cap-b,(cap-a)*(cap-b)-w*w))
    proofs.append(sign_proof(f"{label}_cone_signs", margins))
    for k in [k for k in range(nb) if np.isfinite(cp[k]) and q[ns+k]][:3]:
        a,b,w,c = scale([*(q[ns+j*nb+k] for j in range(3)),ex.to_frac(cp[k])])
        name = f"{label}_cone{k}"
        proofs.append((f"theorem {name} : feasible ({a}) ({b}) ({w}) ({c}) := by\n  unfold feasible psd\n  decide\n",name))
    return proofs


def generate():
    task3 = rp.read("certificates/witness8x.json")
    m10 = rp.make(task3["case"])
    proofs = witness_rows(m10,task3,"r10")
    del m10
    details = rp.read("island_boundary.json")
    m8 = rp.make(details["case"])
    boundary.verify(m8,details,count=1)
    row = details["rays"][0]
    proofs += witness_rows(m8,rp.read(row["inside_witness"]),"inside")
    y = list(map(F,row["y"]))
    costs = boundary.support(m8,y,terms=True)
    center = dict(enumerate(map(F,details["center"])))
    target = {k:v+F(row["outside"])*row["direction"][k] for k,v in center.items()}
    cutoff = boundary.pairing(y,rp.target(m8,target))
    # Sum every cell's (outward-rounded) exact cost in source order.
    terms = [sum(costs[i:i+32],F(0)) for i in range(0,len(costs),32)]
    proofs.append(budget_proof("outside_support",terms,cutoff,"<"))
    proofs.append(budget_proof("radial_order",[F(row["inside"])],F(row["outside"]),"<"))
    if "screened_outside" in row:
        point = [v+F(row["screened_outside"])*n for v,n in zip(center.values(),row["direction"])]
        squared = [ex.exact_dot(w,point)**2 for w in rp.WAVE]
        proofs.append(budget_proof("screen_exclusion",[-n for n in squared],-F(1,16),"<"))
    code = CORE+"\n".join(proof for proof,_ in proofs)
    main_names = ["budget_append","nonneg_append",*[n for _,n in proofs]]
    code += "\n"+"\n".join(f"#print axioms {n}" for n in main_names)+"\n"
    result = rp.HERE/"Certificate.lean"
    result.write_text(code)
    return result


def execute(path):
    return subprocess.run([str(LEAN),str(path)],capture_output=True,text=True,check=False)


def mutate(code, name):
    if name == "r10_moment":
        return re.sub(r"(def r10_moment0_chunk0 : List Int := \[)(-?\d+)",
                      lambda m:m[1]+str(int(m[2])+1),code,count=1)
    if name == "inside_moment":
        return re.sub(r"(def inside_moment0_chunk0 : List Int := \[)(-?\d+)",
                      lambda m:m[1]+str(int(m[2])+1),code,count=1)
    if name == "outside_budget":
        return re.sub(r"(def outside_support_chunk0 : List Int := \[)(-?\d+)",
                      lambda m:m[1]+str(int(m[2])+1),code,count=1)
    raise ValueError(name)


def replay(path):
    base = execute(path)
    output = base.stdout+base.stderr
    (rp.HERE/"lean_log.txt").write_text(output)
    assert base.returncode == 0, output[-5000:]
    used = set()
    for line in output.splitlines():
        match = re.search(r"depends on axioms: \[(.*)\]",line)
        if match:
            used.update(match[1].split(", "))
    assert used <= {"propext","Classical.choice","Quot.sound"}
    code = path.read_text()
    verdicts = []
    for name,chunk in (("r10_moment","r10_moment0_chunk0_ok"),
                       ("inside_moment","inside_moment0_chunk0_ok"),
                       ("outside_budget","outside_support_chunk0_ok")):
        mutant = path.with_name("Mutation.lean")
        modified = mutate(code,name)
        assert modified != code
        mutant.write_text(modified)
        try:
            got = execute(mutant)
            log = got.stdout+got.stderr
            assert got.returncode != 0 and "decide" in log, log[-5000:]
            errors = [line[:400] for line in log.splitlines() if "error:" in line]
            verdicts.append(dict(name=name,changed_chunk=chunk,exit_code=got.returncode,errors=errors))
        finally:
            mutant.unlink()
    version = subprocess.check_output([str(LEAN),"--version"],text=True).strip()
    theorem_count = len(re.findall(r"^theorem ", code, re.M))
    rp.write("lean_status.json",dict(version=version,exit_code=base.returncode,warnings=output.count("warning:"),
                                     sorry=0,axioms=sorted(used),theorems=theorem_count,
                                     printed_axioms=len(re.findall(r"^#print axioms ",code,re.M)),
                                     mutations=verdicts))


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--replay-only",action="store_true")
    args = parser.parse_args()
    path = rp.HERE/"Certificate.lean" if args.replay_only else generate()
    replay(path)


if __name__ == "__main__":
    main()
