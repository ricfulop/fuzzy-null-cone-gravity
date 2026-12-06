"""Generate and verify a pure-Init Lean replay of measured exact arithmetic."""

from fractions import Fraction as F
from itertools import combinations
from math import lcm
from pathlib import Path
import re
import subprocess

from geometry import det_fast, dot
from stage1 import ROOT, dump, read

LEAN=Path.home()/".elan/toolchains/leanprover--lean4---v4.36.0/bin/lean"
BANNER="""import Init

def dot (a b : List Int) : Int := (List.zipWith (· * ·) a b).sum

def minor (rows : List (List Int)) (col : Nat) : List (List Int) :=
  rows.map (fun row => (row.take col) ++ (row.drop (col + 1)))

def det : Nat → List (List Int) → Int
  | 0, _ => 1
  | _, [] => 0
  | n+1, row :: rest =>
    (row.zipIdx.map (fun (v,j) => (if j % 2 == 0 then v else -v) * det n (minor rest j))).sum

def charge (m k : List Int) : Int := -(dot m k) / 2

"""


def literal(values):
    return "["+", ".join(literal(x) if isinstance(x,list) else ("("+str(x)+")" if x<0 else str(x))
                         for x in values)+"]"


def lean_source():
    s1=read("pfv_stage1.json")
    names=[]
    text=BANNER
    def theorem(name,statement):
        nonlocal text
        text += f"theorem {name} : {statement} := by decide\n#print axioms {name}\n\n"
        names.append(name)
    for seed in ("orome","aule"):
        data=read("inputs/period_geometry.json")[seed]
        for phase,rec in data["phases"].items():
            theorem(f"tadpole_{seed}_{phase}",f'({rec["o3_count"]} + {rec["chi_o7"]} : Nat) = 4 * {rec["L"]}')
    samples=[(name,s1["control"]["records"][name]["strict"]) for name in ("orome","aule")]
    samples += [("dkmmr",s1["control"]["records"]["dkmmr"])]
    for seed in s1["seeds"]:
        passing=[row for row in seed["rows"] if row["grade"]=="PASS"]
        if passing:
            samples.append((seed["seed"]+"_survivor",min(passing,key=lambda row:F(row["Q"]))))
    for name,row in samples:
        m=row["M"]
        k=row["K_published_sign"]
        p=list(map(F,row["p"]))
        den=lcm(*(v.denominator for v in p))
        numerator=[int(v*den) for v in p]
        text+=f"def m_{name} : List Int := {literal(m)}\n"
        text+=f"def k_{name} : List Int := {literal(k)}\n"
        text+=f"def pNum_{name} : List Int := {literal(numerator)}\n"
        theorem(f"charge_{name}",f'charge m_{name} k_{name} = {row["Q"]}')
        theorem(f"flat_{name}",f'dot k_{name} pNum_{name} = 0')
    for phase in ("AdS","dS"):
        audit=read(f"inputs/orome_{phase}.json")
        for mark in audit["marks"]:
            s = f'{phase}_{mark["ray"]}'
            gram=mark["gram"]
            r=mark["rank"]
            idx,witness,det_value=next((ids, candidate, det_fast(candidate))
                                       for ids in combinations(range(len(gram)),r)
                                       if det_fast(candidate:=[[gram[i][j] for j in ids] for i in ids]))
            # The adjugate identity certifies all rows lie in the span of the
            # selected independent rows. Lean checks the integer identity.
            adj=[[(-1)**(i+j)*det_fast([z[:i]+z[i+1:] for t,z in enumerate(witness) if t!=j])
                  for j in range(r)] for i in range(r)]
            coeff=[[dot([v[k] for k in idx],col) for col in zip(*adj)] for v in gram]
            selected=[gram[i] for i in idx]
            text+=f"def minor_{s} : List (List Int) := {literal(witness)}\n"
            theorem(f"gram_nonzero_{s}",f"det {r} minor_{s} = ({det_value})")
            text+=f"def coef_{s} : List (List Int) := {literal(coeff)}\n"
            text+=f"def rows_{s} : List (List Int) := {literal([list(c) for c in zip(*selected)])}\n"
            lhs=f"(coef_{s}.map (fun a => rows_{s}.map (dot a)))"
            rhs=literal([[det_value*v for v in row] for row in gram])
            theorem(f"gram_upper_{s}",f"{lhs} = ({rhs} : List (List Int))")
            s2=read("quiver_stage2.json") if (ROOT/"quiver_stage2.json").exists() else None
            if s2:
                record=s2["rays"][f'orome/{phase}/{mark["ray"]}']
                rho=record["local_numeric_lattice"]["rho_S"]
                neutral=record["neutral_rank"]
                theorem(f"local_pair_rank_{s}",f"({rho}+2 : Nat) / 2 < {r}")
                theorem(f"compact_rank_{s}",f"({neutral}+{r} : Nat) < {audit['h11']}")
    return text.rstrip()+"\n",names


def run():
    source,names=lean_source()
    path=ROOT/"Certify.lean"
    path.write_text(source)
    check=subprocess.run([str(LEAN),str(path)],capture_output=True,text=True)
    if check.returncode or check.stderr or "warning:" in check.stdout:
        raise ValueError(check.stdout+check.stderr)
    allowed={"propext","Classical.choice","Quot.sound"}
    axioms=set()
    for found in re.findall(r"depends on axioms: \[([^\]]+)\]",check.stdout):
        axioms.update(item.strip() for item in found.split(","))
    if not axioms <= allowed or len(check.stdout.splitlines()) != len(names):
        raise ValueError(check.stdout)
    mutations=[
        ("curvature","(34 + 166 : Nat)", "(35 + 166 : Nat)"),
        ("charge","charge m_orome k_orome = 51","charge m_orome k_orome = 50"),
        ("orthogonality","dot k_orome pNum_orome = 0","dot k_orome pNum_orome = 1"),
    ]
    if "gram_nonzero_AdS_82" in names:
        match=re.search(r"theorem gram_nonzero_AdS_82 : det 4 minor_AdS_82 = \((-?\d+)\)",source)
        prefix="det 4 minor_AdS_82 = "
        mutations.append(("restriction_minor",prefix+f"({match[1]})",prefix+f"({int(match[1])+1})"))
    scratch=ROOT/"scratch"
    scratch.mkdir(exist_ok=True)
    outcomes=[]
    for name,before,after in mutations:
        if source.count(before) != 1:
            # The curvature record is duplicated across the two published phases.
            if name!="curvature" or source.count(before)!=2:
                raise ValueError(f"mutation target missing or ambiguous: {name}")
        changed=scratch/"Mutation.lean"
        changed.write_text(source.replace(before,after,1))
        result=subprocess.run([str(LEAN),str(changed)],capture_output=True,text=True)
        if not result.returncode or "error:" not in (result.stdout+result.stderr):
            raise ValueError(f"mutation compiled: {name}")
        outcomes.append({"name":name,"before":before,"after":after,
                         "exit_code":result.returncode,"rejected":True})
    changed.unlink()
    dump("lean_status.json",{"toolchain":subprocess.check_output([str(LEAN),"--version"],text=True).strip(),
                            "theorems":names,"warnings":0,"sorry":0,"axioms":sorted(axioms),
                            "mutations":outcomes})


if __name__=="__main__":
    run()
