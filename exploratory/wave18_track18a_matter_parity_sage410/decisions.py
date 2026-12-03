"""Generate the decision ledger including every screened ordered stack pair."""
import csv
import json
from fractions import Fraction
from itertools import permutations

from base import HERE


FIXED = [
    ("A01","base","35f67a9beda43ede9f3e26620517ffbb4a975e1b","PINNED","Clean detached base, three excluded ancestries absent"),
    ("A02","scope","S7=S9=Kbar and intersecting toric divisors","SCREEN","Exhaust all ordered stack pairs within this slice"),
    ("A03","base data","Sage blocks 356, 410, 420","PINNED","Extract only required Kreuzer–Skarke blocks at 33e9d78"),
    ("A04","Kähler lower bound","Exact stretch vertices and mixed products","CERTIFIED","Effective stack divisor intersects a product of nef classes nonnegatively"),
    ("A05","smoothness","Fixed projective top phase","CERTIFIED","Two prime Jacobian unit ideals with replayable overlap reductions"),
    ("A06","solid angle cover","Star subdivisions in order e1, f1, f2","CERTIFIED","Projective toric blowups of the product over the stored fan"),
    ("A07","flux lattice","Chow and fixed-point localization","CERTIFIED","Independent integrals for the Gram, Chern classes and graph pairings"),
    ("A08","flux target","All base hypercharge pairings zero","CERTIFIED","Masslessness for each axion, plus F-theory-limit primitivity"),
    ("A09","residual surface","Include both forced t-boundary even singlet components","CERTIFIED","Containment, off-W3 status and generic multiplicity one"),
    ("A10","graph witnesses","D1 and D5 tuned x graphs","CERTIFIED","Proper-smooth transport in the same coefficient family"),
    ("A11","integral family","Unimodular column lift of the Hermite coordinates","CERTIFIED","Manifest integer divisor-product class at the sharp family bound"),
    ("A12","scope of exclusion","Fixed phase and divisor-product flux","CERTIFIED","Remainder fluxes, other twists and resolution phases remain separate questions"),
    ("A13","fallback","Sage 410 T2 (D2,D3)","OBSTRUCTED","Same-slice explicit smooth member and nonintegral D1 graph pairing"),
    ("A14","fallback","Sage 356 T0 (D1,D0) with D4 graph","HELD","Tuned member fails charts, formal tadpole is fractional"),
    ("A15","fallback","Sage 420 T2 (D0,D4)","REJECTED","Universal coordinate-stratum singularity in this phase"),
    ("A16","twist probe","Sage 410 T2 (D6,D4), S7=Kbar+D4","HELD","Passes structural singular-stratum screen, formal tadpole is fractional"),
    ("A17","twist probe","Sage 410 T2 (D6,D4), S7=Kbar-D2","HELD","Passes structural singular-stratum screen, formal tadpole is fractional"),
    ("A18","formal verification","Pure Init, Lean 4.36.0","CERTIFIED","Graph and split pair residues, sharp graph congruence and D3 arithmetic"),
    ("A19","execution","Local CPU capped at 2 BLAS threads","COMPLETE","No parallel heavy jobs, cloud spend or repository publication"),
]


def rows():
    base=json.loads((HERE/"base_screen.json").read_text())
    struct={tuple(pair):frozenset(tuple(x) for x in ss) for pair,ss in
            json.loads((HERE/"structural_default.json").read_text())}
    pairs={tuple(row["stacks"]):row for row in base["candidate_rows"]}
    result=list(FIXED)
    for a,b in permutations(range(9),2):
        pair=(a,b)
        label=f"410 ({a},{b})"
        row=pairs.get(pair)
        if row is None:
            status,reason="REJECTED","Gauge stacks are disjoint, so the bifundamental locus is empty"
        elif not all(row["h0"]):
            status,reason="REJECTED","At least one coefficient bundle is ineffective"
        elif pair==(4,6):
            status,reason="SELECTED","Exact minimum 3/2, smooth explicit member, tied tadpole under fan symmetry"
        elif pair==(5,6):
            status,reason="TIED","KS coordinate exchange maps it to (4,6), hence identical budget"
        elif struct[pair]:
            status,reason="REJECTED","Forced singularity on "+", ".join(sorted(" ".join(x) for x in struct[pair]))
        elif Fraction(row["eq_lower"])>Fraction(3,2):
            status,reason="REJECTED",f'Equal-volume lower bound {row["eq_lower"]} exceeds 3/2'
        else:
            raise AssertionError(pair)
        result.append((f"B{a}{b}","ordered stacks",label,status,reason))
    return result


def render():
    import io
    dest=io.StringIO(newline="")
    w=csv.writer(dest,delimiter="\t",lineterminator="\n")
    w.writerow(("id","scope","choice","decision","evidence"))
    w.writerows(rows())
    return dest.getvalue()


if __name__=="__main__":
    (HERE/"decisions.tsv").write_text(render())
