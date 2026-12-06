"""Write independent exact and numerical results, findings and audit handoff."""
import csv
import json
from pathlib import Path
from geometry import geometry
from supergravity import controls, exact_cfi
from verdict import handoff

ROOT=Path(__file__).resolve().parent
FINDINGS=[
    ("F01","CRITICAL","CONFIRMED","Rank three, exact common shift, literal gaugings miss it."),
    ("F02","CRITICAL","CONFIRMED-SCOPED","Cover and stated rotations/swap only for the bound 4; exact even-coefficient maximum below 4."),
    ("F03","CRITICAL","CONFIRMED","Literal a, h1, h2 fail Lie closure and off-shell FW, mirrors included."),
    ("F04","MAJOR","CONFIRMED-SCOPED","Isotropic restriction hides two RR axion couplings; at h=8 exactly one full-spectrum zero."),
    ("F05","MAJOR","CONFIRMED","Rank-two putative gaugings all have zero Im S component."),
    ("F06","MAJOR","CONFIRMED-SCOPED","Compact algebra, NK ratio, exact H and local B/flux redefinition; Page lattice open."),
    ("F07","MAJOR","CONFIRMED-SCOPED","Bound one for singly wrapped connected homogeneous orbits on the cover."),
    ("F08","MINOR","CONFIRMED-SCOPED","Even CFI coefficients pass, multiples of eight fail; global quantization open."),
    ("F09","MINOR","CONFIRMED-SCOPED","Threshold h=96 on the frozen grid in the torus-volume convention."),
    ("F10","MINOR","CONFIRMED","Table 3 b:c index zero; cannot infer the vectorlike multiplicity from the index."),
    ("F11","VERIFIED_PASS","CONFIRMED-SCOPED","Closed-sector F-terms, BF and formal net Bianchi pass. Plane calibration alone certifies no D6."),
    ("F12","VERIFIED_PASS","CONFIRMED","P1/P2/P3 and N1/N2/N3 replay independently."),
    ("F13","OPEN","OPEN","Global M1 realization, localization, arbitrary quotient physics, instanton lifts and C2–C5."),
]


def calculate():
    return {"supersymmetry":exact_cfi(),"geometry":geometry(),"controls":controls()}


def dump(path,data):
    path.write_text(json.dumps(data,ensure_ascii=False,indent=2,allow_nan=False)+"\n")


def main():
    results=calculate()
    dump(ROOT/"independent_results.json",results)
    with (ROOT/"findings.tsv").open("w",newline="") as output:
        writer=csv.writer(output,delimiter="\t",lineterminator="\n")
        writer.writerow(["id","severity","grade","evidence"])
        writer.writerows(FINDINGS)
    dump(ROOT/"wave24_handoff.json",handoff(results,FINDINGS))


if __name__=="__main__":
    main()
