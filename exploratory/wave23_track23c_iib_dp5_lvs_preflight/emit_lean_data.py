"""Regenerate the integer certificate block of the Lean file."""

import json
from itertools import combinations
from math import prod
from pathlib import Path

from geometry_calc import CoxModel, exponents

HERE = Path(__file__).resolve().parent


def lean_list(ls):
    return "[" + ", ".join(str(i) for i in ls) + "]"


def certificate():
    source = json.loads((HERE/"design_gate.json").read_text())["model"]
    model = CoxModel(source)
    ambient = model.integration_functional()
    weights = [(e, int(ambient(prod(z**i for z,i in zip(model.z,e)))))
               for e in exponents(4,5)]
    items = ",\n  ".join(f"({lean_list(e)}, {n})" for e,n in weights)
    cone_list = ", ".join(lean_list(i for i in sorted(c)) for c in model.cones)
    sr_list = ", ".join(lean_list(i for i in sorted(face)) for face in model.sr)
    return (
        f"def ambientValues : List (List Nat × Int) := [\n  {items}]\n\n"
        f"def cones : List (List Nat) := [{cone_list}]\n\n"
        f"def sr : List (List Nat) := [{sr_list}]\n\n"
        f"def weights : List (List Int) := [{', '.join(lean_list(w) for w in model.columns)}]\n\n"
        f"def equationWeight : List Int := {lean_list(model.degrees[0])}\n"
    )


if __name__ == "__main__":
    print(certificate(), end="")
