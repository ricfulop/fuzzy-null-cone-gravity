"""Grade-driven verdict for X-A4b-M1 (frozen with design_gate.json)."""
import json
import os

HERE = os.path.dirname(os.path.abspath(__file__))
PROBES = ("P0", "P1", "P2", "P3", "P4", "P5")
GRADES = {"VERIFIED_PASS", "AMENDED", "MAJOR_DEFECT", "CRITICAL_DEFECT", "OPEN"}


def verdict(grades, p5_w_exact, major_changes_numbers=False):
    if set(grades) != set(PROBES) or not set(grades.values()) <= GRADES:
        raise ValueError("grades must cover P0-P5 with known labels")
    if type(p5_w_exact) is not bool or type(major_changes_numbers) is not bool:
        raise TypeError("flags must be bool")
    g = grades.values()
    if "CRITICAL_DEFECT" in g or (grades["P5"] != "OPEN" and not p5_w_exact):
        return "REJECTED"
    if "OPEN" in g:
        return "INCOMPLETE"
    if "MAJOR_DEFECT" in g:
        return "REJECTED" if major_changes_numbers else "CONFIRMED_WITH_CORRECTIONS"
    return "AUDITED_FIRST_PRINCIPLES_DERIVATION" if p5_w_exact else "REJECTED"


def gate():
    with open(os.path.join(HERE, "design_gate.json")) as fh:
        return json.loads(fh.read(), parse_constant=lambda x: (_ for _ in ()).throw(ValueError(x)))
