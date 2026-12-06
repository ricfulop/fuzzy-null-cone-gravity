"""X24P frozen grade-only reducers (Task 0).  Every verdict field is computed here from
per-item grades; nothing downstream may hard-code a label (erratum 51 rule)."""

DYNAMICS_ITEMS = {"b_reversibility": {"PASS", "FAIL", "OPEN"},
                  "b_scaling": {"PASS", "FAIL", "OPEN"},
                  "b_singular": {"PASS", "FAIL", "OPEN"},
                  "b_replay": {"PASS", "FAIL", "OPEN"}}
RADIAL_ITEMS = {"c_identity": {"PASS", "FAIL"},
                "c_robust": {"ROBUST", "FRAGILE"},
                "c_assoc": {"PASS", "FAIL", "OPEN"},
                "c_equil": {"PASS", "FAIL"}}
PROCEDURAL_ITEMS = {"e_freeze": {"PASS", "FAIL"},
                    "d10": {"CLEAN", "GRADE-NEUTRAL", "GRADE-CHANGING"},
                    "d11": {"CLEAN", "GRADE-NEUTRAL", "GRADE-CHANGING"}}
OVERALL_ITEMS = {"a_fixed": {"PASS", "FAIL"},
                 "a_chain": {"PASS", "FAIL", "OPEN"},
                 "d_phase": {"PASS", "TENSION", "FAIL", "OPEN"},
                 "e_ledger": {"PASS", "FAIL"},
                 "regrade": {"SAME", "DIFFERENT-GRADES", "DIFFERENT-VERDICT"}}
STRATEGY_ITEMS = {"su6_cost": {"LOW", "HIGH"},
                  "llr_pilot": {"CPU-FEASIBLE", "CPU-INFEASIBLE"}}

DYNAMICS_LABELS = ("BENIGN-ENDPOINT-ARTIFACT", "REAL-HMC-INTEGRATION-DEFECT", "UNRESOLVED")
RADIAL_LABELS = ("PHYSICAL-TAIL-OVERLAP", "EQUILIBRATION-DEFICIT", "ESTIMATOR-ARTIFACT",
                 "COMBINED-TAIL-AND-EQUILIBRATION", "UNRESOLVED")
PROCEDURAL_LABELS = ("CLEAN", "GRADE-NEUTRAL", "GRADE-CHANGING")
OVERALL_LABELS = ("CONFIRMED", "CONFIRMED-WITH-SCOPE", "AMENDED", "REFUTED")
STRATEGY_LABELS = ("(a)", "(b)", "(c)", "(d)")


def _check(grades, schema):
    if set(grades) != set(schema):
        raise ValueError(f"expected exactly {sorted(schema)}, got {sorted(grades)}")
    for key, value in grades.items():
        if value not in schema[key]:
            raise ValueError(f"invalid grade {key}={value}")


def dynamics(g):
    _check(g, DYNAMICS_ITEMS)
    core = (g["b_reversibility"], g["b_scaling"], g["b_singular"])
    if "FAIL" in core:
        return "REAL-HMC-INTEGRATION-DEFECT"
    if all(v == "PASS" for v in core) and g["b_replay"] in ("PASS", "OPEN"):
        return "BENIGN-ENDPOINT-ARTIFACT"
    return "UNRESOLVED"


def radial(g):
    _check(g, RADIAL_ITEMS)
    if g["c_identity"] == "FAIL" or g["c_robust"] == "FRAGILE":
        return "ESTIMATOR-ARTIFACT"
    if g["c_assoc"] == "PASS":
        return "PHYSICAL-TAIL-OVERLAP" if g["c_equil"] == "PASS" else "COMBINED-TAIL-AND-EQUILIBRATION"
    if g["c_assoc"] == "FAIL" and g["c_equil"] == "FAIL":
        return "EQUILIBRATION-DEFICIT"
    return "UNRESOLVED"


def procedural(g):
    _check(g, PROCEDURAL_ITEMS)
    if g["e_freeze"] == "FAIL" or "GRADE-CHANGING" in (g["d10"], g["d11"]):
        return "GRADE-CHANGING"
    if "GRADE-NEUTRAL" in (g["d10"], g["d11"]):
        return "GRADE-NEUTRAL"
    return "CLEAN"


def overall(g, dyn, rad, proc, c_identity):
    _check(g, OVERALL_ITEMS)
    if dyn not in DYNAMICS_LABELS or rad not in RADIAL_LABELS or proc not in PROCEDURAL_LABELS:
        raise ValueError("invalid sub-verdict")
    if c_identity not in RADIAL_ITEMS["c_identity"]:
        raise ValueError("invalid c_identity")
    if (g["a_fixed"] == "FAIL" or g["a_chain"] == "FAIL" or g["d_phase"] == "FAIL"
            or g["regrade"] == "DIFFERENT-VERDICT"):
        return "REFUTED"
    if (c_identity == "FAIL" or g["e_ledger"] == "FAIL" or proc == "GRADE-CHANGING"
            or g["regrade"] == "DIFFERENT-GRADES" or g["d_phase"] == "TENSION"
            or (dyn == "REAL-HMC-INTEGRATION-DEFECT" and g["d_phase"] != "PASS")):
        return "AMENDED"
    if (dyn == "REAL-HMC-INTEGRATION-DEFECT" and g["d_phase"] == "PASS"
            and rad == "EQUILIBRATION-DEFICIT" and proc == "CLEAN"):
        return "CONFIRMED"
    return "CONFIRMED-WITH-SCOPE"


def strategy(g, overall_grades, dyn, proc):
    _check(g, STRATEGY_ITEMS)
    if (overall_grades["a_fixed"] == "FAIL" or overall_grades["a_chain"] == "FAIL"
            or overall_grades["d_phase"] == "FAIL" or dyn == "REAL-HMC-INTEGRATION-DEFECT"
            or proc == "GRADE-CHANGING"):
        return "(d)"
    if g["su6_cost"] == "LOW":
        return "(a)"
    if g["llr_pilot"] == "CPU-FEASIBLE":
        return "(b)"
    return "(c)"


def reduce_all(grades):
    """grades: {"dynamics": {...}, "radial": {...}, "procedural": {...}, "overall": {...},
    "strategy": {...}}; returns the five verdict fields."""
    if set(grades) != {"dynamics", "radial", "procedural", "overall", "strategy"}:
        raise ValueError("five grade blocks are required")
    dyn = dynamics(grades["dynamics"])
    rad = radial(grades["radial"])
    proc = procedural(grades["procedural"])
    ov = overall(grades["overall"], dyn, rad, proc, grades["radial"]["c_identity"])
    st = strategy(grades["strategy"], grades["overall"], dyn, proc)
    return {"overall": ov, "dynamics": dyn, "radial": rad, "procedural": proc, "strategy": st}
