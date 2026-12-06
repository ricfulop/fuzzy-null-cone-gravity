from verdict import flux_grade, quiver_grade, stage1_grade, stage2_grade


def test_grade_flip():
    checks = {"cone": "PASS", "tadpole": False}
    for outcome, value in [("SEARCH-EXHAUSTED",False),("A2-PFV-FOUND",True)]:
        checks["tadpole"] = value
        row = {"passes": int(flux_grade(checks)=="PASS"),
               "complete": True, "rigorous_obstruction": False}
        assert stage1_grade([row], True) == outcome


def test_quiver_pass_reachable_and_flips():
    checks = {key:"PASS" for key in
              ("projection","contraction","neutral_rank","D_term_rank","charge",
               "Freed_Witten","charged_zero_modes","anomaly")}
    for outcome, value in [("QUIVER-CONSISTENT","PASS"),("QUIVER-OBSTRUCTED","FAIL")]:
        checks["neutral_rank"] = value
        assert stage2_grade("A2-PFV-FOUND",[{"grade":quiver_grade(checks)[0]}],1)==outcome
