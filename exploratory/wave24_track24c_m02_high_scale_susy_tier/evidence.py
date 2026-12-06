"""Translate later vacuum evidence into the pre-registered grades."""


def freeze_grade(complete, obstructed=False):
    return "FAIL" if obstructed else "PASS" if complete else "OPEN"


def operator_grade(evidence):
    if "FAIL" in evidence:
        return "FAIL"
    if evidence and all(x in {"COMPUTED", "EXACT_ZERO"} for x in evidence):
        return "PASS"
    return "OPEN"


def higgs_grade(physical_roots_GeV, band_GeV):
    if physical_roots_GeV is None:
        return "OPEN"
    lower, upper = band_GeV
    return "PASS" if any(lower <= scale <= upper for scale in physical_roots_GeV) else "FAIL"
