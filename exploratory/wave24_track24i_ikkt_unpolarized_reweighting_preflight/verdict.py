"""Frozen grade reducer. Values are emitted by the evidence builders."""
CONTROL = ("design", "shape", "kernel", "negative_fermion",
           "negative_truncation", "calibration_ward", "su2_phase")
DIRECT = ("mobility", "phase", "start", "ward", "blocks", "cutoffs")


def verdict(grades):
    if not all(grades[item] == "PASS" for item in CONTROL):
        return "INCOMPLETE"
    if grades["projection"] == "STOP":
        return "REWEIGHT-NO-GO"
    if grades["mobility"] != "PASS":
        return "INCOMPLETE"
    if grades["phase"] == "FAIL" or grades["start"] == "FAIL":
        return "REWEIGHT-NO-GO"
    direct = [grades[item] for item in DIRECT]
    if all(item == "PASS" for item in direct):
        return "REWEIGHT-GO"
    if "OPEN" in direct:
        return "INCOMPLETE"
    robustness_failures = sum(grades[key] == "FAIL" for key in ("ward", "blocks", "cutoffs"))
    if robustness_failures <= 1 and (grades["phase"] == "MARGINAL" or robustness_failures == 1):
        return "REWEIGHT-MARGINAL"
    return "INCOMPLETE"


def task_verdicts(grades):
    parts = [
        ("design",), ("shape",), ("kernel", "negative_fermion"),
        ("calibration_ward", "su2_phase", "negative_truncation"),
        DIRECT,
    ]
    results = {}
    for index, part in enumerate(parts):
        values = [grades[key] for key in part]
        task = "FAIL" if "FAIL" in values else "OPEN" if "OPEN" in values else (
            "MARGINAL" if "MARGINAL" in values else "PASS")
        results[str(index)] = task
    if grades["projection"] == "STOP" and results["3"] == "PASS":
        results["4"] = "SKIPPED-PROJECTION-STOP"
    results["5"] = verdict(grades)
    return results
