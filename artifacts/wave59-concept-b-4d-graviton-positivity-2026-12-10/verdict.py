"""Pure decision rule for the parsed results/evidence.json payload."""

PARTIAL = "CONCEPT_B_PARTIALLY_CONSTRAINED"
ALLOWED = "CONCEPT_B_4D_ENTROPIC_POSITIVITY_ALLOWED"
OBSTRUCTED = "CONCEPT_B_BROAD_ENTROPIC_OBSTRUCTED"


def require(condition, field):
    if not condition:
        raise ValueError(field)


def record(value, keys, field):
    require(type(value) is dict and set(value) == set(keys.split()), field)
    return value


def boolean(value, field):
    require(type(value) is bool, field)
    return value


def finite(value, field):
    require(type(value) in (int, float) and -float("inf") < value < float("inf"), field)
    return value


def count(value, field):
    require(type(value) is int and value >= 0, field)
    return value


def interval(value, field):
    require(type(value) is list and len(value) == 2, field)
    lo, hi = (finite(x, field) for x in value)
    require(lo <= hi, field)
    return lo, hi


def margin(value, field):
    return value is not None and finite(value, field) > 1e-8


def classify(evidence):
    e = record(evidence, "schema baseline W regulators b1 b2 b3 audit", "evidence")
    require(type(e["schema"]) is int and e["schema"] == 1, "schema")
    require(e["baseline"] == "dcb589b52578da2f167aea38dc118fdf794c2d74", "baseline")
    require(type(e["W"]) is int and e["W"] == 411, "W")
    require(e["regulators"] == ["R1", "R2", "R3", "R4"], "regulators")
    b1 = record(e["b1"], "spin_cap mp_digits full_helicity continuum_mass all_spin "
                "two_sided full_crossing vs_margin negative_g2_margin finite_spin_fail", "b1")
    require(count(b1["spin_cap"], "spin_cap") >= 60 and b1["spin_cap"] % 2 == 0, "spin_cap")
    require(count(b1["mp_digits"], "mp_digits") >= 45, "mp_digits")
    b1_flags = [boolean(b1[key], key) for key in (
        "full_helicity", "continuum_mass", "all_spin", "two_sided", "full_crossing", "finite_spin_fail")]
    vs_ok = margin(b1["vs_margin"], "vs_margin")
    negative_ok = margin(b1["negative_g2_margin"], "negative_g2_margin")
    physics_ready = all(b1_flags) and vs_ok and negative_ok

    b2 = record(e["b2"], "width_domain onset_domain no_narrow_poles normalized_model "
                "full_class covered_witness strict_separation null_residual", "b2")
    require(interval(b2["width_domain"], "width_domain") == (0.1, 1), "width_domain")
    onset_lo, onset_hi = interval(b2["onset_domain"], "onset_domain")
    require(onset_lo == 1 and onset_hi >= 4, "onset_domain")
    no_poles, model, full_class, witness = (boolean(b2[key], key) for key in (
        "no_narrow_poles", "normalized_model", "full_class", "covered_witness"))
    separation = margin(b2["strict_separation"], "strict_separation")
    resid = b2["null_residual"]
    if resid is not None:
        require(finite(resid, "null_residual") >= 0, "null_residual")
    require(not witness or (no_poles and model and resid is not None and resid <= 1e-8), "witness")
    require(not separation or (full_class and model and not witness), "separation")

    b3 = record(e["b3"], "cut_relative_error full_nonfactorized matching prescription_table "
                "c2_unique reference_interval", "b3")
    error = finite(b3["cut_relative_error"], "cut_relative_error")
    require(error >= 0, "cut_relative_error")
    cut_pass = boolean(b3["full_nonfactorized"], "full_nonfactorized")
    require(not cut_pass or error <= 1e-7, "cut crosscheck")
    matching = boolean(b3["matching"], "matching")
    unique = boolean(b3["c2_unique"], "c2_unique")
    require(interval(b3["reference_interval"], "reference_interval") == (-1, 1), "reference_interval")
    rows = b3["prescription_table"]
    cutoffs = (0.01, 0.0001, 0.000001, 0.00000001)
    require(type(rows) is list and len(rows) == len(cutoffs), "prescription_table")
    bounds = []
    for row, cutoff in zip(rows, cutoffs):
        record(row, "mIR bounds", "prescription row")
        require(finite(row["mIR"], "mIR") == cutoff, "mIR")
        require((row["bounds"] is not None) == matching, "matched bounds")
        if matching:
            bounds.append(interval(row["bounds"], "c2 bounds"))
    require(not unique or (matching and all(lo == hi for lo, hi in bounds)), "c2_unique")

    audit = record(e["audit"], "lean_axiom_free lean_mutations gigalean_get_pins "
                   "paid_spend github_publication vbm_writes", "audit")
    require(finite(audit["paid_spend"], "paid_spend") == 0, "paid_spend")
    require(not boolean(audit["github_publication"], "github_publication"), "github_publication")
    require(count(audit["vbm_writes"], "vbm_writes") == 0, "vbm_writes")
    custody_ready = all(
        count(audit[key], key) >= limit
        for key, limit in (("lean_axiom_free", 24), ("lean_mutations", 24), ("gigalean_get_pins", 4))
    )
    if physics_ready and custody_ready and witness:
        return ALLOWED
    if physics_ready and custody_ready and separation:
        return OBSTRUCTED
    return PARTIAL
