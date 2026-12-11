"""Frozen verdict for the four causal-diamond candidates."""
from hashlib import sha256
import json
import math
from pathlib import Path
import re

ROOT = Path(__file__).resolve().parent
INVALID = "INVALID_FAIL_CLOSED"


def require(condition):
    if not condition:
        raise ValueError("invalid evidence")


def unique(pairs):
    out = {}
    for key, value in pairs:
        require(key not in out)
        out[key] = value
    return out


def invalid_constant(_):
    raise ValueError("nonfinite JSON constant")


def finite_float(value):
    number = float(value)
    require(math.isfinite(number))
    return number


def load(path):
    return json.loads(path.read_bytes(), object_pairs_hook=unique,
                      parse_constant=invalid_constant, parse_float=finite_float)


def mapping(value, keys):
    require(type(value) is dict and set(value) == set(keys))


def flag(value):
    require(type(value) is bool)
    return value


def count(value):
    require(type(value) is int and value >= 0)
    return value


def number(value, signed=False):
    require(type(value) in (int, float) and math.isfinite(value))
    require(signed or value >= 0)
    return value


def digest(root, relative):
    path = root / relative
    require(path.is_file() and path.resolve().is_relative_to(root.resolve()))
    return sha256(path.read_bytes()).hexdigest()


def classify(evidence, root=ROOT):
    try:
        design = load(ROOT / "design_gate.json")
        return checked(evidence, root, design)
    except (ValueError, TypeError, KeyError, OSError, OverflowError):
        return INVALID


def checked(e, root, d):
    mapping(e, ["schema", "sha256", "s1", "s2", "s3", "s4"])
    require(e["schema"] == d["schema"])
    mapping(e["sha256"], d["source_files"])
    for relative, expected in e["sha256"].items():
        require(type(expected) is str and re.fullmatch("[0-9a-f]{64}", expected))
        require(digest(root, relative) == expected)
    s1 = e["s1"]
    mapping(s1, ["global_identity", "flux_identity", "decades", "shift_residual", "phase_max_ratio"])
    global_ok, flux_ok = flag(s1["global_identity"]), flag(s1["flux_identity"])
    decades, shift = number(s1["decades"]), number(s1["shift_residual"])
    phase = number(s1["phase_max_ratio"]) <= d["phase_max_observed_ratio"]
    invariant = global_ok and flux_ok and decades >= d["shift_decades_min"] and shift == 0

    s2 = e["s2"]
    mapping(s2, ["integer_levels", "tachyon_free", "triality_matched", "supertrace",
                 "mismatch_absorbed", "dps", "level", "dex", "convergence_dex", "controls"])
    integer, tachyon, triality = (flag(s2[key]) for key in
                                 ("integer_levels", "tachyon_free", "triality_matched"))
    require(type(s2["supertrace"]) is int)
    absorbed, controls = flag(s2["mismatch_absorbed"]), flag(s2["controls"])
    dps, level = count(s2["dps"]), count(s2["level"])
    mapping(s2["dex"], d["tau2"])
    mapping(s2["convergence_dex"], d["tau2"])
    dex = min(number(x, signed=True) for x in s2["dex"].values())
    convergence = min(number(x, signed=True) for x in s2["convergence_dex"].values())
    spectrum = absorbed or (integer and tachyon and triality and controls and
                            s2["supertrace"] == d["target_supertrace"] and
                            dps >= d["schwinger_dps_min"] and level >= d["schwinger_level_min"] and
                            dex >= d["schwinger_cancellation_dex_min"] and
                            convergence >= d["schwinger_convergence_dex_min"])

    mapping(e["s3"], d["models"])
    any_local, viable_model, all_excluded = False, False, True
    for model in e["s3"].values():
        mapping(model, ["derived", "full_likelihood", "early_eft", "locality", "couplings_fixed",
                        "electron_delta_a", "casimir_fraction", "microscope_eta", "p_value"])
        derived, full, early, locality, fixed = (
            flag(model[key]) for key in
            ("derived", "full_likelihood", "early_eft", "locality", "couplings_fixed"))
        electron, casimir, microscope, p = (
            number(model[key]) for key in
            ("electron_delta_a", "casimir_fraction", "microscope_eta", "p_value"))
        require(p <= 1)
        laboratory = (electron <= d["electron_delta_a_max"] and
                      casimir <= d["casimir_fraction_max"] and microscope <= d["microscope_eta_max"])
        local = fixed and laboratory and locality
        any_local |= local
        viable_model |= local and full and early and derived and p >= d["likelihood_p_min"]
        all_excluded &= full and p < d["likelihood_p_min"]

    s4 = e["s4"]
    mapping(s4, ["version", "theorems", "axioms", "warnings", "imports", "sorries",
                 "mutations", "killed", "pins", "vbm_writes"])
    require(type(s4["version"]) is str)
    theorems, axioms, warnings, imports, sorries, mutations, killed, pins, writes = (
        count(s4[key]) for key in ("theorems", "axioms", "warnings", "imports", "sorries",
                                  "mutations", "killed", "pins", "vbm_writes"))
    require(killed <= mutations and writes == 0)
    certificates = (s4["version"] == "4.36.0" and theorems >= d["lean_theorems_min"] and
                    axioms == warnings == imports == sorries == 0 and
                    killed == mutations == theorems and pins >= d["verified_pins_min"])
    if invariant and phase and spectrum and viable_model and certificates:
        return "BOUNDARY1_SEQUESTERED_CC_VIABLE"
    if not invariant or not any_local or all_excluded:
        return "BOUNDARY1_OBSTRUCTED"
    return "BOUNDARY1_PARTIALLY_RESOLVED"


def read_verdict(path, root=ROOT):
    try:
        return classify(load(path), root)
    except (ValueError, TypeError, OSError, OverflowError):
        return INVALID


if __name__ == "__main__":
    result = read_verdict(ROOT / "results/evidence.json")
    print(result)
    raise SystemExit(result == INVALID)
