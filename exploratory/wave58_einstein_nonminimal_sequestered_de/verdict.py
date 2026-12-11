"""Immutable disk evidence gate for the scoped joint closure test."""
from hashlib import sha256
import json
import math
from pathlib import Path
import re

ROOT = Path(__file__).resolve().parent
INVALID = "INVALID_FAIL_CLOSED"
OBSTRUCTED = "EINSTEIN_NONMINIMAL_DE_OBSTRUCTED"
UNSCREENED = "EINSTEIN_NONMINIMAL_DE_VIABLE_UNSCREENED"
SCREENED = "EINSTEIN_NONMINIMAL_DE_VIABLE_SCREENED_ONLY"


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
    require(type(value) is dict and value.keys() == set(keys))


def flag(value):
    require(type(value) is bool)
    return value


def count(value):
    require(type(value) is int and value >= 0)
    return value


def number(value):
    require(type(value) in (int, float) and math.isfinite(value))
    return value


def strict_equal(left, right):
    if type(left) is not type(right):
        return False
    if type(left) is dict:
        return left.keys() == right.keys() and all(strict_equal(left[k], right[k]) for k in left)
    if type(left) is list:
        return len(left) == len(right) and all(strict_equal(a, b) for a, b in zip(left, right))
    return left == right


def digest(path):
    require(path.is_file() and not path.is_symlink())
    return sha256(path.read_bytes()).hexdigest()


def fit_pass(row, d, calibration, regime):
    mapping(row, ["stable", "crossing", "early_valid", "ct_squared", "delta_chi2",
                  "gamma_abs", "gdot_abs_per_year", "bbn_abs", "screening_derived"])
    stable, crossing, early, screened = (
        flag(row[k]) for k in ("stable", "crossing", "early_valid", "screening_derived"))
    ct, delta, gamma, gdot, bbn = (
        number(row[k]) for k in ("ct_squared", "delta_chi2", "gamma_abs",
                                 "gdot_abs_per_year", "bbn_abs"))
    require(min(gamma, gdot, bbn) >= 0)
    gravity = (gamma < d["cassini"] and gdot < d["llr_per_year"]
               if regime == "unscreened" else screened)
    return (stable and crossing and early and ct == 1 and gravity and bbn < d["bbn"] and
            delta <= d["delta_chi2_max"][calibration] + d["comparison_rounding"])


def checked(e, root, d):
    mapping(e, ["schema", "sha256", "background_grid_complete", "fits", "orbifold", "certification"])
    require(strict_equal(e["schema"], d["schema"]))
    mapping(e["sha256"], [*d["results"], "inputs/provenance.json"])
    for rel, expected in e["sha256"].items():
        require(type(expected) is str and re.fullmatch("[0-9a-f]{64}", expected))
        require(digest(root / rel) == expected)

    require(flag(e["background_grid_complete"]))
    mapping(e["fits"], d["models"])
    viable = set()
    for model in e["fits"].values():
        mapping(model, d["regimes"])
        for regime, fits in model.items():
            mapping(fits, d["calibrations"])
            if all([fit_pass(row, d, cal, regime) for cal, row in fits.items()]):
                viable.add(regime)

    orb = e["orbifold"]
    mapping(orb, ["exact_scoped_no_go", "target_constructed", "a0", "tachyon_free", "modular_dps"])
    no_go, target, tachyon_free = (
        flag(orb[k]) for k in ("exact_scoped_no_go", "target_constructed", "tachyon_free"))
    require(type(orb["a0"]) is int or orb["a0"] is None)
    dps = count(orb["modular_dps"])
    require(no_go or target)
    if target:
        require(orb["a0"] == d["target_a0"] and tachyon_free and dps >= 50)
    else:
        require(orb["a0"] is None and not tachyon_free and dps == 0)

    cert = e["certification"]
    mapping(cert, ["theorems", "mutations_killed", "imports", "axioms", "sorries", "lean_version",
                   "pins", "vbm_writes", "paid_usd", "remote_launches"])
    require(cert["lean_version"] == "4.36.0")
    require(count(cert["theorems"]) >= d["theorems_min"])
    require(count(cert["mutations_killed"]) == cert["theorems"])
    require(all([count(cert[k]) == 0 for k in
                 ("imports", "axioms", "sorries", "vbm_writes", "remote_launches")]))
    require(count(cert["pins"]) == d["pins"] and number(cert["paid_usd"]) == 0)

    if target and "unscreened" in viable:
        return UNSCREENED
    if target and "screened" in viable:
        return SCREENED
    return OBSTRUCTED


def read_verdict(path, root=ROOT):
    try:
        return checked(load(path), root, load(ROOT / "design_gate.json"))
    except (ValueError, TypeError, KeyError, OSError, OverflowError, RecursionError):
        return INVALID


if __name__ == "__main__":
    result = read_verdict(ROOT / "results/evidence.json")
    print(result)
    raise SystemExit(result == INVALID)
