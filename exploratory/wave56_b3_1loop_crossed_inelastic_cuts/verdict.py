"""Frozen Wave 56 decision rules and strict evidence schema."""
from hashlib import sha256
import itertools
import json
import math
from pathlib import Path

HERE = Path(__file__).resolve().parent
INVALID = "INVALID_FAIL_CLOSED"
CLOSED = "BOUNDARY3_1LOOP_CAUSAL_UNITARY_CLOSED"
PARTIAL = "BOUNDARY3_1LOOP_PARTIALLY_CLOSED"
OBSTRUCTED = "BOUNDARY3_1LOOP_OBSTRUCTED"


def require(ok, message):
    if not ok:
        raise ValueError(message)


def digest(data):
    return sha256(data).hexdigest()


def unique(pairs):
    doc = {}
    for key, value in pairs:
        require(key not in doc, f"duplicate key: {key}")
        doc[key] = value
    return doc


def floating(token):
    value = float(token)
    require(math.isfinite(value), "non-finite JSON number")
    return value


def parse(data):
    return json.loads(data, object_pairs_hook=unique, parse_float=floating, parse_constant=floating)


DESIGN = parse((HERE / "design_gate.json").read_bytes())
ANCHORS = set(itertools.product(DESIGN["alphas"], DESIGN["masses"], DESIGN["impact_ratios"]))
SECTORS = {
    "hh_pp": (0, 4, 8, 12), "gg_pp": (0, 4, 8, 12), "psipsi_pp": (0, 4, 8, 12),
    "hg_pp": tuple(range(2, 13, 2)), "hg_pm": tuple(range(6, 13, 2)),
    "hpsi_32": tuple(range(3, 13, 2)), "hpsi_52": tuple(range(5, 13, 2)),
    "gpsi_12": tuple(range(1, 13, 2)), "gpsi_32": tuple(range(3, 13, 2)),
    "coupled": tuple(range(4, 13, 2)),
}
BLOCKS = {(a, sector, j) for a in DESIGN["alphas"] for sector, spins in SECTORS.items() for j in spins}
PROOFS = ("theorems", "axioms", "mutations_killed", "pins", "tamper_kills")
REQUIREMENTS = ("cuts", "crossing", "subtractions", "iteration", "inelastic", "triangle_extractor")
RESIDUALS = {"strong", "bump", "subtraction", "other"}


def shape(row, keys):
    require(type(row) is dict and set(row) == set(keys.split()), f"invalid keys, expected {keys}")


def number(value, nonnegative=False):
    require(type(value) in (int, float) and math.isfinite(value), "expected finite number")
    require(not nonnegative or value >= 0, "expected nonnegative number")
    return value


def count(value):
    require(type(value) is int and value >= 0, "expected nonnegative integer")
    return value


def census(rows, keys, allowed, read_row):
    require(type(rows) is list and len(rows) == len(allowed), "incorrect census size")
    observed = set()
    for row in rows:
        shape(row, keys)
        key = read_row(row)
        require(key in allowed and key not in observed, "unknown or duplicate census cell")
        observed.add(key)


def anchor(row):
    a, m, b = number(row["alpha"], True), number(row["mass"], True), count(row["impact"])
    number(row["tree_drift"], True)
    if row["physical"] is not None:
        physical = row["physical"]
        shape(physical, "drift delay delay_low delay_high norm elastic_delay elastic_norm origin")
        number(physical["drift"], True)
        delay = number(physical["delay"])
        low, high = number(physical["delay_low"]), number(physical["delay_high"])
        require(low <= delay <= high, "invalid subtraction bracket")
        number(physical["norm"], True)
        number(physical["elastic_delay"])
        number(physical["elastic_norm"], True)
        origin = physical["origin"]
        require(type(origin) is str and origin in RESIDUALS, "invalid witness origin")
        require(origin != "strong" or b <= 2, "strong witness outside strong regime")
        require(origin != "bump" or 1 <= a <= 2.5, "bump witness outside bump")
        require(origin != "subtraction" or low <= 0 <= high, "subtraction does not change sign")
    number(row["toy_delay"])
    return a, m, b


def block(row):
    a, j = number(row["alpha"], True), count(row["two_j"])
    sector = row["sector"]
    require(type(sector) is str, "invalid sector")
    number(row["tree_min"])
    number(row["control_deficit"])
    if row["physical"] is not None:
        shape(row["physical"], "gram_error optical_error minimum_flux norm")
        for key in ("gram_error", "optical_error", "norm"):
            number(row["physical"][key], True)
        number(row["physical"]["minimum_flux"])
    return a, sector, j


def evaluate(doc):
    shape(doc, "anchors blocks triangle proofs prerequisites")
    census(doc["anchors"], "alpha mass impact tree_drift toy_delay physical", ANCHORS, anchor)
    census(doc["blocks"], "alpha sector two_j tree_min control_deficit physical", BLOCKS, block)
    shape(doc["proofs"], " ".join(PROOFS))
    n, axioms, kills, pins, tamper = (count(doc["proofs"][key]) for key in PROOFS)
    shape(doc["prerequisites"], " ".join(REQUIREMENTS))
    require(all(type(v) is bool for v in doc["prerequisites"].values()), "invalid prerequisite")
    triangle = doc["triangle"]
    if triangle is not None:
        shape(triangle, "coefficient")
        number(triangle["coefficient"])
    tol = DESIGN["optical_tolerance"]
    tree_bad = sum(row["tree_min"] < -tol for row in doc["blocks"])
    physical_blocks = [row["physical"] for row in doc["blocks"] if row["physical"] is not None]
    failures = sum(b["minimum_flux"] < -tol or b["optical_error"] > tol or b["gram_error"] > tol
                   or b["norm"] > 1 + tol for b in physical_blocks)
    resolution = DESIGN["anchor_drift"]
    resolved = [row for row in doc["anchors"] if row["physical"] is not None
                and max(row["physical"]["drift"], row["tree_drift"]) < resolution]
    dtol = DESIGN["delay_tolerance"]
    negatives = [row for row in resolved if row["physical"]["delay_low"] < -dtol]
    weak = [row for row in negatives if row["impact"] >= 5]
    critical = any(row["alpha"] >= 10 and row["physical"]["delay"] < -dtol for row in weak)
    proof_ok = n >= DESIGN["minimum_theorems"] and axioms == 0 and kills == n and (
        pins >= DESIGN["minimum_pins"] and tamper >= DESIGN["minimum_tamper_kills"])
    ready = proof_ok and all(doc["prerequisites"].values())
    gr = 15 * math.pi / 4
    calibration = triangle is not None and abs(triangle["coefficient"] / gr - 1) < DESIGN["triangle_relative_error"]
    excess = any(row["physical"]["norm"] > 1 + tol for row in resolved)
    verdict = INVALID
    if ready:
        if tree_bad or failures or critical or excess or (triangle is not None and not calibration):
            verdict = OBSTRUCTED
        elif len(resolved) == len(ANCHORS) and len(physical_blocks) == len(BLOCKS) and calibration:
            sharp = len(negatives) <= DESIGN["sharp_reduction_fraction"] * sum(
                row["toy_delay"] < -dtol for row in doc["anchors"])
            explained = all(row["physical"]["origin"] != "other" for row in negatives)
            if not negatives:
                verdict = CLOSED
            elif not weak or (sharp and explained):
                verdict = PARTIAL
            else:
                verdict = OBSTRUCTED
    return {"verdict": verdict, "certified_tree_order_optical_obstruction": tree_bad > 0,
            "physical_blocks": len(physical_blocks), "resolved": len(resolved),
            "physical_optical_failures": failures, "negative_witnesses": negatives}


def classify(data):
    try:
        return evaluate(parse(data))
    except (ValueError, TypeError, OverflowError, RecursionError) as error:
        return {"verdict": INVALID, "error": str(error)}
