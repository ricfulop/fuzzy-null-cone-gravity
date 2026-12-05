"""Frozen E-BAO gate: pre-grid evaluation and the grade-driven verdict map.

Lane E-BAO, wave 25. Running this file rewrites gate_status.json. It evaluates
G0 (data pins) and G1 (Planck sound-horizon anchor). G2a-c (calibration fits),
G3 (r_d bracket) and G4 (grid closure) stay PENDING until the model and the
(w0, wa) map exist. The verdict map is driven by grades; test_gate.py checks
its reachability and its single-grade flips.
"""

import hashlib
import json
import math
import sys
from pathlib import Path

import numpy as np

HERE = Path(__file__).resolve().parent
DESIGN_PATH = HERE / "design_gate.json"
STATUS_PATH = HERE / "gate_status.json"

PRE_GRID_GATES = ("G0", "G1", "G2a", "G2b", "G2c")
POST_GRID_GATES = ("G3", "G4")
ALL_GATES = PRE_GRID_GATES + POST_GRID_GATES
GRADES = ("PASS", "FAIL", "PENDING")
BRACKET_KEYS = ("0.99", "1.00", "1.01")
DELTA_CHI2_THRESHOLD = 5.991  # design_gate.json region_rule; test_gate.py checks that they agree
VERDICT_CLASSES = (
    "STOP_DATA_PIN",
    "STOP_CALIBRATION",
    "OPEN_GATE_PENDING",
    "GRID_UNRESOLVED",
    "GRID_PERMITTED",
    "RD_SENSITIVE",
    "REGION_TOUCHES_PRIOR_BOX",
    "LCDM_INSIDE_95",
    "LCDM_OUTSIDE_95",
)
PENDING_REASON = {
    "G2a": "LCDM BAO-only calibration fit not yet run",
    "G2b": "LCDM BBN-calibrated calibration fit not yet run",
    "G2c": "w0waCDM BAO-only calibration fit not yet run",
    "G3": "region not computed, so the r_d bracket is not evaluated",
    "G4": "(w0, wa) grid not computed, so closure is not checked",
}


def _reject_constant(token):
    raise ValueError("non-finite JSON constant: " + token)


def load_json_strict(path):
    with open(path, "r", encoding="utf-8") as handle:
        text = handle.read()
    return json.loads(text, parse_constant=_reject_constant)


def dump_json_strict(obj, path):
    text = json.dumps(obj, indent=2, sort_keys=True, allow_nan=False) + "\n"
    with open(path, "w", encoding="utf-8") as handle:
        handle.write(text)


def sha256_of(path):
    digest = hashlib.sha256()
    with open(path, "rb") as handle:
        for block in iter(lambda: handle.read(1 << 16), b""):
            digest.update(block)
    return digest.hexdigest()


def read_mean_rows(path):
    rows = []
    with open(path, "r", encoding="utf-8") as handle:
        for line in handle:
            text = line.strip()
            if not text or text.startswith("#"):
                continue
            z_text, value_text, label = text.split()
            rows.append([float(z_text), float(value_text), label])
    return rows


def read_covariance(path):
    with open(path, "r", encoding="utf-8") as handle:
        rows = [line.split() for line in handle if line.strip()]
    return np.array([[float(x) for x in row] for row in rows], dtype=float)


def rd_fit_mpc(omega_b, omega_bc, n_eff, fit):
    """Sound-horizon fit of arXiv:2503.14738 eq. (2), in Mpc. Fails closed on non-positive input."""
    for label, value in (("omega_b", omega_b), ("omega_bc", omega_bc), ("n_eff", n_eff)):
        if isinstance(value, bool) or not math.isfinite(value) or value <= 0:
            raise ValueError(label + " must be a finite positive number")
    return (
        fit["norm_mpc"]
        * (omega_b / fit["pivot_omega_b"]) ** fit["exponent_omega_b"]
        * (omega_bc / fit["pivot_omega_bc"]) ** fit["exponent_omega_bc"]
        * (n_eff / fit["pivot_n_eff"]) ** fit["exponent_n_eff"]
    )


def delta_chi2_from_sigma(n_sigma):
    """Delta chi2 for 2 dof whose two-sided coverage is erf(N / sqrt(2)) (paper eq. 22)."""
    return -2.0 * math.log(1.0 - math.erf(n_sigma / math.sqrt(2.0)))


def g2c_window(design):
    lo, hi = design["calibration_targets"]["G2c"]["sigma_window"]
    return delta_chi2_from_sigma(lo), delta_chi2_from_sigma(hi)


def grade_g0(design):
    pins = design["data"]
    mean_pin = pins["dr2_bao_mean"]
    cov_pin = pins["dr2_bao_cov"]
    mean_path = HERE / mean_pin["path"]
    cov_path = HERE / cov_pin["path"]
    problems = []
    mean_sha = sha256_of(mean_path)
    cov_sha = sha256_of(cov_path)
    if mean_sha != mean_pin["sha256"]:
        problems.append("mean sha256 differs from pin")
    if cov_sha != cov_pin["sha256"]:
        problems.append("covariance sha256 differs from pin")
    try:
        rows = read_mean_rows(mean_path)
    except ValueError:
        rows = []
        problems.append("mean file is not three columns: z, value, label")
    layout = [[row[0], row[2]] for row in rows]
    if layout != mean_pin["rows"]:
        problems.append("mean row layout differs from the frozen layout")
    if not all(math.isfinite(row[1]) for row in rows):
        problems.append("non-finite mean value")
    cov = None
    try:
        cov = read_covariance(cov_path)
    except ValueError:
        problems.append("covariance file is not a rectangular numeric table")
    cov_shape = None
    if cov is not None:
        cov_shape = [int(cov.shape[0]), int(cov.shape[1])]
        if cov_shape != cov_pin["shape"]:
            problems.append("covariance shape differs from pin")
        elif not np.all(np.isfinite(cov)):
            problems.append("covariance has non-finite entries")
        elif not np.allclose(cov, cov.T, rtol=1e-9, atol=0.0):
            problems.append("covariance is not symmetric")
        else:
            try:
                np.linalg.cholesky(cov)
            except np.linalg.LinAlgError:
                problems.append("covariance is not positive definite")
    evidence = {
        "mean_sha256": mean_sha,
        "cov_sha256": cov_sha,
        "mean_rows": len(rows),
        "cov_shape": cov_shape,
        "problems": problems,
    }
    return ("PASS" if not problems else "FAIL"), evidence


def grade_g1(design):
    anchor = design["planck_anchor"]
    rd = rd_fit_mpc(
        anchor["omega_b"],
        anchor["omega_b"] + anchor["omega_cdm"],
        anchor["n_eff"],
        design["rd_fit"],
    )
    rel = abs(rd - anchor["r_drag_mpc"]) / anchor["r_drag_mpc"]
    grade = "PASS" if rel <= anchor["tolerance_fraction"] else "FAIL"
    return grade, {
        "rd_eq2_mpc": rd,
        "planck_r_drag_mpc": anchor["r_drag_mpc"],
        "relative_difference": rel,
        "tolerance_fraction": anchor["tolerance_fraction"],
    }


def compute_grades(design):
    g0, e0 = grade_g0(design)
    g1, e1 = grade_g1(design)
    grades = {
        "G0": g0,
        "G1": g1,
        "G2a": "PENDING",
        "G2b": "PENDING",
        "G2c": "PENDING",
        "G3": "PENDING",
        "G4": "PENDING",
    }
    return grades, {"G0": e0, "G1": e1}


def _check_region(region):
    """Fail closed on a region record: flags are booleans and each delta chi2 is finite and matches membership."""
    if not isinstance(region, dict):
        raise ValueError("region record must be a mapping")
    required = ("lcdm_inside_by_bracket", "delta_chi2_lcdm_by_bracket", "touches_prior_box")
    missing = [key for key in required if key not in region]
    if missing:
        raise ValueError("region record is missing: " + ", ".join(missing))
    inside = region["lcdm_inside_by_bracket"]
    delta = region["delta_chi2_lcdm_by_bracket"]
    for label, mapping in (("lcdm_inside_by_bracket", inside), ("delta_chi2_lcdm_by_bracket", delta)):
        if not isinstance(mapping, dict) or set(mapping) != set(BRACKET_KEYS):
            raise ValueError(label + " must report every r_d bracket: " + ", ".join(BRACKET_KEYS))
    if not isinstance(region["touches_prior_box"], bool):
        raise ValueError("touches_prior_box must be a boolean")
    for key in BRACKET_KEYS:
        flag, value = inside[key], delta[key]
        if not isinstance(flag, bool):
            raise ValueError("LCDM membership at r_d factor " + key + " must be a boolean")
        if isinstance(value, bool) or not isinstance(value, (int, float)) or not math.isfinite(value) or value < 0:
            raise ValueError("delta chi2 at r_d factor " + key + " must be a finite, non-negative number")
        if flag != (value <= DELTA_CHI2_THRESHOLD):
            raise ValueError("LCDM membership at r_d factor " + key + " disagrees with its delta chi2")


def verdict(grades, region=None):
    """Map gate grades, and an optional region record, to one verdict class."""
    if set(grades) != set(ALL_GATES):
        raise ValueError("grades must name exactly: " + ", ".join(ALL_GATES))
    for name in ALL_GATES:
        if grades[name] not in GRADES:
            raise ValueError(name + " has unknown grade " + repr(grades[name]))
    if grades["G0"] == "FAIL":
        return "STOP_DATA_PIN"
    if any(grades[name] == "FAIL" for name in ("G1", "G2a", "G2b", "G2c")):
        return "STOP_CALIBRATION"
    if any(grades[name] == "PENDING" for name in PRE_GRID_GATES):
        return "OPEN_GATE_PENDING"
    if grades["G3"] == "FAIL" or grades["G4"] == "FAIL":
        return "GRID_UNRESOLVED"
    if region is None:
        if any(grades[name] != "PENDING" for name in POST_GRID_GATES):
            raise ValueError("G3 or G4 has passed, so a region record is required")
        return "GRID_PERMITTED"
    _check_region(region)
    if grades["G3"] == "PENDING" or grades["G4"] == "PENDING":
        return "OPEN_GATE_PENDING"
    inside = region["lcdm_inside_by_bracket"]
    if len(set(inside.values())) > 1:
        return "RD_SENSITIVE"
    if region["touches_prior_box"]:
        return "REGION_TOUCHES_PRIOR_BOX"
    return "LCDM_INSIDE_95" if inside["1.00"] else "LCDM_OUTSIDE_95"


def compute_status(design=None):
    design = load_json_strict(DESIGN_PATH) if design is None else design
    grades, evidence = compute_grades(design)
    lo, hi = g2c_window(design)
    return {
        "schema": "wave25-E-bao-cpl/gate-status/v1",
        "lane": "E-BAO",
        "stage": "pre_grid_freeze",
        "grid_run": False,
        "verdict": verdict(grades),
        "grades": grades,
        "evidence": evidence,
        "pending": {name: PENDING_REASON[name] for name in ALL_GATES if grades[name] == "PENDING"},
        "frozen_derived": {
            "G2c_delta_chi2_window": [lo, hi],
            "delta_chi2_threshold": design["region_rule"]["delta_chi2_threshold"],
        },
    }


def main():
    status = compute_status()
    dump_json_strict(status, STATUS_PATH)
    print(status["verdict"])
    return 0


if __name__ == "__main__":
    sys.exit(main())
