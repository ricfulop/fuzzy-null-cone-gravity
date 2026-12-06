"""Frozen E-BAO gate: pre-grid evaluation and the grade-driven verdict map.

Lane E-BAO, wave 25. Running this file rewrites gate_status.json. It evaluates
G0 (data pins) and G1 (Planck sound-horizon anchor) are evaluated here. G2a is graded
from calibration_status.json, written by calibrate_g2.py, and G2b from
calibration_g2b_status.json, written by calibrate_g2b.py, and G2c from
calibration_g2c_status.json, written by calibrate_g2c.py. G3 (r_d bracket) and G4
(grid closure) stay PENDING until the model and the (w0, wa) map exist. The verdict
map is driven by grades; test_gate.py checks its reachability and its single-grade flips.
"""

import functools
import hashlib
import json
import math
import re
import sys
from decimal import Decimal, ROUND_CEILING, ROUND_FLOOR, ROUND_HALF_EVEN, localcontext
from fractions import Fraction
from pathlib import Path

sys.dont_write_bytecode = True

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
CALIBRATION_PATH = HERE / "calibration_status.json"
CALIBRATION_SCHEMA = "wave25-E-bao-cpl/calibration-g2a/v1"
G2A_INPUTS = (
    "design_gate.json",
    "data/desi_gaussian_bao_ALL_GCcomb_mean.txt",
    "data/desi_gaussian_bao_ALL_GCcomb_cov.txt",
    "bao_model.py",
    "calibrate_g2.py",
)
CALIBRATION_G2B_PATH = HERE / "calibration_g2b_status.json"
CALIBRATION_G2B_SCHEMA = "wave25-E-bao-cpl/calibration-g2b/v1"
G2B_INPUTS = (
    "design_gate.json",
    "data/desi_gaussian_bao_ALL_GCcomb_mean.txt",
    "data/desi_gaussian_bao_ALL_GCcomb_cov.txt",
    "bao_model.py",
    "calibrate_g2b.py",
)
CALIBRATION_G2C_PATH = HERE / "calibration_g2c_status.json"
CALIBRATION_G2C_SCHEMA = "wave25-E-bao-cpl/calibration-g2c/v1"
G2C_INPUTS = (
    "design_gate.json",
    "data/desi_gaussian_bao_ALL_GCcomb_mean.txt",
    "data/desi_gaussian_bao_ALL_GCcomb_cov.txt",
    "bao_model.py",
    "calibrate_g2c.py",
    "calibration_status.json",
)
G2C_KEYS = (
    "starts_converged_and_agree",
    "starts_chi2_agree_with_map",
    "newton_step_small",
    "newton_step_is_minus_hinv_gradient",
    "sigma_stable_at_double_step",
    "hessian_exactly_symmetric",
    "hessian_positive_definite",
    "starts_are_the_frozen_starts",
    "hessian_steps_are_the_frozen_steps",
    "simplex_steps_are_the_frozen_steps",
    "map_inside_prior_box",
    "map_is_the_least_scoring_endpoint",
    "chi2_min_is_finite_and_non_negative",
    "chi2_min_is_the_objective_at_map",
    "gradient_is_the_objective_gradient_at_map",
    "hessian_is_the_objective_hessian_at_map",
    "sigma_at_double_step_is_the_objective_double_step_sigma",
    "starts_chi2_are_the_objective_at_their_endpoints",
    "sigmas_match_cov_diagonal",
    "cov_exactly_symmetric",
    "cov_is_twice_inverse_hessian",
    "sigma_and_correlation_match_cov",
    "delta_chi2_inside_sigma_window",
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


def _reject_duplicate_keys(pairs):
    """object_pairs_hook: a JSON object may not repeat a key, because json would otherwise keep only the last value."""
    obj = {}
    for key, value in pairs:
        if key in obj:
            raise ValueError("duplicate JSON key: " + repr(key))
        obj[key] = value
    return obj


def load_json_strict(path):
    with open(path, "r", encoding="utf-8") as handle:
        text = handle.read()
    return json.loads(text, parse_constant=_reject_constant, object_pairs_hook=_reject_duplicate_keys)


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


def _real(value, name):
    """A real number that is not a bool. A non-finite number is returned, and then fails every comparison it enters."""
    if isinstance(value, bool) or not isinstance(value, (int, float)):
        raise ValueError(name + " must be a real number, not " + repr(value))
    return float(value)


def _pair(value, name):
    if not isinstance(value, (list, tuple)) or len(value) != 2:
        raise ValueError(name + " must be a list of two real numbers")
    return (_real(value[0], name), _real(value[1], name))


def _matrix2(value, name):
    if not isinstance(value, (list, tuple)) or len(value) != 2:
        raise ValueError(name + " must be a 2 x 2 list")
    return (_pair(value[0], name), _pair(value[1], name))


def _close(actual, expected, rel):
    """Equal to expected within a relative tolerance. A non-finite value is never close."""
    return math.isfinite(actual) and math.isfinite(expected) and abs(actual - expected) <= rel * abs(expected)


@functools.lru_cache(maxsize=None)
def _bao_model():
    """bao_model.py from this folder, imported on first use so that verdict.py needs only numpy at load time."""
    if str(HERE) not in sys.path:
        sys.path.insert(0, str(HERE))
    import bao_model

    return bao_model


def _omega_r_is_frozen(fit, design):
    """A05: Omega_r is the radiation density at the frozen h_fid. Both fields are read, so each is type-checked."""
    h_frozen = design["nuisance"]["h_fid_bao_only"]
    nr = design["neutrino_radiation"]
    expected = float(_bao_model().omega_r(h_frozen, nr["omega_gamma_h2"], nr["n_eff"], nr["neutrino_energy_factor"]))
    h_ok = _real(fit["h_fid"], "h_fid") == h_frozen
    omega_ok = _close(_real(fit["omega_r"], "omega_r"), expected, 1e-9)
    return h_ok and omega_ok


def _cov_matches_sigmas(fit):
    """Cov is symmetric to 1e-9 relative in both comparisons, as A11 and A12 required (A14, board #2287). Its diagonal is
    the squared sigmas, and the correlation is cov_12 / (sigma_1 sigma_2).
    """
    (c_oo, c_op), (c_po, c_pp) = _matrix2(fit["cov"], "cov")
    s_om = _real(fit["sigma_omega_m"], "sigma_omega_m")
    s_p = _real(fit["sigma_p_mpc"], "sigma_p_mpc")
    rho = _real(fit["correlation"], "correlation")
    if not (s_om > 0.0 and s_p > 0.0):
        return False
    return (
        _close(c_po, c_op, 1e-9)
        and _close(c_op, c_po, 1e-9)
        and _close(c_oo, s_om * s_om, 1e-9)
        and _close(c_pp, s_p * s_p, 1e-9)
        and _close(rho, c_op / (s_om * s_p), 1e-9)
    )


COV_CONGRUENCE_TOLERANCE = 1e-9  # numerical consistency bound for the A06 covariance rule (A09), not a physics threshold
COV_BLOCK_TOLERANCE = Fraction(repr(COV_CONGRUENCE_TOLERANCE))  # the same bound as an exact decimal, 1/10^9 (A13)


def _exact_matrix(value):
    """A square matrix of stored binary64 values, read exactly as rationals (A12, A13). A ragged matrix raises."""
    size = len(value)
    if any(len(row) != size for row in value):
        raise ValueError("matrix must be square")
    return [[Fraction(float(entry)) for entry in row] for row in value]


def _exact_symmetric(mat):
    """Exact symmetry with no tolerance (A13). An asymmetric matrix is refused, and no symmetric part is taken."""
    size = len(mat)
    return all(mat[i][j] == mat[j][i] for i in range(size) for j in range(i))


def _exact_matmul(a, b):
    """Exact product of rational matrices (A13)."""
    inner = len(b)
    width = len(b[0])
    return [
        [sum((a[i][t] * b[t][j] for t in range(inner)), Fraction(0)) for j in range(width)] for i in range(len(a))
    ]


def _exact_positive_semidefinite(mat):
    """Exact positive semidefiniteness of a symmetric matrix of Fractions, by Gaussian elimination (A13).

    A negative pivot refutes it. A zero pivot is admissible only when the rest of its row is zero, and then that variable
    is decoupled and skipped. A zero pivot with a nonzero entry in its row leaves a principal 2 x 2 minor of determinant
    below zero, so the matrix is refused. A positive pivot is eliminated exactly.
    """
    work = [list(row) for row in mat]
    size = len(work)
    for j in range(size):
        pivot = work[j][j]
        if pivot < 0:
            return False
        if pivot == 0:
            if any(work[j][k] != 0 for k in range(j + 1, size)):
                return False
            continue
        for i in range(j + 1, size):
            factor = work[i][j] / pivot
            for k in range(j + 1, size):
                work[i][k] -= factor * work[j][k]
    return True


def _cov_is_twice_inverse_hessian(fit):
    """A06 covariance rule for G2a: Cov = 2 H^-1, checked by the shared scale-free form (A09)."""
    return _cov_is_twice_inverse_hessian_n(_matrix2(fit["cov"], "cov"), _matrix2(fit["hessian"], "hessian"))


def _map_is_the_least_scoring_endpoint(mapped, endpoints, scores):
    """The least-scoring endpoint rule (boards #4009, #4021). The stored MAP vector equals one of the recorded endpoints, and that
    endpoint's replayed score is the least of all the replayed endpoint scores, compared exactly. A replay of None, no endpoints,
    mismatched lengths or a non-finite score give False. The rule selects among the recorded endpoints. It does not show that they
    are optimizer outputs (board #4063, Open Limit 17)."""
    if scores is None or not endpoints or len(scores) != len(endpoints):
        return False
    values = [float(value) for value in scores]
    if not all(math.isfinite(value) for value in values):
        return False
    least = min(values)
    return any(tuple(point) == tuple(mapped) and values[k] == least for k, point in enumerate(endpoints))


def g2a_checks(fit, design):
    """Each frozen G2a rule, A06 solver check and record guard as a boolean, from the stored fit numbers and the frozen objective.

    The record guards (audit #1069) tie the record to the frozen starts, Hessian steps and h_fid, and check
    that Cov agrees with its own sigmas, correlation and Hessian. The replay keys (board #3375) recompute chi2_min, the
    gradient, the Hessian, the Newton step, the double-step sigmas and each start's chi2 from the frozen objective at the
    stored MAP and endpoints, and compare each exactly. A missing key raises. A bool, or a value of the wrong shape, raises
    as a malformed record. A non-finite number fails every comparison it enters. The least-scoring key (boards #4009, #4021)
    requires the stored MAP to be a recorded endpoint that attains the least replayed endpoint score.
    """
    spec = design["calibration_targets"]["G2a"]
    pre = spec["numerical_preconditions"]
    (om_target, om_sd), (p_target, p_sd) = spec["targets"]["Omega_m"], spec["targets"]["h_r_d_mpc"]
    lo, hi = spec["sigma_ratio_window"]
    tol = spec["tolerance_sigma"]
    om, p = _real(fit["omega_m_map"], "omega_m_map"), _real(fit["p_map_mpc"], "p_map_mpc")
    s_om, s_p = _real(fit["sigma_omega_m"], "sigma_omega_m"), _real(fit["sigma_p_mpc"], "sigma_p_mpc")
    newton_om, newton_p = _pair(fit["newton_step"], "newton_step")
    s2_om, s2_p = _pair(fit["sigma_at_double_step"], "sigma_at_double_step")
    chi2_min = _real(fit["chi2_min"], "chi2_min")
    runs = fit["starts"]
    if not isinstance(runs, list):
        raise ValueError("starts must be a list of Nelder-Mead runs")
    run_start = [_pair(run["start"], "start") for run in runs]
    run_x = [_pair(run["x"], "x") for run in runs]
    run_chi2 = [_real(run["chi2"], "chi2") for run in runs]
    grad = _pair(fit["gradient"], "gradient")
    frozen_starts = [_pair(start, "nelder_mead_starts") for start in pre["nelder_mead_starts"]]
    frozen_steps = _pair(pre["hessian_steps"], "hessian_steps")
    checks = {
        "map_omega_m_within_tolerance": abs(om - om_target) <= tol * om_sd,
        "map_h_r_d_within_tolerance": abs(p - p_target) <= tol * p_sd,
        "sigma_omega_m_ratio_in_window": lo <= s_om / om_sd <= hi,
        "sigma_h_r_d_ratio_in_window": lo <= s_p / p_sd <= hi,
        "starts_converged_and_agree": bool(runs)
        and all(
            run["success"] is True
            and abs(x[0] - om) <= pre["start_agreement_sigma"] * s_om
            and abs(x[1] - p) <= pre["start_agreement_sigma"] * s_p
            for run, x in zip(runs, run_x)
        ),
        "newton_step_small": abs(newton_om) <= pre["newton_step_sigma"] * s_om
        and abs(newton_p) <= pre["newton_step_sigma"] * s_p,
        "sigma_stable_at_double_step": abs(s2_om - s_om) <= pre["sigma_double_step_relative"] * s_om
        and abs(s2_p - s_p) <= pre["sigma_double_step_relative"] * s_p,
        "starts_are_the_frozen_starts": run_start == frozen_starts,
        "hessian_steps_are_the_frozen_steps": _pair(fit["steps"], "steps") == frozen_steps,
        "omega_r_is_the_frozen_h_fid_value": _omega_r_is_frozen(fit, design),
        "chi2_min_is_finite_and_non_negative": math.isfinite(chi2_min) and chi2_min >= 0.0,
        "hessian_exactly_symmetric": _hessian_is_exactly_symmetric(_matrix2(fit["hessian"], "hessian")),
        "hessian_positive_definite": _hessian_is_positive_definite(_matrix2(fit["hessian"], "hessian")),
        "sigma_and_correlation_match_cov": _cov_matches_sigmas(fit),
        "cov_is_twice_inverse_hessian": _cov_is_twice_inverse_hessian(fit),
    }
    replay = _g2a_replay(design, (om, p), run_x, frozen_steps)
    checks.update(
        _g2a_replay_checks(
            replay,
            {
                "chi2": chi2_min,
                "gradient": np.array(grad),
                "hessian": np.array(_matrix2(fit["hessian"], "hessian")),
                "newton": np.array((newton_om, newton_p)),
                "sigma_double": np.array((s2_om, s2_p)),
                "start_chi2": run_chi2,
            },
        )
    )
    checks["map_is_the_least_scoring_endpoint"] = _map_is_the_least_scoring_endpoint(
        (om, p), run_x, None if replay is None else replay["endpoints"]
    )
    checks["all"] = all(checks.values())
    return checks


G2A_REPLAY_KEYS = (
    "chi2_min_is_the_objective_at_map",
    "gradient_is_the_objective_gradient_at_map",
    "hessian_is_the_objective_hessian_at_map",
    "newton_step_is_the_objective_newton_step_at_map",
    "sigma_at_double_step_is_the_objective_double_step_sigma",
    "starts_chi2_are_the_objective_at_their_endpoints",
)


def _g2a_replay(design, mapped, endpoints, steps):
    """The G2a objective of g2a_objective, replayed at the stored MAP and endpoints with the producer's functions. Returns None
    when the MAP is outside the Omega_m box or P <= 0: there the objective is the constant G2C_OUTSIDE, with no derivative."""
    om, p = mapped
    lo, hi = design["nuisance"]["omega_m_box"]
    if not (lo <= om <= hi and p > 0.0):
        return None
    rows, data, cov_inv, orr = bao_replay_inputs(design)
    objective = g2a_objective(rows, data, cov_inv, orr, design)
    x = np.array(mapped, dtype=float)
    with np.errstate(all="ignore"):
        return {
            "chi2": objective(x),
            "gradient": central_gradient(objective, x, steps),
            "hessian": central_hessian(objective, x, steps),
            "hessian_double": central_hessian(objective, x, [2.0 * s for s in steps]),
            "endpoints": [objective(np.array(point, dtype=float)) for point in endpoints],
        }


def _g2a_replay_checks(replay, stored):
    """The G2a replay keys (board #3375). Each stored quantity is compared exactly, as binary64 values, with the same quantity
    recomputed from the frozen objective. A replay of None, from a MAP outside the region, gives False for every key. A Hessian
    that cannot be inverted gives False for the two keys that invert it, and a NaN never compares equal."""
    if replay is None:
        return {name: False for name in G2A_REPLAY_KEYS}
    with np.errstate(all="ignore"):
        try:
            newton_ok = bool(np.array_equal(-np.linalg.solve(replay["hessian"], replay["gradient"]), stored["newton"]))
            sigma_ok = bool(
                np.array_equal(np.sqrt(np.diag(2.0 * np.linalg.inv(replay["hessian_double"]))), stored["sigma_double"])
            )
        except np.linalg.LinAlgError:
            newton_ok = sigma_ok = False
        return {
            "chi2_min_is_the_objective_at_map": bool(replay["chi2"] == stored["chi2"]),
            "gradient_is_the_objective_gradient_at_map": bool(np.array_equal(replay["gradient"], stored["gradient"])),
            "hessian_is_the_objective_hessian_at_map": bool(np.array_equal(replay["hessian"], stored["hessian"])),
            "newton_step_is_the_objective_newton_step_at_map": newton_ok,
            "sigma_at_double_step_is_the_objective_double_step_sigma": sigma_ok,
            "starts_chi2_are_the_objective_at_their_endpoints": bool(
                len(stored["start_chi2"]) > 0
                and len(replay["endpoints"]) == len(stored["start_chi2"])
                and all(value == c for value, c in zip(replay["endpoints"], stored["start_chi2"]))
            ),
        }


def judge_g2a(fit, design):
    return "PASS" if g2a_checks(fit, design)["all"] else "FAIL"


def grade_g2a(design):
    """G2a from calibration_status.json. No record or stale inputs give PENDING. A record that disagrees with its own numbers raises."""
    if not CALIBRATION_PATH.exists():
        return "PENDING", {"reason": PENDING_REASON["G2a"]}
    record = load_json_strict(CALIBRATION_PATH)
    if record.get("schema") != CALIBRATION_SCHEMA or record.get("stage") != "G2a":
        raise ValueError("calibration_status.json is not a G2a record")
    inputs = record["inputs"]
    if set(inputs) != set(G2A_INPUTS):
        raise ValueError("G2a record must carry exactly the hashes: " + ", ".join(G2A_INPUTS))
    stale = [name for name in G2A_INPUTS if sha256_of(HERE / name) != inputs[name]]
    if stale:
        return "PENDING", {"reason": "stale G2a record, inputs changed since the fit: " + ", ".join(stale)}
    checks = g2a_checks(record["fit"], design)
    grade = "PASS" if checks["all"] else "FAIL"
    if record["grade"] != grade or record["checks"] != checks:
        raise ValueError("G2a record disagrees with its own stored numbers")
    fit = record["fit"]
    return grade, {
        "checks": checks,
        "omega_m_map": fit["omega_m_map"],
        "p_map_mpc": fit["p_map_mpc"],
        "sigma_omega_m": fit["sigma_omega_m"],
        "sigma_p_mpc": fit["sigma_p_mpc"],
    }


def _vector_n(value, n, name):
    if not isinstance(value, (list, tuple)) or len(value) != n:
        raise ValueError(name + " must be a list of " + str(n) + " real numbers")
    return tuple(_real(item, name) for item in value)


def _matrix_n(value, n, name):
    if not isinstance(value, (list, tuple)) or len(value) != n:
        raise ValueError(name + " must be a " + str(n) + " x " + str(n) + " list")
    return tuple(_vector_n(row, n, name) for row in value)


def _all_finite(*values):
    return all(bool(np.all(np.isfinite(np.asarray(value, dtype=float)))) for value in values)


def _hessian_is_exactly_symmetric(hess):
    """The stored Hessian is exactly symmetric, with no tolerance (A14). Required for G2a, G2b and G2c."""
    if not _all_finite(hess):
        return False
    return _exact_symmetric(_exact_matrix(hess))


def _hessian_is_positive_definite(hess):
    """The stored Hessian has positive LDL^T pivots, exactly (A12, A14). _exact_ldl reads the lower triangle, so this is
    meaningful only with exact symmetry, which is checked under its own key.
    """
    if not _all_finite(hess):
        return False
    return _exact_ldl(_exact_matrix(hess)) is not None


def _hessian_is_symmetric_positive_definite(hess):
    """A07 check (iv), exact (A13): the stored Hessian of chi2 is exactly symmetric and positive definite.

    The 1e-9 symmetry tolerance and the float Cholesky test of A07, A09 and A11 are removed. An asymmetric Hessian is
    refused at any size of asymmetry, and positive definiteness is an exact LDL^T factorization with positive pivots.
    """
    return _hessian_is_exactly_symmetric(hess) and _hessian_is_positive_definite(hess)


def _cov_is_exactly_symmetric(cov):
    """The stored covariance is exactly symmetric, with no tolerance (A14). Required for G2b and G2c, not for G2a, whose
    record guard keeps its 1e-9 relative symmetry.
    """
    if not _all_finite(cov):
        return False
    return _exact_symmetric(_exact_matrix(cov))


def _cov_is_twice_inverse_hessian_n(cov, hess):
    """A06 covariance rule, exact (A13): Cov = 2 H^-1 with H symmetric and positive definite, to the A09 bound.

    Write H = F F^T for any invertible F, and S = F^T Cov F / 2 - I, so that the A09 residual is the spectral norm of S.
    With R = H Cov H / 2 - H, the block matrix [[eps H, R], [R^T, eps H]] is congruent, through diag(F^-1, F^-1), to
    [[eps I, S], [S^T, eps I]], which is positive semidefinite exactly when ||S||_2 <= eps. The test is one exact
    semidefiniteness check of the stored values: H is never inverted or factored in floats, Cov is never averaged, and the
    only tolerance is the bound itself. H must be exactly symmetric and exactly positive definite. Cov need not be exactly
    symmetric: Cov - 2 H^-1 = 2 F^-T S F^-1, so the bound on ||S||_2 limits any asymmetry of Cov too. Callers that need
    exact symmetry of Cov check it with _cov_is_exactly_symmetric.
    """
    if not _all_finite(cov, hess):
        return False
    return _cov_is_twice_inverse_hessian_exact(_exact_matrix(cov), _exact_matrix(hess))


def _cov_is_twice_inverse_hessian_exact(c, h):
    """The exact core of the A06 rule (A13), on square lists of Fractions: c is Cov and h is H. Stored decimal values are read
    exactly and judged here, so that no binary64 value enters the verdict (A15 rule 1, A17 (d))."""
    size = len(h)
    if len(c) != size or any(len(row) != size for row in c) or any(len(row) != size for row in h):
        raise ValueError("Cov and the Hessian must have the same size")
    if not _exact_symmetric(h) or _exact_ldl(h) is None:
        return False
    hch = _exact_matmul(h, _exact_matmul(c, h))
    r = [[hch[i][j] / 2 - h[i][j] for j in range(size)] for i in range(size)]
    eps_h = [[COV_BLOCK_TOLERANCE * h[i][j] for j in range(size)] for i in range(size)]
    upper = [eps_h[i] + r[i] for i in range(size)]
    lower = [[r[j][i] for j in range(size)] + eps_h[i] for i in range(size)]
    return _exact_positive_semidefinite(upper + lower)


NEWTON_RESIDUAL_TOLERANCE = 1e-9  # relative bound on the Newton residual (A10, exact form A12), not a physics threshold
NEWTON_RESIDUAL_BOUND_SQUARED = Fraction(repr(NEWTON_RESIDUAL_TOLERANCE)) ** 2  # exact (1e-9)^2, with no binary64 rounding


def _exact_ldl(mat):
    """Exact LDL^T factorization of a symmetric matrix of Fractions (A12).

    Returns the unit lower-triangular factor and the pivots, or None unless every pivot is strictly positive, which is
    the condition for the matrix to be positive definite.
    """
    n = len(mat)
    unit = [[Fraction(0)] * n for _ in range(n)]
    pivot = [Fraction(0)] * n
    for j in range(n):
        s = mat[j][j] - sum((unit[j][k] * unit[j][k] * pivot[k] for k in range(j)), Fraction(0))
        if s <= 0:
            return None
        pivot[j] = s
        unit[j][j] = Fraction(1)
        for i in range(j + 1, n):
            t = mat[i][j] - sum((unit[i][k] * unit[j][k] * pivot[k] for k in range(j)), Fraction(0))
            unit[i][j] = t / s
    return unit, pivot


def _exact_inverse_quadratic(factor, vec):
    """vec^T H^-1 vec for H = L D L^T, by forward substitution alone (A12).

    With w = L^-1 vec the form is the sum of w_i^2 / d_i. No inverse of H and no square root is formed, so it is exact.
    """
    unit, pivot = factor
    w = []
    for i, value in enumerate(vec):
        w.append(value - sum((unit[i][k] * w[k] for k in range(i)), Fraction(0)))
    return sum((w[i] * w[i] / pivot[i] for i in range(len(w))), Fraction(0))


def _newton_is_minus_hinv_gradient(newton, hess, grad):
    """A07 check (ii), second part, in the exact form of A12: the stored Newton step solves H step = -grad to 1e-9.

    The stored binary64 values are read exactly, as rationals, so no rounding enters the verdict. H must be exactly
    symmetric and exactly positive definite. With r = H step + grad, the step passes when r^T H^-1 r is at most
    (1e-9)^2 grad^T H^-1 grad, the squared form of ||L^-1 r|| <= 1e-9 ||L^-1 grad|| for H = L L^T. Both forms are
    evaluated by forward substitution on an LDL^T factorization, so H is never inverted. The test is exact: it does not
    depend on the parameter units, on common scaling, or on subnormal rounding, and no prescaling is applied. A zero
    gradient requires a zero step. A non-finite value is refused; vectors and a matrix of different lengths raise.
    """
    if not _all_finite(newton, hess, grad):
        return False
    n = len(grad)
    if len(newton) != n or len(hess) != n or any(len(row) != n for row in hess):
        raise ValueError("step, gradient and Hessian must share one length")
    mat = [[Fraction(float(value)) for value in row] for row in hess]
    step = [Fraction(float(value)) for value in newton]
    g = [Fraction(float(value)) for value in grad]
    return _newton_is_minus_hinv_gradient_exact(step, mat, g)


def _newton_is_minus_hinv_gradient_exact(step, mat, g):
    """The exact core of the A12 Newton check, on rational step, Hessian and gradient (A15 rule 1, A16 (a)). A Hessian that is
    not exactly symmetric or not positive definite gives False. A length mismatch raises."""
    n = len(g)
    if len(step) != n or len(mat) != n or any(len(row) != n for row in mat):
        raise ValueError("step, gradient and Hessian must share one length")
    if any(mat[i][j] != mat[j][i] for i in range(n) for j in range(i)):
        return False
    factor = _exact_ldl(mat)
    if factor is None:
        return False
    r = [sum((mat[i][j] * step[j] for j in range(n)), Fraction(0)) + g[i] for i in range(n)]
    lhs = _exact_inverse_quadratic(factor, r)
    rhs = NEWTON_RESIDUAL_BOUND_SQUARED * _exact_inverse_quadratic(factor, g)
    return bool(lhs <= rhs)


def _sigmas_match_cov_diagonal(sigmas, cov):
    """Each stored sigma is positive and equals the square root of the matching diagonal entry of Cov."""
    for k, sigma in enumerate(sigmas):
        variance = cov[k][k]
        if not (sigma > 0.0 and math.isfinite(variance) and variance > 0.0):
            return False
        if not _close(sigma, math.sqrt(variance), 1e-9):
            return False
    return True


def _map_inside_nuisance_box(om, h, omega_b, design):
    """Record guard: the MAP lies inside the frozen Omega_m and h boxes, and omega_b and omega_bc are positive.
    The producer's objective returns 1e30 outside these, so a MAP there can only come from a damaged record."""
    nr = design["neutrino_radiation"]
    (om_lo, om_hi), (h_lo, h_hi) = design["nuisance"]["omega_m_box"], design["nuisance"]["h_box"]
    omega_nu = nr["sigma_m_nu_ev"] / nr["omega_nu_per_ev"]
    return bool(om_lo <= om <= om_hi and h_lo <= h <= h_hi and omega_b > 0.0 and om * h * h - omega_nu > 0.0)


G2B_REPLAY_KEYS = (
    "chi2_min_is_the_objective_at_map",
    "gradient_is_the_objective_gradient_at_map",
    "hessian_is_the_objective_hessian_at_map",
    "sigma_at_double_step_is_the_objective_double_step_sigma",
    "starts_chi2_are_the_objective_at_their_endpoints",
)


def _g2b_replay(design, mapped, endpoints, steps):
    """The G2b objective of g2b_objective, replayed at the stored MAP, at the double steps and at each stored endpoint, with the
    producer's functions (board #4194). Returns None when the MAP is outside the nuisance box, where the objective is the
    constant G2B_OUTSIDE and has no derivative."""
    om, h, omega_b = mapped
    if not _map_inside_nuisance_box(om, h, omega_b, design):
        return None
    rows, data, cov_inv, _ = bao_replay_inputs(design)
    objective = g2b_objective(rows, data, cov_inv, design)
    x = np.array(mapped, dtype=float)
    with np.errstate(all="ignore"):
        return {
            "chi2": objective(x),
            "gradient": central_gradient(objective, x, steps),
            "hessian": central_hessian(objective, x, steps),
            "hessian_double": central_hessian(objective, x, [2.0 * s for s in steps]),
            "endpoints": [objective(np.array(point, dtype=float)) for point in endpoints],
        }


def _g2b_replay_checks(replay, stored):
    """The G2b replay keys. Each stored quantity is compared exactly, as binary64 values, with the same quantity recomputed from
    the frozen objective. A replay of None, from a MAP outside the nuisance box, gives False for every key. A Hessian that cannot
    be inverted gives False for its sigma key, and a NaN never compares equal."""
    if replay is None:
        return {name: False for name in G2B_REPLAY_KEYS}
    with np.errstate(all="ignore"):
        try:
            sigma_ok = bool(
                np.array_equal(np.sqrt(np.diag(2.0 * np.linalg.inv(replay["hessian_double"]))), stored["sigma_double"])
            )
        except np.linalg.LinAlgError:
            sigma_ok = False
        return {
            "chi2_min_is_the_objective_at_map": bool(replay["chi2"] == stored["chi2"]),
            "gradient_is_the_objective_gradient_at_map": bool(np.array_equal(replay["gradient"], stored["gradient"])),
            "hessian_is_the_objective_hessian_at_map": bool(np.array_equal(replay["hessian"], stored["hessian"])),
            "sigma_at_double_step_is_the_objective_double_step_sigma": sigma_ok,
            "starts_chi2_are_the_objective_at_their_endpoints": bool(
                len(stored["start_chi2"]) > 0
                and len(replay["endpoints"]) == len(stored["start_chi2"])
                and all(value == c for value, c in zip(replay["endpoints"], stored["start_chi2"]))
            ),
        }


def g2b_checks(fit, design):
    """Each frozen G2b rule, A07 solver check and record guard as a boolean, from the stored fit numbers only.

    The G2b rule is the MAP of (Omega_m, H0 = 100 h) within 0.5 target sigma of both targets. A07 checks (i) to (v)
    guard the solver: the starts, the Newton step and its gradient, the double step, the Hessian, and the starts chi2.
    The other checks are record guards. They tie the record to the frozen starts and steps, check that the MAP is
    admissible, and check that Cov agrees with its sigmas and with the Hessian. A missing key raises. A bool, or a value
    of the wrong shape, raises as a malformed record. A non-finite number fails every comparison it enters.

    The replay keys (board #4194) recompute chi2_min, the gradient, the Hessian, the double-step sigmas and each start's chi2
    from g2b_objective at the stored MAP and endpoints, and compare each exactly. The least-scoring key
    requires the stored MAP to be the least-scoring recorded endpoint. A moved MAP or a changed derivative gives False.
    """
    spec = design["calibration_targets"]["G2b"]
    pre = spec["numerical_preconditions"]
    (om_target, om_sd), (h0_target, h0_sd) = spec["targets"]["Omega_m"], spec["targets"]["H0"]
    tol = spec["tolerance_sigma"]
    om = _real(fit["omega_m_map"], "omega_m_map")
    h = _real(fit["h_map"], "h_map")
    omega_b = _real(fit["omega_b_map"], "omega_b_map")
    sigmas = (
        _real(fit["sigma_omega_m"], "sigma_omega_m"),
        _real(fit["sigma_h"], "sigma_h"),
        _real(fit["sigma_omega_b"], "sigma_omega_b"),
    )
    chi2_min = _real(fit["chi2_min"], "chi2_min")
    runs = fit["starts"]
    if not isinstance(runs, list):
        raise ValueError("starts must be a list of Nelder-Mead runs")
    run_start = [_vector_n(run["start"], 3, "start") for run in runs]
    run_x = [_vector_n(run["x"], 3, "x") for run in runs]
    run_chi2 = [_real(run["chi2"], "chi2") for run in runs]
    run_success = [run["success"] for run in runs]
    cov = _matrix_n(fit["cov"], 3, "cov")
    hess = _matrix_n(fit["hessian"], 3, "hessian")
    grad = _vector_n(fit["gradient"], 3, "gradient")
    newton = _vector_n(fit["newton_step"], 3, "newton_step")
    sigma_double = _vector_n(fit["sigma_at_double_step"], 3, "sigma_at_double_step")
    steps = _vector_n(fit["steps"], 3, "steps")
    simplex = _vector_n(fit["simplex_steps"], 3, "simplex_steps")
    mapped = (om, h, omega_b)
    frozen_starts = [_vector_n(start, 3, "nelder_mead_starts") for start in pre["nelder_mead_starts"]]
    frozen_steps = _vector_n(pre["hessian_steps"], 3, "hessian_steps")
    frozen_simplex = _vector_n(pre["nelder_mead_simplex_steps"], 3, "nelder_mead_simplex_steps")
    checks = {
        "map_omega_m_within_tolerance": abs(om - om_target) <= tol * om_sd,
        "map_h0_within_tolerance": abs(100.0 * h - h0_target) <= tol * h0_sd,
        "starts_converged_and_agree": bool(runs)
        and all(success is True for success in run_success)
        and all(abs(x[k] - mapped[k]) <= pre["start_agreement_sigma"] * sigmas[k] for x in run_x for k in range(3)),
        "starts_chi2_agree_with_map": bool(runs)
        and all(abs(c - chi2_min) <= pre["starts_chi2_agreement_abs"] for c in run_chi2),
        "newton_step_small": all(abs(newton[k]) <= pre["newton_step_sigma"] * sigmas[k] for k in range(3)),
        "newton_step_is_minus_hinv_gradient": _newton_is_minus_hinv_gradient(newton, hess, grad),
        "sigma_stable_at_double_step": all(
            abs(sigma_double[k] - sigmas[k]) <= pre["sigma_double_step_relative"] * sigmas[k] for k in range(3)
        ),
        "hessian_exactly_symmetric": _hessian_is_exactly_symmetric(hess),
        "hessian_positive_definite": _hessian_is_positive_definite(hess),
        "starts_are_the_frozen_starts": run_start == frozen_starts,
        "hessian_steps_are_the_frozen_steps": steps == frozen_steps,
        "simplex_steps_are_the_frozen_steps": simplex == frozen_simplex,
        "map_inside_nuisance_box": _map_inside_nuisance_box(om, h, omega_b, design),
        "chi2_min_is_finite_and_non_negative": math.isfinite(chi2_min) and chi2_min >= 0.0,
        "sigmas_match_cov_diagonal": _sigmas_match_cov_diagonal(sigmas, cov),
        "cov_exactly_symmetric": _cov_is_exactly_symmetric(cov),
        "cov_is_twice_inverse_hessian": _cov_is_twice_inverse_hessian_n(cov, hess),
    }
    replay = _g2b_replay(design, mapped, run_x, frozen_steps)
    checks.update(
        _g2b_replay_checks(
            replay,
            {
                "chi2": chi2_min,
                "gradient": np.array(grad),
                "hessian": np.array(hess),
                "sigma_double": np.array(sigma_double),
                "start_chi2": run_chi2,
            },
        )
    )
    checks["map_is_the_least_scoring_endpoint"] = _map_is_the_least_scoring_endpoint(
        mapped, run_x, None if replay is None else replay["endpoints"]
    )
    checks["all"] = all(checks.values())
    return checks


def judge_g2b(fit, design):
    return "PASS" if g2b_checks(fit, design)["all"] else "FAIL"


def grade_g2b(design):
    """G2b from calibration_g2b_status.json. No record or stale inputs give PENDING. A record that disagrees with its own numbers raises."""
    if not CALIBRATION_G2B_PATH.exists():
        return "PENDING", {"reason": PENDING_REASON["G2b"]}
    record = load_json_strict(CALIBRATION_G2B_PATH)
    if record.get("schema") != CALIBRATION_G2B_SCHEMA or record.get("stage") != "G2b":
        raise ValueError("calibration_g2b_status.json is not a G2b record")
    inputs = record["inputs"]
    if set(inputs) != set(G2B_INPUTS):
        raise ValueError("G2b record must carry exactly the hashes: " + ", ".join(G2B_INPUTS))
    stale = [name for name in G2B_INPUTS if sha256_of(HERE / name) != inputs[name]]
    if stale:
        return "PENDING", {"reason": "stale G2b record, inputs changed since the fit: " + ", ".join(stale)}
    checks = g2b_checks(record["fit"], design)
    grade = "PASS" if checks["all"] else "FAIL"
    if record["grade"] != grade or record["checks"] != checks:
        raise ValueError("G2b record disagrees with its own stored numbers")
    fit = record["fit"]
    return grade, {
        "checks": checks,
        "omega_m_map": fit["omega_m_map"],
        "h_map": fit["h_map"],
        "H0_map": 100.0 * fit["h_map"],
        "omega_b_map": fit["omega_b_map"],
        "sigma_omega_m": fit["sigma_omega_m"],
        "sigma_H0": 100.0 * fit["sigma_h"],
    }


# --- G2c: flat w0waCDM, BAO-only (A08, A15 to A19). The stored decimal fields are read exactly and judged exactly. ------------


DECIMAL_TEXT = re.compile(r"[+-]?(?:[0-9]+\.?[0-9]*|\.[0-9]+)(?:[eE][+-]?[0-9]+)?")
DECIMAL_EXPONENT_LIMIT = 1000  # a stored value outside 10^(+-1000) is refused, so that no huge integer is ever formed
COVARIANCE_GUARD = Fraction(1, 10**9)  # the 1e-9 relative bound of A16 (c) and A18 (c), decided exactly
G2C_PRECISION_FLOOR = 40  # A15 rule 3: p is the least integer >= 40 with 10^(1-p) K <= 1e-9
G2C_N_PARAMETERS = 4  # (Omega_m, P, w0, wa)
G2C_OUTSIDE = 1.0e30  # the A08 objective outside its region, so never the MAP
G2C_MEAN_PATH = HERE / "data" / "desi_gaussian_bao_ALL_GCcomb_mean.txt"
G2C_COV_PATH = HERE / "data" / "desi_gaussian_bao_ALL_GCcomb_cov.txt"
# The five replay keys of the G2c objective compare exactly, with no tolerance (board #3671). On the producing machine each
# replay is bit-identical to the stored record. A record made on another platform can differ in the last bit; it then fails
# closed and is re-bound on that platform (report, Open Limit 16).


def _decimal(value, name):
    """A stored decimal string, read exactly with Decimal (A15 rule 1, A17 (c)). A JSON number, a value of another type, or a
    string that is not a finite decimal numeral raises as a malformed record."""
    if not isinstance(value, str) or DECIMAL_TEXT.fullmatch(value) is None:
        raise ValueError(name + " must be a finite decimal string, not " + repr(value))
    number = Decimal(value)
    if not -DECIMAL_EXPONENT_LIMIT < number.adjusted() < DECIMAL_EXPONENT_LIMIT:
        raise ValueError(name + " is outside the accepted exponent range")
    return number


def _decimal_vector(value, n, name):
    if not isinstance(value, list) or len(value) != n:
        raise ValueError(name + " must be a list of " + str(n) + " decimal strings")
    return [_decimal(item, name) for item in value]


def _decimal_matrix(value, n, name):
    if not isinstance(value, list) or len(value) != n:
        raise ValueError(name + " must be a " + str(n) + " x " + str(n) + " list of decimal strings")
    return [_decimal_vector(row, n, name) for row in value]


def _integer(value, name):
    if isinstance(value, bool) or not isinstance(value, int):
        raise ValueError(name + " must be an integer, not " + repr(value))
    return value


def round_fraction(value, p, rounding=ROUND_HALF_EVEN):
    """One correctly rounded division at precision p (A16 (b), A18 (b)): Decimal(numerator) / Decimal(denominator) under a
    context of precision p. The two integers are exact, so the division is the only rounding."""
    with localcontext() as ctx:
        ctx.prec = p
        ctx.rounding = rounding
        return Decimal(value.numerator) / Decimal(value.denominator)


def decimal_sqrt(text, p):
    """Decimal.sqrt of a stored decimal at precision p, correctly rounded once (A16 (c), A18 (a))."""
    with localcontext() as ctx:
        ctx.prec = p
        ctx.rounding = ROUND_HALF_EVEN
        return Decimal(text).sqrt()


def _exact_ldl_solve(factor, rhs):
    """Solve H x = rhs from the exact LDL^T factor of H, by substitution alone (A12): forward, diagonal, then backward."""
    unit, pivot = factor
    n = len(rhs)
    w = []
    for i in range(n):
        w.append(rhs[i] - sum((unit[i][k] * w[k] for k in range(i)), Fraction(0)))
    x = [Fraction(0)] * n
    for i in reversed(range(n)):
        x[i] = w[i] / pivot[i] - sum((unit[k][i] * x[k] for k in range(i + 1, n)), Fraction(0))
    return x


def _exact_inverse(factor):
    """The exact inverse of H from its LDL^T factor, one column per unit vector (A15 rule 3)."""
    n = len(factor[1])
    columns = [_exact_ldl_solve(factor, [Fraction(int(i == j)) for i in range(n)]) for j in range(n)]
    return [[columns[j][i] for j in range(n)] for i in range(n)]


def g2c_precision(h, factor):
    """A15 rule 3, exact: p is the least integer >= 40 with 10^(1-p) K <= 1e-9, where K = n sum_i H_ii (H^-1)_ii and n = 4.
    Returns p, K and the exact inverse of H. p depends on the stored H alone, and no grade chooses it (A17 (e))."""
    n = len(h)
    inverse = _exact_inverse(factor)
    k = n * sum((h[i][i] * inverse[i][i] for i in range(n)), Fraction(0))
    p = G2C_PRECISION_FLOOR
    while Fraction(1, 10 ** (p - 1)) * k > COVARIANCE_GUARD:
        p += 1
    return p, k, inverse


def g2c_diagnostics(h, k, p, inverse, eigenvalues):
    """Recorded and never graded (A15 rule 6, A16 (e), A17 (g)): K, the bound 10^(1-p) K and kappa_inf, each rounded up to six
    significant digits; the enclosure of cond(H), with lo = max_i H_ii / min_i H_ii rounded down and hi = tr(H) tr(H^-1)
    rounded up; and the eigenvalues of H from a symmetric eigensolver, which are approximate binary64 values. grade_g2c derives them again from the stored Hessian and refuses a stored block
    that disagrees (boards #3646 item 3, #4148)."""
    n = len(h)
    diag = [h[i][i] for i in range(n)]
    h_inf = max(sum((abs(entry) for entry in row), Fraction(0)) for row in h)
    inverse_inf = max(sum((abs(entry) for entry in row), Fraction(0)) for row in inverse)
    lo = max(diag) / min(diag)
    hi = sum(diag, Fraction(0)) * sum((inverse[i][i] for i in range(n)), Fraction(0))
    return {
        "K": str(round_fraction(k, 6, ROUND_CEILING)),
        "bound_10_pow_1_minus_p_times_K": str(round_fraction(Fraction(1, 10 ** (p - 1)) * k, 6, ROUND_CEILING)),
        "kappa_inf": str(round_fraction(h_inf * inverse_inf, 6, ROUND_CEILING)),
        "cond_H_enclosure": [str(round_fraction(lo, 6, ROUND_FLOOR)), str(round_fraction(hi, 6, ROUND_CEILING))],
        "eigenvalues_H_approximate": [float(value) for value in eigenvalues],
    }


# Relative. The eigensolver's error on this Hessian is about kappa times eps, near 3e-10, so 1e-8 leaves thirty-fold room.
G2C_EIGENVALUE_RELATIVE_TOLERANCE = 1.0e-8


def g2c_derived_diagnostics(fit):
    """The G2c diagnostics, recomputed from the record's own decimal Hessian exactly as fit_wcdm_bao_only computes them (boards
    #3646 item 3, #4148). The four exact fields come from exact arithmetic on the Hessian, and the eigenvalues from the
    symmetric eigensolver on the same binary64 values. A Hessian that is not exactly symmetric and positive definite has no
    diagnostics, so it raises."""
    h_exact = [[Fraction(value) for value in row] for row in _decimal_matrix(fit["hessian"], 4, "hessian")]
    factor = _exact_ldl(h_exact)
    if factor is None or not _exact_symmetric(h_exact):
        raise ValueError("G2c Hessian is not exactly symmetric and positive definite, so it has no diagnostics")
    p, k, inverse = g2c_precision(h_exact, factor)
    hess = np.array([[float(value) for value in row] for row in h_exact], dtype=float)
    return g2c_diagnostics(h_exact, k, p, inverse, np.linalg.eigvalsh(hess))


def _g2c_diagnostics_agree(stored, derived):
    """The four exact fields must equal the derived strings, and each eigenvalue must agree with the derived one to
    G2C_EIGENVALUE_RELATIVE_TOLERANCE relative. A block with missing or extra keys, or a value of another type, does not agree."""
    if not isinstance(stored, dict) or set(stored) != set(derived):
        return False
    exact_fields = ("K", "bound_10_pow_1_minus_p_times_K", "kappa_inf", "cond_H_enclosure")
    if any(stored[name] != derived[name] for name in exact_fields):
        return False
    stored_eigenvalues = stored["eigenvalues_H_approximate"]
    derived_eigenvalues = derived["eigenvalues_H_approximate"]
    if not isinstance(stored_eigenvalues, list) or len(stored_eigenvalues) != len(derived_eigenvalues):
        return False
    return all(
        isinstance(value, float)
        and math.isfinite(value)
        and abs(value - reference) <= G2C_EIGENVALUE_RELATIVE_TOLERANCE * abs(reference)
        for value, reference in zip(stored_eigenvalues, derived_eigenvalues)
    )


def _variance_guard_exact(cov_ii, sigma):
    """A16 (c)(i) and A19 (b): |Cov_ii - sigma_i^2| <= 1e-9 sigma_i^2, decided exactly on rationals."""
    return abs(cov_ii - sigma * sigma) <= COVARIANCE_GUARD * sigma * sigma


def _correlation_guard_exact(cov_12, sigma_1, sigma_2, rho):
    """A16 (c)(ii) and (iii), A18 (c): rho agrees with r = Cov_12 / (sigma_1 sigma_2) to 1e-9 relative in both directions, and
    |rho| < 1 strictly. Decided exactly. The sigmas are positive here, so r is defined."""
    r = cov_12 / (sigma_1 * sigma_2)
    return (
        abs(rho - r) <= COVARIANCE_GUARD * abs(r)
        and abs(r - rho) <= COVARIANCE_GUARD * abs(rho)
        and abs(rho) < 1
    )


def _sigmas_match_cov_exact(sigma, cov):
    """sigmas_match_cov_diagonal: each sigma is positive and squares to its Cov_ii under A16 (c)(i), decided exactly."""
    return all(sigma[k] > 0 and _variance_guard_exact(cov[k][k], sigma[k]) for k in range(len(sigma)))


def _sigma_and_correlation_exact(h, cov, sigma_text, rho_text, p_record):
    """sigma_and_correlation_match_cov (A16 (c), A17 (a), A19): the four variance guards and the correlation guard, exact on the
    stored decimals, the digit counts of sigma and rho against p, and p equal to the value A15 rule 3 computes from the stored H.
    A Hessian that is not exactly symmetric or not positive definite gives False, because p is then not defined.
    The correlation is the p-digit quotient of the stored sigmas (A16 (c)): Cov_12 over the product of the two stored
    sigmas, rounded once. It is not the correctly rounded correlation of Cov, and the guard judges it against the stored
    sigmas."""
    if not _exact_symmetric(h):
        return False
    factor = _exact_ldl(h)
    if factor is None:
        return False
    p_rule, _, _ = g2c_precision(h, factor)
    if p_record != p_rule:
        return False
    sigma = [Fraction(text) for text in sigma_text]
    if not _sigmas_match_cov_exact(sigma, cov):
        return False
    if not _correlation_guard_exact(cov[0][1], sigma[0], sigma[1], Fraction(rho_text)):
        return False
    return all(len(text.as_tuple().digits) <= p_rule for text in list(sigma_text) + [rho_text])


def _map_inside_prior_box(om, p, w0, wa, design):
    """map_inside_prior_box (A17 (f)): Omega_m in the frozen box, P > 0, w0 and wa in the prior box, and w0 + wa < 0. This is
    the region where the A08 objective is finite."""
    om_lo, om_hi = design["nuisance"]["omega_m_box"]
    w0_lo, w0_hi = design["model"]["prior_box"]["w0"]
    wa_lo, wa_hi = design["model"]["prior_box"]["wa"]
    return bool(om_lo <= om <= om_hi and p > 0.0 and w0_lo <= w0 <= w0_hi and wa_lo <= wa <= wa_hi and w0 + wa < 0.0)


def _delta_chi2_in_window(delta, design):
    """delta_chi2_inside_sigma_window (A17 (b)): a closed interval with the binary64 endpoints of g2c_window."""
    lo, hi = g2c_window(design)
    return bool(math.isfinite(delta) and lo <= delta <= hi)


def bao_replay_inputs(design):
    """The frozen inputs of the BAO objectives (A05): the DR2 rows, the inverse covariance, and Omega_r at the frozen h_fid. The
    G2a and G2c producers and the judge all read them here, so each replay uses the same numbers (boards #3335, #3375)."""
    bm = _bao_model()
    rows = read_mean_rows(G2C_MEAN_PATH)
    data = np.array([row[1] for row in rows], dtype=float)
    cov_inv = bm.inverse_covariance(read_covariance(G2C_COV_PATH))
    nr = design["neutrino_radiation"]
    h_fid = float(design["nuisance"]["h_fid_bao_only"])
    orr = float(bm.omega_r(h_fid, nr["omega_gamma_h2"], nr["n_eff"], nr["neutrino_energy_factor"]))
    return rows, data, cov_inv, orr


def g2c_objective(rows, data, cov_inv, orr, design):
    """The A08 objective: the chi2 of the BAO-only prediction at x = (Omega_m, P, w0, wa), and G2C_OUTSIDE outside the frozen
    region (Omega_m in its box, P > 0, w0 and wa in the prior box, and w0 + wa < 0). The producer and the judge both call this
    function, so the replay evaluates the producer's objective."""
    bm = _bao_model()
    om_lo, om_hi = design["nuisance"]["omega_m_box"]
    w0_lo, w0_hi = design["model"]["prior_box"]["w0"]
    wa_lo, wa_hi = design["model"]["prior_box"]["wa"]

    def objective(x):
        om, p, w0, wa = float(x[0]), float(x[1]), float(x[2]), float(x[3])
        inside = om_lo <= om <= om_hi and p > 0.0 and w0_lo <= w0 <= w0_hi and wa_lo <= wa <= wa_hi and w0 + wa < 0.0
        if not inside:
            return G2C_OUTSIDE
        return bm.chi2(bm.bao_vector(rows, om, p, orr, w0, wa), data, cov_inv)

    return objective


def g2a_objective(rows, data, cov_inv, orr, design):
    """The flat LCDM objective of calibrate_g2.py: the chi2 of the BAO-only prediction at x = (Omega_m, P), with Omega_r at the
    frozen h_fid and the default w0 = -1, wa = 0. It is G2C_OUTSIDE outside the Omega_m box or for P <= 0. The producer and the
    judge both call this function, so the replay evaluates the producer's objective (board #3375)."""
    bm = _bao_model()
    lo, hi = design["nuisance"]["omega_m_box"]

    def objective(x):
        om, p = float(x[0]), float(x[1])
        if not (lo <= om <= hi) or not (p > 0.0):
            return G2C_OUTSIDE
        return bm.chi2(bm.bao_vector(rows, om, p, orr), data, cov_inv)

    return objective


G2B_OUTSIDE = 1.0e30  # the G2b objective outside its nuisance box, or where omega_b or Omega_m h^2 - omega_nu is not positive


def g2b_objective(rows, data, cov_inv, design):
    """The G2b objective of calibrate_g2b.py: the 13-point BAO chi2 plus the BBN term, at x = (Omega_m, h, omega_b). The sound
    horizon is h r_d = h rd_fit(omega_b, Omega_m h^2 - omega_nu, N_eff) at bracket factor 1.00, and Omega_r is taken at the
    sampled h (A07). It is G2B_OUTSIDE outside the Omega_m and h boxes, for omega_b <= 0, or where Omega_m h^2 - omega_nu <= 0.
    The producer and the judge both call this function, so the replay evaluates the producer's objective (board #4194)."""
    bm = _bao_model()
    nr = design["neutrino_radiation"]
    rd_fit = design["rd_fit"]
    prior = design["prior_bbn"]
    (om_lo, om_hi), (h_lo, h_hi) = design["nuisance"]["omega_m_box"], design["nuisance"]["h_box"]
    omega_nu = nr["sigma_m_nu_ev"] / nr["omega_nu_per_ev"]

    def objective(x):
        om, h, omega_b = float(x[0]), float(x[1]), float(x[2])
        if not (om_lo <= om <= om_hi and h_lo <= h <= h_hi) or not (omega_b > 0.0):
            return G2B_OUTSIDE
        omega_bc = om * h * h - omega_nu
        if not (omega_bc > 0.0):
            return G2B_OUTSIDE
        r_d = rd_fit_mpc(omega_b, omega_bc, nr["n_eff"], rd_fit)
        orr = bm.omega_r(h, nr["omega_gamma_h2"], nr["n_eff"], nr["neutrino_energy_factor"])
        model = bm.bao_vector(rows, om, h * r_d, orr)
        pull = (omega_b - prior["omega_b_mean"]) / prior["omega_b_sd"]
        return bm.chi2(model, data, cov_inv) + pull * pull

    return objective


def unit_step(n, index, step):
    """The n-vector with step in position index and zero elsewhere."""
    e = np.zeros(n)
    e[index] = step
    return e


def central_gradient(f, x, steps):
    """Central differences at the frozen steps, in the producer's order of operations, for x of any length."""
    n = len(x)
    grad = np.empty(n)
    for i in range(n):
        e = unit_step(n, i, steps[i])
        grad[i] = (f(x + e) - f(x - e)) / (2.0 * steps[i])
    return grad


def central_hessian(f, x, steps):
    """Central second differences at the frozen steps, in the producer's order of operations, for x of any length."""
    n = len(x)
    f0 = f(x)
    hess = np.empty((n, n))
    for i in range(n):
        e = unit_step(n, i, steps[i])
        hess[i, i] = (f(x + e) - 2.0 * f0 + f(x - e)) / steps[i] ** 2
    for i in range(n):
        for j in range(i + 1, n):
            ei, ej = unit_step(n, i, steps[i]), unit_step(n, j, steps[j])
            value = (f(x + ei + ej) - f(x + ei - ej) - f(x - ei + ej) + f(x - ei - ej)) / (4.0 * steps[i] * steps[j])
            hess[i, j] = value
            hess[j, i] = value
    return hess


G2C_REPLAY_KEYS = (
    "chi2_min_is_the_objective_at_map",
    "gradient_is_the_objective_gradient_at_map",
    "hessian_is_the_objective_hessian_at_map",
    "sigma_at_double_step_is_the_objective_double_step_sigma",
    "starts_chi2_are_the_objective_at_their_endpoints",
)


def _exact_float_is(exact, value):
    """True when the rational equals the binary64 value exactly. A non-finite value is never equal."""
    value = float(value)
    return bool(math.isfinite(value) and exact == Fraction(value))


def _g2c_replay(design, mapped, endpoints, steps):
    """The A08 objective replayed at the stored MAP, at the double steps and at each stored endpoint, with the producer's
    functions (boards #3335, #3671). Returns None when the MAP is outside the region, where the objective is the constant
    G2C_OUTSIDE and has no derivative."""
    if not _map_inside_prior_box(*mapped, design):
        return None
    rows, data, cov_inv, orr = bao_replay_inputs(design)
    objective = g2c_objective(rows, data, cov_inv, orr, design)
    x = np.array(mapped, dtype=float)
    with np.errstate(all="ignore"):
        return {
            "chi2": objective(x),
            "gradient": central_gradient(objective, x, steps),
            "hessian": central_hessian(objective, x, steps),
            "hessian_double": central_hessian(objective, x, [2.0 * s for s in steps]),
            "endpoints": [objective(np.array(point, dtype=float)) for point in endpoints],
        }


def _g2c_replay_checks(replay, stored):
    """The G2c replay keys (board #3671). Each stored quantity is compared exactly with the same quantity recomputed from the
    frozen objective. chi2, the gradient, each start's chi2 and the double-step sigmas are binary64 values, compared as such.
    The Hessian is compared as exact rationals, since each stored entry is the exact decimal of a binary64 value, so a change
    of 1e-30 is refused. The chi2 key also needs the frozen Omega_r. A replay of None, from a MAP outside the region, gives
    False for every key."""
    if replay is None:
        return {name: False for name in G2C_REPLAY_KEYS}
    with np.errstate(all="ignore"):
        try:
            sigma_ok = bool(
                np.array_equal(
                    np.sqrt(np.diag(2.0 * np.linalg.inv(replay["hessian_double"]))),
                    np.array(stored["sigma_double"], dtype=float),
                )
            )
        except np.linalg.LinAlgError:
            sigma_ok = False
    endpoints_ok = bool(stored["start_chi2"]) and all(
        inside and float(value) == c
        for value, c, inside in zip(replay["endpoints"], stored["start_chi2"], stored["endpoints_inside"])
    )
    return {
        "chi2_min_is_the_objective_at_map": bool(stored["omega_r_is_frozen"] and float(replay["chi2"]) == stored["chi2"]),
        "gradient_is_the_objective_gradient_at_map": bool(
            np.array_equal(replay["gradient"], np.array(stored["gradient"], dtype=float))
        ),
        "hessian_is_the_objective_hessian_at_map": all(
            _exact_float_is(stored["hessian"][i][j], replay["hessian"][i][j]) for i in range(4) for j in range(4)
        ),
        "sigma_at_double_step_is_the_objective_double_step_sigma": sigma_ok,
        "starts_chi2_are_the_objective_at_their_endpoints": endpoints_ok,
    }


def g2c_checks(fit, design, chi2_g2a_min):
    """Each frozen G2c key as a boolean (A17 (f)), from the stored record and the G2a chi2_min, which is the reference of the
    window. A missing key, or a value of the wrong type or shape, raises as a malformed record, Omega_r included even when the
    MAP is outside the region. A singular or non-positive definite Hessian gives False for the keys that need it and never
    raises (swift-vertex, #2929). The five replay keys compare the stored objective values exactly with the frozen objective at
    the stored MAP and endpoints (boards #3335, #3671), and the window is decided on the replayed chi2. A moved MAP or a changed
    derivative gives False, and a MAP outside the region gives False without a replay. "all" is the conjunction."""
    pre = design["calibration_targets"]["G2c"]["numerical_preconditions"]
    om = _real(fit["omega_m_map"], "omega_m_map")
    p_map = _real(fit["p_map_mpc"], "p_map_mpc")
    w0 = _real(fit["w0_map"], "w0_map")
    wa = _real(fit["wa_map"], "wa_map")
    chi2_min = _real(fit["chi2_min"], "chi2_min")
    chi2_ref = _real(chi2_g2a_min, "chi2_min of the G2a record")
    runs = fit["starts"]
    if not isinstance(runs, list):
        raise ValueError("starts must be a list of Nelder-Mead runs")
    run_start = [_vector_n(run["start"], 4, "start") for run in runs]
    run_x = [_vector_n(run["x"], 4, "x") for run in runs]
    run_chi2 = [_real(run["chi2"], "chi2") for run in runs]
    h_text = _decimal_matrix(fit["hessian"], 4, "hessian")
    cov_text = _decimal_matrix(fit["cov"], 4, "cov")
    sigma_text = _decimal_vector(fit["sigma"], 4, "sigma")
    rho_text = _decimal(fit["correlation_omega_m_p"], "correlation_omega_m_p")
    p_record = _integer(fit["p_digits"], "p_digits")
    grad = _vector_n(fit["gradient"], 4, "gradient")
    newton = _vector_n(fit["newton_step"], 4, "newton_step")
    sigma_double = _vector_n(fit["sigma_at_double_step"], 4, "sigma_at_double_step")
    steps = _vector_n(fit["steps"], 4, "steps")
    simplex = _vector_n(fit["simplex_steps"], 4, "simplex_steps")
    frozen_starts = [_vector_n(start, 4, "nelder_mead_starts") for start in pre["nelder_mead_starts"]]
    frozen_steps = _vector_n(pre["hessian_steps"], 4, "hessian_steps")
    frozen_simplex = _vector_n(pre["nelder_mead_simplex_steps"], 4, "nelder_mead_simplex_steps")
    h = [[Fraction(entry) for entry in row] for row in h_text]
    cov = [[Fraction(entry) for entry in row] for row in cov_text]
    sigma_exact = [Fraction(entry) for entry in sigma_text]
    sigma_float = [float(entry) for entry in sigma_text]  # binary64, used only for the comparisons of A17 (c)
    mapped = (om, p_map, w0, wa)
    replay = _g2c_replay(design, mapped, run_x, frozen_steps)
    checks = {
        "starts_converged_and_agree": bool(runs)
        and all(
            run["success"] is True
            and all(abs(x[k] - mapped[k]) <= pre["start_agreement_sigma"] * sigma_float[k] for k in range(4))
            for run, x in zip(runs, run_x)
        ),
        "starts_chi2_agree_with_map": bool(runs)
        and all(abs(c - chi2_min) <= pre["starts_chi2_agreement_abs"] for c in run_chi2),
        "newton_step_small": all(abs(newton[k]) <= pre["newton_step_sigma"] * sigma_float[k] for k in range(4)),
        "newton_step_is_minus_hinv_gradient": _newton_is_minus_hinv_gradient_exact(
            [Fraction(value) for value in newton], h, [Fraction(value) for value in grad]
        ),
        "sigma_stable_at_double_step": all(
            abs(sigma_double[k] - sigma_float[k]) <= pre["sigma_double_step_relative"] * sigma_float[k] for k in range(4)
        ),
        "hessian_exactly_symmetric": _exact_symmetric(h),
        "hessian_positive_definite": _exact_ldl(h) is not None,
        "starts_are_the_frozen_starts": run_start == frozen_starts,
        "hessian_steps_are_the_frozen_steps": steps == frozen_steps,
        "simplex_steps_are_the_frozen_steps": simplex == frozen_simplex,
        "map_inside_prior_box": _map_inside_prior_box(om, p_map, w0, wa, design),
        "map_is_the_least_scoring_endpoint": _map_is_the_least_scoring_endpoint(
            mapped, run_x, None if replay is None else replay["endpoints"]
        ),
        "chi2_min_is_finite_and_non_negative": math.isfinite(chi2_min) and chi2_min >= 0.0,
        "sigmas_match_cov_diagonal": _sigmas_match_cov_exact(sigma_exact, cov),
        "cov_exactly_symmetric": _exact_symmetric(cov),
        "cov_is_twice_inverse_hessian": _cov_is_twice_inverse_hessian_exact(cov, h),
        "sigma_and_correlation_match_cov": _sigma_and_correlation_exact(h, cov, sigma_text, rho_text, p_record),
        "delta_chi2_inside_sigma_window": replay is not None and _delta_chi2_in_window(chi2_ref - replay["chi2"], design),
    }
    checks.update(
        _g2c_replay_checks(
            replay,
            {
                "omega_r_is_frozen": _omega_r_is_frozen(fit, design),
                "chi2": chi2_min,
                "gradient": grad,
                "hessian": h,
                "sigma_double": sigma_double,
                "start_chi2": run_chi2,
                "endpoints_inside": [_map_inside_prior_box(*point, design) for point in run_x],
            },
        )
    )
    checks["all"] = all(checks.values())
    return checks


def judge_g2c(fit, design, chi2_g2a_min):
    return "PASS" if g2c_checks(fit, design, chi2_g2a_min)["all"] else "FAIL"


def grade_g2c(design):
    """G2c from calibration_g2c_status.json. No record, stale inputs or a G2a reference that is not PASS give PENDING. A record
    that disagrees with its own stored numbers raises."""
    if not CALIBRATION_G2C_PATH.exists():
        return "PENDING", {"reason": PENDING_REASON["G2c"]}
    g2a_grade, _ = grade_g2a(design)
    if g2a_grade != "PASS":
        return "PENDING", {"reason": "G2a reference is " + g2a_grade + ", so the G2c window has no reference"}
    record = load_json_strict(CALIBRATION_G2C_PATH)
    if record.get("schema") != CALIBRATION_G2C_SCHEMA or record.get("stage") != "G2c":
        raise ValueError("calibration_g2c_status.json is not a G2c record")
    inputs = record["inputs"]
    if set(inputs) != set(G2C_INPUTS):
        raise ValueError("G2c record must carry exactly the hashes: " + ", ".join(G2C_INPUTS))
    stale = [name for name in G2C_INPUTS if sha256_of(HERE / name) != inputs[name]]
    if stale:
        return "PENDING", {"reason": "stale G2c record, inputs changed since the fit: " + ", ".join(stale)}
    chi2_g2a = load_json_strict(CALIBRATION_PATH)["fit"]["chi2_min"]
    checks = g2c_checks(record["fit"], design, chi2_g2a)
    grade = "PASS" if checks["all"] else "FAIL"
    if record["grade"] != grade or record["checks"] != checks:
        raise ValueError("G2c record disagrees with its own stored numbers")
    fit = record["fit"]
    derived = g2c_derived_diagnostics(fit)
    if not _g2c_diagnostics_agree(record.get("diagnostics"), derived):
        raise ValueError("G2c record disagrees with its own stored diagnostics")
    lo, hi = g2c_window(design)
    return grade, {
        "checks": checks,
        "omega_m_map": fit["omega_m_map"],
        "p_map_mpc": fit["p_map_mpc"],
        "w0_map": fit["w0_map"],
        "wa_map": fit["wa_map"],
        "chi2_min": fit["chi2_min"],
        "chi2_min_G2a": chi2_g2a,
        "delta_chi2_map": chi2_g2a - fit["chi2_min"],
        "delta_chi2_window": [lo, hi],
        "p_digits": fit["p_digits"],
        "diagnostics": derived,
    }


def compute_grades(design):
    g0, e0 = grade_g0(design)
    g1, e1 = grade_g1(design)
    g2a, e2a = grade_g2a(design)
    g2b, e2b = grade_g2b(design)
    g2c, e2c = grade_g2c(design)
    grades = {
        "G0": g0,
        "G1": g1,
        "G2a": g2a,
        "G2b": g2b,
        "G2c": g2c,
        "G3": "PENDING",
        "G4": "PENDING",
    }
    return grades, {"G0": e0, "G1": e1, "G2a": e2a, "G2b": e2b, "G2c": e2c}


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
