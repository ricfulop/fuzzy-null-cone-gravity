"""Frozen E-BAO gate: pre-grid evaluation and the grade-driven verdict map.

Lane E-BAO, wave 25. Running this file rewrites gate_status.json. It evaluates
G0 (data pins) and G1 (Planck sound-horizon anchor) are evaluated here. G2a is graded
from calibration_status.json, written by calibrate_g2.py, and G2b from
calibration_g2b_status.json, written by calibrate_g2b.py. G2c (calibration fit),
G3 (r_d bracket) and G4 (grid closure) stay PENDING until the model and the
(w0, wa) map exist. The verdict map is driven by grades; test_gate.py checks
its reachability and its single-grade flips.
"""

import functools
import hashlib
import json
import math
import sys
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


def g2a_checks(fit, design):
    """Each frozen G2a rule, A06 solver check and record guard as a boolean, from the stored fit numbers only.

    The record guards (audit #1069) tie the record to the frozen starts, Hessian steps and h_fid, and check
    that Cov agrees with its own sigmas, correlation and Hessian. A missing key raises. A bool, or a value of
    the wrong shape, raises as a malformed record. A non-finite number fails every comparison it enters.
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
    checks["all"] = all(checks.values())
    return checks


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
    h = _exact_matrix(hess)
    c = _exact_matrix(cov)
    size = len(h)
    if len(c) != size:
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
    if any(mat[i][j] != mat[j][i] for i in range(n) for j in range(i)):
        return False
    factor = _exact_ldl(mat)
    if factor is None:
        return False
    step = [Fraction(float(value)) for value in newton]
    g = [Fraction(float(value)) for value in grad]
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


def g2b_checks(fit, design):
    """Each frozen G2b rule, A07 solver check and record guard as a boolean, from the stored fit numbers only.

    The G2b rule is the MAP of (Omega_m, H0 = 100 h) within 0.5 target sigma of both targets. A07 checks (i) to (v)
    guard the solver: the starts, the Newton step and its gradient, the double step, the Hessian, and the starts chi2.
    The other checks are record guards. They tie the record to the frozen starts and steps, check that the MAP is
    admissible, and check that Cov agrees with its sigmas and with the Hessian. A missing key raises. A bool, or a value
    of the wrong shape, raises as a malformed record. A non-finite number fails every comparison it enters.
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


def compute_grades(design):
    g0, e0 = grade_g0(design)
    g1, e1 = grade_g1(design)
    g2a, e2a = grade_g2a(design)
    g2b, e2b = grade_g2b(design)
    grades = {
        "G0": g0,
        "G1": g1,
        "G2a": g2a,
        "G2b": g2b,
        "G2c": "PENDING",
        "G3": "PENDING",
        "G4": "PENDING",
    }
    return grades, {"G0": e0, "G1": e1, "G2a": e2a, "G2b": e2b}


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
