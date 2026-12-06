#!/usr/bin/env python3
"""Wave 25 Lane A, Unit 2, task U2-T1: photon control of the fermion-pair optical relation.

Gate: unit2_design_gate.json (frozen at commit f3b687e), task U2-T1. The optical-theorem
construction with the graviton replaced by a photon must give
    Im M(gamma gamma -> gamma gamma)(s, 0) = s sigma_BW(s)   (per species),
with sigma_BW from spectrum_defs.bw_sigma_hat, to relative error 1e-8 at s/m^2 = 4.5, 10, 1e4.

Run from this folder:  python3 -I -B unit2_photon_control.py

Construction. The normalisation is built here, not assumed:
  unitarity:      Im M(s, 0) = (1/2) sum_f int dPhi_2 avg|M(gamma gamma -> f fbar)|^2
  cross section:  s sigma = (s / F) int dPhi_2 avg|M|^2, flux F = 2 s for massless collinear beams
  phase space:    dPhi_2 = (beta / 32 pi^2) dOmega, beta = sqrt(1 - 4 m^2 / s)
  average:        (1/4) over the photon linear-polarisation pairs {x, y} x {x, y}
  spin sum:       explicit 4x4 Dirac matrices, both fermion-exchange diagrams

Conventions: Dirac representation; metric diag(1, -1, -1, -1); upper-index vectors; m = 1, so
s/m^2 = s; alpha = e^2/(4 pi) and e^4 = (4 pi alpha)^2. Results are reported divided by alpha^2.
Unit charge and one colour: the species factor N_c Q^4 is 1 here.

Amplitude (up to an overall phase): M = e^2 ubar(p1) Gamma v(p2), with
  Gamma = eps2slash S(p1 - k2) eps1slash + eps1slash S(p1 - k1) eps2slash,
  S(q) = (qslash + m) / (q^2 - m^2).
The vertex beside ubar(p1) carries the photon whose momentum enters q = p1 - k at that vertex.
The control compares the helicity-averaged (unpolarised) forward amplitude, which is the average
of the helicity-definite ones; the sum over linear polarisations equals the helicity sum.
"""
import hashlib
import json
import os
import sys

HERE = os.path.dirname(os.path.abspath(__file__))
if HERE not in sys.path:
    sys.path.insert(0, HERE)

import mpmath as mp  # noqa: E402
from spectrum_defs import bw_sigma_hat  # noqa: E402

GATE_FILE = "unit2_design_gate.json"
GATE_COMMIT = "f3b687e"
RESULTS_FILE = "unit2_photon_control_results.json"
SHA_FILE = "unit2_photon_control_results.sha256.json"
SCHEMA = "wave25-A-unit2-photon-control/1"
SHA_SCHEMA = "wave25-A-sha256/1"

DPS = 40
REF_DPS = 50
R_POINTS = ("4.5", "10", "1e4")
GATE_TOL = "1e-8"
WARD_TOL = "1e-25"
ALGEBRA_TOL = "1e-25"
SPLIT_POINTS = ("-1", "0", "0.9", "0.99", "0.999", "0.9999", "1")
ALGEBRA_POINTS = (("4.5", "0.3"), ("4.5", "-0.7"), ("10", "0.95"), ("10", "-0.2"), ("1e4", "0.5"), ("37.3", "0.11"))
WARD_POINTS = (("4.5", "0.3"), ("10", "-0.6"), ("1e4", "0.4"))

METRIC = (1, -1, -1, -1)
POL = ((0, 1, 0, 0), (0, 0, 1, 0))  # physical linear polarisations, transverse to the beam axis
ALL_PAIRS = ((0, 0), (0, 1), (1, 0), (1, 1))
MASS = mp.mpf(1)
DEFAULT_FLAGS = {
    "drop_B": False,      # True removes the diagram with photon 1 beside ubar(p1)
    "swap": False,        # True exchanges the two propagator momenta (wrong pairing)
    "mass_sign": 1,       # sign of m in the propagator numerator
    "avg_den": 4,         # photon polarisation average denominator
    "flux_over_s": 2,     # flux F = flux_over_s * s
    "beta_power": 1,      # power of beta in the phase-space factor
    "pol_pairs": ALL_PAIRS,
}


# ---- Dirac algebra --------------------------------------------------------------
def _block(a, b, c, d):
    out = mp.zeros(4, 4)
    for i in range(2):
        for j in range(2):
            out[i, j] = a[i, j]
            out[i, j + 2] = b[i, j]
            out[i + 2, j] = c[i, j]
            out[i + 2, j + 2] = d[i, j]
    return out


def _gamma_matrices():
    eye2 = mp.eye(2)
    zero2 = mp.zeros(2, 2)
    pauli = (
        mp.matrix([[0, 1], [1, 0]]),
        mp.matrix([[0, -1j], [1j, 0]]),
        mp.matrix([[1, 0], [0, -1]]),
    )
    return [_block(eye2, zero2, zero2, -eye2)] + [_block(zero2, s, -s, zero2) for s in pauli]


GAMMA = _gamma_matrices()
G0 = GAMMA[0]
I4 = mp.eye(4)


def dot(a, b):
    return sum(METRIC[i] * a[i] * b[i] for i in range(4))


def _vsub(a, b):
    return [a[i] - b[i] for i in range(4)]


def slash(a):
    out = mp.zeros(4, 4)
    for mu in range(4):
        if a[mu] != 0:
            out += GAMMA[mu] * (METRIC[mu] * a[mu])
    return out


def propagator(q, mass_sign=1):
    numerator = slash(q) + I4 * (mass_sign * MASS)
    denominator = dot(q, q) - MASS * MASS
    return numerator * (1 / denominator)


# ---- kinematics and amplitude ----------------------------------------------------
def kinematics(r, c):
    """Centre-of-mass kinematics at s = r m^2 and cos(theta) = c; photon 1 along +z."""
    r = mp.mpf(r)
    c = mp.mpf(c)
    beta = mp.sqrt(1 - 4 / r)
    E = mp.sqrt(r) / 2
    p = beta * E
    st = mp.sqrt(1 - c * c)
    return {
        "beta": beta,
        "k1": [E, 0, 0, E],
        "k2": [E, 0, 0, -E],
        "p1": [E, p * st, 0, p * c],
        "p2": [E, -p * st, 0, -p * c],
    }


def gamma_matrix(kin, e1, e2, flags=DEFAULT_FLAGS):
    p1, k1, k2 = kin["p1"], kin["k1"], kin["k2"]
    if flags["swap"]:
        q_beside_e2, q_beside_e1 = _vsub(p1, k1), _vsub(p1, k2)
    else:
        q_beside_e2, q_beside_e1 = _vsub(p1, k2), _vsub(p1, k1)
    gam = slash(e2) * propagator(q_beside_e2, flags["mass_sign"]) * slash(e1)
    if not flags["drop_B"]:
        gam = gam + slash(e1) * propagator(q_beside_e1, flags["mass_sign"]) * slash(e2)
    return gam


def squared(kin, e1, e2, flags=DEFAULT_FLAGS):
    """Spin-summed |ubar(p1) Gamma v(p2)|^2 = Tr[(p1slash + m) Gamma (p2slash - m) Gammabar]."""
    gam = gamma_matrix(kin, e1, e2, flags)
    gbar = G0 * gam.H * G0
    left = slash(kin["p1"]) + I4 * MASS
    right = slash(kin["p2"]) - I4 * MASS
    prod = left * gam * right * gbar
    return sum(prod[i, i] for i in range(4))


def angular_sum(kin, flags=DEFAULT_FLAGS):
    """Sum over the photon polarisation pairs of the spin-summed squared amplitude (real part)."""
    total = mp.mpf(0)
    for i, j in flags["pol_pairs"]:
        total += mp.re(squared(kin, POL[i], POL[j], flags))
    return total


# ---- the control --------------------------------------------------------------------
def im_over_alpha2(r, method="A", flags=DEFAULT_FLAGS):
    """Im M(s, 0)/alpha^2 = (s/F) int dPhi_2 avg|M|^2 / alpha^2, using e^4/alpha^2 = 16 pi^2.

    Reduces to pi beta / (flux_over_s * avg_den) times the cos(theta) integral of the sum.
    method A: tanh-sinh on [-1, 1]; method B: tanh-sinh on sub-intervals that resolve the
    near-threshold pole at cos(theta) = 1/beta.
    """
    with mp.workdps(DPS):
        r = mp.mpf(r)
        beta = mp.sqrt(1 - 4 / r)

        def integrand(c):
            return angular_sum(kinematics(r, c), flags)

        if method == "A":
            value, err = mp.quad(integrand, [-1, 1], error=True)
        elif method == "B":
            value, err = mp.quad(integrand, [mp.mpf(x) for x in SPLIT_POINTS], error=True)
        else:
            raise ValueError(method)
        prefactor = mp.pi * beta ** flags["beta_power"] / (flags["flux_over_s"] * flags["avg_den"])
        return prefactor * value, err


def reference_over_alpha2(r):
    """s sigma_BW / alpha^2 = r * bw_sigma_hat(r), with bw_sigma_hat in units alpha^2 / m^2."""
    with mp.workdps(REF_DPS):
        r = mp.mpf(r)
        return r * bw_sigma_hat(r)


def bw_closed_form_over_alpha2(r):
    """2 pi [(3 - b^4) L - 2 b (2 - b^2)], L = ln((1+b)/(1-b)); the same quantity, closed form."""
    with mp.workdps(REF_DPS):
        r = mp.mpf(r)
        beta = mp.sqrt(1 - 4 / r)
        L = mp.log((1 + beta) / (1 - beta))
        return 2 * mp.pi * ((3 - beta ** 4) * L - 2 * beta * (2 - beta ** 2))


def _relative(a, b):
    return abs(a - b) / abs(b)


def point_result(r):
    with mp.workdps(DPS):
        beta = mp.sqrt(1 - 4 / mp.mpf(r))
        value_a, err_a = im_over_alpha2(r, "A")
        value_b, err_b = im_over_alpha2(r, "B")
        ref = reference_over_alpha2(r)
        closed = bw_closed_form_over_alpha2(r)
        rel_a = _relative(value_a, ref)
        rel_b = _relative(value_b, ref)
        cross = _relative(value_a, value_b)
        tol = mp.mpf(GATE_TOL)
        passed = rel_a <= tol and rel_b <= tol and cross <= tol
        return {
            "r_s_over_m2": r,
            "beta": mp.nstr(beta, 30),
            "Im_M_over_alpha2_method_A": mp.nstr(value_a, 30),
            "Im_M_over_alpha2_method_B": mp.nstr(value_b, 30),
            "s_sigma_BW_over_alpha2_from_spectrum_defs": mp.nstr(ref, 30),
            "s_sigma_BW_over_alpha2_closed_form": mp.nstr(closed, 30),
            "relative_error_method_A": mp.nstr(rel_a, 6),
            "relative_error_method_B": mp.nstr(rel_b, 6),
            "relative_difference_A_vs_B": mp.nstr(cross, 6),
            "quadrature_error_estimate_A": mp.nstr(err_a, 6),
            "quadrature_error_estimate_B": mp.nstr(err_b, 6),
            "reference_closed_form_relative_difference": mp.nstr(_relative(closed, ref), 6),
            "pass": bool(passed),
        }


# ---- algebra and gauge checks -----------------------------------------------------------
def textbook_bracket(r, c):
    """Standard unpolarised gamma gamma -> f fbar bracket (m = 1); T = 8 * bracket is the identity."""
    beta = mp.sqrt(1 - 4 / r)
    a = 1 + beta * c
    b = 1 - beta * c
    S = 2 / (1 - beta ** 2 * c ** 2)
    return a / b + b / a + 2 * (1 - beta ** 2) * S - (1 - beta ** 2) ** 2 * S ** 2


def clifford_residual():
    with mp.workdps(DPS):
        worst = mp.mpf(0)
        for mu in range(4):
            for nu in range(4):
                anti = GAMMA[mu] * GAMMA[nu] + GAMMA[nu] * GAMMA[mu]
                target = I4 * (2 * METRIC[mu]) if mu == nu else mp.zeros(4, 4)
                diff = anti - target
                for i in range(4):
                    for j in range(4):
                        worst = max(worst, abs(diff[i, j]))
        return worst


def algebra_checks():
    rows = []
    worst = mp.mpf(0)
    with mp.workdps(DPS):
        for r, c in ALGEBRA_POINTS:
            r_mp, c_mp = mp.mpf(r), mp.mpf(c)
            total = angular_sum(kinematics(r_mp, c_mp))
            target = 8 * textbook_bracket(r_mp, c_mp)
            rel = _relative(total, target)
            worst = max(worst, rel)
            rows.append({"r_s_over_m2": r, "cos_theta": c, "relative_deviation": mp.nstr(rel, 6)})
        clifford = clifford_residual()
        passed = worst <= mp.mpf(ALGEBRA_TOL) and clifford <= mp.mpf(ALGEBRA_TOL)
        return {
            "points": rows,
            "max_relative_deviation_trace_vs_textbook": mp.nstr(worst, 6),
            "clifford_residual": mp.nstr(clifford, 6),
            "pass": bool(passed),
        }


def ward_residual(r, c, flags=DEFAULT_FLAGS):
    """Largest |squared amplitude| with photon 1 (or photon 2) polarisation replaced by its
    momentum, relative to the physical squared sum at the same kinematic point."""
    with mp.workdps(DPS):
        kin = kinematics(mp.mpf(r), mp.mpf(c))
        worst = mp.mpf(0)
        for e in POL:
            worst = max(worst, abs(squared(kin, kin["k1"], e, flags)))
            worst = max(worst, abs(squared(kin, e, kin["k2"], flags)))
        scale = abs(angular_sum(kin, DEFAULT_FLAGS))
        return worst / scale


def ward_checks():
    rows = []
    passed = True
    for r, c in WARD_POINTS:
        rel = ward_residual(r, c)
        ok = rel <= mp.mpf(WARD_TOL)
        passed = passed and bool(ok)
        rows.append({"r_s_over_m2": r, "cos_theta": c, "relative_residual": mp.nstr(rel, 6), "pass": bool(ok)})
    return {"points": rows, "pass": passed}


# ---- results ----------------------------------------------------------------------------
def _read_bytes(path):
    with open(path, "rb") as fh:
        return fh.read()


def dumps_strict(obj):
    return json.dumps(obj, indent=2, sort_keys=True, allow_nan=False) + "\n"


def gate_task_field(gate_bytes, task_id, field="pass"):
    gate = json.loads(gate_bytes.decode("utf-8"))
    task = next(t for t in gate["tasks"] if t["id"] == task_id)
    return task[field]


def build_results():
    gate_bytes = _read_bytes(os.path.join(HERE, GATE_FILE))
    points = [point_result(r) for r in R_POINTS]
    algebra = algebra_checks()
    ward = ward_checks()
    all_points = all(p["pass"] for p in points)
    passed = all_points and algebra["pass"] and ward["pass"]
    return {
        "schema": SCHEMA,
        "unit": "Unit 2 of Lane A",
        "task": "U2-T1 photon control",
        "gate": {
            "file": GATE_FILE,
            "sha256": hashlib.sha256(gate_bytes).hexdigest(),
            "commit": GATE_COMMIT,
            "pass_text": gate_task_field(gate_bytes, "U2-T1", "pass"),
            "fail_text": gate_task_field(gate_bytes, "U2-T1", "fail"),
            "tolerance_relative": GATE_TOL,
        },
        "conventions": {
            "metric": "(+,-,-,-)",
            "representation": "Dirac",
            "mass": "m = 1, so s/m^2 = r",
            "alpha": "e^2/(4 pi); results divided by alpha^2",
            "species_factor": "N_c Q^4 = 1 (unit charge, one colour); not applied to other species here",
            "optical_relation": "Im M(s,0) = (1/2) sum_f int dPhi_2 avg|M|^2 = s sigma",
            "phase_space": "dPhi_2 = (beta / 32 pi^2) dOmega, total beta / (8 pi)",
            "flux": "2 s for massless collinear beams",
            "polarisation_average": "1/4 over (x,y) x (x,y) linear photon polarisations",
            "forward_amplitude": "helicity-averaged (unpolarised) forward amplitude",
            "integration": "mpmath tanh-sinh, method A on [-1,1] and method B on split sub-intervals, "
                           "both at 40 digits",
        },
        "points": points,
        "algebra_checks": algebra,
        "ward_checks": ward,
        "verdict": {"U2-T1": "PASS" if passed else "FAIL"},
        "not_claimable": [
            "no graviton amplitude: U2-T2 covers the graviton Ward identities only",
            "no threshold or high-energy claim: that is U2-T3",
            "no species factor N_c Q^4 other than 1 applied",
            "no positivity bound and no matched Wilson box",
            "no LINK1-PASS",
            "no Lean certificate",
        ],
    }


def main():
    results = build_results()
    text = dumps_strict(results)
    with open(os.path.join(HERE, RESULTS_FILE), "w", encoding="utf-8") as fh:
        fh.write(text)
    data = text.encode("utf-8")
    record = {
        "bytes": len(data),
        "file": RESULTS_FILE,
        "schema": SHA_SCHEMA,
        "sha256": hashlib.sha256(data).hexdigest(),
    }
    with open(os.path.join(HERE, SHA_FILE), "w", encoding="utf-8") as fh:
        fh.write(dumps_strict(record))
    print("U2-T1 verdict:", results["verdict"]["U2-T1"])
    for p in results["points"]:
        print("r =", p["r_s_over_m2"], "rel_A =", p["relative_error_method_A"],
              "rel_B =", p["relative_error_method_B"], "A-vs-B =", p["relative_difference_A_vs_B"])
    print("algebra pass:", results["algebra_checks"]["pass"], "ward pass:", results["ward_checks"]["pass"])
    print("sha256:", record["sha256"])


if __name__ == "__main__":
    main()
