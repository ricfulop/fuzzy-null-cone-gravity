#!/usr/bin/env python3
"""Wave 25 Lane A, Unit 2, step U2-T2: exact gauge (Ward) identities for the
one-species fermion-pair amplitude  gamma(k1, eps1) + h(k2, eps2) -> f(p1) fbar(p2).

Gate: unit2_design_gate.json (frozen at commit f3b687e), task U2-T2.
Run from this folder:  python3 -I -B unit2_ward_exact.py

Conventions: Dirac representation; metric diag(1, -1, -1, -1); vectors carry
upper-index components; kappa = e = Q = 1 (every diagram carries one e and one
kappa, so these only fix normalisation, not relative signs). The fermion mass is
m = 3 in the units of each kinematic point; no physical scale is claimed.

Amplitude: ubar(p1) Gamma v(p2), with Gamma the sum of four diagrams:
  A  photon vertex next to ubar(p1), graviton vertex next to v(p2)
  B  graviton vertex next to ubar(p1), photon vertex next to v(p2)
  C  contact vertex from the vierbein expansion of -e Q gamma^a e_a^mu A_mu
  D  s-channel photon: photon + graviton -> gamma* -> f fbar through the
     h-gamma-gamma vertex. The gate's orders text does not list D. It is included
     here, and the diagnostic rows 'graviton_ward_..._without_D' show it is needed.

Squared amplitude: T = Tr[(p1slash + m) Gamma (p2slash - m) Gammabar] with
Gammabar = g0 Gamma^dagger g0. T is the sum over spins of |ubar Gamma v|^2, so
T = 0 exactly iff every spin component of ubar Gamma v vanishes.
"""
import hashlib
import json
import os

import sympy as sp
from sympy import I, Matrix, eye, zeros

HERE = os.path.dirname(os.path.abspath(__file__))
RESULTS_FILE = "unit2_ward_results.json"
SHA_FILE = "unit2_ward_results.sha256.json"
GATE_COMMIT = "f3b687e"

MASS = sp.Integer(3)
KAPPA = sp.Integer(1)
EQ = sp.Integer(1)
METRIC = (1, -1, -1, -1)
RAT = sp.Rational


def _block(a, b, c, d):
    return a.row_join(b).col_join(c.row_join(d))


_PAULI = (Matrix([[0, 1], [1, 0]]), Matrix([[0, -I], [I, 0]]), Matrix([[1, 0], [0, -1]]))
_Z2 = zeros(2, 2)
_I2 = eye(2)
GAMMA = [_block(_I2, _Z2, _Z2, -_I2)] + [_block(_Z2, s, -s, _Z2) for s in _PAULI]


def _vec(*comps):
    return [sp.sympify(c) for c in comps]


# Two exact on-shell kinematic points, both with k1 = (5,0,0,5), k2 = (5,0,0,-5), s = 100.
KINEMATICS = {
    "sym": {
        "p1": _vec(5, RAT(16, 5), 0, RAT(12, 5)),
        "p2": _vec(5, -RAT(16, 5), 0, -RAT(12, 5)),
        "k1": _vec(5, 0, 0, 5),
        "k2": _vec(5, 0, 0, -5),
    },
    "gen": {
        "p1": _vec(5, RAT(4, 3), RAT(8, 3), RAT(8, 3)),
        "p2": _vec(5, -RAT(4, 3), -RAT(8, 3), -RAT(8, 3)),
        "k1": _vec(5, 0, 0, 5),
        "k2": _vec(5, 0, 0, -5),
    },
}

# Physical photon polarisation (transverse to k1) and a linear-polarisation TT graviton.
EPS1_PHYS = _vec(0, 1, 0, 0)
EPS1_E2 = _vec(0, 0, 1, 0)  # the second transverse photon polarisation; the amplitude is linear in eps1
_E1 = _vec(0, 1, 0, 0)
_E2 = _vec(0, 0, 1, 0)
EPS2_PHYS = [[_E1[m] * _E1[n] - _E2[m] * _E2[n] for n in range(4)] for m in range(4)]

# Gauge vectors with xi.k2 = 0. xi_parallel is proportional to k2, so its mode is degenerate.
XI = {
    "xi_a": _vec(0, 1, 1, 0),
    "xi_b": _vec(0, 1, 0, 0),
    "xi_c": _vec(2, 1, -1, -2),
    "xi_parallel_k2": _vec(1, 0, 0, -1),
}

WARD_KEYS = ["photon_ward_physical_graviton", "photon_ward_pure_gauge_graviton"] + [
    "graviton_ward_" + name for name in XI
] + ["graviton_ward_xi_a_photon_e2"]

MUTATIONS = [
    {"name": "flip_A", "weights": {"A": -1}, "a_sum_sign": 1},
    {"name": "flip_B", "weights": {"B": -1}, "a_sum_sign": 1},
    {"name": "flip_C", "weights": {"C": -1}, "a_sum_sign": 1},
    {"name": "double_C", "weights": {"C": 2}, "a_sum_sign": 1},
    {"name": "flip_D", "weights": {"D": -1}, "a_sum_sign": 1},
    {"name": "drop_D", "weights": {"D": 0}, "a_sum_sign": 1},
    {"name": "A_momentum_sum_sign", "weights": {}, "a_sum_sign": -1},
]


def _dot(a, b):
    return sum(METRIC[i] * a[i] * b[i] for i in range(4))


def _vadd(a, b):
    return [a[i] + b[i] for i in range(4)]


def _vsub(a, b):
    return [a[i] - b[i] for i in range(4)]


def _neg(a):
    return [-x for x in a]


def _lower2(t):
    return [[METRIC[m] * METRIC[n] * t[m][n] for n in range(4)] for m in range(4)]


def _pure_gauge(k, xi):
    """Upper-index tensor k^mu xi^nu + xi^mu k^nu (gauge mode of a graviton with momentum k)."""
    return [[k[m] * xi[n] + xi[m] * k[n] for n in range(4)] for m in range(4)]


def _slash(a):
    out = zeros(4, 4)
    for mu in range(4):
        out += METRIC[mu] * a[mu] * GAMMA[mu]
    return out


def _propagator(q):
    """Fermion propagator i(qslash + m)/(q^2 - m^2)."""
    return I * (_slash(q) + MASS * eye(4)) / (_dot(q, q) - MASS**2)


def _photon_vertex(eps1):
    """Fermion-photon vertex -i e Q gamma^mu eps1_mu."""
    return -I * EQ * _slash(eps1)


def _graviton_vertex(eps2_low, q):
    """Fermion-graviton vertex -i (kappa/4) eps_{mu nu} gamma^mu q^nu, q = p_in + p_out."""
    out = zeros(4, 4)
    for mu in range(4):
        for nu in range(4):
            c = eps2_low[mu][nu]
            if c != 0:
                out += c * q[nu] * GAMMA[mu]
    return -I * KAPPA / 4 * out


def _contact_vertex(eps2_low, eps1):
    """Contact vertex i (e Q kappa / 2) eps_{mu nu} gamma^mu eps1^nu."""
    out = zeros(4, 4)
    for mu in range(4):
        for nu in range(4):
            c = eps2_low[mu][nu]
            if c != 0:
                out += c * eps1[nu] * GAMMA[mu]
    return I * EQ * KAPPA / 2 * out


def _field_strength(k, e):
    """Upper-index F^{mu nu} = -i (k^mu e^nu - k^nu e^mu) for a field e^{-ikx}."""
    return [[-I * (k[m] * e[n] - k[n] * e[m]) for n in range(4)] for m in range(4)]


def _hgg_vertex(eps2_low, fa, fb):
    """Vertex i (kappa/2) [eps_{mu al} Fa^{mu nu} Fb^{al}_nu + eps_{mu al} Fb^{mu nu} Fa^{al}_nu]."""
    total = 0
    for mu in range(4):
        for al in range(4):
            c = eps2_low[mu][al]
            if c == 0:
                continue
            t1 = sum(fa[mu][nu] * METRIC[nu] * fb[al][nu] for nu in range(4))
            t2 = sum(fb[mu][nu] * METRIC[nu] * fa[al][nu] for nu in range(4))
            total += c * (t1 + t2)
    return I * KAPPA / 2 * total


def _s_channel(kin, eps1, eps2_low):
    """Diagram D: internal photon with momentum -P into the h-gamma-gamma vertex, P = k1 + k2.
    Factors: fermion vertex (-i e Q) times photon propagator (-i/P^2) gives -eQ/P^2 for the
    sum over the internal index, sum_lam gamma^lam V(e_b = unit vector lam)."""
    p_tot = _vadd(kin["k1"], kin["k2"])
    fa = _field_strength(kin["k1"], eps1)
    total = zeros(4, 4)
    for lam in range(4):
        e_b = [1 if i == lam else 0 for i in range(4)]
        fb = _field_strength(_neg(p_tot), e_b)
        total += GAMMA[lam] * _hgg_vertex(eps2_low, fa, fb)
    return (-I * EQ) * (-I / _dot(p_tot, p_tot)) * total


def amplitude(kin, eps1, eps2_up, weights=None, a_sum_sign=1):
    """Dirac matrix Gamma in ubar(p1) Gamma v(p2) for photon (k1, eps1) and graviton (k2, eps2_up).

    weights: multiplicative control factors for diagrams A, B, C, D (mutation controls).
    a_sum_sign: +1 gives p_in = -p2 in the derivative vertex of diagram A (correct);
                -1 is the mutation that flips it.
    """
    w = {"A": 1, "B": 1, "C": 1, "D": 1}
    w.update(weights or {})
    p1, p2, k1, k2 = kin["p1"], kin["p2"], kin["k1"], kin["k2"]
    eps2_low = _lower2(eps2_up)
    qa = _vsub(p1, k1)  # internal momentum, photon next to ubar(p1)
    qb = _vsub(p1, k2)  # internal momentum, graviton next to ubar(p1)
    sum_a = _vadd(qa, [-a_sum_sign * x for x in p2])  # diagram A: p_in + p_out, p_in = -p2
    sum_b = _vadd(qb, p1)  # diagram B: p_in + p_out, p_out = p1
    ga = _photon_vertex(eps1) * _propagator(qa) * _graviton_vertex(eps2_low, sum_a)
    gb = _graviton_vertex(eps2_low, sum_b) * _propagator(qb) * _photon_vertex(eps1)
    gc = _contact_vertex(eps2_low, eps1)
    gd = _s_channel(kin, eps1, eps2_low)
    return w["A"] * ga + w["B"] * gb + w["C"] * gc + w["D"] * gd


def squared(gam, kin):
    """T = Tr[(p1slash + m) Gamma (p2slash - m) Gammabar] = sum over spins |ubar Gamma v|^2."""
    p1, p2 = kin["p1"], kin["p2"]
    gbar = GAMMA[0] * gam.H * GAMMA[0]
    lhs = _slash(p1) + MASS * eye(4)
    rhs = _slash(p2) - MASS * eye(4)
    return sp.expand((lhs * gam * rhs * gbar).trace())


def ward_table(kin, weights=None, a_sum_sign=1):
    """Squared amplitudes for the Ward checks and the physical configuration at one point."""

    def trace_for(eps1, eps2):
        return squared(amplitude(kin, eps1, eps2, weights, a_sum_sign), kin)

    out = {
        "physical": trace_for(EPS1_PHYS, EPS2_PHYS),
        "photon_ward_physical_graviton": trace_for(kin["k1"], EPS2_PHYS),
        "photon_ward_pure_gauge_graviton": trace_for(kin["k1"], _pure_gauge(kin["k2"], XI["xi_a"])),
    }
    for name, xi in XI.items():
        out["graviton_ward_" + name] = trace_for(EPS1_PHYS, _pure_gauge(kin["k2"], xi))
    out["graviton_ward_xi_a_photon_e2"] = trace_for(EPS1_E2, _pure_gauge(kin["k2"], XI["xi_a"]))
    return out


def _check_kinematics(point, kin):
    p1, p2, k1, k2 = kin["p1"], kin["p2"], kin["k1"], kin["k2"]
    assert _dot(p1, p1) == MASS**2 and _dot(p2, p2) == MASS**2, point
    assert _dot(k1, k1) == 0 and _dot(k2, k2) == 0, point
    assert _vadd(p1, p2) == _vadd(k1, k2), point
    assert _dot(_vsub(p1, k1), _vsub(p1, k1)) - MASS**2 != 0, point
    assert _dot(_vsub(p1, k2), _vsub(p1, k2)) - MASS**2 != 0, point
    assert _dot(_vadd(k1, k2), _vadd(k1, k2)) != 0, point
    assert _dot(EPS1_PHYS, k1) == 0 and _dot(EPS1_PHYS, EPS1_PHYS) == -1, point
    assert _dot(EPS1_E2, k1) == 0 and _dot(EPS1_E2, EPS1_E2) == -1, point
    for name, xi in XI.items():
        assert _dot(xi, k2) == 0, (point, name)


def _exact(val):
    val = sp.expand(sp.sympify(val))
    return "0" if val == 0 else str(val)


def _contact_projection_zero(eps2_up, k1):
    """True if eps_{mu nu} k1^nu = 0 for every mu, i.e. the contact vertex drops out for this photon."""
    eps_low = _lower2(eps2_up)
    return all(sum(eps_low[mu][nu] * k1[nu] for nu in range(4)) == 0 for mu in range(4))


def _clifford_checks():
    anticomm_ok = True
    for m in range(4):
        for n in range(4):
            lhs = GAMMA[m] * GAMMA[n] + GAMMA[n] * GAMMA[m]
            rhs = 2 * (METRIC[m] if m == n else 0) * eye(4)
            anticomm_ok = anticomm_ok and lhs == rhs
    herm_ok = GAMMA[0].H == GAMMA[0] and all(GAMMA[i].H == -GAMMA[i] for i in (1, 2, 3))
    return {"anticommutator_is_2g": bool(anticomm_ok), "gamma0_hermitian_gammai_antihermitian": bool(herm_ok)}


def build_results():
    checks = []
    physical = []
    diagnostics = []
    mutations = []
    zero_all = True
    phys_ok = True
    tables = {}
    for point, kin in KINEMATICS.items():
        _check_kinematics(point, kin)
        table = ward_table(kin)
        tables[point] = table
        for key in WARD_KEYS:
            is_zero = bool(table[key] == 0)
            zero_all = zero_all and is_zero
            checks.append({"point": point, "check": key, "trace": _exact(table[key]), "zero": is_zero})
        phys = table["physical"]
        pos = bool(sp.im(phys) == 0 and sp.re(phys) > 0)
        phys_ok = phys_ok and pos
        physical.append({"point": point, "trace": _exact(phys), "real_and_positive": pos})
        no_d = ward_table(kin, weights={"D": 0})
        for key in ("graviton_ward_xi_a", "graviton_ward_xi_c"):
            diagnostics.append({
                "point": point,
                "check": key + "_without_D",
                "trace": _exact(no_d[key]),
                "nonzero": bool(no_d[key] != 0),
            })
    for mut in MUTATIONS:
        for point, kin in KINEMATICS.items():
            table = ward_table(kin, weights=mut["weights"], a_sum_sign=mut["a_sum_sign"])
            nonzero = [key for key in WARD_KEYS if table[key] != 0]
            mutations.append({
                "name": mut["name"],
                "point": point,
                "detected": bool(nonzero),
                "nonzero_checks": nonzero,
            })
    mut_ok = all(m["detected"] for m in mutations)
    verdict = "PASS" if (zero_all and phys_ok and mut_ok) else "FAIL"
    return {
        "schema": "wave25-A-unit2-ward/1",
        "gate": {"file": "unit2_design_gate.json", "gate_commit": GATE_COMMIT, "task": "U2-T2"},
        "conventions": {
            "representation": "Dirac",
            "metric": "diag(1,-1,-1,-1)",
            "couplings": "kappa = e = Q = 1",
            "mass_units": "m = 3 in the units of each kinematic point; no physical scale claimed",
            "arithmetic": "exact sympy rationals with Gaussian unit I",
        },
        "diagram_note": (
            "The gate's orders text lists fermion exchange and the contact vertex. Diagram D, the "
            "s-channel photon through the h-gamma-gamma vertex, is included here. The diagnostic "
            "rows *_without_D show the graviton identity fails without it."
        ),
        "kinematic_points": {
            point: {key: [str(x) for x in vec] for key, vec in kin.items()}
            for point, kin in KINEMATICS.items()
        },
        "polarisations": {
            "photon_physical_upper": [str(x) for x in EPS1_PHYS],
            "photon_second_transverse_upper": [str(x) for x in EPS1_E2],
            "graviton_physical_upper": [[str(x) for x in row] for row in EPS2_PHYS],
            "gauge_vectors_upper": {name: [str(x) for x in xi] for name, xi in XI.items()},
        },
        "clifford_checks": _clifford_checks(),
        "contact_projection_vanishes_for_physical_graviton": {
            point: _contact_projection_zero(EPS2_PHYS, kin["k1"]) for point, kin in KINEMATICS.items()
        },
        "photon_ward_note": (
            "The contact vertex is proportional to eps_{mu nu} k1^nu. For the physical graviton this "
            "vanishes (see contact_projection_vanishes_for_physical_graviton), so "
            "photon_ward_physical_graviton does not test diagram C. The pure-gauge-graviton photon row "
            "does test C, and the mutation flip_C is detected only there."
        ),
        "ward_checks": checks,
        "physical_squared": physical,
        "diagnostics": diagnostics,
        "mutations": mutations,
        "verdict": {"U2-T2": verdict},
        "not_claimable": [
            "any Im part beyond the fermion pair",
            "U2-T1 photon control, U2-T3 threshold and high-energy limits (not computed in this step)",
            "any positivity bound or matched Wilson box",
            "any LINK1-PASS",
            "any Lean certificate",
        ],
    }


def dumps_strict(obj):
    return json.dumps(obj, indent=2, sort_keys=True, ensure_ascii=True, allow_nan=False) + "\n"


def main():
    results = build_results()
    text = dumps_strict(results)
    data = text.encode("utf-8")
    with open(os.path.join(HERE, RESULTS_FILE), "w", encoding="utf-8") as fh:
        fh.write(text)
    rec = {
        "bytes": len(data),
        "file": RESULTS_FILE,
        "schema": "wave25-A-sha256/1",
        "sha256": hashlib.sha256(data).hexdigest(),
    }
    with open(os.path.join(HERE, SHA_FILE), "w", encoding="utf-8") as fh:
        fh.write(dumps_strict(rec))
    print("U2-T2 verdict:", results["verdict"]["U2-T2"])
    print("results bytes:", rec["bytes"], "sha256:", rec["sha256"])


if __name__ == "__main__":
    main()
