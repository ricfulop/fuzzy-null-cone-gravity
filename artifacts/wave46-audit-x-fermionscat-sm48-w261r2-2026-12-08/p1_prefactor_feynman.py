"""Probe 1, prefactor structure (W46-XFERMIONSCAT): tree-level graviton exchange with explicit spinors.

For every process whose external states couple to gravity through their stress tensors only (scalars,
photons, Weyl fermions), the tree amplitude is the sum over the allowed graviton-exchange diagrams of
T1_{mu nu} P^{mu nu rho sigma} T2_{rho sigma} / q^2, with P = (eta eta + eta eta - eta eta) / 2 and the
on-shell stress-tensor matrix elements built from explicit Dirac spinors and photon polarisation
vectors (Weyl representation, metric (+,-,-,-)). Identical fermions carry the Fermi sign between
diagrams. |M| is fitted to s^a |t|^b |u|^c over many angles and two energies; a residual at round-off
level shows the amplitude is that monomial. Channels with external gravitons (hh, h-gamma, h-psi,
hh -> gamma gamma, hh -> psi psibar) are fixed by little-group weight, mass dimension and the allowed
massless poles (the numerators are listed in COUNTING and evaluated with explicit spinors).

The W45 prefactors are read by replaying the audited evaluator in a child process (w45_child_replay.py):
P_ch = M_ch / f_grav on many kinematic points, fitted the same way.
Writes results/p1_prefactor_feynman.json.
"""
from __future__ import annotations

import json
import math
import subprocess
import sys
import tempfile
from pathlib import Path

import numpy as np

LANE = Path(__file__).resolve().parent
ROOT = LANE.parents[1]
GATE = json.loads((LANE / "design_gate.json").read_text(encoding="utf-8"))
W45 = ROOT / GATE["audited"]["lane_relpath"]

ETA = np.diag([1.0, -1.0, -1.0, -1.0])
S0 = np.eye(2, dtype=complex)
SX = np.array([[0, 1], [1, 0]], dtype=complex)
SY = np.array([[0, -1j], [1j, 0]], dtype=complex)
SZ = np.array([[1, 0], [0, -1]], dtype=complex)
Z2 = np.zeros((2, 2), dtype=complex)
GAMMA = [np.block([[Z2, S0], [S0, Z2]])] + [np.block([[Z2, s], [-s, Z2]]) for s in (SX, SY, SZ)]
G0 = GAMMA[0]


# ---------------------------------------------------------------------------
# kinematics and wave functions
# ---------------------------------------------------------------------------
def mom(E: float, th: float, ph: float) -> np.ndarray:
    return E * np.array([1.0, math.sin(th) * math.cos(ph), math.sin(th) * math.sin(ph), math.cos(th)])


def xi(th: float, ph: float, h: int) -> np.ndarray:
    """Two-component helicity eigenspinor along (th, ph); h = +1 or -1."""
    if h > 0:
        return np.array([math.cos(th / 2), np.exp(1j * ph) * math.sin(th / 2)])
    return np.array([-np.exp(-1j * ph) * math.sin(th / 2), math.cos(th / 2)])


def u_spinor(E: float, th: float, ph: float, h: int) -> np.ndarray:
    """Massless Dirac spinor of helicity h/2 (Weyl representation)."""
    x = math.sqrt(2 * E) * xi(th, ph, h)
    return np.concatenate((np.zeros(2), x)) if h > 0 else np.concatenate((x, np.zeros(2)))


def v_spinor(E: float, th: float, ph: float, h: int) -> np.ndarray:
    """Massless antifermion spinor of physical helicity h/2."""
    if h > 0:
        return np.concatenate((math.sqrt(2 * E) * xi(th, ph, -1), np.zeros(2)))
    return np.concatenate((np.zeros(2), -math.sqrt(2 * E) * xi(th, ph, +1)))


def bar(sp: np.ndarray) -> np.ndarray:
    return sp.conj() @ G0


def eps_vec(th: float, ph: float, h: int) -> np.ndarray:
    """Photon polarisation of helicity h along (th, ph): rotate (0, -h, -i, 0)/sqrt2 from the z axis."""
    e = np.array([0.0, -h, -1j, 0.0]) / math.sqrt(2.0)
    ry = np.array([[1, 0, 0, 0], [0, math.cos(th), 0, math.sin(th)], [0, 0, 1, 0], [0, -math.sin(th), 0, math.cos(th)]])
    rz = np.array([[1, 0, 0, 0], [0, math.cos(ph), -math.sin(ph), 0], [0, math.sin(ph), math.cos(ph), 0], [0, 0, 0, 1]])
    return rz @ ry @ e


def lower(v: np.ndarray) -> np.ndarray:
    return ETA @ v


def current(b: np.ndarray, a: np.ndarray) -> np.ndarray:
    """b-bar gamma^mu a (upper index)."""
    return np.array([b @ G @ a for G in GAMMA])


def t_fermion(J: np.ndarray, P: np.ndarray) -> np.ndarray:
    """T^{mu nu} = (J^mu P^nu + J^nu P^mu) / 4 (on-shell; upper indices)."""
    return 0.25 * (np.outer(J, P) + np.outer(P, J))


def f_tensor(k: np.ndarray, e: np.ndarray) -> np.ndarray:
    """F^{mu nu} = k^mu e^nu - k^nu e^mu (upper indices; the factors of i are common to all diagrams)."""
    return np.outer(k, e) - np.outer(e, k)


def t_photon(Fa: np.ndarray, Fb: np.ndarray) -> np.ndarray:
    """Bilinear Maxwell stress tensor F_a^{mu a} F_b{a}^{nu} + F_b^{mu a} F_a{a}^{nu} + eta^{mu nu} F_a.F_b / 2."""
    Fa_l = ETA @ Fa @ ETA
    term = Fa @ ETA @ Fb + Fb @ ETA @ Fa
    ff = np.sum(Fa_l * Fb)
    return term + 0.5 * ff * np.linalg.inv(ETA)


def t_scalar(pa: np.ndarray, pb: np.ndarray) -> np.ndarray:
    return np.outer(pa, pb) + np.outer(pb, pa) - np.linalg.inv(ETA) * (pa @ ETA @ pb)


def contract(T1: np.ndarray, T2: np.ndarray) -> complex:
    """T1_{mu nu} P^{mu nu rho sigma} T2_{rho sigma} with T's given with upper indices."""
    T1l = ETA @ T1 @ ETA
    tr1 = np.trace(ETA @ T1)
    tr2 = np.trace(ETA @ T2)
    return complex(np.sum(T1l * T2) - 0.5 * tr1 * tr2)


# ---------------------------------------------------------------------------
# processes: (p1, h1) + (p2, h2) -> (p3, h3) + (p4, h4), COM frame, p1 along +z
# ---------------------------------------------------------------------------
def kin(E: float, th: float, ph: float):
    p1 = mom(E, 0.0, 0.0)
    p2 = mom(E, math.pi, 0.0)
    p3 = mom(E, th, ph)
    p4 = mom(E, math.pi - th, ph + math.pi)
    s = (p1 + p2) @ ETA @ (p1 + p2)
    t = (p1 - p3) @ ETA @ (p1 - p3)
    u = (p1 - p4) @ ETA @ (p1 - p4)
    angs = {"1": (0.0, 0.0), "2": (math.pi, 0.0), "3": (th, ph), "4": (math.pi - th, ph + math.pi)}
    return p1, p2, p3, p4, s, t, u, angs


def amp(process: str, E: float, th: float, ph: float, hel: tuple, fermi: int = -1) -> tuple[complex, float, float, float]:
    p1, p2, p3, p4, s, t, u, A = kin(E, th, ph)

    def Fin(p, k, h):
        return f_tensor(p, eps_vec(*A[k], h))

    def Fout(p, k, h):
        return f_tensor(p, eps_vec(*A[k], h).conj())

    if process == "scalar_t":  # phi1 phi2 -> phi1 phi2, t-channel only
        M = contract(t_scalar(p1, p3), t_scalar(p2, p4)) / t
    elif process == "photon_fermion_t":  # gamma(p1,h1) psi(p2,h2) -> gamma(p3,h1) psi(p4,h2)
        h1, h2 = hel
        Tg = t_photon(Fin(p1, "1", h1), Fout(p3, "3", h1))
        J = current(bar(u_spinor(E, *A["4"], h2)), u_spinor(E, *A["2"], h2))
        M = contract(Tg, t_fermion(J, p2 + p4)) / t
    elif process == "photon_photon_to_fermion_pair_s":  # gamma(h1) gamma(h2) -> psi(p3,h3) psibar(p4,h4)
        h1, h2, h3, h4 = hel
        Tg = t_photon(Fin(p1, "1", h1), Fin(p2, "2", h2))
        J = current(bar(u_spinor(E, *A["3"], h3)), v_spinor(E, *A["4"], h4))
        M = contract(Tg, t_fermion(J, p3 - p4)) / s
    elif process == "fermion_fermion_distinct_t":  # psi(h1) chi(h2) -> psi(h1) chi(h2)
        h1, h2 = hel
        J1 = current(bar(u_spinor(E, *A["3"], h1)), u_spinor(E, *A["1"], h1))
        J2 = current(bar(u_spinor(E, *A["4"], h2)), u_spinor(E, *A["2"], h2))
        M = contract(t_fermion(J1, p1 + p3), t_fermion(J2, p2 + p4)) / t
    elif process == "fermion_fermion_identical":  # psi(h) psi(h) -> psi(h) psi(h): t and u with Fermi sign
        h = hel[0]
        J13 = current(bar(u_spinor(E, *A["3"], h)), u_spinor(E, *A["1"], h))
        J24 = current(bar(u_spinor(E, *A["4"], h)), u_spinor(E, *A["2"], h))
        J14 = current(bar(u_spinor(E, *A["4"], h)), u_spinor(E, *A["1"], h))
        J23 = current(bar(u_spinor(E, *A["3"], h)), u_spinor(E, *A["2"], h))
        Mt = contract(t_fermion(J13, p1 + p3), t_fermion(J24, p2 + p4)) / t
        Mu = contract(t_fermion(J14, p1 + p4), t_fermion(J23, p2 + p3)) / u
        M = Mt + fermi * Mu
    elif process == "fermion_antifermion":  # psi(p1,h1) psibar(p2,h2) -> psi(p3,h1) psibar(p4,h2): t and s
        h1, h2 = hel
        J13 = current(bar(u_spinor(E, *A["3"], h1)), u_spinor(E, *A["1"], h1))
        J42 = current(bar(v_spinor(E, *A["2"], h2)), v_spinor(E, *A["4"], h2))
        J21 = current(bar(v_spinor(E, *A["2"], h2)), u_spinor(E, *A["1"], h1))
        J34 = current(bar(u_spinor(E, *A["3"], h1)), v_spinor(E, *A["4"], h2))
        Mt = contract(t_fermion(J13, p1 + p3), t_fermion(J42, -(p2 + p4))) / t
        Ms = contract(t_fermion(J21, p1 - p2), t_fermion(J34, p3 - p4)) / s
        M = Mt + fermi * Ms
    elif process == "photon_photon_identical":  # gamma gamma -> gamma gamma: t, u and s diagrams
        h1, h2, h3, h4 = hel
        F1, F2 = Fin(p1, "1", h1), Fin(p2, "2", h2)
        F3, F4 = Fout(p3, "3", h3), Fout(p4, "4", h4)
        Mt = contract(t_photon(F1, F3), t_photon(F2, F4)) / t
        Mu = contract(t_photon(F1, F4), t_photon(F2, F3)) / u
        Ms = contract(t_photon(F1, F2), t_photon(F3, F4)) / s
        M = Mt + Mu + Ms
    else:
        raise ValueError(process)
    return M, s, t, u


def fit_monomial(rows: list[tuple[float, float, float, float]]) -> dict:
    """Least-squares fit of log|M| = c + a log s + b log|t| + d log|u|; returns exponents and residual."""
    X = np.array([[1.0, math.log(s), math.log(abs(t)), math.log(abs(u))] for s, t, u, _ in rows])
    y = np.array([math.log(m) for *_, m in rows])
    coef, *_ = np.linalg.lstsq(X, y, rcond=None)
    resid = float(np.max(np.abs(X @ coef - y)))
    exps = [float(c) for c in coef[1:]]
    rounded = [round(2 * e) / 2 for e in exps]
    return {"exponents_s_t_u": exps, "exponents_half_integer": rounded,
            "max_abs_dev_from_half_integer": max(abs(a - b) for a, b in zip(exps, rounded)),
            "max_log_residual": resid}


ANGLES = [0.31, 0.62, 0.95, 1.27, 1.58, 1.91, 2.23, 2.56, 2.84]
ENERGIES = [1.0, 1.7]
PHI = 0.37

A = abs
PROCESSES = [
    # (process, label, helicities, diagrams, kwargs, closed form for |M| up to a constant)
    ("scalar_t", "phi phi' -> phi phi' (control)", (), "t", {}, lambda s, t, u: s * A(u) / A(t)),
    ("photon_fermion_t", "gamma(+1) psi(+1/2): lambda = 1/2", (1, 1), "t", {},
     lambda s, t, u: s ** 1.5 * A(u) ** 0.5 / A(t)),
    ("photon_fermion_t", "gamma(+1) psi(-1/2): lambda = 3/2", (1, -1), "t", {},
     lambda s, t, u: s ** 0.5 * A(u) ** 1.5 / A(t)),
    ("photon_photon_to_fermion_pair_s", "gamma(+1) gamma(-1) -> psibar(+1/2) psi(-1/2), p3 = psibar", None, "s", {},
     lambda s, t, u: A(t) ** 0.5 * A(u) ** 1.5 / s),
    ("fermion_fermion_distinct_t", "psi(-1/2) chi(-1/2) -> same (distinct species)", (-1, -1), "t", {},
     lambda s, t, u: s * A(s - 3 * u) / A(t)),
    ("fermion_fermion_distinct_t", "psi(-1/2) chi(+1/2) -> same (distinct species)", (-1, 1), "t", {},
     lambda s, t, u: A(u) * A(3 * s - u) / A(t)),
    ("fermion_fermion_identical", "psi_L psi_L -> psi_L psi_L, Fermi sign -1", (-1,), "t+u", {"fermi": -1},
     lambda s, t, u: s * A(s * s - 1.5 * t * u) / A(t * u)),
    ("fermion_fermion_identical", "psi_L psi_L -> psi_L psi_L, wrong sign +1 (diagnostic)", (-1,), "t+u", {"fermi": +1},
     None),
    ("fermion_antifermion", "psi_L(-1/2) psibar(+1/2) -> same, Fermi sign -1", (-1, 1), "t+s", {"fermi": -1},
     lambda s, t, u: A(u) * A(u * u - 1.5 * s * t) / A(s * t)),
    ("photon_photon_identical", "gamma(+1) gamma(+1) -> gamma(+1) gamma(+1)", (1, 1, 1, 1), "t+u+s", {},
     lambda s, t, u: s ** 3 / A(t * u)),
    ("photon_photon_identical", "gamma(+1) gamma(-1) -> gamma(+1) gamma(-1)", (1, -1, 1, -1), "t+u+s", {},
     lambda s, t, u: A(u) ** 3 / A(s * t)),
]


def spread(vals: list[float]) -> float:
    return float(max(vals) / min(vals) - 1.0)


def run_feynman() -> dict:
    out = {}
    for proc, label, hel, diagrams, kw, form in PROCESSES:
        rows = []
        for E in ENERGIES:
            for th in ANGLES:
                if proc == "photon_photon_to_fermion_pair_s":
                    # final-state order of the W45 block: p3 = psibar(+1/2), p4 = psi(-1/2); the amplitude for
                    # psi(p3') psibar(p4') with p3' = p4, p4' = p3 is evaluated at the mirrored angle
                    M, s, t, u = amp(proc, E, math.pi - th, PHI + math.pi, (1, -1, -1, 1))
                    t, u = u, t
                else:
                    M, s, t, u = amp(proc, E, th, PHI, hel, **kw)
                rows.append((s, t, u, abs(M)))
        fit = fit_monomial(rows)
        rec = {"diagrams": diagrams, "monomial_fit": fit,
               "is_monomial": bool(fit["max_log_residual"] < 1e-10 and fit["max_abs_dev_from_half_integer"] < 1e-10)}
        if rec["is_monomial"]:
            e = fit["exponents_half_integer"]
            rec["times_stu_exponents"] = [e[0] + 1, e[1] + 1, e[2] + 1]
        if form is not None:
            rec["closed_form_ratio_spread"] = spread([m / form(s, t, u) for s, t, u, m in rows])
        out[label] = rec
    # crossing: psi psibar -> psi psibar equals the identical-fermion function with (s, t, u) -> (u, s, t)
    f_id = PROCESSES[6][5]
    rows = []
    for E in ENERGIES:
        for th in ANGLES:
            M, s, t, u = amp("fermion_antifermion", E, th, PHI, (-1, 1), fermi=-1)
            rows.append(abs(M) / f_id(u, s, t))
    out["crossing_identical_to_fermion_antifermion_ratio_spread"] = spread(rows)
    return out


# ---------------------------------------------------------------------------
# little-group counting for channels with external gravitons (all-incoming helicities)
# ---------------------------------------------------------------------------
COUNTING = {
    # channel: (all-incoming helicities (1,2,3,4), numerator in brackets, allowed poles, |N| exponents (s,|t|,|u|))
    "hh_pp": ((2, 2, -2, -2), "[12]^4 <34>^4 / (s t u)", "t, u", (4, 0, 0)),
    "hh_pm": ((2, -2, -2, 2), "[14]^4 <23>^4 / (s t u)", "s, t", (0, 0, 4)),
    "hg_pp": ((2, 1, -2, -1), "<3|2|1]^2 <34>^2 [12]^2 / (s t u)", "s, t, u", (3, 0, 1)),
    "hg_pm": ((2, -1, -2, 1), "<3|4|1]^2 <32>^2 [14]^2 / (s t u)", "s, t, u", (1, 0, 3)),
    "hpsi_32": ((2, 0.5, -2, -0.5), "<3|2|1]^3 <34> [12] / (s t u)", "s (fermion), t, u (fermion)", (2.5, 0, 1.5)),
    "hpsi_52": ((2, -0.5, -2, 0.5), "<3|4|1]^3 <32> [14] / (s t u)", "s (fermion), t, u (fermion)", (1.5, 0, 2.5)),
    "gpsi_12": ((1, 0.5, -1, -0.5), "<3|2|1] <34> [12] / t", "t only", (2.5, 0, 1.5)),
    "gpsi_32": ((1, -0.5, -1, 0.5), "<3|4|1] <32> [14] / t", "t only", (1.5, 0, 2.5)),
    "hh_to_gg_pm": ((2, -2, -1, 1), "<2|3|1]^2 <23>^2 [14]^2 / (s t u)", "s, t, u", (0, 1, 3)),
    "hh_to_psi_pm": ((2, -2, -0.5, 0.5), "<2|3|1]^3 <23> [14] / (s t u)", "s, t (fermion), u (fermion)", (0, 1.5, 2.5)),
    "gg_to_psi_pm": ((1, -1, -0.5, 0.5), "<2|3|1] <23> [14] / s", "s only", (0, 1.5, 2.5)),
}
ALLOWED_POLES = {
    "hh_pp": "stu", "hh_pm": "stu", "gg_pp": "stu", "gg_pm": "stu", "psipsi_pp": "stu", "psipsi_pm": "stu",
    "hg_pp": "stu", "hg_pm": "stu", "hpsi_32": "stu", "hpsi_52": "stu", "gpsi_12": "t", "gpsi_32": "t",
    "hh_to_gg_pm": "stu", "hh_to_psi_pm": "stu", "gg_to_psi_pm": "s",
}


def spinors(p: np.ndarray):
    """lambda, lambda-tilde for a real massless momentum (incoming if E > 0; for E < 0 use -p and factors of i)."""
    sign = 1.0 if p[0] > 0 else -1.0
    q = sign * p
    if q[0] + q[3] > 0.5 * q[0]:
        a = math.sqrt(q[0] + q[3])
        lam = np.array([a, (q[1] + 1j * q[2]) / a])
    else:  # equivalent form (differs by a phase) that is regular along -z
        b = math.sqrt(q[0] - q[3])
        lam = np.array([(q[1] - 1j * q[2]) / b, b])
    lt = lam.conj()
    if sign < 0:
        lam, lt = 1j * lam, 1j * lt
    return lam, lt


def angle(a, b):
    return a[0][0] * b[0][1] - a[0][1] * b[0][0]


def square(a, b):
    return -(a[1][0] * b[1][1] - a[1][1] * b[1][0])


def numerator(ch: str, sp: list) -> complex:
    S = lambda i, j: square(sp[i], sp[j])  # noqa: E731
    Ang = lambda i, j: angle(sp[i], sp[j])  # noqa: E731
    sand = lambda i, k, j: Ang(i, k) * S(k, j)  # noqa: E731  <i|k|j]
    if ch == "hh_pp":
        return S(0, 1) ** 4 * Ang(2, 3) ** 4
    if ch == "hh_pm":
        return S(0, 3) ** 4 * Ang(1, 2) ** 4
    if ch == "hg_pp":
        return sand(2, 1, 0) ** 2 * Ang(2, 3) ** 2 * S(0, 1) ** 2
    if ch == "hg_pm":
        return sand(2, 3, 0) ** 2 * Ang(2, 1) ** 2 * S(0, 3) ** 2
    if ch == "hpsi_32":
        return sand(2, 1, 0) ** 3 * Ang(2, 3) * S(0, 1)
    if ch == "hpsi_52":
        return sand(2, 3, 0) ** 3 * Ang(2, 1) * S(0, 3)
    if ch == "gpsi_12":
        return sand(2, 1, 0) * Ang(2, 3) * S(0, 1)
    if ch == "gpsi_32":
        return sand(2, 3, 0) * Ang(2, 1) * S(0, 3)
    if ch == "hh_to_gg_pm":
        return sand(1, 2, 0) ** 2 * Ang(1, 2) ** 2 * S(0, 3) ** 2
    if ch == "hh_to_psi_pm":
        return sand(1, 2, 0) ** 3 * Ang(1, 2) * S(0, 3)
    if ch == "gg_to_psi_pm":
        return sand(1, 2, 0) * Ang(1, 2) * S(0, 3)
    raise ValueError(ch)


def little_group_weights(ch: str, sp: list) -> list[float]:
    """Measured helicity of each leg: N(t lambda_i, lambda-tilde_i / t) = t^(-2 h_i) N."""
    base = numerator(ch, sp)
    out = []
    for i in range(4):
        c = 1.3
        sp2 = [(l.copy(), lt.copy()) for l, lt in sp]
        sp2[i] = (c * sp[i][0], sp[i][1] / c)
        r = numerator(ch, sp2) / base
        out.append(round(-math.log(abs(r)) / (2 * math.log(c)) * 2) / 2)
    return out


def run_counting() -> dict:
    out = {}
    for ch, (hels, form, poles, exps) in COUNTING.items():
        rows = []
        weights = None
        for E in ENERGIES:
            for th in ANGLES:
                p1, p2, p3, p4, s, t, u, _ = kin(E, th, PHI)
                sp = [spinors(p1), spinors(p2), spinors(-p3), spinors(-p4)]
                N = numerator(ch, sp)
                rows.append((s, t, u, abs(N)))
                if weights is None:
                    weights = little_group_weights(ch, sp)
        fit = fit_monomial(rows)
        # prefactor P = |M| s |t| |u| = |N| times every Mandelstam variable absent from the denominator of the form
        denom = form.split("/")[-1]
        pref = [e + (0 if v in denom else 1) for e, v in zip(fit["exponents_half_integer"], "stu")]
        out[ch] = {"all_incoming_helicities": list(hels), "numerator": form, "allowed_poles": poles,
                   "measured_helicity_weights": weights, "weights_match": weights == [float(h) for h in hels],
                   "N_exponents_s_t_u": fit["exponents_half_integer"],
                   "prefactor_exponents_from_N": pref, "expected_prefactor_exponents": list(exps),
                   "prefactor_matches_expected": pref == [float(x) for x in exps],
                   "max_log_residual": fit["max_log_residual"]}
    return out


# ---------------------------------------------------------------------------
# W45 prefactors from the audited evaluator (child process), fitted the same way
# ---------------------------------------------------------------------------
def w45_prefactors() -> dict:
    m_lam = 3290000000000000 / 2435360000000000000
    m2 = m_lam * m_lam
    mu2 = (1e-6 * m_lam) ** 2
    zs = [math.cos(a) for a in ANGLES]
    ops = []
    alphas = [1.5, 5.5]
    for al in alphas:
        for mech in ("mech_b_sm48_pole_free", "mech_c_sm48_hybrid"):
            ops.append({"op": "amps", "s": al * m2, "z": zs, "m2": m2, "mu2": mu2, "mech": mech, "ir_shift": False})
    with tempfile.TemporaryDirectory() as td:
        req = Path(td) / "req.json"
        res = Path(td) / "res.json"
        req.write_text(json.dumps(ops, allow_nan=False), encoding="utf-8")
        r = subprocess.run([sys.executable, "-I", "-B", str(LANE / "w45_child_replay.py"), str(W45), str(req), str(res)],
                           capture_output=True, text=True, check=False)
        if r.returncode != 0:
            raise RuntimeError(r.stderr[-400:])
        resp = json.loads(res.read_text(encoding="utf-8"))
    chans = ["hh_pp", "hh_pm", "gg_pp", "gg_pm", "psipsi_pp", "psipsi_pm", "hg_pp", "hg_pm", "hpsi_32", "hpsi_52",
             "gpsi_12", "gpsi_32", "hh_to_gg_pm", "hh_to_psi_pm", "gg_to_psi_pm"]
    out = {}
    for mech_i, mech in enumerate(("mech_b_sm48_pole_free", "mech_c_sm48_hybrid")):
        rec = {}
        for ch in chans:
            rows = []
            for a_i, al in enumerate(alphas):
                vals = resp[2 * a_i + mech_i]["values"]
                for j, z in enumerate(zs):
                    s = al * m2
                    t = -0.5 * s * (1 - z)
                    u = -0.5 * s * (1 + z)
                    M = complex(*vals[ch][j])
                    fg = complex(*vals["f_grav"][j])
                    if ch in ("gg_pp", "gg_pm", "psipsi_pp", "psipsi_pm"):
                        # remove the contact terms W45 adds (s^2 f_eh, u^2 f_eh, s^2 f_4psi, u^2 f_4psi)
                        key = "f_eh" if ch.startswith("gg") else "f_4psi"
                        lead = s if ch.endswith("pp") else u
                        M = M - lead ** 2 * complex(*vals[key][j])
                    if ch in ("hg_pp", "hg_pm"):
                        fg = complex(*vals["f_hg_pp" if ch == "hg_pp" else "f_hg_pm"][j])
                    rows.append((s, t, u, abs(M / fg)))
            fit = fit_monomial(rows)
            rec[ch] = {"exponents_s_t_u": fit["exponents_half_integer"], "max_log_residual": fit["max_log_residual"],
                       "rows": rows}
        out[mech] = rec
    return out


AUDIT_EXP = {**{ch: v[3] for ch, v in COUNTING.items()}, "gg_pp": (4, 0, 0), "gg_pm": (0, 0, 4)}
AUDIT_SOURCE = {ch: "little-group counting" for ch in COUNTING}
AUDIT_SOURCE.update({"gg_pp": "stress tensor", "gg_pm": "stress tensor", "psipsi_pp": "stress tensor",
                     "psipsi_pm": "stress tensor", "gpsi_12": "stress tensor and counting",
                     "gpsi_32": "stress tensor and counting", "gg_to_psi_pm": "stress tensor and counting"})


def audit_prefactor(ch: str, s: float, t: float, u: float) -> float:
    """|M| s |t| |u| of the minimal-coupling tree amplitude, up to a constant."""
    if ch == "psipsi_pp":
        return s * s * abs(s * s - 1.5 * t * u)
    if ch == "psipsi_pm":
        return u * u * abs(u * u - 1.5 * s * t)
    a, b, c = AUDIT_EXP[ch]
    return s ** a * abs(t) ** b * abs(u) ** c


def crossing_pairs(pref: dict) -> dict:
    pairs = [("hpsi_32", "hpsi_52"), ("gpsi_12", "gpsi_32")]
    out = {}
    for a, b in pairs:
        ea, eb = pref[a], pref[b]
        crossed = [ea[2], ea[1], ea[0]]
        # spread at the audit points of |P_a(u,t,s)| / |P_b(s,t,u)| (0 for an exact crossing pair)
        vals = []
        for E in ENERGIES:
            for th in ANGLES:
                s = 4 * E * E
                t = -2 * E * E * (1 - math.cos(th))
                u = -2 * E * E * (1 + math.cos(th))
                pa = abs(u) ** ea[0] * abs(t) ** ea[1] * s ** ea[2]
                pb = s ** eb[0] * abs(t) ** eb[1] * abs(u) ** eb[2]
                vals.append(pa / pb)
        mism = spread(vals)
        out[f"{a}<->{b}"] = {"crossed_exponents_of_first": crossed, "second": eb, "exact_pair": crossed == list(eb),
                             "max_rel_mismatch_at_audit_points": mism}
    return out


def singular_without_exchange(pref: dict) -> dict:
    out = {}
    for ch, e in pref.items():
        m = [e[0] - 1, e[1] - 1, e[2] - 1]  # |M| exponents after f = 1 / (s t u)
        allowed = ALLOWED_POLES[ch]
        bad = [v for v, x in zip("stu", m) if x < 0 and v not in allowed]
        out[ch] = {"amplitude_exponents_s_t_u": m, "allowed_poles": allowed, "singular_without_exchange": bad}
    return out


def main(argv: list[str] | None = None) -> int:
    args = sys.argv[1:] if argv is None else argv
    out_path = Path(args[args.index("--out") + 1]) if "--out" in args else LANE / "results" / "p1_prefactor_feynman.json"
    feyn = run_feynman()
    count = run_counting()
    w45 = w45_prefactors()
    lane = {ch: v["exponents_s_t_u"] for ch, v in w45["mech_b_sm48_pole_free"].items()}
    lane_c = {ch: v["exponents_s_t_u"] for ch, v in w45["mech_c_sm48_hybrid"].items()}
    comparison = {}
    for ch in lane:
        ratios = []
        for mech in w45:
            for s, t, u, p in w45[mech][ch]["rows"]:
                ratios.append(p / audit_prefactor(ch, s, t, u))
        comparison[ch] = {"w45_exponents_s_t_u": lane[ch],
                          "audit_structure": ("s^2 |s^2 - (3/2) t u|" if ch == "psipsi_pp" else
                                              "u^2 |u^2 - (3/2) s t|" if ch == "psipsi_pm" else list(AUDIT_EXP[ch])),
                          "audit_source": AUDIT_SOURCE[ch], "ratio_spread": spread(ratios)}
    for mech in w45:
        for ch in w45[mech]:
            w45[mech][ch].pop("rows")
    stress_vs_count = {
        "gpsi_12": feyn["gamma(+1) psi(+1/2): lambda = 1/2"].get("times_stu_exponents") == list(AUDIT_EXP["gpsi_12"]),
        "gpsi_32": feyn["gamma(+1) psi(-1/2): lambda = 3/2"].get("times_stu_exponents") == list(AUDIT_EXP["gpsi_32"]),
        "gg_to_psi_pm": feyn["gamma(+1) gamma(-1) -> psibar(+1/2) psi(-1/2), p3 = psibar"].get("times_stu_exponents")
        == list(AUDIT_EXP["gg_to_psi_pm"]),
    }
    repaired = {**lane, "gpsi_12": list(AUDIT_EXP["gpsi_12"]), "gpsi_32": list(AUDIT_EXP["gpsi_32"]),
                "gg_to_psi_pm": list(AUDIT_EXP["gg_to_psi_pm"])}
    doc = {
        "schema_version": "w46_xfermionscat_p1_prefactor_v1",
        "audited_commit": GATE["audited"]["final_commit"],
        "stress_tensor_amplitudes": feyn,
        "little_group_counting": count,
        "little_group_counting_all_consistent": all(v["weights_match"] and v["prefactor_matches_expected"]
                                                    for v in count.values()),
        "stress_tensor_agrees_with_counting": stress_vs_count,
        "w45_implemented_prefactor_exponents": w45,
        "w45_mech_b_equals_mech_c": lane == lane_c,
        "comparison": comparison,
        "crossing_pairs_w45": crossing_pairs(lane),
        "crossing_pairs_repaired": crossing_pairs(repaired),
        "singular_without_exchange_w45": singular_without_exchange(lane),
        "singular_without_exchange_repaired": singular_without_exchange(repaired),
        "mismatched_channels": sorted(ch for ch, v in comparison.items() if v["ratio_spread"] > 1e-12),
        "repair_used_in_F2": {ch: list(AUDIT_EXP[ch]) for ch in ("gpsi_12", "gpsi_32", "gg_to_psi_pm")},
        "repair_sign_gg_to_psi_pm": -1,
        "repair_sign_rule": ("the fits above measure |M| only, so they do not fix the relative sign of the gamma-gamma -> "
                             "psi-psibar off-diagonal; the repair takes the sign for which the exactly rank-1 leading "
                             "UV level residue is g g^T (three-cycle product >= 0), as a unitary completion requires; "
                             "p1_exact_levels.py records the other sign as the diagnostic variant repaired_naive_sign"),
    }
    doc["fermion_crossing_prefactor_trigger"] = bool(
        any(not v["exact_pair"] for v in doc["crossing_pairs_w45"].values())
        or doc["mismatched_channels"]
        or any(v["singular_without_exchange"] for v in doc["singular_without_exchange_w45"].values()))
    out_path.parent.mkdir(parents=True, exist_ok=True)
    out_path.write_text(
        json.dumps(doc, indent=1, sort_keys=True, allow_nan=False) + "\n", encoding="utf-8")
    print(json.dumps({"mismatched": doc["mismatched_channels"], "trigger": doc["fermion_crossing_prefactor_trigger"],
                      "stress_vs_count": stress_vs_count}, indent=1))
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
