#!/usr/bin/env python3
"""Wave 25 Lane A, Unit 2, U2-T2b: trace completion of the h gamma -> f fbar amplitude.

The U2-T2 port (unit2_hgamma_port.py) keeps the traceless part of each vertex. This module adds
the eta_{mu nu} trace terms, which multiply tr(eps) = eta^{mu nu} eps_{mu nu}. They vanish for
traceless graviton modes, so every TT result of U2-T2 and U2-T3 is unchanged. They matter for
gauge modes with xi.k2 != 0, which the port does not test. The port's own files are not edited.

Feynman rules, with signature (+,-,-,-), g = eta + h, and the port's kappa and i conventions:
  The fermion and photon couplings give L_1 = -(1/2) h_{mu nu} T^{mu nu} with
    T_D^{mu nu}  = (i/4) psibar (gamma^mu d^nu + gamma^nu d^mu) psi - eta^{mu nu} L_D,
    T_EM^{mu nu} = F^{mu a} F^{nu}_a - (1/4) eta^{mu nu} F^2   (traceless identically),
  and the photon contact term comes from sqrt(g) e^mu_a A_mu. The completed vertices are
    V_F(eps; q, m) = (-i kappa/4) [eps_{mu nu} gamma^mu q^nu - tr(eps) (qslash - 2 m)]
    V_C(eps; e1)   = ( i kappa/2) [eps_{mu nu} gamma^mu e1^nu - tr(eps) e1slash]
    V_G(eps; Fa,Fb)= ( i kappa/2) [eps_{mu a}(Fa^{mu n} Fb^{a}_n + Fb^{mu n} Fa^{a}_n)
                                   - (1/2) tr(eps) (Fa.Fb)]
The first terms are the port's. The second terms are the trace terms. T_EM is traceless, so the
completed hgg vertex annihilates eps = eta. The port's hgg bracket does not, which the tests check.
The coefficients (cF, cC, cG) multiply the three trace terms. The completed amplitude uses (1, 1, 1).
Scope and fit. The photon Ward identity (e1 -> k1) does not test cG: there F(k1, e1) = 0, so the
s-channel vanishes for every cG. It detects only the fermion-minus-contact difference d, so it fixes
d = 0. On graviton configurations e1.P = 0 is a Lorentz invariant, so the graviton identity alone
gives only 2d + cG = 1. With d = 0 that fixes cG = 1. The fit therefore uses both sets of
configurations. The fit's d-column assumes rc = -rf on shell, and the cancellation metric checks it.

Run tests from this folder:  python3 -I -B -m pytest -p no:cacheprovider -W error -q test_unit2_trace_completion.py
Write the results record:    python3 -I -B unit2_trace_completion.py --write
"""
import hashlib
import json
import os
import sys

HERE = os.path.dirname(os.path.abspath(__file__))
if HERE not in sys.path:  # the script may run under python3 -I, which omits the script folder
    sys.path.insert(0, HERE)

import mpmath as mp  # noqa: E402
import unit2_hgamma_port as hp  # noqa: E402
from unit2_photon_control import GAMMA, I4, METRIC, dot, slash  # noqa: E402

mp.mp.dps = 50
I = mp.mpc(0, 1)
RESULTS = os.path.join(HERE, "unit2_trace_completion_results.json")

# Reference k2 of both U2-T2 points. The test file checks it against unit2_hgamma_port.
K2_REF = (5, 0, 0, -5)
# Six gauge modes with xi.k2 != 0 at both kinematic points: xi.k2 = dot(xi, K2_REF) = 5 xi0 + 5 xi3.
XI_NONTRANSVERSE = [
    [1, 0, 0, 0],
    [0, 0, 0, 1],
    [1, 1, 0, 0],
    [1, 2, 3, 0],
    [0, 1, 1, 1],
    [3, -1, 2, 1],
]


def _mp_list(v):
    return [mp.mpf(x) for x in v]


def trace_low(eps_low):
    """tr(eps) = eta^{mu nu} eps_{mu nu} for a lower-index tensor."""
    return sum(METRIC[m] * eps_low[m][m] for m in range(4))


def fa_dot_fb(fa, fb):
    """Full contraction F_a^{mu nu} F_b,{mu nu} of two upper-index field strengths."""
    return sum(fa[m][n] * fb[m][n] * METRIC[m] * METRIC[n] for m in range(4) for n in range(4))


def graviton_vertex(eps_low, q, m, kappa=1, c=1):
    """Fermion-graviton vertex with trace term weight c (c = 0 gives the port's vertex)."""
    base = hp.graviton_vertex(eps_low, q, kappa)
    trace_term = (-I * kappa / 4) * (-c * trace_low(eps_low)) * (slash(q) - 2 * m * I4)
    return base + trace_term


def contact_vertex(eps_low, e1, kappa=1, c=1):
    """Photon-fermion-graviton contact vertex with trace term weight c."""
    base = hp.contact_vertex(eps_low, e1, kappa)
    trace_term = (I * kappa / 2) * (-c * trace_low(eps_low)) * slash(e1)
    return base + trace_term


def hgg_vertex(eps_low, fa, fb, kappa=1, c=1):
    """Scalar h-gamma-gamma vertex with trace term weight c (the port's bracket plus the trace part)."""
    base = hp.hgg_vertex(eps_low, fa, fb, kappa)
    return base + (I * kappa / 2) * (-c * mp.mpf(1) / 2) * trace_low(eps_low) * fa_dot_fb(fa, fb)


def s_channel(k1, k2, e1, eps_low, kappa=1, c=1):
    """Diagram D with the trace-completed hgg vertex. Same contraction as hp.s_channel."""
    p_tot = hp.vadd(k1, k2)
    fa = hp.field_strength(k1, e1)
    total = mp.zeros(4, 4)
    for lam in range(4):
        e_b = [mp.mpf(1) if i == lam else mp.mpf(0) for i in range(4)]
        fb = hp.field_strength(hp.neg(p_tot), e_b)
        total += GAMMA[lam] * hgg_vertex(eps_low, fa, fb, kappa, c)
    return (-I) * (-I / dot(p_tot, p_tot)) * total


def amplitude(kin, e1, eps2_up, m, kappa=1, coeffs=(1, 1, 1), weights=(1, 1, 1, 1)):
    """Dirac matrix Gamma in ubar(p1) Gamma v(p2), with trace terms weighted by coeffs = (cF, cC, cG).

    weights multiplies the four diagrams as in the port (1 = the completed amplitude).
    """
    cf, cc, cg = coeffs
    wa, wb, wc, wd = weights
    p1, p2, k1, k2 = kin["p1"], kin["p2"], kin["k1"], kin["k2"]
    eps2_low = hp.lower2(eps2_up)
    qa = hp.vsub(p1, k1)  # internal momentum, photon next to ubar(p1)
    qb = hp.vsub(p1, k2)  # internal momentum, graviton next to ubar(p1)
    sum_a = hp.vadd(qa, hp.neg(p2))  # graviton vertex next to v(p2): p_in = -p2, p_out = qa
    sum_b = hp.vadd(qb, p1)  # graviton vertex next to ubar(p1): p_in = qb, p_out = p1
    ga = hp.photon_vertex(e1) * hp.propagator(qa, m) * graviton_vertex(eps2_low, sum_a, m, kappa, cf)
    gb = graviton_vertex(eps2_low, sum_b, m, kappa, cf) * hp.propagator(qb, m) * hp.photon_vertex(e1)
    gc = contact_vertex(eps2_low, e1, kappa, cc)
    gd = s_channel(k1, k2, e1, eps2_low, kappa, cg)
    return wa * ga + wb * gb + wc * gc + wd * gd


def ward_residual(gam, kin, m):
    """P1 Gamma P2 with P1 = p1slash + m and P2 = p2slash - m. Zero for every on-shell spinor pair."""
    return (slash(kin["p1"]) + m * I4) * gam * (slash(kin["p2"]) - m * I4)


def max_abs(matrix):
    return max(abs(matrix[i, j]) for i in range(4) for j in range(4))


def points():
    """The two exact on-shell points of U2-T2 (unit2_ward_exact.py at 9aa3812), as (kin, mass)."""
    return hp.u2t2_points()


# Both U2-T2 points are in the CM frame, where P = k1 + k2 = (sqrt(s), 0, 0, 0) and e1.P = 0 for a
# transverse photon. e1.P is a Lorentz scalar, so the boosts below keep e1.P = 0 for every graviton
# configuration. They test covariance of the Ward identities only; they do not separate the trace
# structures. The photon configurations (e1 = k1, e1.P = k1.k2 = s/2 != 0) fix cF - cC.
BOOSTS = [
    [mp.mpf("0.3"), mp.mpf("0.1"), mp.mpf("-0.2")],
    [mp.mpf("-0.4"), mp.mpf("0.25"), mp.mpf("0.1")],
]
IDENTITY = [[mp.mpf(1) if a == b else mp.mpf(0) for b in range(4)] for a in range(4)]


def boost_matrix(v):
    """Lorentz boost with velocity v (3 components), acting on upper-index vectors."""
    v2 = sum(x * x for x in v)
    g = 1 / mp.sqrt(1 - v2)
    lam = [[mp.mpf(0)] * 4 for _ in range(4)]
    lam[0][0] = g
    for i in range(3):
        lam[0][i + 1] = g * v[i]
        lam[i + 1][0] = g * v[i]
        for j in range(3):
            lam[i + 1][j + 1] = (mp.mpf(1) if i == j else mp.mpf(0)) + (g - 1) * v[i] * v[j] / v2
    return lam


def boost_vec(lam, a):
    return [sum(lam[i][j] * a[j] for j in range(4)) for i in range(4)]


def boost_tensor(lam, t):
    return [[sum(lam[a][c] * lam[b][d] * t[c][d] for c in range(4) for d in range(4))
             for b in range(4)] for a in range(4)]


def frames():
    """(kin, mass, Lambda) for both points in the CM frame and in each boost."""
    out = []
    for kin, m in points().values():
        out.append((kin, m, IDENTITY))
        for v in BOOSTS:
            lam = boost_matrix(v)
            kin_b = {key: boost_vec(lam, kin[key]) for key in ("p1", "p2", "k1", "k2")}
            out.append((kin_b, m, lam))
    return out


def photon_pols():
    return {"EX": _mp_list(hp.EX), "EY": _mp_list(hp.EY)}


def trace_columns(kin, e1, eps_up, m):
    """On-shell residual contributions P1 dGamma P2 of each trace term, and the truncated residual r0."""
    r0 = ward_residual(amplitude(kin, e1, eps_up, m, coeffs=(0, 0, 0)), kin, m)
    rf = ward_residual(amplitude(kin, e1, eps_up, m, coeffs=(1, 0, 0)), kin, m) - r0
    rc = ward_residual(amplitude(kin, e1, eps_up, m, coeffs=(0, 1, 0)), kin, m) - r0
    rg = ward_residual(amplitude(kin, e1, eps_up, m, coeffs=(0, 0, 1)), kin, m) - r0
    return r0, rf, rc, rg


def solve_coefficients(configs):
    """Fit the on-shell Ward residual r0 + cF rf + cC rc + cG rg = 0 over configs.

    On shell rc = -rf (checked by the helper), so the residual depends on the fermion and contact
    coefficients only through d = cF - cC. The fit is in (d, cG) with columns rf and rg. Pass
    graviton_ward_configs() + photon_ward_configs(). Graviton configs alone have rf = 2 rg, because
    e1.P = 0 there, and then only 2d + cG = 1 is fixed. Photon configs alone leave cG undetermined.
    The helper refuses (ValueError) an empty input, an input where max |rf + rc| exceeds 10^(-dps/2),
    a singular system, and one with cond(A^T A) > 10^(dps/2). The last keeps at least half the
    working digits, rather than returning a roundoff-selected answer.
    Returns ((d, cG), residual norm, cond(A^T A)), with cond = lambda_max / lambda_min.
    """
    if not configs:
        raise ValueError("fit refused: no configurations")
    rows, rhs = [], []
    worst_onshell = mp.mpf(0)
    for kin, e1, eps_up, m in configs:
        r0, rf, rc, rg = trace_columns(kin, e1, eps_up, m)
        worst_onshell = max(worst_onshell, max_abs(rf + rc))
        for i in range(4):
            for j in range(4):
                for part in (mp.re, mp.im):
                    rows.append([part(rf[i, j]), part(rg[i, j])])
                    rhs.append(-part(r0[i, j]))
    onshell_tol = mp.mpf(10) ** (-(mp.mp.dps // 2))
    if worst_onshell > onshell_tol:
        raise ValueError(
            "fit refused: on-shell rc = -rf fails, max |rf + rc| = %s exceeds 10^(-dps/2) = %s"
            % (mp.nstr(worst_onshell, 6), mp.nstr(onshell_tol, 6))
        )
    A = mp.matrix(rows)
    b = mp.matrix(rhs)
    AtA = A.T * A
    eig = mp.eigsy(AtA, eigvals_only=True)
    vals = sorted(abs(eig[i]) for i in range(2))
    limit = mp.mpf(10) ** (mp.mp.dps // 2)
    if vals[0] == 0 or vals[1] > limit * vals[0]:
        shown = "inf" if vals[0] == 0 else mp.nstr(vals[1] / vals[0], 6)
        raise ValueError(
            "fit refused: cond(A^T A) = %s exceeds 10^(dps/2) = %s; pass graviton_ward_configs() "
            "+ photon_ward_configs()" % (shown, mp.nstr(limit, 6))
        )
    x = mp.lu_solve(AtA, A.T * b)
    residual = mp.norm(A * x - b)
    return [x[0], x[1]], residual, vals[1] / vals[0]


def fermion_contact_cancellation(configs):
    """Max over configs of |P1 (dGamma_F + dGamma_C) P2| and of |P1 dGamma_F P2|."""
    worst_sum = mp.mpf(0)
    worst_single = mp.mpf(0)
    for kin, e1, eps_up, m in configs:
        _, rf, rc, _ = trace_columns(kin, e1, eps_up, m)
        worst_sum = max(worst_sum, max_abs(rf + rc))
        worst_single = max(worst_single, max_abs(rf))
    return worst_sum, worst_single


def graviton_ward_configs():
    """Pure-gauge gravitons with xi.k2 != 0, both physical photon polarisations, every frame."""
    configs = []
    for kin, m, lam in frames():
        for e1_upper in (hp.EX, hp.EY):
            e1 = boost_vec(lam, _mp_list(e1_upper))
            for xi in XI_NONTRANSVERSE:
                eps_up = hp.pure_gauge(kin["k2"], boost_vec(lam, _mp_list(xi)))
                configs.append((kin, e1, eps_up, m))
    return configs


def photon_ward_configs():
    """Photon gauge e1 = k1 with TT, pure-gauge and generic trace-carrying gravitons, every frame."""
    tt = hp.graviton_tt_basis()
    generic = [[mp.mpf(1) if a == b else mp.mpf(0) for b in range(4)] for a in range(4)]
    generic[0][1] = generic[1][0] = mp.mpf(2)
    generic[2][3] = generic[3][2] = mp.mpf(3)
    out = []
    for kin, m, lam in frames():
        k1 = kin["k1"]
        modes = [boost_tensor(lam, tt["plus"]), boost_tensor(lam, tt["cross"]), boost_tensor(lam, generic)]
        modes += [hp.pure_gauge(kin["k2"], boost_vec(lam, _mp_list(xi))) for xi in XI_NONTRANSVERSE]
        for eps_up in modes:
            out.append((kin, k1, eps_up, m))
    return out


def results():
    """Recompute every headline number. Returns a dict of strings (no floats) for the JSON record."""
    out = {"schema": "wave25_u2t2b_trace_completion_v2", "kappa": "1", "dps": 50}
    cfgs = graviton_ward_configs()
    photon = photon_ward_configs()
    (d, cg), resid, cond = solve_coefficients(cfgs + photon)
    out["fit_configs"] = "graviton + photon; graviton alone leaves 2d + cG = 1"
    out["fit_cF_minus_cC"] = mp.nstr(d, 3)  # rounding-level: |d| is at 50-digit noise
    out["fit_cG"] = mp.nstr(cg, 12)
    out["fit_residual_norm"] = mp.nstr(resid, 6)
    out["fit_condition_AtA"] = mp.nstr(cond, 4)
    cancel_sum, single = fermion_contact_cancellation(cfgs + photon)
    out["fermion_plus_contact_onshell_max"] = mp.nstr(cancel_sum, 6)
    out["fermion_trace_onshell_max"] = mp.nstr(single, 6)
    worst_full = mp.mpf(0)
    worst_trunc = mp.mpf(0)
    for kin, e1, eps_up, m in cfgs:
        worst_full = max(worst_full, max_abs(ward_residual(amplitude(kin, e1, eps_up, m), kin, m)))
        worst_trunc = max(worst_trunc, max_abs(ward_residual(amplitude(kin, e1, eps_up, m, coeffs=(0, 0, 0)), kin, m)))
    out["graviton_ward_max_residual_completed"] = mp.nstr(worst_full, 6)
    out["graviton_ward_max_residual_truncated"] = mp.nstr(worst_trunc, 6)
    worst_photon = mp.mpf(0)
    for kin, e1, eps_up, m in photon_ward_configs():
        worst_photon = max(worst_photon, max_abs(ward_residual(amplitude(kin, e1, eps_up, m), kin, m)))
    out["photon_ward_max_residual_completed"] = mp.nstr(worst_photon, 6)
    out["xi_k2_values"] = [str(dot(x, K2_REF)) for x in XI_NONTRANSVERSE]
    return out


def _canonical_text(obj):
    return json.dumps(obj, indent=2, sort_keys=True, allow_nan=False) + "\n"


SIDECAR = os.path.join(HERE, "unit2_trace_completion_results.sha256.json")


def sidecar_text(text):
    """sha256 record of the results bytes, in the same schema as the other Unit 2 records."""
    data = text.encode("utf-8")
    return _canonical_text({
        "bytes": len(data),
        "file": os.path.basename(RESULTS),
        "schema": "wave25-A-sha256/1",
        "sha256": hashlib.sha256(data).hexdigest(),
    })


def main(argv):
    text = _canonical_text(results())
    if "--write" in argv:
        with open(RESULTS, "w", encoding="utf-8") as fh:
            fh.write(text)
        with open(SIDECAR, "w", encoding="utf-8") as fh:
            fh.write(sidecar_text(text))
        print("wrote", RESULTS, "and", SIDECAR)
    else:
        sys.stdout.write(text)


if __name__ == "__main__":
    main(sys.argv[1:])
