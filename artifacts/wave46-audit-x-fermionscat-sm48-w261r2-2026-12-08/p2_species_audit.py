"""Probe 2 audit of the W45-FERMIONSCAT species-scale construction (W46-XFERMIONSCAT).

Independent of the audited lane: the Han-Willenbrock matrix is rebuilt from explicit stress tensors
(p1_prefactor_feynman), the J = 2, 4, 6 annihilation coefficients c_J[n] in exact rational arithmetic
(python-flint), the Hilbert transform in closed form (mpmath), and the flavour-diagonal partial waves with the
audit's evaluator (w46_amp / w46_pw) at two quadrature levels. The audited functions are only replayed in a
child process (w45_child_replay.py) for comparison.

Stages
  hw          J = 2 s-channel graviton-exchange matrix for a real scalar, a Weyl fermion and a vector
  tau         c_J[n] exact (n <= 250) and numerically to n = 20000; tau_J(alpha) with the W45 truncation and
              with the converged sum
  diag        flavour-diagonal V / psi / H partial waves (J = 2, 4, 6) and the single-flavour elastic channels
  rebuild     W45 J = 2 coupled construction: ceilings, rung sweep, pure annihilation, 1 / sqrt(N_f) scaling,
              higher-spin 3x3 check, live W26-1R2 gate at M_P
  extensions  alpha_max horizon (40.5, 100.5, and the alpha_max where the SM48 ceiling reaches 1e17 GeV),
              J = 4 and 6 ceilings, single-flavour elastic ceilings, materiality variants
  flags       the W45 P2 flags for the input sets F1, F2 and F3

Writes results/p2_species_audit.json (no timings).
"""
from __future__ import annotations

import argparse
import json
import math
import subprocess
import sys
import tempfile
from pathlib import Path

import flint
import mpmath as mp
import numpy as np
import scipy.special as sps
import sympy as sy

import p1_exact_levels as EX
import p1_prefactor_feynman as PF
import w46_amp as A
import w46_gate as G
import w46_pw as W

LANE = Path(__file__).resolve().parent
REPO = LANE.parents[1]
W45_LANE = REPO / "exploratory" / "wave45_fermionscat_sm48_chiral_w261r2"
CHILD = LANE / "w45_child_replay.py"
RESULTS = LANE / "results"


def _reject_constant(token):
    raise ValueError(f"non-finite JSON constant: {token!r}")


def load_json(path: Path):
    return json.loads(path.read_text(encoding="utf-8"), parse_constant=_reject_constant)


GATE = load_json(LANE / "design_gate.json")
W45_P2 = load_json(W45_LANE / "results" / "p2_species_scale_unitarity.json")
W45_SM48 = load_json(W45_LANE / "results" / "sm48_chiral_content.json")
MP_GEV = float(A.M_P_GEV)
SMG_GEV = float(A.LAMBDA_SMG_GEV)
ALPHAS_PRIMARY = tuple(float(a) for a in GATE["w45_declared_domain"]["p2_alphas_primary"])
HORIZON_EXTRA = (40.5, 100.5)
C_GRAV = 53.0 / 30.0
MECH_B = A.MECH["mech_b_sm48_pole_free"]
SPECIES = {"SM48": (12, 48, 4), "Nf48": (0, 48, 0), "Nf48_photon": (1, 48, 0)}
N_W45 = 250
N_TAIL = 20000
INF = float("inf")


def fnum(x: float) -> float:
    if x == INF or x == -INF or x != x:
        raise ValueError("non-finite number in a pinned record")
    return float(f"{x:.12e}")


def fopt(x: float):
    return None if (x == INF or x != x) else fnum(x)


def run_child(ops: list) -> list:
    with tempfile.TemporaryDirectory() as td:
        req = Path(td) / "req.json"
        resp = Path(td) / "resp.json"
        req.write_text(json.dumps(ops, allow_nan=False), encoding="utf-8")
        res = subprocess.run([sys.executable, "-I", "-B", str(CHILD), str(W45_LANE), str(req), str(resp)],
                             capture_output=True, text=True, check=False)
        if res.returncode != 0:
            raise RuntimeError("child replay failed: " + res.stderr[-400:])
        return load_json(resp)


def cpx(pair) -> complex:
    return complex(pair[0], pair[1])


# ---------------------------------------------------------------------------
# Stage hw: J = 2 graviton-exchange matrix for {real scalar pair, Weyl pair, vector pair}
# ---------------------------------------------------------------------------
def dsmall(j: int, lam: int, mu: int, beta: float) -> float:
    """Standard Wigner d^j_{lam mu}(beta) (integer j), as in p1_exact_levels.wigner_q."""
    tot = 0.0
    for s in range(0, 2 * j + 1):
        a1, a3, a4 = j + mu - s, lam - mu + s, j - lam - s
        if min(a1, a3, a4) < 0:
            continue
        tot += ((-1) ** (lam - mu + s) / (math.factorial(a1) * math.factorial(s) * math.factorial(a3)
                                          * math.factorial(a4))
                * math.cos(beta / 2) ** (2 * j + mu - lam - 2 * s) * math.sin(beta / 2) ** (lam - mu + 2 * s))
    return math.sqrt(math.factorial(j + lam) * math.factorial(j - lam) * math.factorial(j + mu)
                     * math.factorial(j - mu)) * tot


HW_STATES = {"S": 0, "F": -1, "V": 2}  # pair helicity lambda = h_1 - h_2
HW_SYM = {"S": 2, "F": 1, "V": 1}       # identical-particle factor of the two-particle state


def hw_tensor(state: str, E: float, th: float, outgoing: bool) -> np.ndarray:
    """Stress-tensor matrix element of the pair at angle th (particle 1 along th, particle 2 along th + pi).

    Final-state wave functions are the rotations by th of the initial ones (same helicity phases), conjugated."""
    ta, tb = th, th + math.pi
    pa, pb = PF.mom(E, ta, 0.0), PF.mom(E, tb, 0.0)
    if state == "S":
        return PF.t_scalar(pa, pb)
    if state == "F":  # psi(h = -1/2) at ta, psibar(h = +1/2) at tb
        if outgoing:
            J = PF.current(PF.bar(PF.u_spinor(E, ta, 0.0, -1)), PF.v_spinor(E, tb, 0.0, +1))
        else:
            J = PF.current(PF.bar(PF.v_spinor(E, tb, 0.0, +1)), PF.u_spinor(E, ta, 0.0, -1))
        return PF.t_fermion(J, pa - pb)
    ea, eb = PF.eps_vec(ta, 0.0, +1), PF.eps_vec(tb, 0.0, -1)  # gamma(+1) at ta, gamma(-1) at tb
    if outgoing:
        ea, eb = ea.conj(), eb.conj()
    return PF.t_photon(PF.f_tensor(pa, ea), PF.f_tensor(pb, eb))


def stage_hw() -> dict:
    E = 0.7
    s = 4 * E * E
    gx, gw = np.polynomial.legendre.leggauss(24)
    names = list(HW_STATES)
    tmat = np.zeros((3, 3), dtype=complex)
    pure = {}
    for i, X in enumerate(names):
        for j, Y in enumerate(names):
            lx, ly = HW_STATES[X], HW_STATES[Y]
            vals = []
            for z, w in zip(gx, gw):
                th = math.acos(z)
                M = -PF.contract(hw_tensor(X, E, 0.0, False), hw_tensor(Y, E, th, True)) / s
                vals.append((z, w, M, dsmall(2, lx, ly, th)))
            integ = sum(w * d * M for z, w, M, d in vals)
            tmat[j, i] = 0.25 / math.sqrt(HW_SYM[X] * HW_SYM[Y]) * integ / s
            if not (X == "S" and Y == "S"):
                ratios = [M / d for z, w, M, d in vals if abs(d) > 1e-3]
                pure[f"{X}->{Y}"] = float(max(abs(r - ratios[0]) for r in ratios) / abs(ratios[0]))
    t120 = tmat * 120.0
    herm = float(np.max(np.abs(tmat - tmat.conj().T)))
    tr = 0.5 * (tmat + tmat.conj().T)
    ev = np.linalg.eigvalsh(tr)
    cyc = complex(tr[1, 0] * tr[2, 1] * tr[0, 2])
    exact = {"S": -1, "F": -3, "V": -12}
    diag_ok = all(abs(t120[k, k].real - exact[n]) < 1e-12 and abs(t120[k, k].imag) < 1e-12
                  for k, n in enumerate(names))
    c_w = sy.Rational(4) * 1 + sy.Rational(48) * 3 + sy.Rational(12) * 12  # N_S * 1 + N_f * 3 + N_V * 12
    # W45 committed values (sm48_chiral_content.json) and the 3x3 matrix they define
    hw45 = W45_SM48["han_willenbrock_j2"]
    d45 = hw45["T_J2_over_GN_s"]
    x45 = hw45["cross_channel_rank1_factorization"]
    ss, ff, vv = (float(sy.sympify(d45[k])) for k in ("real_scalar", "chiral_weyl_fermion", "massless_vector"))
    sf, sv, vf = (float(sy.sympify(x45[k])) for k in ("t_sf_over_GN_s", "t_sv_over_GN_s", "t_vf_over_GN_s"))
    m45 = np.array([[ss, sf, sv], [sf, ff, vf], [sv, vf, vv]])
    ev45 = np.linalg.eigvalsh(m45)
    return {
        "convention": "T^{J=2}_{YX} / (G_N s) = (1/4) (S_X S_Y)^(-1/2) int dz d^2_{lam_X lam_Y}(z) M(X -> Y) / s, "
                      "M = -T_X . P . T_Y / s (M_P = 1), standard Wigner d; S = 2 for the real-scalar pair",
        "pair_helicities": HW_STATES,
        "T_over_GN_s_times_120": [[[float(x.real), float(x.imag)] for x in row] for row in t120],
        "diagonal_matches_minus_1_3_12_over_120": bool(diag_ok),
        "single_J2_projection_max_rel_dev": pure,
        "hermiticity_max_abs": herm,
        "eigenvalues_times_120": [float(e * 120) for e in ev],
        "rank_one": bool(abs(ev[1]) < 1e-12 and abs(ev[2]) < 1e-12 or abs(ev[0]) < 1e-12 and abs(ev[1]) < 1e-12),
        "three_cycle_product_times_120_cubed": float((cyc * 120 ** 3).real),
        "three_cycle_sign_negative": bool(cyc.real < 0),
        "c_W_SM48_times_120": int(c_w), "c_W_SM48": "73/30" if c_w == 292 else str(c_w / 120),
        "w45_committed": {"diag": [ss, ff, vv], "t_sf": sf, "t_sv": sv, "t_vf": vf,
                          "eigenvalues_times_120": [float(e * 120) for e in ev45],
                          "three_cycle_product_times_120_cubed": float(sf * vf * sv * 120 ** 3),
                          "rank_one": bool(np.sum(np.abs(ev45) > 1e-12) == 1)},
        "normalisation_factor_audit_over_w45_diag": [float(t120[k, k].real / 120 / v) for k, v in
                                                      enumerate((ss, ff, vv))],
        "w45_d2_0m1_used": "+sqrt(6)/2 z sqrt(1 - z^2) (sm48_chiral_content.py:301)",
        "standard_d2_0m1": "-sqrt(3/2) sin(theta) cos(theta) = d^2_{1,0}",
        "standard_d2_0m1_at_theta_0p7": dsmall(2, 0, -1, 0.7),
    }


# ---------------------------------------------------------------------------
# Stage tau: c_J[n] and tau_J(alpha)
# ---------------------------------------------------------------------------
def c_exact(Js, n_max: int) -> dict:
    """c_J[n] = 2 int_0^1 d^J_{11}(theta) (1 - theta)^4 R_n(theta) d theta, R_n = prod_{k<n} (k - n theta)^2 / (n!)^2.

    W45 (p2:79-94) uses J = 2: int_{-1}^{1} dz d^2_{11}(z) ((1 + z)/2)^4 R_n."""
    qs = {J: (EX.wigner_q(2 * J, 2, 2, (8, 0)), EX.kfac(2 * J, 2)) for J in Js}
    out = {J: [flint.fmpq(0)] for J in Js}
    for n in range(1, n_max + 1):
        lv = EX.level_poly(n)
        nf2 = flint.fmpq(math.factorial(n) ** 2)
        for J, (q, k2) in qs.items():
            out[J].append(2 * k2 * EX.project(q, lv) / nf2)
    return out


def hilbert_float(y: np.ndarray) -> np.ndarray:
    """Float closed form of hilbert_exact for y < 1 (the tail n > 250, no principal value needed)."""
    c0 = w_b(y)
    c1 = 30 * (2 * (y - 1) * (y - 2) ** 2 + 2 * (y - 1) ** 2 * (y - 2))
    c2 = 30 * (2 * (y - 2) ** 2 + 8 * (y - 1) * (y - 2) + 2 * (y - 1) ** 2)
    c3 = 30 * (12 * (y - 2) + 12 * (y - 1))
    c4 = 720.0
    tot = np.zeros_like(y)
    for k, ck in enumerate((c1, c2, c3, c4), start=1):
        tot = tot + ck / math.factorial(k) * ((2 - y) ** k - (1 - y) ** k) / k
    return tot + c0 * np.log(np.abs((2 - y) / (1 - y)))


def c_numeric(J: int, n_lo: int, n_hi: int, n_strip: int = 60) -> np.ndarray:
    """c_J[n] for n_lo <= n <= n_hi by Gauss-Legendre on the strips [k/n, (k+1)/n], k < n_strip and the mirror strips.

    sqrt(R_n) = Gamma(n - n theta) Gamma(n theta) sin(pi n theta) / (pi n!) (reflection formula)."""
    gx, gw = np.polynomial.legendre.leggauss(12)
    out = np.zeros(n_hi + 1)
    jac = sps.eval_jacobi
    for n in range(n_lo, n_hi + 1):
        ks = list(range(0, min(n_strip, n))) + list(range(max(min(n_strip, n), n - 8), n))
        a = np.array(ks, dtype=float)[:, None] / n
        th = (a + (gx[None, :] + 1.0) / (2.0 * n)).ravel()
        w = np.tile(gw / (2.0 * n), len(ks))
        x = n * th
        lg = sps.gammaln(n - x) + sps.gammaln(x) - sps.gammaln(n + 1.0) - math.log(math.pi)
        sq = np.exp(lg) * np.sin(math.pi * x)
        r = sq * sq
        d = (1 - th) * jac(J - 1, 0, 2, 1 - 2 * th)
        out[n] = 2.0 * float(np.sum(w * d * (1 - th) ** 4 * r))
    return out


def w_b(u):
    return 30 * (u - 1) ** 2 * (u - 2) ** 2


def hilbert_exact(y) -> mp.mpf:
    """PV int_1^2 w(u) / (u - y) du for w = 30 (u-1)^2 (u-2)^2, closed form (exact up to mp precision)."""
    y = mp.mpf(y)
    # w(u) = sum_k w^(k)(y) (u - y)^k / k!, k = 0..4
    c = [w_b(y), 30 * (2 * (y - 1) * (y - 2) ** 2 + 2 * (y - 1) ** 2 * (y - 2)),
         30 * (2 * (y - 2) ** 2 + 8 * (y - 1) * (y - 2) + 2 * (y - 1) ** 2),
         30 * (12 * (y - 2) + 12 * (y - 1)), mp.mpf(720)]
    tot = mp.mpf(0)
    for k in range(1, 5):
        tot += c[k] / mp.factorial(k) * ((2 - y) ** k - (1 - y) ** k) / k
    if y != 1 and y != 2:
        tot += c[0] * mp.log(abs((2 - y) / (1 - y)))
    return tot


def tau_J(J: int, alpha: float, cvals, n_sum: int, tail: np.ndarray | None = None) -> complex:
    """W45 tau_J per unit c_W (p2:97-118) with sum over n <= n_sum (and an optional numeric tail n > n_sum)."""
    al = mp.mpf(alpha)
    im = mp.mpf(0)
    re = mp.mpf(0)
    for n in range(1, n_sum + 1):
        cn = mp.mpf(int(cvals[n].p)) / mp.mpf(int(cvals[n].q))
        y = al / n
        if 1 < y < 2:
            im += n * cn * w_b(y)
        re += n * cn * hilbert_exact(y)
    if tail is not None:
        ns = np.arange(n_sum + 1, len(tail), dtype=float)
        y = alpha / ns
        if np.any(y >= 1.0):
            raise ValueError("numeric tail must lie below the support (alpha / n < 1)")
        re += mp.mpf(float(np.sum(ns * tail[n_sum + 1:] * hilbert_float(y))))
    im_val = mp.mpf("1.25") * al * al * im
    re_val = (-al / (8 * mp.pi) if J == 2 else 0) + mp.mpf("1.25") / mp.pi * al * al * re
    return complex(float(re_val), float(im_val))


def stage_tau(alphas: list[float]) -> tuple[dict, dict, dict]:
    mp.mp.dps = 40
    cex = c_exact((2, 4, 6), N_W45)
    cnum = {J: c_numeric(J, 100, N_TAIL) for J in (2, 4, 6)}
    check = {}
    for J in (2, 4, 6):
        rel = max(abs(float(cex[J][n]) - cnum[J][n]) / abs(float(cex[J][n])) for n in range(100, N_W45 + 1)
                  if float(cex[J][n]) != 0.0)
        check[str(J)] = fnum(rel)
    # W45 child: c2 and tau2
    ch = run_child([{"op": "p2_c2"}, {"op": "p2_tau2", "alphas": alphas}])
    c2_w45 = ch[0]["values"]
    c2_dev = max(abs(c2_w45[n] - float(cex[2][n])) / abs(float(cex[2][n])) for n in range(1, N_W45 + 1))
    tau_w45 = {a: cpx(v) for a, v in zip(alphas, ch[1]["values"])}
    # Hilbert transform check against direct quadrature
    hchk = []
    for y in (0.3, 1.37, 1.9, 2.6, 7.0):
        if 1 < y < 2:
            ref = mp.quad(lambda u: (w_b(u) - w_b(y)) / (u - y), [1, y, 2]) + w_b(y) * mp.log((2 - y) / (y - 1))
        else:
            ref = mp.quad(lambda u: w_b(u) / (u - y), [1, 2])
        hchk.append(float(abs(hilbert_exact(y) - ref) / abs(ref)))
    taus = {"w45def": {}, "converged": {}}
    for J in (2, 4, 6):
        tail = np.concatenate(([0.0], [float(cex[J][n]) for n in range(1, N_W45 + 1)], cnum[J][N_W45 + 1:]))
        taus["w45def"][J] = {a: tau_J(J, a, cex[J], N_W45) for a in alphas}
        taus["converged"][J] = {a: tau_J(J, a, cex[J], N_W45, tail) for a in alphas}
    # remainder beyond N_TAIL: n c_J[n] ~ C / (n^2 log n); bound by the last-decade fit
    rows = []
    for a in alphas:
        t45 = tau_w45[a]
        t2 = taus["w45def"][2][a]
        tc = taus["converged"][2][a]
        rows.append({"alpha": a, "w45_tau2": [fnum(t45.real), fnum(t45.imag)], "audit_tau2": [fnum(t2.real), fnum(t2.imag)],
                     "rel_dev_audit_vs_w45": fnum(abs(t2 - t45) / abs(t45)),
                     "converged_tau2": [fnum(tc.real), fnum(tc.imag)],
                     "truncation_rel_shift": fnum(abs(tc - t2) / abs(t2))})
    tail_size = {str(J): fnum(float(sum(n * cnum[J][n] for n in range(N_TAIL - 1000, N_TAIL + 1)))) for J in (2, 4, 6)}
    # remainder n > N_TAIL from the asymptotic n c_J[n] ~ C / (n^2 log n) fitted at N_TAIL, times H(0+)
    h0 = float(hilbert_exact(mp.mpf("1e-30")))
    rem = {}
    for J in (2, 4, 6):
        C = N_TAIL ** 2 * math.log(N_TAIL) * N_TAIL * cnum[J][N_TAIL]
        r_abs = C / (N_TAIL * math.log(N_TAIL)) * h0
        rem[str(J)] = fnum(max(1.25 / math.pi * a * a * r_abs / abs(taus["converged"][J][a]) for a in alphas))
    for r in rows:
        r["remainder_rel_estimate_beyond_n_converged"] = rem["2"]
    out = {"c_exact_first": {str(J): [str(cex[J][n]) for n in range(1, 5)] for J in (2, 4, 6)},
           "c2_1_equals_1_over_7": bool(cex[2][1] == flint.fmpq(1, 7)),
           "c_numeric_vs_exact_max_rel_n100_250": check,
           "c2_w45_vs_exact_max_rel": fnum(c2_dev),
           "hilbert_closed_form_vs_quad_max_rel": fnum(max(hchk)),
           "tau2_rows": rows, "n_sum_w45": N_W45, "n_sum_converged": N_TAIL,
           "sum_n_c_n_last_1000_terms": tail_size,
           "remainder_rel_estimate_beyond_n_converged_max_over_alpha": rem,
           "tau_J_alpha": {k: {str(J): {str(a): [fnum(v.real), fnum(v.imag)] for a, v in d.items()}
                               for J, d in taus[k].items()} for k in taus}}
    return out, taus, cex


# ---------------------------------------------------------------------------
# Stage diag: single-channel partial waves at m2 = 1 (T = m2 A + m2^2 B)
# ---------------------------------------------------------------------------
TAB = {  # channel: (pair (2 lam, 2 mu), norm, 2J list, prefactor-exponent key)
    "hh_pp": ((0, 0), A.N_ID, [0, 4, 8, 12]), "hh_pm": ((8, 8), A.N_DIST, [8, 12]),
    "gg_pm": ((4, 4), A.N_DIST, [4, 8, 12]),
    "hg_pp": ((2, 2), A.N_DIST, [2, 4, 6, 8, 10, 12]), "hg_pm": ((6, 6), A.N_DIST, [6, 8, 10, 12]),
    "hpsi_32": ((3, 3), A.N_DIST, [3, 5, 7, 9, 11]), "hpsi_52": ((5, 5), A.N_DIST, [5, 7, 9, 11]),
    "gpsi_12": ((1, 1), A.N_DIST, [1, 3, 5, 7, 9, 11]), "gpsi_32": ((3, 3), A.N_DIST, [3, 5, 7, 9, 11]),
    "psipsi_pp": ((0, 0), A.N_ID, [0, 4, 8, 12]), "psipsi_pm": ((2, 2), A.N_DIST, [2, 4, 6, 8, 10, 12]),
}
SINGLE_FLAVOUR = ["hh_pp", "hh_pm", "hg_pp", "hg_pm", "hpsi_32", "hpsi_52", "gpsi_12", "gpsi_32",
                  "psipsi_pp", "psipsi_pm"]
CONTACT = {"gg_pm", "psipsi_pp", "psipsi_pm"}  # carry the S_uv contact term (own imaginary part)
DIAG_CH = {"V": "gg_pm", "psi": "psipsi_pm", "H": "hh_pp"}


def pw_tables(alpha: float, level: int, variants=("lane", "repaired")) -> dict:
    th, omt, wz = W.make_grid(alpha, level)
    n_node = 16 if level == 0 else 32
    uvd = A.smeared_uv(alpha, th, omt, MECH_B["kind"], MECH_B["beta0"], n_node=n_node)
    pairs = {p for p, _, _ in TAB.values()}
    tabs = {p: A.wigner_d_table(p[0], p[1], 12 if p[0] % 2 == 0 else 11, th, omt) for p in pairs}
    s = alpha
    u = -s * omt
    imf = 1j * uvd["f_uv"].imag
    imuv = {"gg_pm": u ** 4 * imf, "psipsi_pm": u ** 4 * imf, "hh_pp": s ** 4 * imf}
    out = {}
    for v in variants:
        amps = W.channel_amplitudes(alpha, th, omt, 1.0, MECH_B, v, n_node=n_node, uvd=uvd)
        rv = {}
        for ch, (pair, norm, tjs) in TAB.items():
            lin, box = amps[ch]
            for tj in tjs:
                d = tabs[pair][tj]
                a = norm * 0.5 * complex(np.dot(d, wz * lin))
                b = norm * 0.5 * complex(np.dot(d, wz * box))
                sa = norm * 0.5 * float(np.dot(np.abs(d), np.abs(wz * lin)))
                sb = norm * 0.5 * float(np.dot(np.abs(d), np.abs(wz * box)))
                iu = norm * 0.5 * complex(np.dot(d, wz * imuv[ch])) if ch in imuv else 0j
                rv[(ch, tj)] = (a, b, sa, sb, iu)
        out[v] = rv
    return out


def stage_diag(alphas: list[float]) -> dict:
    tabs = {}
    for a in alphas:
        tabs[a] = {lvl: pw_tables(a, lvl) for lvl in (0, 1)}
    return tabs


# ---------------------------------------------------------------------------
# Coupled construction (W45 p2:171-261), generalised to J = 4, 6
# ---------------------------------------------------------------------------
def sectors(species):
    n_v, n_f, n_s = species
    out = []
    if n_v > 0:
        out.append(("V", math.sqrt(12.0 * n_v / 120.0)))
    if n_f > 0:
        out.append(("psi", math.sqrt(3.0 * n_f / 120.0)))
    if n_s > 0:
        out.append(("H", math.sqrt(1.0 * n_s / 120.0)))
    return out


def coupled_min_eig(m: float, species, alphas, J: int, taus: dict, tabs: dict, *, include_diag=True,
                    insertion="w45", diag_im_uv=True, level=1, taukey="w45def"):
    m2 = m * m
    sec = sectors(species)
    v = np.array([x for _, x in sec])
    cw = float(v @ v)
    best = (INF, None)
    for alpha in alphas:
        t = taus[taukey][J][alpha]
        ins = alpha < 1.0 if insertion == "w45" else (insertion == "all")
        im1 = (1.0 + C_GRAV / cw) * cw * (m2 * t.real) ** 2 if ins else 0.0
        T = (m2 * t + 1j * im1) * np.outer(v, v)
        if include_diag:
            rv = tabs[alpha][level]["lane"]
            for i, (name, _) in enumerate(sec):
                a, b, _, _, iu = rv[(DIAG_CH[name], 2 * J)]
                if not diag_im_uv:
                    a = a - iu
                T[i, i] += m2 * a + m2 * m2 * b
            ImT = (T - T.conj().T) / 2j
            U = ImT - T.conj().T @ T
            e = float(np.linalg.eigvalsh(0.5 * (U + U.conj().T))[0])
        else:
            ts = (m2 * t + 1j * im1) * cw
            e = float(ts.imag - abs(ts) ** 2)
        if e < best[0]:
            best = (e, alpha)
    return best


def bisect(f, lo=1e-4, hi=1.0, rel=1e-12):
    flo = f(lo)
    if not flo > 0:
        return {"root": 0.0, "lower_bracket_fails": True}
    fhi = f(hi)
    while fhi >= 0 and hi < 1e4:
        hi *= 2.0
        fhi = f(hi)
    if fhi >= 0:
        return {"root": INF, "upper_bracket_never_fails": True}
    for _ in range(200):
        mid = 0.5 * (lo + hi)
        if (hi - lo) / mid < rel:
            break
        if f(mid) > 0:
            lo = mid
        else:
            hi = mid
    root = 0.5 * (lo + hi)
    return {"root": root, "bracket_rel_width": (hi - lo) / root, "f_below": f(root * (1 - 1e-6)),
            "f_above": f(root * (1 + 1e-6)), "f_root": f(root)}


def ceiling(species, alphas, J, taus, tabs, **kw):
    res = {}
    for level in (0, 1):
        r = bisect(lambda m: coupled_min_eig(m, species, alphas, J, taus, tabs, level=level, **kw)[0])
        res[level] = r
    r1 = res[1]
    root = r1["root"]
    out = {"lambda_over_M_P": fopt(root), "lambda_GeV": fopt(root * MP_GEV) if root not in (0.0, INF) else
           (0.0 if root == 0.0 else None),
           "quadrature_rel_err": fopt(abs(res[0]["root"] - root) / root) if root not in (0.0, INF) and
           res[0]["root"] not in (0.0, INF) else None}
    if root not in (0.0, INF):
        # binding alpha: the alpha whose eigenvalue is most negative just above the root (the W45 rule,
        # worst alpha exactly at the root, can pick a tiny-scale alpha whose eigenvalue is ~1e-30 > 0)
        out["binding_alpha"] = coupled_min_eig(root * (1.0 + 1e-6), species, alphas, J, taus, tabs, **kw)[1]
        out["binding_alpha_w45_rule_at_root"] = coupled_min_eig(root, species, alphas, J, taus, tabs, **kw)[1]
        out["root_certified"] = bool(r1["bracket_rel_width"] < 1e-10 and abs(r1["f_root"]) < 1e-9
                                     and r1["f_below"] > 0 and r1["f_above"] < 0)
    else:
        out["root_certified"] = False
        out["note"] = "fails at M_UV = 1e-4 M_P" if root == 0.0 else "no violation up to 1e4 M_P"
    return out


def rung_pass(m_gev, species, alphas, J, taus, tabs, **kw) -> dict:
    m = m_gev / MP_GEV
    e1, a1 = coupled_min_eig(m, species, alphas, J, taus, tabs, level=1, **kw)
    e0, _ = coupled_min_eig(m, species, alphas, J, taus, tabs, level=0, **kw)
    err = abs(e1 - e0)
    return {"min_eig_ImT_minus_TdagT": fnum(e1), "err": fnum(err), "worst_alpha": a1,
            "pass": bool(e1 > 0.0), "resolved": bool(abs(e1) > 10 * err)}


# ---------------------------------------------------------------------------
# Higher-spin 3x3 {h+h-, V_sing, Psi_sing} check (W45 p2:319-368), lane and repaired
# ---------------------------------------------------------------------------
def hispin(m_gev: float, variant: str, level: int) -> dict:
    m2 = (m_gev / MP_GEV) ** 2
    pre21 = {"lane": (0.5, 3.5, 1.0), "repaired": (1.5, 2.5, -1.0)}[variant]
    mins = (INF, None)
    for alpha in (1.5, 5.5, 10.5, 20.5):
        th, omt, wz = W.make_grid(alpha, level)
        n_node = 16 if level == 0 else 32
        uvd = A.smeared_uv(alpha, th, omt, "b", 0.0, n_node=n_node)
        amps = W.channel_amplitudes(alpha, th, omt, m2, MECH_B, variant, n_node=n_node, uvd=uvd)
        s = alpha * m2
        at, au = s * th, s * omt
        u = -au
        f_uv = uvd["f_uv"] / m2 ** 3
        tabs = {p: A.wigner_d_table(p[0], p[1], 60, th, omt) for p in [(8, 8), (4, 4), (2, 2), (8, 4), (8, 2), (4, 2)]}

        def P(arr, pair, tj):
            return A.N_DIST * 0.5 * complex(np.dot(tabs[pair][tj], wz * arr))

        def full(ch):
            return amps[ch][0] + amps[ch][1]

        for J in (4, 6, 8, 10, 20, 30):
            tj = 2 * J
            t44 = P(full("hh_pm"), (8, 8), tj)
            t22 = P(full("gg_pm"), (4, 4), tj) + 11.0 * P(u ** 4 * 1j * f_uv.imag, (4, 4), tj)
            t11 = P(full("psipsi_pm"), (2, 2), tj) + 47.0 * P(u ** 4 * 1j * f_uv.imag, (2, 2), tj)
            t42 = math.sqrt(12.0) * P(au ** 3 * at * f_uv, (8, 4), tj)
            t41 = math.sqrt(48.0) * P(au ** 2.5 * at ** 1.5 * f_uv, (8, 2), tj)
            t21 = pre21[2] * math.sqrt(576.0) * P(au ** pre21[1] * at ** pre21[0] * f_uv, (4, 2), tj)
            M3 = np.array([[t44, t42, t41], [t42, t22, t21], [t41, t21, t11]])
            ImM = (M3 - M3.conj().T) / 2j
            U = ImM - M3.conj().T @ M3
            e = float(np.linalg.eigvalsh(0.5 * (U + U.conj().T))[0])
            if e < mins[0]:
                mins = (e, (alpha, J))
    return {"min_eig": mins[0], "where": list(mins[1])}


def stage_hispin() -> dict:
    out = {}
    for label, m_gev in (("Lambda_SMG", SMG_GEV), ("1e17_GeV", 1e17)):
        out[label] = {}
        for v in ("lane", "repaired"):
            r1 = hispin(m_gev, v, 1)
            r0 = hispin(m_gev, v, 0)
            err = abs(r1["min_eig"] - r0["min_eig"])
            out[label][v] = {"min_eig_ImT_minus_TdagT": fnum(r1["min_eig"]), "err": fnum(err), "where": r1["where"],
                             "all_positive": bool(r1["min_eig"] > 0), "resolved": bool(abs(r1["min_eig"]) > 10 * err)}
        w = W45_P2["higher_spin_coupled_checks"][label]["min_eig_ImT_minus_TdagT"]
        out[label]["w45_committed_min_eig"] = w
        out[label]["lane_rel_dev_vs_w45"] = fnum(abs(out[label]["lane"]["min_eig_ImT_minus_TdagT"] - w) / abs(w))
    return out


# ---------------------------------------------------------------------------
# Single-flavour elastic channels
# ---------------------------------------------------------------------------
_EXQ: dict = {}
_EXL: dict = {}


def im_uv_exact_class(ch: str, variant: str, tj: int, alpha: float) -> str:
    """Exact sign class of the s-channel UV absorptive part of a single channel (no contact term)."""
    a_s, b_t, c_u = W.PREF[variant][ch]
    pair = TAB[ch][0]
    key = (ch, variant, tj)
    if key not in _EXQ:
        _EXQ[key] = EX.wigner_q(tj, pair[0], pair[1], (int(round(2 * c_u)), int(round(2 * b_t))))
    lv = [n for n in range(1, int(alpha) + 2) if 1.0 < alpha / n < 2.0]
    sg = []
    for n in lv:
        if n not in _EXL:
            _EXL[n] = EX.level_poly(n)
        sg.append(EX.sign_str(EX.project(_EXQ[key], _EXL[n])))
    if any(x > 0 for x in sg) and any(x < 0 for x in sg):
        return "indefinite"
    if any(x < 0 for x in sg):
        return "negative"
    return "positive" if any(x > 0 for x in sg) else "zero"


def smallest_root(a: complex, b: complex) -> float:
    """Smallest positive root of (Im T - |T|^2) / m2 with T = m2 a + m2^2 b."""
    c = [-abs(b) ** 2, -2.0 * (a.conjugate() * b).real, b.imag - abs(a) ** 2, a.imag]
    r = np.roots(c)
    pos = sorted(x.real for x in r if abs(x.imag) <= 1e-10 * max(1.0, abs(x)) and x.real > 0)
    return pos[0] if pos else INF


def stage_single(tabs: dict, rungs: dict) -> dict:
    rows = []
    for v in ("lane", "repaired"):
        for ch in SINGLE_FLAVOUR:
            for tj in TAB[ch][2]:
                for alpha in ALPHAS_PRIMARY:
                    a, b, sa, sb, _ = tabs[alpha][1][v][(ch, tj)]
                    a0, b0, _, _, _ = tabs[alpha][0][v][(ch, tj)]
                    err_ia = abs(a.imag - a0.imag) + 1e-15 * sa
                    cls = W.classify(a.imag, err_ia)
                    exact = im_uv_exact_class(ch, v, tj, alpha) if ch not in CONTACT else None
                    ia = a.imag
                    status = cls
                    if cls != "resolved_positive" and exact == "zero":
                        ia = 0.0
                        status = "exact_zero"
                    a_used = complex(a.real, ia)
                    den = abs(a_used) ** 2 - b.imag
                    if status == "exact_zero" or cls == "resolved_positive" or cls == "resolved_negative":
                        if ia > 0 and den > 0:
                            m2f = ia / den
                        elif ia <= 0 and den > 0:
                            m2f = 0.0
                        else:
                            m2f = INF
                        m2r = smallest_root(a_used, b)
                    else:
                        m2f = m2r = None
                    rec = {"variant": v, "channel": ch, "twoJ": tj, "alpha": alpha, "ImA": fnum(a.imag),
                           "err_ImA": fnum(err_ia), "ImA_class": status, "ImA_exact_uv_class": exact,
                           "absA2": fnum(abs(a) ** 2), "ImB": fnum(b.imag),
                           "M_star_frozen_GeV": (None if m2f is None else (fopt(math.sqrt(m2f) * MP_GEV) if m2f != INF
                                                                             else None)),
                           "M_star_root_GeV": (None if m2r is None else (fopt(math.sqrt(m2r) * MP_GEV) if m2r != INF
                                                                           else None))}
                    # unitarity at the rungs, both levels
                    for lab, mg in rungs.items():
                        m2 = (mg / MP_GEV) ** 2
                        T1 = m2 * a_used + m2 * m2 * b
                        T0 = m2 * complex(a0.real, ia if status == "exact_zero" else a0.imag) + m2 * m2 * b0
                        nl1 = T1.imag - abs(T1) ** 2
                        nl0 = T0.imag - abs(T0) ** 2
                        err = abs(nl1 - nl0) + 1e-15 * (m2 * (sa + abs(a)) + m2 * m2 * sb + abs(T1) ** 2)
                        rec["nl_" + lab] = fnum(nl1)
                        rec["class_" + lab] = W.classify(nl1, err)
                    rows.append(rec)
    return {"rows": rows}


def single_summary(single: dict, threshold_gev: float) -> dict:
    out = {}
    for v in ("lane", "repaired"):
        rv = [r for r in single["rows"] if r["variant"] == v]
        lowest_f = min((r for r in rv if r["M_star_frozen_GeV"] is not None), key=lambda r: r["M_star_frozen_GeV"],
                       default=None)
        lowest_r = min((r for r in rv if r["M_star_root_GeV"] is not None), key=lambda r: r["M_star_root_GeV"],
                       default=None)
        unres = [r for r in rv if r["ImA_class"] == "unresolved"]
        out[v] = {"lowest_frozen": lowest_f, "lowest_root": lowest_r, "n_unresolved_ImA": len(unres),
                  "unresolved_sample": unres[:6],
                  "n_exact_zero_ImA": sum(1 for r in rv if r["ImA_class"] == "exact_zero"),
                  "below_threshold_frozen": [r for r in rv if r["M_star_frozen_GeV"] is not None and
                                             r["M_star_frozen_GeV"] < threshold_gev],
                  "below_threshold_root": [r for r in rv if r["M_star_root_GeV"] is not None and
                                           r["M_star_root_GeV"] < threshold_gev]}
        for lab in ("Lambda_SMG", "1e16_GeV", "1e17_GeV", "M_P"):
            bad = [r for r in rv if r["class_" + lab] == "resolved_negative"]
            out[v]["resolved_violations_" + lab] = len(bad)
            out[v]["violations_sample_" + lab] = bad[:4]
    return out


# ---------------------------------------------------------------------------
# Main
# ---------------------------------------------------------------------------
def live_gate_mp() -> dict:
    gate = G.load()
    resp = gate.evaluate_uv_vacuum({
        "M_s": "2435360000000000000", "M_KK": "2435360000000000000", "g_2": "2", "f_2": "0", "g_3": "0",
        "beta": "0", "c_R2": "0", "c_hpsi": "0.820084", "c_R2F2": "0", "c_hh": "0", "c_4psi": "1",
        "units": "dimensionless_M", "m_IR_over_M": "1/1000000"})
    fc = resp["status"] == "FAIL_CLOSED_INVALID" and any("weak_coupling_scope_violated" in e
                                                          for e in resp["validation_errors"])
    return {"status": resp["status"], "validation_errors": resp["validation_errors"], "fail_closed_confirmed": fc}


def p2_flags(hw_ok, sweep_ok, ceil_sm48, ceil_f48, ceil_f48g, ratio_pure, pure_scaling_err, fail_mp, gate_fc,
             pass_smg, pass_1e16, pass_1e17) -> dict:
    root_ok = bool(ceil_sm48["root_certified"] and ceil_f48["root_certified"] and ceil_f48g["root_certified"]
                   and abs(ratio_pure - math.sqrt(36.0 / 73.0)) < 1e-10)
    planck_ok = bool(fail_mp and gate_fc and pure_scaling_err < 0.02 and pure_scaling_err < 1e-10)
    req = bool(hw_ok and sweep_ok and root_ok and planck_ok)
    lsm = ceil_sm48["lambda_GeV"] or 0.0
    lf = ceil_f48["lambda_GeV"] or 0.0
    p_pass = bool(req and pass_smg and pass_1e16 and pass_1e17 and (1e17 < lsm < lf < MP_GEV) and fail_mp)
    p_tight = bool(req and pass_smg and (not p_pass) and lsm <= 1e17)
    p_obs = bool(req and (not pass_smg))
    return {"P2.han_willenbrock_j2_symbolic_certified": bool(hw_ok),
            "P2.multiscale_sweep_5_rungs_completed": bool(sweep_ok),
            "P2.species_ceiling_root_certified": root_ok,
            "P2.planck_scale_violation_and_scaling_certified": planck_ok,
            "P2_SPECIES_BOUNDED_SUBPLANCKIAN_PASS": p_pass,
            "P2_SPECIES_TIGHT_BELOW_1E17": p_tight,
            "P2_SPECIES_OBSTRUCTED_BELOW_SMG": p_obs}


def main() -> int:
    ap = argparse.ArgumentParser()
    ap.add_argument("--out", default=str(RESULTS / "p2_species_audit.json"))
    ap.add_argument("--quick", action="store_true")
    args = ap.parse_args()
    alphas_all = sorted(set(ALPHAS_PRIMARY) | set(HORIZON_EXTRA))
    doc = {"schema_version": "w46_p2_species_audit_v1", "audited_final_commit": GATE["audited"]["final_commit"],
           "alphas_primary": list(ALPHAS_PRIMARY), "M_P_GeV": MP_GEV}
    doc["hw"] = stage_hw()
    tau_doc, taus, cex = stage_tau(alphas_all)
    doc["tau"] = tau_doc
    tabs = stage_diag(alphas_all)
    # W45 diag and coupled replays
    ch = run_child([{"op": "p2_diag", "alphas": list(ALPHAS_PRIMARY)}])
    devs = []
    for a in ALPHAS_PRIMARY:
        row = ch[0]["values"][repr(a)]
        for name, chn in DIAG_CH.items():
            lin45, box45 = cpx(row[name][0]), cpx(row[name][1])
            a1, b1, sa, sb, _ = tabs[a][1]["lane"][(chn, 4)]
            devs.append({"alpha": a, "sector": name, "lin_abs_dev": fnum(abs(lin45 - a1)), "lin_scale": fnum(sa),
                         "box_abs_dev": fnum(abs(box45 - b1)), "box_scale": fnum(sb),
                         "lin_rel_dev": fnum(abs(lin45 - a1) / abs(a1)), "box_rel_dev": fnum(abs(box45 - b1) / abs(b1))})
    doc["diag_vs_w45"] = {"rows": devs, "max_lin_rel_dev": max(d["lin_rel_dev"] for d in devs),
                          "max_box_rel_dev": max(d["box_rel_dev"] for d in devs)}
    # attribution: the same coupled construction fed with the W45 child's own diagonal (lin, box) values
    tabs_w45 = {}
    for a in ALPHAS_PRIMARY:
        row = ch[0]["values"][repr(a)]
        ent = {(chn, 4): (cpx(row[name][0]), cpx(row[name][1]), 0.0, 0.0, 0j) for name, chn in DIAG_CH.items()}
        tabs_w45[a] = {0: {"lane": ent}, 1: {"lane": ent}}
    attr = {}
    for name in ("SM48", "Nf48", "Nf48_photon"):
        c = ceiling(SPECIES[name], ALPHAS_PRIMARY, 2, taus, tabs_w45)
        attr[name] = {"lambda_over_M_P_with_w45_diag": c["lambda_over_M_P"], "binding_alpha": c.get("binding_alpha")}
    doc["ceiling_attribution_w45_diag"] = attr

    kw0 = {}
    ceil = {}
    for name, sp in SPECIES.items():
        ceil[name] = ceiling(sp, ALPHAS_PRIMARY, 2, taus, tabs, **kw0)
    for name in ("SM48", "Nf48"):
        ceil[name + "_pure_annihilation"] = ceiling(SPECIES[name], ALPHAS_PRIMARY, 2, taus, tabs,
                                                     include_diag=False)
    ratio_pure = ceil["SM48_pure_annihilation"]["lambda_over_M_P"] / ceil["Nf48_pure_annihilation"]["lambda_over_M_P"]
    w45e = W45_P2["exact_species_ceilings_primary"]
    keymap = {"SM48": "full_SM48_cW_73_30", "Nf48": "fermions_Nf48_cW_6_5", "Nf48_photon": "fermions_plus_photon_cW_13_10",
              "SM48_pure_annihilation": "full_SM48_pure_annihilation",
              "Nf48_pure_annihilation": "fermions_Nf48_pure_annihilation"}
    for k, wk in keymap.items():
        ceil[k]["w45_committed_over_M_P"] = w45e[wk]["lambda_sp_over_M_P"]
        ceil[k]["w45_committed_binding_alpha"] = w45e[wk]["binding_alpha"]
        ceil[k]["rel_dev_vs_w45"] = fnum(abs(ceil[k]["lambda_over_M_P"] - w45e[wk]["lambda_sp_over_M_P"])
                                         / w45e[wk]["lambda_sp_over_M_P"])
        if k in attr:
            attr[k]["rel_dev_vs_w45"] = fnum(abs(attr[k]["lambda_over_M_P_with_w45_diag"]
                                                 - w45e[wk]["lambda_sp_over_M_P"]) / w45e[wk]["lambda_sp_over_M_P"])
    doc["ceilings_J2_w45def"] = ceil
    doc["ratio_pure_annihilation"] = {"audit": fnum(ratio_pure), "sqrt_36_over_73": fnum(math.sqrt(36 / 73)),
                                      "abs_dev": fnum(abs(ratio_pure - math.sqrt(36 / 73)))}
    # N_f scaling of the pure-annihilation ceiling
    prods = []
    for nf in (1, 4, 16, 48, 96, 192):
        c = ceiling((0, nf, 0), ALPHAS_PRIMARY, 2, taus, tabs, include_diag=False)
        prods.append(c["lambda_over_M_P"] * math.sqrt(nf))
    pure_scaling_err = max(abs(p - prods[0]) / prods[0] for p in prods)
    doc["nf_scaling_pure_annihilation_max_rel_dev"] = fnum(pure_scaling_err)

    rungs = {"Lambda_SMG": SMG_GEV, "1e16_GeV": 1e16, "1e17_GeV": 1e17,
             "Lambda_sp_exact_SM48": ceil["SM48"]["lambda_GeV"], "Lambda_sp_exact_Nf48": ceil["Nf48"]["lambda_GeV"],
             "M_P": MP_GEV}
    sweep = {}
    for lab, mg in rungs.items():
        sweep[lab] = {sp: {J: rung_pass(mg, SPECIES[sp], ALPHAS_PRIMARY, J, taus, tabs) for J in (2, 4, 6)}
                      for sp in ("SM48", "Nf48", "Nf48_photon")}
    doc["rung_sweep"] = {lab: {sp: {str(J): r for J, r in d.items()} for sp, d in v.items()} for lab, v in sweep.items()}
    # W45 coupled replay at the rungs
    ops = [{"op": "p2_coupled", "m": mg / MP_GEV, "n_v": SPECIES[sp][0], "n_f": SPECIES[sp][1], "n_s": SPECIES[sp][2],
            "alphas": list(ALPHAS_PRIMARY), "diag": True} for lab, mg in rungs.items() for sp in ("SM48", "Nf48")]
    chr_ = run_child(ops)
    k = 0
    cmp_rows = []
    for lab in rungs:
        for sp in ("SM48", "Nf48"):
            w = chr_[k]["values"]
            k += 1
            mine = sweep[lab][sp][2]
            cmp_rows.append({"rung": lab, "species": sp, "w45_min_eig": fnum(w["min_eig_ImT_minus_TdagT"]),
                             "audit_min_eig": mine["min_eig_ImT_minus_TdagT"], "audit_err": mine["err"],
                             "w45_pass": bool(w["unitarity_pass"]), "audit_pass": mine["pass"]})
    doc["rung_sweep_vs_w45_child"] = cmp_rows

    doc["hispin_3x3"] = stage_hispin()
    doc["live_gate_M_P"] = live_gate_mp()

    # ---- extensions --------------------------------------------------------
    ext = {}
    a40 = tuple(sorted(set(ALPHAS_PRIMARY) | {40.5}))
    a100 = tuple(sorted(set(ALPHAS_PRIMARY) | {40.5, 100.5}))
    ext["horizon_full"] = {"alpha_max_40_5": ceiling(SPECIES["SM48"], a40, 2, taus, tabs),
                           "alpha_max_100_5": ceiling(SPECIES["SM48"], a100, 2, taus, tabs),
                           "alpha_max_100_5_Nf48": ceiling(SPECIES["Nf48"], a100, 2, taus, tabs)}
    sub = (1.15, 1.50, 2.50, 3.50, 5.50, 10.50, 15.50, 20.50, 40.50, 100.50)
    hrows = []
    for amax in (1.5, 5.5, 10.5, 20.5, 40.5, 100.5):
        al = tuple(a for a in sub if a <= amax + 1e-12)
        c = ceiling(SPECIES["SM48"], al, 2, taus, tabs, include_diag=False)
        w = next(r for r in W45_P2["multi_horizon_sensitivity_table"] if r["alpha_max"] == amax)
        hrows.append({"alpha_max": amax, "audit_pure_ann_SM48_GeV": c["lambda_GeV"],
                      "w45_pure_ann_SM48_GeV": w["lambda_sp_SM48_GeV"],
                      "rel_dev": fnum(abs(c["lambda_GeV"] - w["lambda_sp_SM48_GeV"]) / w["lambda_sp_SM48_GeV"])})
    ext["horizon_pure_annihilation_vs_w45"] = hrows
    # smallest alpha_max where the full-construction SM48 ceiling reaches 1e17 GeV (alphas = primary + alpha_max)
    extra_tabs = {}
    tau_cache = {J: dict(taus["w45def"][J]) for J in (2,)}
    cex2 = cex[2]

    def ceil_amax(amax: float) -> float:
        if amax not in tabs and amax not in extra_tabs:
            extra_tabs[amax] = {lvl: pw_tables(amax, lvl, ("lane",)) for lvl in (0, 1)}
        if amax not in tau_cache[2]:
            tau_cache[2][amax] = tau_J(2, amax, cex2, N_W45)
        tt = {"w45def": {2: tau_cache[2]}}
        tb = dict(tabs)
        tb.update(extra_tabs)
        al = tuple(sorted(set(ALPHAS_PRIMARY) | {amax}))
        r = bisect(lambda m: coupled_min_eig(m, SPECIES["SM48"], al, 2, tt, tb)[0], rel=1e-9)
        return r["root"] * MP_GEV

    scan = []
    reach = None
    grid = [20.5 + 10.0 * k for k in range(0, 9)] + [110.5, 130.5, 160.5, 200.5]
    prev = None
    for amax in grid:
        cg = ceil_amax(amax)
        scan.append({"alpha_max": amax, "SM48_ceiling_GeV": fnum(cg)})
        if cg <= 1e17 and reach is None:
            lo, hi = prev, amax
            for _ in range(30):
                mid = 0.5 * (lo + hi)
                if ceil_amax(mid) <= 1e17:
                    hi = mid
                else:
                    lo = mid
                if hi - lo < 0.01:
                    break
            reach = hi
            break
        prev = amax
    ext["horizon_full_scan"] = {"rule": "alphas = ALPHAS_PRIMARY + {alpha_max}, full J = 2 construction, lane",
                                "rows": scan, "alpha_max_where_ceiling_reaches_1e17_GeV": reach}
    # J = 4 and 6 ceilings
    ext["spin_ceilings"] = {str(J): {sp: ceiling(SPECIES[sp], ALPHAS_PRIMARY, J, taus, tabs) for sp in ("SM48", "Nf48")}
                            for J in (4, 6)}
    ext["spin_ceilings_no_insertion"] = {str(J): ceiling(SPECIES["SM48"], ALPHAS_PRIMARY, J, taus, tabs,
                                                         insertion="none") for J in (4, 6)}
    # materiality variants (J = 2, SM48 and Nf48)
    mat = {}
    for lab, kw in (("no_alpha_lt_1_insertion", {"insertion": "none"}), ("insertion_every_alpha", {"insertion": "all"}),
                    ("diag_without_s_channel_uv_im", {"diag_im_uv": False}),
                    ("converged_tau_sum", {"taukey": "converged"})):
        rr = {sp: ceiling(SPECIES[sp], ALPHAS_PRIMARY, 2, taus, tabs, **kw) for sp in ("SM48", "Nf48", "Nf48_photon")}
        rp = {lab2: {sp: rung_pass(mg, SPECIES[sp], ALPHAS_PRIMARY, 2, taus, tabs, **kw)["pass"]
                     for sp in ("SM48", "Nf48")} for lab2, mg in rungs.items() if lab2 in ("Lambda_SMG", "1e16_GeV",
                                                                                         "1e17_GeV", "M_P")}
        base = ceil["SM48"]["lambda_over_M_P"]
        v = rr["SM48"]["lambda_over_M_P"]
        mat[lab] = {"ceilings": rr, "rung_pass": rp,
                    "SM48_rel_shift": (fnum(abs(v - base) / base) if v is not None else None)}
    ext["materiality"] = mat
    # single-flavour elastic channels
    sr = {"Lambda_SMG": SMG_GEV, "1e16_GeV": 1e16, "1e17_GeV": 1e17, "M_P": MP_GEV}
    single = stage_single(tabs, sr)
    thr = 0.99 * 4.0099e17
    ext["single_flavour"] = {"summary": single_summary(single, thr), "n_rows": len(single["rows"]),
                             "threshold_GeV": thr}
    doc["single_flavour_rows"] = single["rows"]
    doc["extensions"] = ext

    # ---- flags for F1, F2, F3 ----------------------------------------------
    hw45_ok = bool(W45_SM48["han_willenbrock_j2"]["han_willenbrock_j2_symbolic_certified"])
    hw_rebuild_ok = bool(doc["hw"]["diagonal_matches_minus_1_3_12_over_120"] and doc["hw"]["c_W_SM48"] == "73/30")
    fail_mp = bool((not sweep["M_P"]["SM48"][2]["pass"]) and (not sweep["M_P"]["Nf48"][2]["pass"]))
    gate_fc = doc["live_gate_M_P"]["fail_closed_confirmed"]

    def rp(lab, extra=True):
        return bool(sweep[lab]["SM48"][2]["pass"] and sweep[lab]["Nf48"][2]["pass"] and extra)

    hs = doc["hispin_3x3"]
    sweep_lane = bool(len(rungs) >= 5 and hs["Lambda_SMG"]["lane"]["all_positive"] and hs["1e17_GeV"]["lane"]["all_positive"])
    sweep_rep = bool(len(rungs) >= 5 and hs["Lambda_SMG"]["repaired"]["all_positive"]
                     and hs["1e17_GeV"]["repaired"]["all_positive"])
    common = dict(ceil_sm48=ceil["SM48"], ceil_f48=ceil["Nf48"], ceil_f48g=ceil["Nf48_photon"], ratio_pure=ratio_pure,
                  pure_scaling_err=pure_scaling_err, fail_mp=fail_mp, gate_fc=gate_fc)
    f1 = p2_flags(hw45_ok and hw_rebuild_ok, sweep_lane, pass_smg=rp("Lambda_SMG"), pass_1e16=rp("1e16_GeV"),
                  pass_1e17=rp("1e17_GeV"), **common)
    f2 = p2_flags(hw45_ok and hw_rebuild_ok, sweep_rep, pass_smg=rp("Lambda_SMG"), pass_1e16=rp("1e16_GeV"),
                  pass_1e17=rp("1e17_GeV"), **common)

    def extra(lab):
        ok_spin = all(sweep[lab][sp][J]["pass"] for sp in ("SM48", "Nf48") for J in (4, 6))
        ok_single = all(r["class_" + lab] != "resolved_negative" for r in single["rows"] if r["variant"] == "lane")
        return bool(ok_spin and ok_single)

    f3 = p2_flags(hw45_ok and hw_rebuild_ok, sweep_lane, pass_smg=rp("Lambda_SMG", extra("Lambda_SMG")),
                  pass_1e16=rp("1e16_GeV", extra("1e16_GeV")), pass_1e17=rp("1e17_GeV", extra("1e17_GeV")), **common)
    doc["p2_flags"] = {"F1": f1, "F2": f2, "F3": f3, "w45_committed": W45_P2["gate_flags"],
                       "F3_extra_requirements": {lab: extra(lab) for lab in ("Lambda_SMG", "1e16_GeV", "1e17_GeV")}}

    # ---- trigger components ------------------------------------------------
    base = 4.0099e17
    hz = ext["horizon_full"]["alpha_max_100_5"]["lambda_GeV"]
    spin_low = [ext["spin_ceilings"][J][sp]["lambda_GeV"] for J in ("4", "6") for sp in ("SM48", "Nf48")]
    sf_low = [r["M_star_frozen_GeV"] for r in single["rows"] if r["M_star_frozen_GeV"] is not None
              and r["ImA_class"] in ("resolved_positive", "exact_zero", "resolved_negative")]  # lane and repaired
    trig_ceiling = bool((hz is not None and abs(hz - base) / base > 0.01)
                        or any(x is not None and x < 0.99 * base for x in spin_low)
                        or any(x < 0.99 * base for x in sf_low))
    flag_change = {lab: (mat[lab]["rung_pass"] != {k2: {sp: sweep[k2][sp][2]["pass"] for sp in ("SM48", "Nf48")}
                                                    for k2 in mat[lab]["rung_pass"]})
                   for lab in ("no_alpha_lt_1_insertion", "insertion_every_alpha", "diag_without_s_channel_uv_im")}
    shift = {lab: mat[lab]["SM48_rel_shift"] for lab in flag_change}
    trig_model = bool((not doc["hw"]["diagonal_matches_minus_1_3_12_over_120"])
                      or any(abs(f - 1.0) > 1e-12 for f in doc["hw"]["normalisation_factor_audit_over_w45_diag"])
                      or any(flag_change.values()) or any(x is None or x > 0.01 for x in shift.values()))
    doc["trigger_components"] = {
        "A.ceiling_horizon_conditional": trig_ceiling,
        "A.ceiling_horizon_conditional.parts": {"alpha_max_100_5_SM48_GeV": hz, "spin_ceilings_GeV": spin_low,
                                                "lowest_single_flavour_frozen_GeV": min(sf_low) if sf_low else None},
        "A.p2_model_inconsistency": trig_model,
        "A.p2_model_inconsistency.parts": {"hw_factor": doc["hw"]["normalisation_factor_audit_over_w45_diag"],
                                           "rung_flag_change": flag_change, "SM48_rel_shift": shift},
        "F_sets_p2_flags_equal_committed": {k: doc["p2_flags"][k] == W45_P2["gate_flags"] for k in ("F1", "F2", "F3")},
    }
    out = Path(args.out)
    out.parent.mkdir(parents=True, exist_ok=True)
    out.write_text(json.dumps(doc, indent=1, sort_keys=True, allow_nan=False) + "\n", encoding="utf-8")
    print(json.dumps(doc["trigger_components"], sort_keys=True, indent=1))
    print(json.dumps(doc["p2_flags"], sort_keys=True))
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
