"""W50-XCINF-EIKONAL probe tasks.

Each task runs inside a worker process (never in the process that reduces the audit verdict).
Workers import the unchanged W49 modules from their own lane path and evaluate them on audit
grids; audit-specific quantities (regulator variants, Wigner-Smith delays, resolved box phases,
ultra-fine one-sided slopes, species roots above the W49 horizons, exact saddles) are built on
top of those unchanged W49 functions.
"""
import json
import math
from pathlib import Path
import sys

import numpy as np

HERE = Path(__file__).resolve().parent
REPO = HERE.parents[1]
W49_LANE = REPO / "exploratory" / "wave49_cinf_eikonal_3pm_bridge"
DESIGN = json.loads((HERE / "design_gate.json").read_text())

_S = {}
EPS = float(np.finfo(float).eps)


# ---------------------------------------------------------------- worker setup
def init_worker():
    lane = str(W49_LANE)
    while lane in sys.path:
        sys.path.remove(lane)
    sys.path.insert(0, lane)
    from compat import ensure_kernels_compat

    ensure_kernels_compat()
    import cinf_kernel as CK
    import e1_spark as E1
    import e2_eikonal_3pm as E2

    _S.update(CK=CK, E1=E1, E2=E2, W=CK.W, UV=CK.UV, MU2_DEFAULT=float(CK.W.MU2))


def _mods():
    if not _S:
        init_worker()
    return _S["CK"], _S["E1"], _S["E2"], _S["W"]


# ---------------------------------------------------------------- grids (pure numpy, no W49 imports)
def focus_window(center, lo, hi, rel, n):
    a, b = max(lo, center * (1.0 - rel)), min(hi, center * (1.0 + rel))
    return np.linspace(a, b, n)


def dense_pw_alphas():
    c = DESIGN["p1"]["dense_pw"]
    lo, hi = c["alpha_range"]
    base = np.geomspace(lo, hi, 700)
    focus = [focus_window(a, lo, hi, c["focus_halfwidth_rel"], 121) for a in c["focus_alphas"]]
    return np.unique(np.round(np.r_[base, np.concatenate(focus)], 12))


def dense_e2_alphas():
    lo, hi = DESIGN["p2"]["dense_e2"]["alpha_range"]
    base = np.geomspace(lo, hi, 960)
    offs = np.array([1e-6, 1e-5, 1e-4, 1e-3, 3e-3, 1e-2, 3e-2])
    edges = np.array(DESIGN["p2"]["boundary"]["alphas"])
    near = np.concatenate([edges[:, None] * (1.0 - offs), edges[:, None] * (1.0 + offs)], axis=1).ravel()
    alphas = np.unique(np.round(np.r_[base, edges, near], 12))
    return alphas[(alphas >= lo) & (alphas <= hi)]


def dense_eta(n_geom):
    return np.unique(np.r_[np.geomspace(1.0, 10.0, n_geom), 1.0 + np.geomspace(1e-8, 0.01, 12)])


def variant_alphas():
    lo, hi = DESIGN["p2"]["dense_e2"]["alpha_range"]
    return np.geomspace(lo, hi, 320)


def ws_alphas():
    lo, hi = DESIGN["p2"]["dense_e2"]["alpha_range"]
    # interleaved with the dense grid: half-step offsets in log alpha
    g = np.geomspace(lo, hi, 331)
    return np.sqrt(g[:-1] * g[1:])


def tp_alphas():
    c = DESIGN["p2"]["tp"]
    return np.geomspace(c["alpha_min"], c["alpha_target"], 210)


BOX_ALPHAS = (1e-3, 1e-2, 0.1, 0.5, 1.0, 2.5, 10.0, 32.0, 100.0, 316.22776601683796, 1000.0)
BOX_B_OVER_RS = (1.0, 2.0, 5.0, 10.0)
SPECIES_ALPHAS = (100.5, 150.5, 200.5, 300.5, 500.5, 700.5, 1000.5)
SADDLE_CONFIGS = (
    (0.8, 200.0), (1.6, 200.0), (3.2, 250.0), (2.4, 240.0), (4.0, 300.0), (1.2, 220.0),
    (0.4, 100.0), (0.2, 150.0), (0.8, 300.0),
)


# ---------------------------------------------------------------- shared W49-definition helpers
def fd_steps():
    _, _, E2, _ = _mods()
    return tuple(E2.DESIGN["e2"]["relative_difference_steps"])


def delays_from(vals, e):
    """W49 centered-FD delay, FD error and margin layout (unchanged definitions)."""
    _, _, E2, _ = _mods()
    h, fh = fd_steps()
    center, l_v, r_v, fl, fr = vals
    raw = (r_v.real - l_v.real) / (2.0 * h * e)
    measured = (fr.real - fl.real) / (2.0 * fh * e)
    delay = E2.margin(measured)
    diff = measured - raw
    nch = len(E2.CHANNELS)
    err = np.column_stack((np.abs(diff[:, :nch]), np.max(np.abs(np.linalg.eigvalsh(E2.coupled(diff))), axis=1)))
    return delay, err, measured, raw


def phases_variant(alpha, mass, b, integ, variant="v0"):
    """Replica of W49 e2_eikonal_3pm.phases with one analytic term switched per variant."""
    from scipy.special import jv, k0, k1

    _, _, E2, W = _mods()
    q, a = integ
    b_arr = np.atleast_1d(np.asarray(b, dtype=float))
    b_m = b_arr * mass
    z = b_m[:, None] * q
    x = mass * mass
    s = alpha * x
    nch = len(E2.CHANNELS)
    out = np.empty((len(b_arr), nch + len(E2.PAIRS)), dtype=complex)
    out[:, :nch] = x * (jv(0, z) @ a[:nch].T)
    mu_b = math.sqrt(W.MU2) * b_m
    d_1pm = E2.GN * s * np.where(mu_b > 700.0, 0.0, k0(np.minimum(mu_b, 700.0)))
    c2 = {"reg2pm_c0p25": 0.25, "reg2pm_c4": 4.0}.get(variant, 1.0)
    d_2pm = (E2.GN * E2.GN * s) / (math.pi * (b_arr * b_arr + c2 / x))
    mu_f = 10.0 if variant == "reg3pm_mu10" else 1.0
    m_f = {"reg3pm_M2x": 2.0, "reg3pm_Mhalf": 0.5}.get(variant, 1.0)
    mub = mu_f * mu_b
    mb = m_f * b_m
    mub_k1 = np.where(mub > 700.0, 0.0, mub * k1(np.minimum(mub, 700.0)))
    mb_k1 = np.where(mb > 700.0, 0.0, mb * k1(np.minimum(mb, 700.0)))
    d_3pm = (2.0 * (E2.GN ** 3) * (s * s) / (b_arr * b_arr)) * (mub_k1 - mb_k1)
    if variant in ("no_2pm", "tree_only"):
        d_2pm = 0.0 * d_2pm
    if variant == "flip_2pm":
        d_2pm = -d_2pm
    if variant in ("no_3pm", "tree_only"):
        d_3pm = 0.0 * d_3pm
    if variant == "nonuniversal":
        d_1pm = 0.0 * d_1pm
    out[:, :nch] += (d_1pm + d_2pm + d_3pm)[:, None]
    for offset, nu in enumerate(E2.ORDERS, nch):
        out[:, offset] = x * (jv(nu, z) @ a[offset])
    return out


def _kernels(alpha, factors, order=128, spectral_order=16, use_regge=False):
    _, _, E2, _ = _mods()
    return [E2.kernel(alpha * f * f, order=order, spectral_order=spectral_order, use_regge=use_regge) for f in factors]


def _factors():
    h, fh = fd_steps()
    return (1.0, 1.0 - h, 1.0 + h, 1.0 - fh, 1.0 + fh)


# ---------------------------------------------------------------- task: dense linear partial waves
def task_dense_pw(alpha):
    CK, E1, _, _ = _mods()
    c1 = CK.waves_cinf(alpha, level=1, limit=120)
    c2 = CK.waves_cinf(alpha, level=2, limit=120)
    b1 = {(name, spin): mat for name, spin, mat in CK.linear_blocks(c1)}
    entries, negs = 0, []
    min_m, min_raw = float("inf"), float("inf")
    max_even, max_odd = -1, -1
    for name, spin, m2 in CK.linear_blocks(c2):
        m1 = b1[(name, spin)]
        im2 = (m2 - m2.conj().T) / 2j
        im1 = (m1 - m1.conj().T) / 2j
        e2 = float(np.linalg.eigvalsh(0.5 * (im2 + im2.conj().T))[0])
        e1 = float(np.linalg.eigvalsh(0.5 * (im1 + im1.conj().T))[0])
        scale = float(np.linalg.norm(m2, 2))
        err = abs(e2 - e1) + 1e-14 * max(1.0, scale)
        entries += 1
        min_m = min(min_m, e2 + 10.0 * err)
        min_raw = min(min_raw, e2)
        if e2 < -10.0 * err:
            negs.append([float(alpha), name, int(spin), e2, err])
        if spin % 2:
            max_odd = max(max_odd, int(spin))
        else:
            max_even = max(max_even, int(spin))
    rec = {
        "alpha": float(alpha),
        "entries": entries,
        "resolved_negs": negs,
        "min_lam_plus_10err": min_m,
        "min_raw_lam": min_raw,
        "max_even_two_j": max_even,
        "max_odd_two_j": max_odd,
    }
    return rec


def task_dense_pw_crosscheck(alpha):
    """Identity check of the audit loop against the unchanged W49 _eval_pw_alpha."""
    _, E1, _, _ = _mods()
    ref = E1._eval_pw_alpha(alpha)
    mine = task_dense_pw(alpha)
    same = (
        ref["entries"] == mine["entries"]
        and ref["min_lam_plus_10err"] == mine["min_lam_plus_10err"]
        and ref["min_raw_lam"] == mine["min_raw_lam"]
        and len(ref["resolved_negs"]) == len(mine["resolved_negs"])
    )
    return {"alpha": float(alpha), "identical": bool(same)}


# ---------------------------------------------------------------- task: dense W49-definition eikonal grid
def _pm_scope(alpha, mass, b):
    """|d delta_3PM/db| / |d delta_1PM/db| at the gated points (W49 analytic terms, central FD in b)."""
    from scipy.special import k0, k1

    _, _, E2, W = _mods()
    x = mass * mass
    s = alpha * x
    mu = math.sqrt(W.MU2) * mass

    def d1(bb):
        return E2.GN * s * k0(mu * bb)

    def d3(bb):
        return (2.0 * E2.GN ** 3 * s * s / (bb * bb)) * (mu * bb * k1(mu * bb) - mass * bb * k1(np.minimum(mass * bb, 700.0)))

    hb = 1e-5
    g1 = (d1(b * (1 + hb)) - d1(b * (1 - hb))) / (2 * hb * b)
    g3 = (d3(b * (1 + hb)) - d3(b * (1 - hb))) / (2 * hb * b)
    return float(np.max(np.abs(g3) / np.abs(g1)))


def task_dense_e2(alpha, do_quad):
    _, _, E2, _ = _mods()
    eta = dense_eta(84)
    _, rows, quad_errs, _, _ = E2._eval_alpha_row((0, float(alpha), eta, bool(do_quad)))
    pm = []
    for mass in E2.ALL_MASSES:
        e = mass * math.sqrt(alpha)
        b = E2.radius(e) * eta
        pm.append(_pm_scope(alpha, mass, b))
    return {"alpha": float(alpha), "rows": rows, "quad_errs": quad_errs, "pm_scope": pm, "eta_count": len(eta)}


# ---------------------------------------------------------------- task: regulator variants and v0 control
VARIANTS_DEFAULT = (
    "v0", "no_2pm", "no_3pm", "tree_only", "flip_2pm",
    "reg2pm_c0p25", "reg2pm_c4", "reg3pm_M2x", "reg3pm_Mhalf", "reg3pm_mu10", "nonuniversal",
)


def _variant_eval(alpha, variants, eta, check_identity, by_mode=False):
    _, _, E2, _ = _mods()
    factors = _factors()
    parts = _kernels(alpha, factors)
    out = {v: [] for v in variants}
    ident = 0.0
    for mass in E2.ALL_MASSES:
        e = mass * math.sqrt(alpha)
        b = E2.radius(e) * eta
        for v in variants:
            vals = [phases_variant(alpha * f * f, mass, b, p, v) for f, p in zip(factors, parts)]
            if check_identity and v == "v0":
                ref = [E2.phases(alpha * f * f, mass, b, integrands=p) for f, p in zip(factors, parts)]
                ident = max(ident, max(float(np.max(np.abs(r - m))) for r, m in zip(ref, vals)))
            delay, err, _, _ = delays_from(vals, e)
            rec = {
                "mass": float(mass),
                "points": int(len(b)),
                "min_delay": float(np.min(delay)),
                "min_delay_plus_err": float(np.min(delay + err)),
                "min_delay_minus_err": float(np.min(delay - err)),
            }
            if by_mode:
                rec["min_delay_by_mode"] = np.min(delay, axis=0).tolist()
            out[v].append(rec)
    return out, ident


def task_variants(alpha, mu2):
    _, _, E2, W = _mods()
    eta = E2.impact_ladder()
    if mu2 is None:
        out, ident = _variant_eval(alpha, VARIANTS_DEFAULT, eta, True)
        return {"alpha": float(alpha), "mu2": float(W.MU2), "variants": out, "identity_max_abs": ident}
    # W49's kernel carries the s-channel factor 1/(s - MU2) and 1/(1 - MU2/s). When the centered-FD
    # stencil s = alpha f^2 brackets MU2 the stencil straddles that pole and the delay is undefined
    # (at alpha = MU2 exactly the division is by zero), so the point is recorded as excluded, not evaluated.
    stencil = [float(alpha) * f * f for f in _factors()]
    if min(stencil) <= float(mu2) <= max(stencil):
        return {"alpha": float(alpha), "mu2": float(mu2), "variants": {"v0": []}, "identity_max_abs": 0.0,
                "excluded_pole": True}
    old = W.MU2
    try:
        W.MU2 = float(mu2)
        out, _ = _variant_eval(alpha, ("v0",), eta, False)
    finally:
        W.MU2 = old
    return {"alpha": float(alpha), "mu2": float(mu2), "variants": out, "identity_max_abs": 0.0,
            "excluded_pole": False}


def task_v0_control(alpha):
    _, _, E2, _ = _mods()
    out, ident = _variant_eval(alpha, ("v0",), E2.impact_ladder(), True, by_mode=True)
    return {"alpha": float(alpha), "rows": out["v0"], "identity_max_abs": ident}


def w49_alpha_ladder():
    _, _, E2, _ = _mods()
    return [float(a) for a in E2.alpha_ladder()]


# ---------------------------------------------------------------- task: coupled 3x3 Wigner-Smith delays
def task_ws(alpha):
    from scipy.linalg import expm

    _, _, E2, _ = _mods()
    h, fh = fd_steps()
    eta = np.geomspace(1.0, 10.0, 64)
    factors = _factors()
    parts = _kernels(alpha, factors)
    recs = []
    for mass in E2.ALL_MASSES:
        e = mass * math.sqrt(alpha)
        b = E2.radius(e) * eta
        vals = [E2.phases(alpha * f * f, mass, b, integrands=p) for f, p in zip(factors, parts)]
        blocks = [E2.coupled(v) for v in vals]
        smat = [np.array([expm(2j * blk) for blk in bl]) for bl in blocks]
        s_inv = np.linalg.inv(smat[0])

        def ws(sp, sm, step):
            q = -1j * s_inv @ ((sp - sm) / (2.0 * step * e))
            herm = 0.5 * (q + np.conj(np.transpose(q, (0, 2, 1))))
            return 0.5 * herm

        q_f = ws(smat[4], smat[3], fh)
        q_c = ws(smat[2], smat[1], h)
        lam_f = np.linalg.eigvalsh(q_f)
        err_ws = np.max(np.abs(np.linalg.eigvalsh(q_f - q_c)), axis=1)
        meas = (vals[4].real - vals[3].real) / (2.0 * fh * e)
        raw = (vals[2].real - vals[1].real) / (2.0 * h * e)
        lam_w = np.linalg.eigvalsh(E2.coupled(meas))
        err_w = np.max(np.abs(np.linalg.eigvalsh(E2.coupled(meas - raw))), axis=1)
        ws_pe = lam_f[:, 0] + err_ws
        w_me = lam_w[:, 0] - err_w
        flag = (ws_pe < 0.0) & (w_me > 0.0)
        recs.append({
            "mass": float(mass),
            "points": int(len(b)),
            "ws_min": float(np.min(lam_f[:, 0])),
            "ws_min_plus_err": float(np.min(ws_pe)),
            "w49_min": float(np.min(lam_w[:, 0])),
            "w49_min_minus_err": float(np.min(w_me)),
            "ws_negative_where_w49_positive": int(np.sum(flag)),
            "max_rel_gap_ws_vs_w49": float(np.max(np.abs(lam_f[:, 0] - lam_w[:, 0]) / np.maximum(1e-300, np.abs(lam_w[:, 0])))),
        })
    return {"alpha": float(alpha), "masses": recs}


# ---------------------------------------------------------------- task: ultra-fine boundary ladders
def task_boundary(alpha):
    _, _, E2, _ = _mods()
    cb = DESIGN["p2"]["boundary"]
    eta = dense_eta(116)
    h1s, h2s = cb["first_order_steps"], cb["second_order_steps"]
    _, fh = fd_steps()
    fac = {1.0}
    for h in h1s:
        fac |= {1.0 - h, 1.0 + h}
    for h in h2s:
        fac |= {1.0 - h, 1.0 + h, 1.0 - 2.0 * h, 1.0 + 2.0 * h}
    fac |= {1.0 - fh, 1.0 + fh}
    fac = sorted(fac)
    parts = dict(zip(fac, _kernels(alpha, fac)))
    first = [{"h": h, "gap": 0.0, "err": 0.0} for h in h1s]
    second = [{"h": h, "gap": 0.0} for h in h2s]
    phase_gap = 0.0
    for mass in E2.ALL_MASSES:
        e = mass * math.sqrt(alpha)
        b = E2.radius(e) * eta
        ph = {f: E2.phases(alpha * f * f, mass, b, integrands=parts[f]) for f in fac}
        c = ph[1.0]
        phase_gap = max(phase_gap, float(np.max(np.abs(ph[1.0 + fh] - ph[1.0 - fh]) / np.maximum(1.0, np.abs(c)))))
        for rec in first:
            h = rec["h"]
            cm, cp = ph[1.0 - h], ph[1.0 + h]
            ls = (c.real - cm.real) / (h * e)
            rs = (cp.real - c.real) / (h * e)
            sc = np.maximum(1.0, np.maximum(np.abs(ls), np.abs(rs)))
            rec["gap"] = max(rec["gap"], float(np.max(np.abs(ls - rs) / sc)))
            mag = np.maximum(np.abs(c), np.maximum(np.abs(cm), np.abs(cp)))
            rec["err"] = max(rec["err"], float(np.max(64.0 * EPS * mag / (h * e) / sc)))
        for rec in second:
            h = rec["h"]
            ls2 = (3.0 * c.real - 4.0 * ph[1.0 - h].real + ph[1.0 - 2.0 * h].real) / (2.0 * h * e)
            rs2 = (-3.0 * c.real + 4.0 * ph[1.0 + h].real - ph[1.0 + 2.0 * h].real) / (2.0 * h * e)
            sc2 = np.maximum(1.0, np.maximum(np.abs(ls2), np.abs(rs2)))
            rec["gap"] = max(rec["gap"], float(np.max(np.abs(ls2 - rs2) / sc2)))
    return {"alpha": float(alpha), "points": int(len(eta)), "phase_gap_scaled": phase_gap, "first": first, "second": second}


# ---------------------------------------------------------------- task: trans-Planckian sub-ceiling sweep
def task_tp(alpha):
    _, _, E2, _ = _mods()
    eta = dense_eta(116)
    mass = E2.SPECIES
    e = mass * math.sqrt(alpha)
    b = E2.radius(e) * eta
    factors = _factors()
    parts = _kernels(alpha, factors, use_regge=True)
    vals = [E2.phases(alpha * f * f, mass, b, integrands=p, use_regge=True) for f, p in zip(factors, parts)]
    delay, err, _, _ = delays_from(vals, e)
    excess, absorp = E2.contraction(vals[0])
    fine = E2.phases(alpha, mass, b, integrands=E2.kernel(alpha, order=256, spectral_order=32, use_regge=True), use_regge=True)
    quad = float(np.max(np.abs(fine - vals[0]) / np.maximum(1.0, np.abs(fine))))
    return {
        "alpha": float(alpha),
        "energy": float(e),
        "points": int(len(b)),
        "min_delay_by_mode": np.min(delay, axis=0).tolist(),
        "min_delay_minus_fd_error": float(np.min(delay - err)),
        "max_singular_excess_by_mode": np.max(excess, axis=0).tolist(),
        "min_absorption_scaled": float(absorp),
        "quad_err": quad,
    }


def task_tp_junction():
    _, _, E2, _ = _mods()
    CK = _S["CK"]
    alpha = DESIGN["p2"]["tp"]["alpha_min"]
    eta = dense_eta(116)
    mass = E2.SPECIES
    e = mass * math.sqrt(alpha)
    b = E2.radius(e) * eta
    h = 1e-4
    out = {"alpha": alpha, "points": int(len(b))}
    pole = {f: E2.phases(alpha * f * f, mass, b, integrands=E2.kernel(alpha * f * f, order=128)) for f in (1.0 - h, 1.0, 1.0 + h)}
    regge = {f: E2.phases(alpha * f * f, mass, b, integrands=E2.kernel(alpha * f * f, order=128, use_regge=True), use_regge=True) for f in (1.0 - h, 1.0, 1.0 + h)}
    out["phase_gap_scaled"] = float(np.max(np.abs(regge[1.0] - pole[1.0]) / np.maximum(1.0, np.abs(pole[1.0]))))
    ls_p = (pole[1.0].real - pole[1.0 - h].real) / (h * e)
    rs_p = (pole[1.0 + h].real - pole[1.0].real) / (h * e)
    rs_r = (regge[1.0 + h].real - regge[1.0].real) / (h * e)
    ls_r = (regge[1.0].real - regge[1.0 - h].real) / (h * e)
    sc = np.maximum(1.0, np.maximum(np.abs(ls_p), np.abs(rs_r)))
    out["slope_gap_scaled"] = float(np.max(np.abs(ls_p - rs_r) / sc))
    out["slope_fd_err"] = float(max(
        np.max(np.abs(ls_p - rs_p) / np.maximum(1.0, np.maximum(np.abs(ls_p), np.abs(rs_p)))),
        np.max(np.abs(ls_r - rs_r) / np.maximum(1.0, np.maximum(np.abs(ls_r), np.abs(rs_r)))),
    ))
    r, theta, _ = E2.momentum_rule(128)
    v_vor = CK.smear_cinf(alpha, theta, 1.0 - theta, n=24)
    v_reg = CK.smear_regge_cinf(alpha, theta)
    out["overlap_alpha1000"] = float(np.max(np.abs(v_vor - v_reg) / np.maximum(1.0, np.abs(v_vor))))
    return out


# ---------------------------------------------------------------- task: resolved model box at anchors
def composite_rule(resolution):
    """Log-mapped composite Gauss-Legendre rule in r on [r_lo, 1/sqrt(2)] (dr weights)."""
    _, _, _, _ = _mods()
    UV = _S["UV"]
    if resolution == 1:
        n_gl, decades, n_lin, r_lo = 24, 8, 48, 1e-10
    else:
        n_gl, decades, n_lin, r_lo = 48, 10, 96, 1e-12
    gx, gw = UV.gl(n_gl)
    r_nodes, r_w = [], []
    lo = math.log(r_lo)
    hi = math.log(1e-2)
    edges = np.linspace(lo, hi, decades + 1)
    for a, b in zip(edges[:-1], edges[1:]):
        y = 0.5 * (b - a) * gx + 0.5 * (b + a)
        r = np.exp(y)
        r_nodes.append(r)
        r_w.append(0.5 * (b - a) * gw * r)
    rmax = 1.0 / math.sqrt(2.0)
    edges = np.linspace(1e-2, rmax, n_lin + 1)
    for a, b in zip(edges[:-1], edges[1:]):
        r_nodes.append(0.5 * (b - a) * gx + 0.5 * (b + a))
        r_w.append(0.5 * (b - a) * gw)
    return np.concatenate(r_nodes), np.concatenate(r_w)


NODE_BLOCK = 512  # nodes per smear evaluation: caps a worker's peak memory near 200 MB on the composite rules


def integrands_at(alpha, r, dr_w, spectral_order):
    """Replica of W49 e2_eikonal_3pm.kernel at arbitrary r nodes, plus the W49 C-infinity box integrand.

    The nodes are independent, so they are evaluated in blocks of NODE_BLOCK to bound memory.
    """
    if len(r) > NODE_BLOCK:
        parts = [_integrands_block(alpha, r[i:i + NODE_BLOCK], dr_w[i:i + NODE_BLOCK], spectral_order)
                 for i in range(0, len(r), NODE_BLOCK)]
        return (np.concatenate([p[0] for p in parts]), np.concatenate([p[1] for p in parts], axis=1),
                np.concatenate([p[2] for p in parts], axis=1))
    return _integrands_block(alpha, r, dr_w, spectral_order)


def _integrands_block(alpha, r, dr_w, spectral_order):
    CK, _, E2, W = _mods()
    theta = r * r
    taper = np.exp(1.0 - 1.0 / (1.0 - 2.0 * theta))
    w = dr_w * r * taper
    at, au = alpha * theta, alpha * (1.0 - theta)
    s, t, u = alpha, -at, -au
    dv = CK.smear_cinf(alpha, theta, 1.0 - theta, spectral_order)
    fuv = dv / (s * at * au)
    pole = 1.0 / ((s - W.MU2) * (t - W.MU2) * (u - W.MU2))
    us = CK.S_uv_inf(s)[0]
    ut, uu = CK.S_uv_inf(t), CK.S_uv_inf(u)
    contact = us * (ut + uu) + ut * uu
    names = list(E2.CHANNELS) + list(E2.PAIRS)
    nch = len(E2.CHANNELS)
    p = np.array([W.polynomial(name, s, at, au) for name in names])
    diagonal = s * s / (at + W.MU2)
    high = p[:nch] / (s ** 4)
    correction = (high - 1.0) + (1.0 / (1.0 - W.MU2 / s) - 1.0) * high
    correction += high / (1.0 - W.MU2 / s) * (at - W.MU2) / (s + W.MU2 - at)
    a = p * fuv
    a[:nch] += diagonal * correction
    a[nch:] += p[nch:] * pole
    for ch in ("gg_pp", "gg_pm", "psipsi_pp", "psipsi_pm"):
        inv = s if ch.endswith("pp") else u
        a[E2.CHANNELS.index(ch)] += (inv * inv) * (CK.C_EH_INF if ch.startswith("gg") else CK.C_4PSI_INF) * contact
    a_box = 4.0 * W.MU2
    bs = W.S_box(s, a_box, 1.0)[0]
    bt, bu = W.S_box(t, a_box, 1.0), W.S_box(u, a_box, 1.0)
    box = 0.5 * (bs * (bt + bu) + bt * bu) * (1.0 + dv)
    q = r * math.sqrt(alpha)
    return q, a * w / (8.0 * math.pi), p * box * w / (8.0 * math.pi)


def _hankel(q, integ, mass, b):
    from scipy.special import jv

    _, _, E2, _ = _mods()
    nch = len(E2.CHANNELS)
    z = (np.atleast_1d(b) * mass)[:, None] * q
    out = np.empty((z.shape[0], nch + len(E2.PAIRS)), dtype=complex)
    out[:, :nch] = jv(0, z) @ integ[:nch].T
    for offset, nu in enumerate(E2.ORDERS, nch):
        out[:, offset] = jv(nu, z) @ integ[offset]
    return out


def _analytic_terms(alpha, mass, b):
    from scipy.special import k0, k1

    _, _, E2, W = _mods()
    x = mass * mass
    s = alpha * x
    b_m = np.atleast_1d(b) * mass
    mu_b = math.sqrt(W.MU2) * b_m
    d1 = E2.GN * s * np.where(mu_b > 700.0, 0.0, k0(np.minimum(mu_b, 700.0)))
    d2 = (E2.GN * E2.GN * s) / (math.pi * (np.atleast_1d(b) ** 2 + 1.0 / x))
    mub_k1 = np.where(mu_b > 700.0, 0.0, mu_b * k1(np.minimum(mu_b, 700.0)))
    mb_k1 = np.where(b_m > 700.0, 0.0, b_m * k1(np.minimum(b_m, 700.0)))
    d3 = (2.0 * (E2.GN ** 3) * (s * s) / (np.atleast_1d(b) ** 2)) * (mub_k1 - mb_k1)
    return d1, d2, d3


def _iteration(d0):
    """i delta_0^2: scalar for the diagonal channels, matrix square on the coupled 3x3 block."""
    _, _, E2, _ = _mods()
    it = 1j * d0 * d0
    blk = E2.coupled(d0)
    sq = 1j * np.einsum("nij,njk->nik", blk, blk)
    for i, col in enumerate(E2.DIAGONAL):
        it[:, col] = sq[:, i, i]
    for k, (i, j) in enumerate(((0, 1), (0, 2), (1, 2)), len(E2.CHANNELS)):
        it[:, k] = sq[:, i, j]
    return it


def task_box(alpha):
    _, _, E2, W = _mods()
    factors = _factors()
    nch = len(E2.CHANNELS)
    # identity: the replica integrands equal the unchanged W49 kernel on the W49 rule
    r128, theta128, w128 = E2.momentum_rule(128)
    UV = _S["UV"]
    gx, gw = UV.gl(128)
    rmax = 1.0 / math.sqrt(2.0)
    q_ref, a_ref = E2.kernel(alpha, order=128, spectral_order=16)
    q_rep, a_rep, _ = integrands_at(alpha, rmax * (gx + 1.0) / 2.0, rmax * gw / 2.0, 16)
    identity = float(np.max(np.abs(a_ref - a_rep)) / max(1e-300, float(np.max(np.abs(a_ref)))))
    rules = {res: composite_rule(res) for res in (1, 2)}
    integ = {}
    for res, (r, dr_w) in rules.items():
        so = 16 if res == 1 else 32
        integ[res] = [integrands_at(alpha * f * f, r, dr_w, so) for f in factors]
    anchors = []
    for mass in E2.ALL_MASSES:
        x = mass * mass
        e = mass * math.sqrt(alpha)
        b = E2.radius(e) * np.array(BOX_B_OVER_RS)
        res_out = {}
        for res in (1, 2):
            d0s, dbox, d3s, d2s = [], [], [], []
            for f, (q, a, bb) in zip(factors, integ[res]):
                lin = x * _hankel(q, a, mass, b)
                loop = x * x * _hankel(q, bb, mass, b)
                d1, d2, d3 = _analytic_terms(alpha * f * f, mass, b)
                lin[:, :nch] += d1[:, None]
                d0s.append(lin)
                dbox.append(loop)
                d3s.append(d3)
                d2s.append(d2)
            res_out[res] = (d0s, dbox, d3s, d2s)
        d0s, dbox, d3s, d2s = res_out[2]
        d0c, dboxc = res_out[1][0][0], res_out[1][1][0]
        res_rel = np.maximum(
            np.max(np.abs(d0s[0] - d0c) / np.maximum(1.0, np.abs(d0s[0])), axis=1),
            np.max(np.abs(dbox[0] - dboxc) / np.maximum(1.0, np.abs(dbox[0])), axis=1),
        )
        its = [_iteration(d0) for d0 in d0s]
        rem = [db - it for db, it in zip(dbox, its)]
        model = [d0 + rr for d0, rr in zip(d0s, rem)]
        for m, d3 in zip(model, d3s):
            m[:, :nch] += d3[:, None]
        w49 = [d0.copy() for d0 in d0s]
        for wv, d2, d3 in zip(w49, d2s, d3s):
            wv[:, :nch] += (d2 + d3)[:, None]
        unsub = [d0 + db for d0, db in zip(d0s, dbox)]
        for m, d3 in zip(unsub, d3s):
            m[:, :nch] += d3[:, None]
        dly_m, err_m, _, _ = delays_from(model, e)
        dly_w, err_w, _, _ = delays_from(w49, e)
        dly_u, err_u, _, _ = delays_from(unsub, e)
        r0 = rem[0]
        d2c = d2s[0]
        ident_res = np.abs((1j * d0s[0][:, :nch] ** 2).real + 2.0 * d0s[0][:, :nch].real * d0s[0][:, :nch].imag)
        ident_scale = np.maximum(1.0, np.abs(d0s[0][:, :nch]) ** 2)
        scale_im = np.maximum(1.0, np.maximum(np.max(np.abs(d0s[0]) ** 2, axis=1), np.max(np.abs(dbox[0]), axis=1)))
        single = [c for c in range(nch) if c not in E2.DIAGONAL]
        im_eigs = np.linalg.eigvalsh(E2.coupled(r0.imag))
        im_hi = np.maximum(np.max(r0.imag[:, single], axis=1), im_eigs[:, -1])
        im_lo = np.minimum(np.min(r0.imag[:, single], axis=1), im_eigs[:, 0])
        for k, bor in enumerate(BOX_B_OVER_RS):
            anchors.append({
                "alpha": float(alpha),
                "mass": float(mass),
                "b_over_rs": float(bor),
                "energy": float(e),
                "resolution_rel": float(res_rel[k]),
                "min_delay_iter_sub": float(np.min(dly_m[k])),
                "min_delay_iter_sub_plus_err": float(np.min(dly_m[k] + err_m[k])),
                "min_delay_iter_sub_minus_err": float(np.min(dly_m[k] - err_m[k])),
                "min_delay_unsubtracted": float(np.min(dly_u[k])),
                "min_delay_unsubtracted_plus_err": float(np.min(dly_u[k] + err_u[k])),
                "min_delay_w49": float(np.min(dly_w[k])),
                "min_delay_w49_minus_err": float(np.min(dly_w[k] - err_w[k])),
                "re_remainder_diag": r0[k, :nch].real.tolist(),
                "im_remainder_diag": r0[k, :nch].imag.tolist(),
                "delta_2pm_q": float(d2c[k]),
                "delta_3pm": float(d3s[0][k]),
                "delta0_abs_max": float(np.max(np.abs(d0s[0][k]))),
                "delta0_im_abs_max": float(np.max(np.abs(d0s[0][k].imag))),
                "delta_box_abs_max": float(np.max(np.abs(dbox[0][k]))),
                "re_box_diag": dbox[0][k, :nch].real.tolist(),
                "im_remainder_scaled_max": float(im_hi[k] / scale_im[k]),
                "im_remainder_scaled_min": float(im_lo[k] / scale_im[k]),
                "iteration_identity_rel": float(np.max(ident_res[k] / ident_scale[k])),
            })
    return {"alpha": float(alpha), "kernel_replica_rel": identity, "anchors": anchors,
            "nodes": [int(len(rules[1][0])), int(len(rules[2][0]))]}


# ---------------------------------------------------------------- task: species root above the W49 horizons
_C2 = {}


def _tau2(alpha, n_sum):
    CK, E1, _, _ = _mods()
    if "c2" not in _C2:
        _C2["c2"] = E1.c2_numeric_all(2200)
    c2 = _C2["c2"]
    re, im = 0.0, 0.0
    for n in range(1, n_sum + 1):
        y = alpha / n
        if CK.A_LO < y < CK.B_HI:
            im += n * c2[n] * float(CK.rho_inf(y))
        re += n * c2[n] * CK.hilbert_rho_inf(y)
    return complex(-alpha / (8.0 * math.pi) + 1.25 / math.pi * alpha * alpha * re, 1.25 * alpha * alpha * im)


def task_species(alpha):
    _, E1, _, _ = _mods()
    if abs(alpha - 100.5) < 1e-12:
        levels = (125, 250, 500, 1000)
    elif abs(alpha - DESIGN["p1"]["species_horizon"]["probe_horizon_alpha"]) < 1e-12:
        levels = tuple(DESIGN["p1"]["species_horizon"]["levels"])
    else:
        n0 = int(math.ceil(alpha))
        levels = (n0, 2 * n0)
    taus = [_tau2(alpha, n) for n in levels]
    out = {"alpha": float(alpha), "levels": list(levels), "tau": [[t.real, t.imag] for t in taus], "roots": []}
    for i in range(0, len(levels), 2):
        _, ra, rb = E1._species_alpha_worker((alpha, taus[i], taus[i + 1]))
        out["roots"].extend([ra, rb])
    return out


# ---------------------------------------------------------------- task: exact saddle-point cubic coefficient
def task_saddle():
    """Exact saddle of the W49 phase: k1, k3 from the x = M^2 scaling at fixed (alpha, b M), then
    sin(T/2) = k1 x cos(T/2) + k3 x^3 cos^3(T/2) solved by brentq and the cubic coefficient fitted."""
    from scipy.optimize import brentq

    _, _, E2, _ = _mods()
    xs = np.linspace(0.02, 0.5, 25)
    sigma_max = 0.25 * DESIGN["p3"]["theta_3pm_tol"] * DESIGN["p3"]["theta_3pm_target_bJ"]
    out = []

    def k_fit(alpha_f, bm, y, sel):
        basis = np.column_stack((xs[sel], xs[sel] ** 3))
        coef, *_ = np.linalg.lstsq(basis, y[sel], rcond=None)
        k1 = float(coef[0] / (-E2.GN * alpha_f / bm))
        k3 = float(coef[1] / (-4.0 * (E2.GN ** 3) * (alpha_f ** 2) / (bm ** 3)))
        resid = float(np.max(np.abs(basis @ coef - y[sel])) / np.max(np.abs(y[sel])))
        return k1, k3, resid

    for alpha_f, bm in SADDLE_CONFIGS:
        integ = E2.kernel(alpha_f, order=512, spectral_order=32)
        slopes = []
        for h_b in (4e-3, 2e-3):
            col = []
            for x0 in xs:
                m0 = math.sqrt(x0)
                b0 = bm / m0
                pts = b0 * (1.0 + h_b * np.array([-3.0, -2.0, -1.0, 1.0, 2.0, 3.0]))
                v = E2.phases(alpha_f, m0, pts, integrands=integ, include_quantum_2pm=False)[:, 0].real
                col.append((-v[0] + 9.0 * v[1] - 45.0 * v[2] + 45.0 * v[3] - 9.0 * v[4] + v[5]) / (60.0 * h_b * b0))
            slopes.append(np.array(col) / np.sqrt(xs))
        rich = slopes[1] + (slopes[1] - slopes[0]) / (2 ** 6 - 1)
        allx = np.ones(len(xs), dtype=bool)
        even = np.arange(len(xs)) % 2 == 0
        k1, k3, resid = k_fit(alpha_f, bm, rich, allx)
        alt = [k_fit(alpha_f, bm, slopes[0], allx), k_fit(alpha_f, bm, slopes[1], allx),
               k_fit(alpha_f, bm, rich, even), k_fit(alpha_f, bm, rich, ~even)]
        sig_k1 = max(abs(a[0] - k1) for a in alt)
        sig_k3 = max(abs(a[1] - k3) for a in alt)

        def theta_bj(xr):
            f = lambda th: math.sin(0.5 * th) - k1 * xr * math.cos(0.5 * th) - k3 * xr ** 3 * math.cos(0.5 * th) ** 3
            return brentq(f, 0.0, 1.0, xtol=1e-300, rtol=4 * EPS, maxiter=500)

        xr = np.array([2e-3, 3e-3, 4e-3, 5e-3, 6e-3])
        th = np.array([theta_bj(v) for v in xr])
        c3_bj = float(np.polyfit(xr ** 2, (th - 2.0 * k1 * xr) / xr ** 3, 1)[-1])
        sigma_c3 = 2.0 * sig_k3 + 2.0 * k1 * k1 * sig_k1
        asymptotic = abs(k1 - 1.0) <= 1e-5
        resolved = sigma_c3 <= sigma_max
        out.append({
            "alpha": alpha_f,
            "b_times_m": bm,
            "k1": k1,
            "k3": k3,
            "sigma_k1": sig_k1,
            "sigma_k3": sig_k3,
            "sigma_c3": sigma_c3,
            "asymptotic": bool(asymptotic),
            "resolved": bool(resolved),
            "used": bool(asymptotic and resolved),
            "coeff_bJ": c3_bj,
            "coeff_bJ_closed_form": 2.0 * k3 - 2.0 * k1 ** 3 / 3.0,
            "coeff_be": 2.0 * k3 + k1 ** 3 / 3.0,
            "coeff_sin": 2.0 * k3,
            "fit_rel_residual": resid,
        })
    return {"configs": out, "rule": "used = |k1 - 1| <= 1e-5 (asymptotic: non-universal remainder negligible) and sigma_c3 <= tol/4 in absolute c3 (step-size and x-subset jackknife)", "sigma_max": sigma_max}


TASKS = {
    "dense_pw": task_dense_pw,
    "dense_pw_cross": task_dense_pw_crosscheck,
    "dense_e2": task_dense_e2,
    "variants": task_variants,
    "v0_control": task_v0_control,
    "ws": task_ws,
    "boundary": task_boundary,
    "tp": task_tp,
    "tp_junction": task_tp_junction,
    "box": task_box,
    "species": task_species,
    "saddle": task_saddle,
}


TASK_TIMEOUT_S = 2400  # a task still running after this raises TimeoutError and is recorded as a task error


def _on_alarm(signum, frame):
    raise TimeoutError(f"task exceeded {TASK_TIMEOUT_S} s")


def run_task(spec):
    import signal

    kind, args = spec
    signal.signal(signal.SIGALRM, _on_alarm)
    signal.alarm(TASK_TIMEOUT_S)
    try:
        return kind, args, TASKS[kind](*args)
    finally:
        signal.alarm(0)
