"""Independent profile fits, freezing-prior check, robustness drops and chi-bar-squared calibration.

Every constrained optimum is found by enumerating the interior and each boundary face of the
convex constraint set as separate bounded least-squares problems (no SLSQP), with multi-starts.
"""

from __future__ import annotations

import argparse
import math
import time

import numpy as np
from scipy.optimize import least_squares
from scipy.stats import chi2 as chi2dist, norm

import cosmo_core as cc
from audit_common import TRACK15E_MIRROR, merge_section, read_json

BASE_START = np.array([0.31, 67.5, 0.0225, 0.78])


def _ls(model, data, x0, lo, hi, wrap=None):
    """Bounded least squares on whitened residuals; wrap maps reduced parameters to theta."""
    wrap = wrap or (lambda v: v)

    def fun(v):
        r, p = cc.whitened(model, wrap(v), data)
        if p["early_de"] > cc.EARLY_DE_CAP:
            r = np.concatenate([r, [1e3 * (p["early_de"] - cc.EARLY_DE_CAP)]])
        else:
            r = np.concatenate([r, [0.0]])
        return r

    x0 = np.clip(np.asarray(x0, float), np.asarray(lo) + 1e-9, np.asarray(hi) - 1e-9)
    res = least_squares(fun, x0, bounds=(lo, hi), method="trf", x_scale="jac", xtol=1e-12,
                        ftol=1e-13, gtol=1e-12, max_nfev=3000, diff_step=1e-6)
    theta = wrap(res.x)
    return float(2 * res.cost), theta, res


def _box(model):
    b = cc.BASE_BOUNDS + cc.EXTRA_BOUNDS[model]
    return [x[0] for x in b], [x[1] for x in b]


def fit_lcdm(data, start=None):
    lo, hi = _box("LCDM")
    return _ls("LCDM", data, BASE_START if start is None else start[:4], lo, hi)


def fit_cpl(data, starts=((-0.8, -0.7), (-1.0, 0.0), (-0.9, -0.3), (-0.6, -1.4))):
    lo, hi = _box("CPL")
    best = None
    for w0, wa in starts:
        out = _ls("CPL", data, np.r_[BASE_START, w0, wa], lo, hi)
        if best is None or out[0] < best[0]:
            best = out
    return best


def fit_cpl_nonphantom(data):
    """Convex region {w0 >= -1, w0 + wa >= -1}: interior, both faces and the vertex."""
    cands = {}
    lo, hi = _box("CPL")
    interior = fit_cpl(data)
    w0, wa = interior[1][4:6]
    if w0 >= -1 and w0 + wa >= -1:
        cands["interior"] = interior
    # face A: w0 + wa = -1, w0 in [-1, -0.35]
    blo, bhi = _box("LCDM")
    wrapA = lambda v: np.r_[v[:4], v[4], -1 - v[4]]
    cands["face_w0_plus_wa"] = min((_ls("CPL", data, np.r_[BASE_START, s], blo + [-1.0], bhi + [-0.35], wrapA)
                                    for s in (-0.95, -0.85, -0.7)), key=lambda t: t[0])
    # face B: w0 = -1, wa in [0, 1.5]
    wrapB = lambda v: np.r_[v[:4], -1.0, v[4]]
    cands["face_w0"] = min((_ls("CPL", data, np.r_[BASE_START, s], blo + [0.0], bhi + [1.5], wrapB)
                            for s in (0.05, 0.3)), key=lambda t: t[0])
    vtx = fit_lcdm(data)
    cands["vertex"] = (vtx[0], np.r_[vtx[1], -1.0, 0.0], vtx[2])
    key = min(cands, key=lambda k: cands[k][0])
    return cands[key], key, {k: v[0] for k, v in cands.items()}


def fit_thawing(data):
    lo, hi = _box("thawing")
    return min((_ls("thawing", data, np.r_[BASE_START, a], lo, hi) for a in (0.05, 0.15, 0.4)),
               key=lambda t: t[0])


def fit_relaxation(data, box="freezing", starts=((0.2, 1.0), (0.05, 3.0), (0.3, 0.6), (0.45, 6.0))):
    """Relaxation ODE without the local freezing condition (box only)."""
    model = "relaxation_free"
    b = cc.BASE_BOUNDS + cc.EXTRA_BOUNDS[box]
    lo, hi = [x[0] for x in b], [x[1] for x in b]
    return min((_ls(model, data, np.r_[BASE_START, f, q], lo, hi) for f, q in starts), key=lambda t: t[0])


def fit_freezing(data, box="freezing"):
    """Freezing arm: relaxation ODE with w_a >= 0. Interior and the w_a = 0 boundary surface."""
    interior = fit_relaxation(data, box)
    cands = {}
    if cc.freezing_margin(interior[1]) >= 0:
        cands["interior"] = interior
    b = cc.BASE_BOUNDS + cc.EXTRA_BOUNDS[box]
    flo, fhi = b[4]
    qlo, qhi = b[5]

    def wrap(v):
        q = cc.freezing_boundary_q(v[0], v[1], v[4])
        return np.r_[v[:5], min(max(q, qlo), qhi)]

    lo = [x[0] for x in cc.BASE_BOUNDS] + [max(flo, 1e-6)]
    hi = [x[1] for x in cc.BASE_BOUNDS] + [fhi]
    cands["wa_zero_boundary"] = min((_ls("relaxation_free", data, np.r_[BASE_START, f], lo, hi, wrap)
                                     for f in (0.1, 0.25, 0.4)), key=lambda t: t[0])
    vtx = fit_lcdm(data)
    cands["lcdm_limit"] = (vtx[0], np.r_[vtx[1], 0.0, 1.0], vtx[2])
    key = min(cands, key=lambda k: cands[k][0])
    return cands[key], key, {k: v[0] for k, v in cands.items()}, interior


def profile_w0wa(data, w0, wa, start):
    blo, bhi = _box("LCDM")
    wrap = lambda v: np.r_[v[:4], w0, wa]
    return _ls("CPL", data, start, blo, bhi, wrap)


def cone_weights(data, center_theta):
    """Profile Fisher matrix in (w0, wa) at the vertex and the chi-bar-squared weights of the cone."""
    h = np.array([0.02, 0.08])
    start = center_theta[:4]
    f = {}
    for i in (-1, 0, 1):
        for j in (-1, 0, 1):
            f[(i, j)] = profile_w0wa(data, -1 + i * h[0], j * h[1], start)[0]
    hess = np.zeros((2, 2))
    hess[0, 0] = (f[(1, 0)] - 2 * f[(0, 0)] + f[(-1, 0)]) / h[0] ** 2
    hess[1, 1] = (f[(0, 1)] - 2 * f[(0, 0)] + f[(0, -1)]) / h[1] ** 2
    hess[0, 1] = hess[1, 0] = (f[(1, 1)] - f[(1, -1)] - f[(-1, 1)] + f[(-1, -1)]) / (4 * h[0] * h[1])
    fisher = hess / 2
    evals, evecs = np.linalg.eigh(fisher)
    root = evecs @ np.diag(np.sqrt(np.maximum(evals, 1e-12))) @ evecs.T
    d1, d2 = root @ np.array([1.0, -1.0]), root @ np.array([0.0, 1.0])
    angle = math.acos(float(d1 @ d2 / np.linalg.norm(d1) / np.linalg.norm(d2)))
    cov = np.linalg.inv(fisher)
    return {"fisher_w0wa": fisher, "sigma_w0": math.sqrt(cov[0, 0]), "sigma_wa": math.sqrt(cov[1, 1]),
            "corr": cov[0, 1] / math.sqrt(cov[0, 0] * cov[1, 1]), "cone_angle_rad": angle,
            "weights_chi2_0_1_2": [angle / (2 * math.pi), 0.5, (math.pi - angle) / (2 * math.pi)]}


def chibar_p(t, weights):
    return float(weights[1] * chi2dist.sf(t, 1) + weights[2] * chi2dist.sf(t, 2))


def one_sided_z(p):
    return float(norm.isf(p))


def laplace_crossing(data, theta_cpl):
    """Gaussian (profile-Hessian) approximation to P(crossing in 0 <= z <= 2.5) under unrestricted CPL."""
    w0, wa = theta_cpl[4:6]
    h = np.array([0.01, 0.04])
    start = theta_cpl[:4]
    f = {}
    for i in (-1, 0, 1):
        for j in (-1, 0, 1):
            f[(i, j)] = profile_w0wa(data, w0 + i * h[0], wa + j * h[1], start)[0]
    hess = np.zeros((2, 2))
    hess[0, 0] = (f[(1, 0)] - 2 * f[(0, 0)] + f[(-1, 0)]) / h[0] ** 2
    hess[1, 1] = (f[(0, 1)] - 2 * f[(0, 0)] + f[(0, -1)]) / h[1] ** 2
    hess[0, 1] = hess[1, 0] = (f[(1, 1)] - f[(1, -1)] - f[(-1, 1)] + f[(-1, -1)]) / (4 * h[0] * h[1])
    cov = np.linalg.inv(hess / 2)
    rng = np.random.default_rng(2026)
    draws = rng.multivariate_normal([w0, wa], cov, size=400000)
    wz = draws[:, 0] + draws[:, 1] * 2.5 / 3.5
    cross = np.mean((draws[:, 0] + 1) * (wz + 1) < 0)
    return {"sigma_w0": math.sqrt(cov[0, 0]), "sigma_wa": math.sqrt(cov[1, 1]),
            "corr": cov[0, 1] / math.sqrt(cov[0, 0] * cov[1, 1]), "P_crossing_laplace": float(cross)}


def run_case(sn_name, quick=False):
    t0 = time.time()
    data = cc.Data(sn_name)
    ref = read_json(TRACK15E_MIRROR / "cosmology_results.json")["groups"]["DR2 " + sn_name]
    out = {"n_sn": data.n_sn, "n_data": data.n_data(), "manifest_files_verified": data.all_verified,
           "manifest_count": data.manifest_count, "loader_sha256": data.loader_sha256,
           "manifest_sha256": data.manifest_sha256}
    if sn_name == "Pantheon+":
        out["pantheon_calibrators_with_zHD_gt_0p01"] = data.pantheon_calibrators_kept
    fits = {}
    l = fit_lcdm(data)
    fits["LambdaCDM"] = {"chi2": l[0], "theta": l[1]}
    c = fit_cpl(data)
    fits["CPL"] = {"chi2": c[0], "theta": c[1]}
    npc, npkey, npall = fit_cpl_nonphantom(data)
    fits["CPL_nonphantom"] = {"chi2": npc[0], "theta": npc[1], "active_piece": npkey, "pieces": npall}
    th = fit_thawing(data)
    fits["thawing"] = {"chi2": th[0], "theta": th[1]}
    fz, fkey, fall, relax = fit_freezing(data)
    fits["freezing"] = {"chi2": fz[0], "theta": fz[1], "active_piece": fkey, "pieces": fall,
                        "freezing_margin_at_best": cc.freezing_margin(fz[1])}
    out["fits"] = fits
    table = {}
    for m in ("freezing", "thawing", "CPL_nonphantom", "CPL"):
        mine = fits[m]["chi2"] - fits["LambdaCDM"]["chi2"]
        theirs = ref[m]["chi2"] - ref["LambdaCDM"]["chi2"]
        table[m] = {"delta_chi2_audit": mine, "delta_chi2_15E": theirs, "difference": mine - theirs}
    out["delta_chi2_table"] = table
    out["absolute_chi2_vs_15E"] = {m: fits[m]["chi2"] - ref[m]["chi2"] for m in fits}
    nested = fits["CPL_nonphantom"]["chi2"] - fits["CPL"]["chi2"]
    out["phantom_nested_delta_chi2"] = nested
    # freezing prior / cap analysis
    out["freezing_prior_check"] = {
        "relaxation_without_wa_condition_chi2_delta_vs_LCDM": relax[0] - fits["LambdaCDM"]["chi2"],
        "relaxation_without_wa_condition_theta": relax[1],
        "relaxation_without_wa_condition_margin": cc.freezing_margin(relax[1]),
        "freezing_best_f0_q": fits["freezing"]["theta"][4:6],
        "box_f0": cc.EXTRA_BOUNDS["freezing"][0], "box_q": cc.EXTRA_BOUNDS["freezing"][1]}
    if not quick:
        wide_relax = fit_relaxation(data, box="relaxation_free",
                                    starts=((0.2, 1.0), (0.6, 0.3), (0.8, 0.1), (0.05, 20.0)))
        wide_frz = fit_freezing(data, box="relaxation_free")
        out["freezing_prior_check"].update({
            "wide_box": cc.EXTRA_BOUNDS["relaxation_free"],
            "freezing_wide_box_delta_vs_LCDM": wide_frz[0][0] - fits["LambdaCDM"]["chi2"],
            "freezing_wide_box_theta": wide_frz[0][1],
            "relaxation_wide_box_delta_vs_LCDM": wide_relax[0] - fits["LambdaCDM"]["chi2"],
            "relaxation_wide_box_theta": wide_relax[1],
            "relaxation_wide_box_wa_margin": cc.freezing_margin(wide_relax[1])})
        # w0, wa of the relaxation fits from finite differences of w(x) at x = 0
        for key in ("relaxation_without_wa_condition_theta", "relaxation_wide_box_theta"):
            t = np.asarray(out["freezing_prior_check"][key])
            bg = cc.Background("relaxation_free", t[0], t[1], t[2], tuple(t[4:6]))
            _, w = bg.de(np.array([0.0, 1e-4]))
            out["freezing_prior_check"][key.replace("theta", "w0_wa")] = [float(w[0]), float((w[1] - w[0]) / 1e-4)]
        # robustness: drop f sigma_8, drop compressed CMB
        robust = {}
        for label, kw in (("no_fsigma8", {"use_rsd": False}), ("no_cmb", {"use_cmb": False})):
            d2 = cc.Data(sn_name, **kw)
            a = fit_cpl(d2)
            b = fit_cpl_nonphantom(d2)[0]
            l2 = fit_lcdm(d2)
            robust[label] = {"phantom_nested_delta_chi2": b[0] - a[0],
                             "cpl_vs_lcdm_delta_chi2": a[0] - l2[0]}
        out["robustness"] = robust
        cw = cone_weights(data, fits["LambdaCDM"]["theta"])
        out["chibar"] = cw
        out["chibar"].update({
            "p_vertex_least_favourable": chibar_p(nested, cw["weights_chi2_0_1_2"]),
            "p_face_half_chi2_1": float(0.5 * chi2dist.sf(nested, 1)),
            "p_chi2_2_naive": float(chi2dist.sf(nested, 2))})
        for k in ("p_vertex_least_favourable", "p_face_half_chi2_1", "p_chi2_2_naive"):
            out["chibar"]["z_one_sided_" + k] = one_sided_z(out["chibar"][k])
        out["cpl_vs_lcdm"] = {"delta_chi2": fits["CPL"]["chi2"] - fits["LambdaCDM"]["chi2"],
                              "p_chi2_2": float(chi2dist.sf(fits["LambdaCDM"]["chi2"] - fits["CPL"]["chi2"], 2))}
        out["cpl_vs_lcdm"]["z_two_sided_equiv"] = float(norm.isf(out["cpl_vs_lcdm"]["p_chi2_2"] / 2))
        out["laplace"] = laplace_crossing(data, fits["CPL"]["theta"])
        out["derived_vs_unrestricted_cpl"] = {
            "freezing_minus_cpl_chi2": fits["freezing"]["chi2"] - fits["CPL"]["chi2"],
            "thawing_minus_cpl_chi2": fits["thawing"]["chi2"] - fits["CPL"]["chi2"]}
    out["seconds"] = time.time() - t0
    return out


def main(quick=False):
    result = {}
    for sn in ("DES-SN5YR", "Pantheon+"):
        result[sn] = run_case(sn, quick)
        print(sn, {m: round(v["delta_chi2_audit"], 3) for m, v in result[sn]["delta_chi2_table"].items()},
              "nested", round(result[sn]["phantom_nested_delta_chi2"], 3), round(result[sn]["seconds"], 1), "s",
              flush=True)
    merge_section("cosmology", result)
    return result


if __name__ == "__main__":
    parser = argparse.ArgumentParser()
    parser.add_argument("--quick", action="store_true")
    main(parser.parse_args().quick)
