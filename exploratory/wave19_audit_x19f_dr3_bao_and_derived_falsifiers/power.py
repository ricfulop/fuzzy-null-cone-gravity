"""Audit X19F task 3: power of Track 19F's frozen BAO rule, attribution, and a blind multi-bin addendum.

Everything here is re-derived from the written protocol (inputs/x19f_protocol_32bc5ed.json), DESI DR2
(inputs/desi_dr2_bao_*.txt), and this audit's own CAMB path (prediction_camb.json). Track 19F code is not
imported. Writes power_audit.json (addendum_proposal.json is built from it by addendum_spec.py).
"""
import itertools
import json
import sys
from math import erfc, factorial, log10, sqrt
from pathlib import Path

import numpy as np
from scipy.optimize import brentq
from scipy.stats import chi2, ncx2, norm

ROOT = Path(__file__).resolve().parent
sys.dont_write_bytecode = True
sys.path.insert(0, str(ROOT))
import bao_core as bc  # noqa: E402

ALPHA_FW = erfc(3.0 / sqrt(2.0))  # two-sided 3 sigma familywise
REFS = ("LCDM", "DES-SN5YR", "Pantheon+", "Union3")
RHO_GRID = np.linspace(0.60, 0.85, 26)
N_MC = 400_000
SEED = 19_2026_1203


def zcrit(slots, two_sided):
    return float(norm.isf(ALPHA_FW / slots / (2 if two_sided else 1)))


# ----------------------------------------------------------------------------- inputs
def load_inputs(use_19f_jacobian=False):
    z, y2, kind, c2 = bc.load_dr2()
    i = bc.target_index(z, kind)
    camb = json.loads((ROOT / "prediction_camb.json").read_text())
    frozen = json.loads((ROOT / "inputs/x19f_dr3_preregistration_32bc5ed.json").read_text())
    protocol = json.loads((ROOT / "inputs/x19f_protocol_32bc5ed.json").read_text())
    if use_19f_jacobian:
        mu = np.array(frozen["planck_propagation"]["mean_DR2_vector"])
        sp = np.array(frozen["planck_propagation"]["covariance_DR2_vector"])
    else:
        mu = np.array(camb["lcdm_planck"]["vector"])
        sp = np.array(camb["lcdm_planck"]["vector_covariance"])
    gain = sp @ np.linalg.inv(sp + c2)
    m_post = mu + gain @ (y2 - mu)
    p_post = sp - gain @ sp
    chol = np.linalg.cholesky(c2)
    white = lambda r: float(np.linalg.norm(np.linalg.solve(chol, r)))
    refs = {"LCDM": {"mu": mu, "Sigma": sp, "post_mean": m_post, "post_cov": p_post,
                     "sigma_planck": float(sqrt(sp[i, i])), "wnorm": white(y2 - m_post)}}
    for sn in REFS[1:]:
        v = np.array(camb["cpl_c4"][sn]["vector"])
        refs[sn] = {"mu": v, "Sigma": np.zeros_like(c2), "post_mean": v, "post_cov": np.zeros_like(c2),
                    "sigma_planck": 0.0, "wnorm": white(y2 - v)}
    lcdm_c4 = {sn: np.array(camb["lcdm_c4"][sn]["vector"]) for sn in REFS[1:]}
    jw = np.array(camb["lcdm_planck"]["jacobian_w0_wa_fixed_cmb"])
    return {"z": z, "y2": y2, "kind": kind, "c2": c2, "i": i, "refs": refs, "frozen": frozen,
            "protocol": protocol, "lcdm_c4": lcdm_c4, "jw": jw}


# ----------------------------------------------------------------------------- frozen rule (single bin)
def scalar_ref(inp, key):
    r, i = inp["refs"][key], inp["i"]
    return {"pre": float(r["mu"][i]), "sigma_planck": r["sigma_planck"], "latent": float(r["post_mean"][i]),
            "P": float(r["post_cov"][i, i]), "wnorm": r["wnorm"]}


def cond_moments(ref, x, s2, sy, rho):
    b = rho * sy / s2
    return b * x + (1 - b) * ref["latent"], sqrt(sy**2 * (1 - rho**2) + (1 - b) ** 2 * ref["P"])


def guard_interval(ref, x, s2, sy, band, z, kernel=0.02, row_frac=0.02, pads=True):
    """DR2-conditional acceptance interval exactly as described in the protocol text."""
    means = [cond_moments(ref, x, s2, sy, r)[0] for r in band]
    # variance s^2(b) = sy^2 - b^2 s2^2 + (1-b)^2 P is concave in b; maximise over the band
    grid = np.linspace(band[0], band[1], 2001)
    smax = max(cond_moments(ref, x, s2, sy, r)[1] for r in grid)
    if not pads:
        return [min(means) - z * smax, max(means) + z * smax]
    h = row_frac * sy
    wmax = max(abs(1 - r * sy / s2) for r in band)
    var = smax**2 + 2 * wmax * sqrt(ref["P"]) * h
    width = z * sqrt(var) + kernel + h * ref["wnorm"]
    return [min(means) - width, max(means) + width]


def anchor_interval(ref, sy, z, kernel=0.02):
    width = z * sqrt(sy**2 + ref["sigma_planck"] ** 2) + kernel
    return [ref["pre"] - width, ref["pre"] + width]


def frozen_intervals(inp, route, s2=None, ratio=None, z=None, guard=True, kernel=0.02, pads=True,
                     use_anchor=True):
    proto = inp["protocol"]
    s2 = s2 if s2 is not None else sqrt(inp["c2"][inp["i"], inp["i"]])
    ratio = ratio if ratio is not None else (proto["volume_forecast"]["independent_increment_ratio_to_dr2"]
                                             if route == "A" else proto["volume_forecast"]["full_ratio_to_dr2"])
    sy = s2 / sqrt(ratio)
    band = proto["routes"][route]["rho_range"]
    z = z if z is not None else zcrit(8, True)
    x = float(inp["y2"][inp["i"]])
    out = {}
    for key in REFS:
        ref = scalar_ref(inp, key)
        g = guard_interval(ref, x, s2, sy, band, z, kernel, pads=pads)
        if route == "A" and use_anchor:
            a = anchor_interval(ref, sy, z, kernel)
            out[key] = [min(g[0], a[0]), max(g[1], a[1])] if guard else a
        else:
            out[key] = g
    return out, sy


def mass_outside(iv, mean, sd):
    return float(norm.cdf(iv[0], mean, sd) + norm.sf(iv[1], mean, sd))


def outcomes(iv_l, iv_u, mean, sd):
    """Exact Gaussian mass of the four headline labels for two intervals."""
    edges = sorted({-np.inf, np.inf, *iv_l, *iv_u})
    res = {"NEITHER_REJECTED": 0.0, "LCDM_ONLY_REJECTED": 0.0, "UNION3_C4_ONLY_REJECTED": 0.0, "BOTH_REJECTED": 0.0}
    names = list(res)
    for lo, hi in zip(edges, edges[1:]):
        c = 0.5 * (lo + hi) if np.isfinite(lo) and np.isfinite(hi) else (hi - 1 if np.isfinite(hi) else lo + 1)
        st = int(not iv_l[0] <= c <= iv_l[1]) + 2 * int(not iv_u[0] <= c <= iv_u[1])
        res[names[st]] += float(norm.cdf(hi, mean, sd) - norm.cdf(lo, mean, sd))
    return res


def frozen_power(inp):
    proto = inp["protocol"]
    s2 = sqrt(inp["c2"][inp["i"], inp["i"]])
    x = float(inp["y2"][inp["i"]])
    out = {}
    frozen_iv = {r: inp["frozen"]["routes"][r]["acceptance_intervals"] for r in ("A", "B")}
    for route in ("A", "B"):
        iv, sy = frozen_intervals(inp, route)
        rho0 = proto["routes"][route]["forecast_central_rho"]
        gens = {}
        for key in ("LCDM", "Union3"):
            m, s = cond_moments(scalar_ref(inp, key), x, s2, sy, rho0)
            gens[key] = (m, s)
        res = {"measurement_sigma": sy, "acceptance_intervals": iv,
               "max_abs_edge_diff_vs_frozen": max(abs(iv[k][j] - frozen_iv[route][k][j]) for k in REFS for j in (0, 1)),
               "conditional_generators": {k: list(v) for k, v in gens.items()}}
        for key, (m, s) in gens.items():
            res[f"truth_{key}"] = {"outcomes": outcomes(iv["LCDM"], iv["Union3"], m, s),
                                   "reject_LCDM": mass_outside(iv["LCDM"], m, s),
                                   "reject_Union3": mass_outside(iv["Union3"], m, s)}
        res["power_reject_LCDM_given_Union3"] = res["truth_Union3"]["reject_LCDM"]
        res["size_reject_LCDM_given_LCDM"] = res["truth_LCDM"]["reject_LCDM"]
        res["power_reject_Union3_given_LCDM"] = res["truth_LCDM"]["reject_Union3"]
        res["size_reject_Union3_given_Union3"] = res["truth_Union3"]["reject_Union3"]
        res["likelihood_ratio_of_NEITHER"] = (res["truth_Union3"]["outcomes"]["NEITHER_REJECTED"]
                                              / res["truth_LCDM"]["outcomes"]["NEITHER_REJECTED"])
        out[route] = res
    # pre-DR2 (unconditional) generator for route A, as 19F's comparison row
    iv, sy = frozen_intervals(inp, "A")
    lam, uni = scalar_ref(inp, "LCDM"), scalar_ref(inp, "Union3")
    out["A_preDR2"] = {
        "truth_LCDM": {"reject_LCDM": mass_outside(iv["LCDM"], lam["pre"], sqrt(sy**2 + lam["sigma_planck"] ** 2)),
                       "reject_Union3": mass_outside(iv["Union3"], lam["pre"], sqrt(sy**2 + lam["sigma_planck"] ** 2))},
        "truth_Union3": {"reject_LCDM": mass_outside(iv["LCDM"], uni["pre"], sy),
                         "reject_Union3": mass_outside(iv["Union3"], uni["pre"], sy)}}
    # sensitivity: DR2 Table 4 error (0.152) in place of the likelihood diagonal
    sens = {}
    for route in ("A", "B"):
        iv, sy = frozen_intervals(inp, route, s2=0.152)
        rho0 = proto["routes"][route]["forecast_central_rho"]
        m, s = cond_moments(uni, x, 0.152, sy, rho0)
        sens[route] = mass_outside(iv["LCDM"], m, s)
    out["sensitivity_table4_sigma_power_reject_LCDM_given_Union3"] = sens
    return out


# ----------------------------------------------------------------------------- attribution (route A)
def route_a_lower_power(inp, guard, kernel_pad, slots8, two_sided, ratio=2 / 3):
    """P(reject LCDM | Union3 truth) on route A, lower tail only when one-sided."""
    s2 = sqrt(inp["c2"][inp["i"], inp["i"]])
    z = zcrit(8 if slots8 else 1, two_sided)
    iv, sy = frozen_intervals(inp, "A", ratio=ratio, z=z, guard=guard, kernel=0.02 if kernel_pad else 0.0)
    lo, hi = iv["LCDM"]
    uni = scalar_ref(inp, "Union3")
    if two_sided:
        return mass_outside([lo, hi], uni["pre"], sy)
    return float(norm.cdf(lo, uni["pre"], sy))


def attribution(inp):
    factors = ("dr2_selection_guard", "kernel_bias_pad", "eight_slots", "two_sided")
    table = {}
    for flags in itertools.product((True, False), repeat=4):
        table[flags] = route_a_lower_power(inp, *flags)
    full = (True, True, True, True)
    shapley = {}
    for k, name in enumerate(factors):
        tot = 0.0
        others = [j for j in range(4) if j != k]
        for size in range(4):
            for subset in itertools.combinations(others, size):
                weight = factorial(size) * factorial(3 - size) / factorial(4)
                on = list(full)
                for j in subset:
                    on[j] = False
                with_k = tuple(on)
                on[k] = False
                without_k = tuple(on)
                tot += weight * (log10(table[without_k]) - log10(table[with_k]))
        shapley[name] = tot
    waterfall = []
    state = list(full)
    waterfall.append({"step": "frozen 19F rule (route A, Union3 truth)", "power": table[tuple(state)]})
    for k, label in enumerate(("drop DR2-conditional guard (Planck-only anchor interval)",
                               "drop 0.02 same-kernel bias pad",
                               "8 slots -> 1 slot",
                               "two-sided -> one-sided (familywise alpha kept)")):
        state[k] = False
        waterfall.append({"step": label, "power": table[tuple(state)]})
    one_at_a_time = {name: table[tuple(False if j == k else True for j in range(4))] for k, name in enumerate(factors)}
    # intrinsic separation of the single bin
    lam, uni = scalar_ref(inp, "LCDM"), scalar_ref(inp, "Union3")
    s2 = sqrt(inp["c2"][inp["i"], inp["i"]])
    sy_a = s2 / sqrt(2 / 3)
    sy_b = s2 / sqrt(5 / 3)
    rho_b = sqrt(3 / 5)
    b = rho_b * sy_b / s2
    sep = {
        "planck_only_delta": uni["pre"] - lam["pre"],
        "route_A_planck_only_null_sd": sqrt(sy_a**2 + lam["sigma_planck"] ** 2),
        "route_A_separation_sigma_planck_only": (lam["pre"] - uni["pre"]) / sqrt(sy_a**2 + lam["sigma_planck"] ** 2),
        "dr2_updated_lcdm_latent": lam["latent"],
        "route_A_separation_sigma_dr2_updated": (lam["latent"] - uni["pre"]) / sqrt(sy_a**2 + lam["P"]),
        "route_B_conditional_delta": (1 - b) * (lam["latent"] - uni["pre"]),
        "route_B_conditional_sd_LCDM": sqrt(sy_b**2 * (1 - rho_b**2) + (1 - b) ** 2 * lam["P"]),
        "route_B_separation_sigma": (1 - b) * (lam["latent"] - uni["pre"]) / sqrt(sy_b**2 * (1 - rho_b**2) + (1 - b) ** 2 * lam["P"]),
        "fraction_of_planck_delta_left_after_dr2_update": (lam["latent"] - uni["pre"]) / (lam["pre"] - uni["pre"]),
    }
    best = {}
    for zname, zval in (("3sigma_one_sided_1slot", 3.0), ("familywise_2.782_one_sided", zcrit(1, False)),
                        ("2sigma_one_sided", 2.0)):
        best[zname] = {
            "planck_only_null": float(norm.cdf((lam["pre"] - zval * sqrt(sy_a**2 + lam["sigma_planck"] ** 2) - uni["pre"]) / sy_a)),
            "dr2_updated_null": float(norm.cdf((lam["latent"] - zval * sqrt(sy_a**2 + lam["P"]) - uni["pre"]) / sy_a)),
        }
    vol = {}
    for ratio in (0.4, 2 / 3, 1.0, 2.0, 4.0):
        vol[f"{ratio:.4f}"] = {"frozen_rule": route_a_lower_power(inp, True, True, True, True, ratio=ratio),
                               "best_single_bin_planck_null_3sigma": float(norm.cdf(
                                   (lam["pre"] - 3.0 * sqrt(s2**2 / ratio + lam["sigma_planck"] ** 2) - uni["pre"]) / (s2 / sqrt(ratio))))}
    return {"factors": list(factors), "shapley_log10_power": shapley,
            "sum_shapley": sum(shapley.values()),
            "log10_ratio_all_off_vs_frozen": log10(table[(False,) * 4]) - log10(table[full]),
            "waterfall": waterfall, "one_factor_removed": one_at_a_time,
            "all_16_combinations": [{"flags": dict(zip(factors, f)), "power": p} for f, p in table.items()],
            "single_bin_separation": sep, "best_single_bin_power": best,
            "volume_sensitivity_route_A": vol}


# ----------------------------------------------------------------------------- multi-bin addendum
def conditional(inp, key, rho, r, use_post=False, point=None):
    """y3 | y2 for a reference: (mean, cov). K = (rho/sqrt r) C2, C3 = C2/r."""
    y2, c2 = inp["y2"], inp["c2"]
    b = rho / sqrt(r)
    if point is not None:
        return point + b * (y2 - point), c2 * (1 - rho**2) / r
    ref = inp["refs"][key]
    mu, sp = ref["mu"], ref["Sigma"]
    if not np.any(sp):
        return mu + b * (y2 - mu), c2 * (1 - rho**2) / r
    a = sp + b * c2
    inv = np.linalg.inv(sp + c2)
    return mu + a @ inv @ (y2 - mu), sp + c2 / r - a @ inv @ a.T


def sys_cov(m, frac):
    """Systematic covariance: uncorrelated per-entry plus coherent fractional scale, each SD frac."""
    return frac**2 * (np.diag(m**2) + np.outer(m, m))


def directional(inp, null, alt, rho, r, sys_frac=0.0, select=None, sys_mode="random_cov"):
    """Directional statistic pieces for 'reject null toward alt' at overlap rho.

    sys_mode 'random_cov': same-kernel systematic as a random effect added to both predictive covariances:
    sys_frac^2 * (diag(mean^2) + mean mean^T), i.e. an uncorrelated per-entry part plus a fully coherent
    fractional scale part (r_d-calibration-like), each with SD sys_frac. 'worst_case_bias': deterministic aligned bias bound
    |b_k| <= sys_frac*|mean_k|, converted into a pad on the threshold (strict upper bound).
    """
    mn, sn = null
    ma, sa = alt
    if select is not None:
        mn, sn, ma, sa = mn[select], sn[np.ix_(select, select)], ma[select], sa[np.ix_(select, select)]
    if sys_mode == "random_cov" and sys_frac > 0:
        sn = sn + sys_cov(mn, sys_frac)
        sa = sa + sys_cov(ma, sys_frac)
    delta = ma - mn
    w = np.linalg.solve(sn, delta)
    norm_d = sqrt(delta @ w)
    pad = (sys_frac * float(np.sum(np.abs(w) * np.abs(mn))) / norm_d) if sys_mode == "worst_case_bias" else 0.0
    D = norm_d
    v = float(w @ sa @ w) / norm_d**2
    return {"w": w / norm_d, "center": mn, "D": D, "v_alt": v, "pad": pad, "alt_cov": sa}


def multibin_power(inp, r=5 / 3, rho_true=None, z=3.0, sys_frac=0.001, envelope=True, select=None,
                   null_key="LCDM", null_point=None, alt_key="Union3", n_mc=N_MC, seed=SEED,
                   sys_mode="random_cov"):
    """Power of the min-over-band directional test (reject null toward alt), by Monte Carlo."""
    rho_true = rho_true if rho_true is not None else 1 / sqrt(r)
    grid = RHO_GRID if envelope else np.array([rho_true])
    stats = []
    for rho in grid:
        nul = conditional(inp, null_key, rho, r, point=null_point)
        alt = conditional(inp, alt_key, rho, r)
        stats.append(directional(inp, nul, alt, rho, r, sys_frac, select, sys_mode))
    rng = np.random.default_rng(seed)
    out = {}
    for truth, (key, pt) in {"alt": (alt_key, None), "null": (null_key, null_point)}.items():
        m, s = conditional(inp, key, rho_true, r, point=pt)
        if select is not None:
            m, s = m[select], s[np.ix_(select, select)]
        if sys_mode == "random_cov" and sys_frac > 0:
            s = s + sys_cov(m, sys_frac)
        draws = rng.multivariate_normal(m, s, size=n_mc, method="cholesky")
        tmin = np.min(np.stack([(draws - st["center"]) @ st["w"] - st["pad"] for st in stats]), axis=0)
        out[truth] = float(np.mean(tmin > z))
    k = int(np.argmin(np.abs(grid - rho_true)))
    st = stats[k]
    analytic = float(norm.sf((z + st["pad"] - st["D"]) / sqrt(st["v_alt"])))
    return {"power_mc": out["alt"], "size_mc": out["null"], "mc_se_power": sqrt(out["alt"] * (1 - out["alt"]) / n_mc),
            "D_central": st["D"], "v_alt_central": st["v_alt"], "pad_central": st["pad"],
            "analytic_power_central_no_envelope": analytic,
            "D_min_over_band": min(s["D"] for s in stats), "D_max_over_band": max(s["D"] for s in stats)}


def two_dof_power(inp, r=5 / 3, alpha=ALPHA_FW):
    """Composite (w0, wa) family test at the central overlap: chi^2_2 projection of the DR3 residual."""
    rho = 1 / sqrt(r)
    mn, sn = conditional(inp, "LCDM", rho, r)
    ma, _ = conditional(inp, "Union3", rho, r)
    ref = inp["refs"]["LCDM"]
    b = rho / sqrt(r)
    B = (ref["Sigma"] + b * inp["c2"]) @ np.linalg.inv(ref["Sigma"] + inp["c2"])
    G = (np.eye(len(mn)) - B) @ inp["jw"]
    L = np.linalg.cholesky(sn)
    W = np.linalg.solve(L, G)
    q, _ = np.linalg.qr(W)
    proj = q.T @ np.linalg.solve(L, ma - mn)
    lam = float(proj @ proj)
    full = np.linalg.solve(L, ma - mn)
    crit = float(chi2.isf(alpha, 2))
    return {"noncentrality": lam, "D2_full_direction": float(full @ full), "critical_chi2_2": crit,
            "power": float(ncx2.sf(crit, 2, lam)),
            "fraction_of_signal_in_w0wa_span": lam / float(full @ full)}


def addendum(inp):
    res = {}
    z1 = zcrit(2, False)  # 2 one-sided slots at familywise 2*Phi(-3) -> 3.000
    res["slot_z"] = z1
    res["primary_multibin_reject_LCDM"] = multibin_power(inp, z=z1)
    res["primary_multibin_reject_Union3"] = multibin_power(inp, z=z1, null_key="Union3", alt_key="LCDM")
    res["primary_multibin_no_sys"] = multibin_power(inp, z=z1, sys_frac=0.0)
    res["primary_multibin_worst_case_bias_bound"] = multibin_power(inp, z=z1, sys_mode="worst_case_bias")
    res["primary_multibin_no_envelope"] = multibin_power(inp, z=z1, envelope=False)
    i = inp["i"]
    res["single_bin_one_sided_2slots_conditional"] = multibin_power(inp, z=z1, select=[i])
    res["volume_band"] = {f"{r:.2f}": multibin_power(inp, r=r, z=z1, n_mc=200_000) for r in (1.4, 5 / 3, 2.0)}
    res["thresholds"] = {f"{z:.1f}": multibin_power(inp, z=z, n_mc=200_000) for z in (2.0, 2.5, 3.0)}
    res["rho_true_low_0.60"] = multibin_power(inp, z=z1, rho_true=0.60, n_mc=200_000)
    res["rho_true_high_0.85"] = multibin_power(inp, z=z1, rho_true=0.85, n_mc=200_000)
    # matched C4 LCDM best-fit point (same data as the CPL point) as the null
    res["matched_C4_LCDM_point_null"] = multibin_power(inp, z=z1, null_key=None,
                                                       null_point=inp["lcdm_c4"]["Union3"], n_mc=200_000)
    res["two_dof_w0wa_family"] = two_dof_power(inp)
    for sn in ("DES-SN5YR", "Pantheon+"):
        res[f"alt_{sn}"] = multibin_power(inp, z=z1, alt_key=sn, n_mc=200_000)
    # Planck-only LCDM null (no DR2 update) on the increment: conditional size given the observed DR2
    r = 5 / 3
    rho = 1 / sqrt(r)
    lam = inp["refs"]["LCDM"]
    inc_cov = inp["c2"] / (r - 1)
    null_m, null_s = lam["mu"], lam["Sigma"] + inc_cov
    delta = inp["refs"]["Union3"]["mu"] - null_m
    w = np.linalg.solve(null_s, delta)
    nd = sqrt(delta @ w)
    true_m, true_s = lam["post_mean"], lam["post_cov"] + inc_cov
    shift = float(w @ (true_m - null_m)) / nd
    sd = sqrt(float(w @ true_s @ w)) / nd
    res["planck_only_null_increment"] = {
        "nominal_size": float(norm.sf(z1)), "conditional_size_given_DR2": float(norm.sf((z1 - shift) / sd)),
        "D": nd, "power_Union3": float(norm.sf((z1 - nd) / sqrt(float(w @ inc_cov @ w)) * nd))}
    # full DR3 alone versus Planck-only LCDM (not prospective: reuses DR2 volume) for reference
    c3 = inp["c2"] / r
    s_full = lam["Sigma"] + c3
    d_full = inp["refs"]["Union3"]["mu"] - lam["mu"]
    wf = np.linalg.solve(s_full, d_full)
    nf = sqrt(d_full @ wf)
    cond = {}
    for truth in ("LCDM", "Union3"):
        m, s = conditional(inp, truth, rho, r)
        shift = float(wf @ (m - lam["mu"])) / nf
        sd = sqrt(float(wf @ s @ wf)) / nf
        cond[truth] = float(norm.sf((z1 - shift) / sd))
    res["full_DR3_unconditional_reference"] = {
        "D": nf, "nominal_size": float(norm.sf(z1)),
        "conditional_size_given_DR2": cond["LCDM"], "conditional_power_given_DR2": cond["Union3"],
        "note": "Full DR3 vector versus Planck-only LCDM ignores that DR3 contains DR2; not a prospective test."}
    # increment volume (in DR2 units) at which D reaches z1 (50% power, no envelope, no systematics)
    d_unit = multibin_power(inp, z=z1, sys_frac=0.0, envelope=False, n_mc=1000)["D_central"]
    res["increment_volume_for_D_equal_3_in_DR2_units"] = (z1 / d_unit) ** 2 * (5 / 3 - 1)
    res["D_no_sys_central"] = d_unit

    def d_at(x, frac):
        rr = 1.0 + x
        rh = 1.0 / sqrt(rr)
        return directional(inp, conditional(inp, "LCDM", rh, rr), conditional(inp, "Union3", rh, rr), rh, rr,
                           sys_frac=frac)["D"]
    res["increment_volume_for_D_equal_3_exact_no_sys"] = float(brentq(lambda x: d_at(x, 0.0) - z1, 0.1, 50.0))
    res["increment_volume_for_D_equal_3_with_sys"] = float(brentq(lambda x: d_at(x, 1e-3) - z1, 0.1, 50.0))
    st = res["primary_multibin_no_envelope"]
    res["expected_log_likelihood_ratio_increment"] = {
        "D2_central": st["D_central"] ** 2, "E_lnLR_under_Union3_equal_cov_approx": 0.5 * st["D_central"] ** 2,
        "median_LR_factor_approx": float(np.exp(0.5 * st["D_central"] ** 2))}
    return res


def main():
    inp = load_inputs()
    inp19 = load_inputs(use_19f_jacobian=True)
    fp = frozen_power(inp)
    fp19 = frozen_power(inp19)
    att = attribution(inp)
    add = addendum(inp)
    out = {"schema": "x19f_power_v1", "familywise_alpha": ALPHA_FW,
           "z_8slot_two_sided": zcrit(8, True), "z_8slot_one_sided": zcrit(8, False),
           "z_1slot_two_sided": zcrit(1, True), "z_1slot_one_sided": zcrit(1, False),
           "z_2slot_one_sided": zcrit(2, False),
           "frozen_rule_own_jacobian": fp, "frozen_rule_19F_jacobian": fp19,
           "attribution": att, "addendum": add,
           "mc": {"draws": N_MC, "seed": SEED, "rho_grid": RHO_GRID.tolist()}}
    (ROOT / "power_audit.json").write_text(json.dumps(out, indent=1, allow_nan=False) + "\n")
    for route in ("A", "B"):
        print(route, "edge diff vs frozen (19F jac)", fp19[route]["max_abs_edge_diff_vs_frozen"],
              "(own jac)", fp[route]["max_abs_edge_diff_vs_frozen"],
              "power(rej L|U3)", fp[route]["power_reject_LCDM_given_Union3"],
              "power(rej U3|L)", fp[route]["power_reject_Union3_given_LCDM"],
              "sizes", fp[route]["size_reject_LCDM_given_LCDM"], fp[route]["size_reject_Union3_given_Union3"],
              "LR neither", fp[route]["likelihood_ratio_of_NEITHER"])
    print(json.dumps({k: att[k] for k in ("shapley_log10_power", "sum_shapley", "log10_ratio_all_off_vs_frozen",
                                          "waterfall", "single_bin_separation", "best_single_bin_power")}, indent=1))
    print(json.dumps({k: v for k, v in add.items() if k not in ("volume_band", "thresholds")}, indent=1))
    print(json.dumps({"volume_band": add["volume_band"], "thresholds": add["thresholds"]}, indent=1))


if __name__ == "__main__":
    main()
