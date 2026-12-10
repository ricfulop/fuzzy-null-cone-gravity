"""Probe 2: Independent 220-anchor 1-loop cuts, 8-anchor 10176/20352 refinement, and 517-block angular sewing."""
from functools import lru_cache
import math

import numpy as np
from scipy.linalg import expm, expm_frechet, svdvals
from scipy.special import jv, k0, k1

import indep_kernel as IK

BOX_ALPHAS = (1e-3, 1e-2, 0.1, 0.5, 1.0, 2.5, 10.0, 32.0, 100.0, 316.22776601683796, 1000.0)
BOX_B_OVER_RS = (1.0, 2.0, 5.0, 10.0)
NCH = len(IK.CHANNELS)
NODE_BLOCK = 512


def _fd_factors():
    h, fh = IK.FD_STEPS
    return (1.0, 1.0 - h, 1.0 + h, 1.0 - fh, 1.0 + fh)


@lru_cache(maxsize=8)
def composite_r_rule(n_gl, decades, n_lin, r_lo):
    """Log-linear composite Gauss-Legendre rule on [r_lo, 1/sqrt(2)]."""
    gx, gw = IK.gauss_legendre(n_gl)
    r_nodes, r_weights = [], []
    log_edges = np.linspace(math.log(r_lo), math.log(1e-2), decades + 1)
    for lo, hi in zip(log_edges[:-1], log_edges[1:]):
        half = 0.5 * (hi - lo)
        mid = 0.5 * (hi + lo)
        y = mid + half * gx
        r = np.exp(y)
        r_nodes.append(r)
        r_weights.append(half * gw * r)
    lin_edges = np.linspace(1e-2, 1.0 / math.sqrt(2.0), n_lin + 1)
    for lo, hi in zip(lin_edges[:-1], lin_edges[1:]):
        half = 0.5 * (hi - lo)
        mid = 0.5 * (hi + lo)
        r_nodes.append(mid + half * gx)
        r_weights.append(half * gw)
    return np.concatenate(r_nodes), np.concatenate(r_weights)


def _integrands_block(alpha, r, dr_w, spectral_order, mu2=IK.DEFAULT_MU2):
    theta = r * r
    taper = np.exp(1.0 - 1.0 / (1.0 - 2.0 * theta))
    w = dr_w * r * taper
    at = alpha * theta
    au = alpha * (1.0 - theta)
    s, t, u = alpha, -at, -au
    dv = IK.smear_cinf(alpha, theta, 1.0 - theta, spectral_order=spectral_order)
    fuv = dv / (s * at * au)
    pole = 1.0 / ((s - mu2) * (t - mu2) * (u - mu2))
    us = IK.stieltjes_uv_inf(s)[0]
    ut = IK.stieltjes_uv_inf(t)
    uu = IK.stieltjes_uv_inf(u)
    contact = us * (ut + uu) + ut * uu

    names = IK.CHANNELS + IK.PAIRS
    p = np.array([IK.helicity_polynomial(name, s, at, au) for name in names])
    diagonal = (s * s) / (at + mu2)
    high = p[:NCH] / (s ** 4)
    correction = (high - 1.0) + (1.0 / (1.0 - mu2 / s) - 1.0) * high
    correction += high / (1.0 - mu2 / s) * (at - mu2) / (s + mu2 - at)
    a = p * fuv
    a[:NCH] += diagonal * correction
    a[NCH:] += p[NCH:] * pole
    for ch in ("gg_pp", "gg_pm", "psipsi_pp", "psipsi_pm"):
        inv = s if ch.endswith("pp") else u
        c_val = IK.C_EH_INF if ch.startswith("gg") else IK.C_4PSI_INF
        a[IK.CHANNELS.index(ch)] += (inv * inv) * c_val * contact

    a_box = 4.0 * mu2
    bs = IK.stieltjes_box(s, a_box, 1.0)[0]
    bt = IK.stieltjes_box(t, a_box, 1.0)
    bu = IK.stieltjes_box(u, a_box, 1.0)
    box_st = 0.5 * bs * bt * (1.0 + dv)
    box_sym = 0.5 * (bs * (bt + bu) + bt * bu) * (1.0 + dv)
    q = r * math.sqrt(alpha)
    scale = w / (8.0 * IK.PI)
    return q, a * scale, p * box_st * scale, p * box_sym * scale


def integrands_at(alpha, r, dr_w, spectral_order, mu2=IK.DEFAULT_MU2):
    if len(r) > NODE_BLOCK:
        parts = [
            _integrands_block(alpha, r[i:i + NODE_BLOCK], dr_w[i:i + NODE_BLOCK], spectral_order, mu2=mu2)
            for i in range(0, len(r), NODE_BLOCK)
        ]
        return (
            np.concatenate([p[0] for p in parts]),
            np.concatenate([p[1] for p in parts], axis=1),
            np.concatenate([p[2] for p in parts], axis=1),
            np.concatenate([p[3] for p in parts], axis=1),
        )
    return _integrands_block(alpha, r, dr_w, spectral_order, mu2=mu2)


def _hankel(q, integ, mass, b):
    z = (np.atleast_1d(b) * mass)[:, None] * q
    out = np.empty((z.shape[0], NCH + len(IK.PAIRS)), dtype=complex)
    out[:, :NCH] = jv(0, z) @ integ[:NCH].T
    for offset, nu in enumerate(IK.PAIR_HANKEL_ORDERS, NCH):
        out[:, offset] = jv(nu, z) @ integ[offset]
    return out


def _analytic_terms(alpha, mass, b, mu2=IK.DEFAULT_MU2):
    x = mass * mass
    s = alpha * x
    b_arr = np.atleast_1d(b)
    b_m = b_arr * mass
    mu_b = math.sqrt(mu2) * b_m
    d1 = IK.GN * s * np.where(mu_b > 700.0, 0.0, k0(np.minimum(mu_b, 700.0)))
    d2 = (IK.GN * IK.GN * s) / (IK.PI * (b_arr * b_arr + 1.0 / x))
    mub_k1 = np.where(mu_b > 700.0, 0.0, mu_b * k1(np.minimum(mu_b, 700.0)))
    mb_k1 = np.where(b_m > 700.0, 0.0, b_m * k1(np.minimum(b_m, 700.0)))
    d3 = (2.0 * (IK.GN ** 3) * (s * s) / (b_arr * b_arr)) * (mub_k1 - mb_k1)
    return d1, d2, d3


def _iteration_sq(d0):
    it = 1j * d0 * d0
    blk = IK.coupled_matrix(d0)
    sq = 1j * np.einsum("nij,njk->nik", blk, blk)
    for i, col in enumerate(IK.COUPLED_DIAG_IDX):
        it[:, col] = sq[:, i, i]
    for k, (i, j) in enumerate(((0, 1), (0, 2), (1, 2)), NCH):
        it[:, k] = sq[:, i, j]
    return it


def _margin(vals):
    return np.column_stack((vals[:, :NCH], np.linalg.eigvalsh(IK.coupled_matrix(vals))[:, 0]))


def _phase_delay(stencil, energy):
    h, fh = IK.FD_STEPS
    _, lv, rv, fl, fr = stencil
    raw = (rv.real - lv.real) / (2.0 * h * energy)
    fine = (fr.real - fl.real) / (2.0 * fh * energy)
    delay = _margin(fine)
    diff = fine - raw
    err = np.column_stack((
        np.abs(diff[:, :NCH]),
        np.max(np.abs(np.linalg.eigvalsh(IK.coupled_matrix(diff))), axis=1),
    ))
    return np.min(delay, axis=1), np.min(delay + err, axis=1)


def _max_exp_log_norm(phase):
    log_norms = np.max(-4.0 * phase[:, IK.SINGLE_IDX].imag, axis=1)
    for i, blk in enumerate(IK.coupled_matrix(phase)):
        gen = 2j * blk
        shift = float(np.max(np.linalg.eigvals(gen).real))
        val = 2.0 * (shift + math.log(float(svdvals(expm(gen - shift * np.eye(3)))[0])))
        log_norms[i] = max(log_norms[i], val)
    return log_norms


def _prefactor_delay(tree, rem, energy):
    h, fh = IK.FD_STEPS
    p = [1.0 + 2j * r[:, :NCH] for r in rem]
    p_blk = [np.eye(3) + 2j * IK.coupled_matrix(r) for r in rem]
    t_blk = [IK.coupled_matrix(d) for d in tree]
    ests = []
    for lo, hi, step in ((1, 2, h), (3, 4, fh)):
        ds = 2.0 * step * energy
        dt = (tree[hi] - tree[lo]) / ds
        dp = (p[hi] - p[lo]) / ds
        diag = dt[:, :NCH].real + 0.5 * (dp / p[0]).imag
        slope = np.min(diag[:, IK.SINGLE_IDX], axis=1)
        for i, (p0, t0) in enumerate(zip(p_blk[0], t_blk[0])):
            diff = (p_blk[hi][i] - p_blk[lo][i]) / ds
            bdot = (t_blk[hi][i] - t_blk[lo][i]) / ds
            gen = 2j * t0
            shift = float(np.max(np.linalg.eigvals(gen).real))
            u, du = expm_frechet(gen - shift * np.eye(3), 2j * bdot)
            if max(np.linalg.cond(p0), np.linalg.cond(u)) > 1e10:
                slope[i] = np.nan
                continue
            smith = np.linalg.solve(u, np.linalg.solve(p0, diff) @ u + du) / (2j)
            herm = 0.5 * (smith + smith.conj().T)
            slope[i] = min(slope[i], float(np.linalg.eigvalsh(herm)[0]))
        ests.append(slope)
    valid = np.isfinite(ests[0]) & np.isfinite(ests[1])
    return ests[1], ests[1] + np.abs(ests[1] - ests[0]), valid


def _prefactor_log_norm(tree, rem):
    scalar = 2.0 * np.log(np.abs(1.0 + 2j * rem[:, IK.SINGLE_IDX])) - 4.0 * tree[:, IK.SINGLE_IDX].imag
    blk_res = []
    for a, b in zip(IK.coupled_matrix(tree), IK.coupled_matrix(rem)):
        g = 2j * a
        shift = float(np.max(np.linalg.eigvals(g).real))
        sig = float(svdvals((np.eye(3) + 2j * b) @ expm(g - shift * np.eye(3)))[0])
        blk_res.append(2.0 * (shift + math.log(sig)))
    return np.maximum(np.max(scalar, axis=1), blk_res)


def _born_gram(tree0):
    h = IK.coupled_matrix(tree0.real)
    gram = h @ h
    off = h - np.eye(3) * h
    inelastic = np.sum(off * off, axis=2)
    recovered = np.diagonal(gram, axis1=1, axis2=2) - np.diagonal(h, axis1=1, axis2=2) ** 2
    return gram, inelastic, float(np.max(np.abs(recovered - inelastic)))


def _evaluate_mesh_triplet(alpha, r, dr_w, spectral_order, masses=IK.ALL_MASSES):
    factors = _fd_factors()
    mesh = [integrands_at(alpha * f * f, r, dr_w, spectral_order) for f in factors]
    by_mass = {}
    for mass in masses:
        x = mass * mass
        energy = mass * math.sqrt(alpha)
        b = IK.schwarzschild_radius(energy) * np.array(BOX_B_OVER_RS)
        tree, planar, all_box, qpm, c3 = [], [], [], [], []
        for f, (q, a, st, sym) in zip(factors, mesh):
            born = x * _hankel(q, a, mass, b)
            shapiro, d2, d3 = _analytic_terms(alpha * f * f, mass, b)
            born[:, :NCH] += shapiro[:, None]
            tree.append(born)
            planar.append(x * x * _hankel(q, st, mass, b))
            all_box.append(x * x * _hankel(q, sym, mass, b))
            qpm.append(d2)
            c3.append(d3)
        by_mass[mass] = (tree, planar, all_box, qpm, c3, energy)
    return by_mass


def _score_pair(alpha, mass, coarse_data, fine_data):
    tree, planar, all_box, qpm, c3, energy = fine_data
    tree_c, planar_c, box_c, _, _, _ = coarse_data
    drifts = [
        np.max(np.abs(f[0] - c[0]) / np.maximum(1.0, np.abs(f[0])), axis=1)
        for f, c in ((tree, tree_c), (planar, planar_c), (all_box, box_c))
    ]
    resolution = np.maximum(drifts[0], drifts[2])
    all_resolution = np.maximum.reduce(drifts)
    rem = [bb - _iteration_sq(born) for bb, born in zip(all_box, tree)]
    rem_s = [bb - _iteration_sq(born) for bb, born in zip(planar, tree)]
    control = [
        born + rr + np.pad(d3[:, None] * np.ones(NCH), ((0, 0), (0, 3)))
        for born, rr, d3 in zip(tree, rem, c3)
    ]
    phase_s = [born + rr for born, rr in zip(tree, rem_s)]
    phase_sym = [born + rr for born, rr in zip(tree, rem)]
    phase_opt = [born.real + rr.real for born, rr in zip(tree, rem)]

    gram, inelastic, rec_err = _born_gram(tree[0])
    coupled_im = np.linalg.eigvalsh(IK.coupled_matrix(rem[0].imag))[:, 0]
    im_scale = np.maximum(
        1.0,
        np.maximum(np.max(np.abs(tree[0]) ** 2, axis=1), np.max(np.abs(all_box[0]), axis=1)),
    )
    diag_qpm = np.abs(rem[0][:, :NCH].real - qpm[0][:, None]) / np.abs(qpm[0][:, None])
    tree_im_eigs = np.linalg.eigvalsh(IK.coupled_matrix(tree[0].imag))

    scores = {}
    for key, phase in (
        ("planar_s_exponent", phase_s),
        ("symmetric_exponent", phase_sym),
        ("optical_gram_control", phase_opt),
        ("inherited_w50", control),
    ):
        delay, upper = _phase_delay(phase, energy)
        scores[key] = (delay, upper, _max_exp_log_norm(phase[0]), None)
    p_delay, p_upper, p_valid = _prefactor_delay(tree, rem, energy)
    scores["symmetric_prefactor"] = (p_delay, p_upper, _prefactor_log_norm(tree[0], rem[0]), p_valid)

    rows = []
    for i, eta in enumerate(BOX_B_OVER_RS):
        conventions = {
            name: {
                "delay": None if ok is not None and not ok[i] else float(d[i]),
                "upper": None if ok is not None and not ok[i] else float(du[i]),
                "log_norm_squared": float(norm[i]),
            }
            for name, (d, du, norm, ok) in scores.items()
        }
        tree_im_min = float(min(np.min(tree[0][i, :NCH].imag), tree_im_eigs[i, 0]))
        tree_im_max_signed = float(max(np.max(tree[0][i, :NCH].imag), tree_im_eigs[i, -1]))
        rows.append({
            "alpha": float(alpha),
            "mass": float(mass),
            "b_over_rs": float(eta),
            "energy": float(energy),
            "resolution": float(resolution[i]),
            "all_resolution": float(all_resolution[i]),
            "tree_drift": float(drifts[0][i]),
            "planar_drift": float(drifts[1][i]),
            "box_drift": float(drifts[2][i]),
            "prefactor_conditioned": bool(p_valid[i]),
            "conventions": conventions,
            "toy_im_scaled": float(min(coupled_im[i], np.min(rem[0][i, :NCH].imag)) / im_scale[i]),
            "tree_im_max": float(np.max(np.abs(tree[0][i].imag))),
            "tree_im_min_signed": tree_im_min,
            "tree_im_max_signed": tree_im_max_signed,
            "tree_abs_max": float(np.max(np.abs(tree[0][i]))),
            "quantum_mismatch_min": float(np.min(diag_qpm[i])),
            "quantum_mismatch_max": float(np.max(diag_qpm[i])),
            "projected_inelastic_max": float(np.max(inelastic[i])),
            "born_gram_min_eigenvalue": float(np.linalg.eigvalsh(gram[i])[0]),
            "gram_recovery_error": rec_err,
        })
    return rows


def run_box_alpha(alpha):
    r1, w1 = composite_r_rule(24, 8, 48, 1e-10)
    r2, w2 = composite_r_rule(48, 10, 96, 1e-12)
    coarse = _evaluate_mesh_triplet(alpha, r1, w1, spectral_order=16)
    fine = _evaluate_mesh_triplet(alpha, r2, w2, spectral_order=32)
    rows = []
    for mass in IK.ALL_MASSES:
        rows.extend(_score_pair(alpha, mass, coarse[mass], fine[mass]))
    return {"alpha": float(alpha), "nodes": [len(r1), len(r2)], "anchors": rows}


def run_unresolved_refinement(_=None):
    """Stress-test the 8 unresolved anchors at alpha = 2.5 across 1344 -> 5088 -> 10176 -> 20352 nodes."""
    alpha = 2.5
    target_masses = (0.45, math.sqrt(0.4))
    configs = (
        ("n1344_s16", (24, 8, 48, 1e-10), 16),
        ("n5088_s32", (48, 10, 96, 1e-12), 32),
        ("n5088_s64", (48, 10, 96, 1e-12), 64),
        ("n10176_s32", (96, 10, 96, 1e-12), 32),
        ("n10176_s64", (96, 10, 96, 1e-12), 64),
        ("n20352_s64", (96, 20, 192, 1e-14), 64),
    )
    evaluated = {}
    node_counts = {}
    for label, rule_args, sp_ord in configs:
        r, w = composite_r_rule(*rule_args)
        node_counts[label] = len(r)
        evaluated[label] = _evaluate_mesh_triplet(alpha, r, w, spectral_order=sp_ord, masses=target_masses)

    comparisons = {}
    pairs = (
        ("1344_s16_to_5088_s32", "n1344_s16", "n5088_s32"),
        ("5088_s32_to_5088_s64", "n5088_s32", "n5088_s64"),
        ("5088_s32_to_10176_s32", "n5088_s32", "n10176_s32"),
        ("5088_s32_to_10176_s64", "n5088_s32", "n10176_s64"),
        ("10176_s64_to_20352_s64", "n10176_s64", "n20352_s64"),
    )
    for cname, lo_lbl, hi_lbl in pairs:
        rows = []
        for mass in target_masses:
            rows.extend(_score_pair(alpha, mass, evaluated[lo_lbl][mass], evaluated[hi_lbl][mass]))
        comparisons[cname] = {
            "coarse_nodes": node_counts[lo_lbl],
            "fine_nodes": node_counts[hi_lbl],
            "max_resolution": max(r["resolution"] for r in rows),
            "max_tree_drift": max(r["tree_drift"] for r in rows),
            "max_planar_drift": max(r["planar_drift"] for r in rows),
            "max_box_drift": max(r["box_drift"] for r in rows),
            "resolved_count_1e6": sum(r["resolution"] <= 1e-6 for r in rows),
            "anchors": rows,
        }

    # Detailed channel-level decomposition of the 1344->5088 vs 5088_s32->5088_s64 vs 10176_s64->20352_s64 drift
    channel_names = list(IK.CHANNELS) + list(IK.PAIRS)
    m_heavy = math.sqrt(0.4)
    decomp = {}
    for cname, lo_lbl, hi_lbl in (
        ("1344_s16_to_5088_s32", "n1344_s16", "n5088_s32"),
        ("5088_s32_to_5088_s64", "n5088_s32", "n5088_s64"),
        ("5088_s32_to_10176_s32", "n5088_s32", "n10176_s32"),
        ("10176_s64_to_20352_s64", "n10176_s64", "n20352_s64"),
    ):
        t_lo, _, b_lo, _, _, _ = evaluated[lo_lbl][m_heavy]
        t_hi, _, b_hi, _, _, _ = evaluated[hi_lbl][m_heavy]
        td = np.abs(t_hi[0][0] - t_lo[0][0]) / np.maximum(1.0, np.abs(t_hi[0][0]))
        bd = np.abs(b_hi[0][0] - b_lo[0][0]) / np.maximum(1.0, np.abs(b_hi[0][0]))
        ti = int(np.argmax(td))
        bi = int(np.argmax(bd))
        decomp[cname] = {
            "worst_tree_channel": channel_names[ti],
            "worst_tree_rel_drift": float(td[ti]),
            "worst_tree_real_diff": float(abs(t_hi[0][0, ti].real - t_lo[0][0, ti].real)),
            "worst_tree_imag_diff": float(abs(t_hi[0][0, ti].imag - t_lo[0][0, ti].imag)),
            "worst_box_channel": channel_names[bi],
            "worst_box_rel_drift": float(bd[bi]),
        }

    return {
        "alpha": alpha,
        "target_masses": list(target_masses),
        "node_counts": node_counts,
        "comparisons": comparisons,
        "heavy_b1_channel_decomposition": decomp,
    }


def _partial_wave_blocks(cols):
    singles = ("hh_pp", "gg_pp", "psipsi_pp", "hg_pp", "hg_pm", "hpsi_32", "hpsi_52", "gpsi_12", "gpsi_32")
    for name in singles:
        for spin, pair in cols[name].items():
            yield name, spin, np.array([[pair[0]]], dtype=complex), np.array([[pair[1]]], dtype=complex)
    for spin, g in cols["gg_pm"].items():
        f = cols["psipsi_pm"][spin]
        gf = cols["gg_to_psi_pm"][spin]
        if spin >= 8:
            h = cols["hh_pm"][spin]
            hg = cols["hh_to_gg_pm"][spin]
            hf = cols["hh_to_psi_pm"][spin]
            born = np.array([[h[0], hg[0], hf[0]], [hg[0], g[0], gf[0]], [hf[0], gf[0], f[0]]], dtype=complex)
            toy = np.array([[h[1], hg[1], hf[1]], [hg[1], g[1], gf[1]], [hf[1], gf[1], f[1]]], dtype=complex)
        else:
            born = np.array([[g[0], gf[0]], [gf[0], f[0]]], dtype=complex)
            toy = np.array([[g[1], gf[1]], [gf[1], f[1]]], dtype=complex)
        yield "coupled", spin, born, toy


def run_angular_sewing(alpha):
    """Independent full-angle partial-wave sewing (2J <= 12) at levels 1 and 2."""
    schemes = [
        list(_partial_wave_blocks(IK.project_partial_waves(alpha, level=lvl, two_j_max=12)))
        for lvl in (1, 2)
    ]
    rows = []
    for coarse, fine in zip(*schemes):
        name, spin, born, toy = fine
        if coarse[:2] != fine[:2]:
            raise ValueError("Partial-wave basis mismatch")
        cut = born.conj().T @ born
        cut_low = coarse[2].conj().T @ coarse[2]
        toy_im = (toy - toy.conj().T) / (2j)
        toy_low = (coarse[3] - coarse[3].conj().T) / (2j)
        born_im = (born - born.conj().T) / (2j)
        born_im_eigs = np.linalg.eigvalsh(born_im)
        deficit = float(np.linalg.eigvalsh(toy_im - cut)[0])
        error = float(np.linalg.norm(cut - cut_low, ord=2) + np.linalg.norm(toy_im - toy_low, ord=2))
        off = born - np.diag(np.diag(born))
        rows.append({
            "sector": name,
            "two_j": int(spin),
            "retained_dimension": int(len(born)),
            "cut_min_eigenvalue": float(np.linalg.eigvalsh(cut)[0]),
            "cut_operator_norm": float(np.linalg.norm(cut, ord=2)),
            "toy_minus_cut_min_eigenvalue": deficit,
            "difference_error": error,
            "tree_imaginary_operator_norm": float(np.linalg.norm(born_im, ord=2)),
            "tree_im_min_eigenvalue": float(born_im_eigs[0]),
            "tree_im_max_eigenvalue": float(born_im_eigs[-1]),
            "max_transition_probability": float(np.max(np.sum(np.abs(off) ** 2, axis=0))),
        })
    return {"alpha": float(alpha), "levels": [1, 2], "max_two_j": 12, "partial_waves": rows}
