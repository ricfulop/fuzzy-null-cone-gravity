"""Wave 53 radial toy controls and retained angular block assembly."""
from functools import lru_cache
import math

import numpy as np
from scipy.linalg import expm, expm_frechet, svdvals
from scipy.special import jv, k0, k1

import kernel as IK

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
