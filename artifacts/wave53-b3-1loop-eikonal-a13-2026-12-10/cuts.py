"""Transverse-cut and toy-box diagnostics on the pinned Wave 50 anchors."""
import math
from functools import lru_cache

import numpy as np
from scipy.linalg import expm, expm_frechet, svdvals

from phase_source import cinf_kernel as CK
from phase_source import e2_eikonal_3pm as E2

W, UV = CK.W, CK.UV
NCH = len(E2.CHANNELS)
SINGLE = [i for i in range(NCH) if i not in E2.DIAGONAL]

BOX_ALPHAS = (1e-3, 1e-2, 0.1, 0.5, 1.0, 2.5, 10.0, 32.0, 100.0, 316.22776601683796, 1000.0)
BOX_B_OVER_RS = (1.0, 2.0, 5.0, 10.0)
SPECIES_ALPHAS = (100.5, 150.5, 200.5, 300.5, 500.5, 700.5, 1000.5)
SADDLE_CONFIGS = (
    (0.8, 200.0), (1.6, 200.0), (3.2, 250.0), (2.4, 240.0), (4.0, 300.0), (1.2, 220.0),
    (0.4, 100.0), (0.2, 150.0), (0.8, 300.0),
)


def fd_steps():
    return tuple(E2.DESIGN["e2"]["relative_difference_steps"])


def delays_from(vals, e):
    """W49 centered-FD delay, FD error and margin layout (unchanged definitions)."""
    h, fh = fd_steps()
    center, l_v, r_v, fl, fr = vals
    raw = (r_v.real - l_v.real) / (2.0 * h * e)
    measured = (fr.real - fl.real) / (2.0 * fh * e)
    delay = E2.margin(measured)
    diff = measured - raw
    nch = len(E2.CHANNELS)
    err = np.column_stack((np.abs(diff[:, :nch]), np.max(np.abs(np.linalg.eigvalsh(E2.coupled(diff))), axis=1)))
    return delay, err, measured, raw

def _factors():
    h, fh = fd_steps()
    return (1.0, 1.0 - h, 1.0 + h, 1.0 - fh, 1.0 + fh)

@lru_cache(maxsize=2)
def composite_rule(resolution):
    """Log-mapped composite Gauss-Legendre rule in r on [r_lo, 1/sqrt(2)] (dr weights)."""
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
                np.concatenate([p[2] for p in parts], axis=1),
                np.concatenate([p[3] for p in parts], axis=1))
    return _integrands_block(alpha, r, dr_w, spectral_order)


def _integrands_block(alpha, r, dr_w, spectral_order):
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
    box_st = 0.5 * bs * bt * (1.0 + dv)
    box = 0.5 * (bs * (bt + bu) + bt * bu) * (1.0 + dv)
    q = r * math.sqrt(alpha)
    return q, a * w / (8.0 * math.pi), p * box_st * w / (8.0 * math.pi), p * box * w / (8.0 * math.pi)


def _hankel(q, integ, mass, b):
    from scipy.special import jv

    nch = len(E2.CHANNELS)
    z = (np.atleast_1d(b) * mass)[:, None] * q
    out = np.empty((z.shape[0], nch + len(E2.PAIRS)), dtype=complex)
    out[:, :nch] = jv(0, z) @ integ[:nch].T
    for offset, nu in enumerate(E2.ORDERS, nch):
        out[:, offset] = jv(nu, z) @ integ[offset]
    return out


def _analytic_terms(alpha, mass, b):
    from scipy.special import k0, k1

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
    it = 1j * d0 * d0
    blk = E2.coupled(d0)
    sq = 1j * np.einsum("nij,njk->nik", blk, blk)
    for i, col in enumerate(E2.DIAGONAL):
        it[:, col] = sq[:, i, i]
    for k, (i, j) in enumerate(((0, 1), (0, 2), (1, 2)), len(E2.CHANNELS)):
        it[:, k] = sq[:, i, j]
    return it


def group_min(values):
    return np.minimum(np.min(values[:, :NCH], axis=1),
                      np.linalg.eigvalsh(E2.coupled(values))[:, 0])


def phase_delay(stencil, energy):
    delay, err, _, _ = delays_from(stencil, energy)
    return np.min(delay, axis=1), np.min(delay + err, axis=1)


def max_exponent_log_norm(phase):
    """log(||exp(2i phase)||₂²); remove a scalar to avoid overflow."""
    log_norms = np.max(-4 * phase[:, SINGLE].imag, axis=1)
    for i, block in enumerate(E2.coupled(phase)):
        generator = 2j * block
        shift = max(np.linalg.eigvals(generator).real)
        value = 2 * (shift + np.log(svdvals(expm(generator - shift * np.eye(3)))[0]))
        log_norms[i] = max(log_norms[i], value)
    return log_norms


def prefactor_delay(tree, remainder, energy):
    """Half real proper-delay generator, using S^-1 dS/dE when invertible.

    Scalar expression uses P'/P + 2i delta0'. The coupled expression uses
    the product rule and the Fréchet derivative of the matrix exponential.
    """
    h, fine = fd_steps()
    p = [1 + 2j * r[:, :NCH] for r in remainder]
    p_blocks = [np.eye(3) + 2j * E2.coupled(r) for r in remainder]
    tree_blocks = [E2.coupled(d) for d in tree]
    estimates = []
    for left, right, step in ((1, 2, h), (3, 4, fine)):
        ds = 2 * step * energy
        d_tree = (tree[right] - tree[left]) / ds
        d_pref = (p[right] - p[left]) / ds
        diag = d_tree[:, :NCH].real + (d_pref / p[0]).imag / 2
        slope = np.min(diag[:, SINGLE], axis=1)
        for i, (p0, t0) in enumerate(zip(p_blocks[0], tree_blocks[0])):
            diff = (p_blocks[right][i] - p_blocks[left][i]) / ds
            block_dot = (tree_blocks[right][i] - tree_blocks[left][i]) / ds
            generator = 2j * t0
            shift = max(np.linalg.eigvals(generator).real)
            u, du = expm_frechet(generator - shift*np.eye(3), 2j*block_dot)
            if max(np.linalg.cond(p0), np.linalg.cond(u)) > 1e10:
                slope[i] = np.nan
                continue
            smith = np.linalg.solve(u, np.linalg.solve(p0, diff) @ u + du) / (2j)
            slope[i] = min(slope[i], np.linalg.eigvalsh((smith + smith.conj().T) / 2)[0])
        estimates.append(slope)
    valid = np.isfinite(estimates[0]) & np.isfinite(estimates[1])
    return estimates[1], estimates[1]+np.abs(estimates[1]-estimates[0]), valid


def prefactor_log_norm(tree, r):
    scalar = 2*np.log(np.abs(1+2j*r[:, SINGLE])) - 4*tree[:, SINGLE].imag
    block_result = []
    for a, b in zip(E2.coupled(tree), E2.coupled(r)):
        g = 2j*a
        shift = max(np.linalg.eigvals(g).real)
        sigma = svdvals((np.eye(3)+2j*b) @ expm(g-shift*np.eye(3)))[0]
        block_result.append(2*(shift+np.log(sigma)))
    return np.maximum(np.max(scalar, axis=1), block_result)


def leading_cut(tree):
    """Leading transverse convolution of available Hermitian Born amplitudes.

    For T0=2H, 2 Im T1=T0 T0†. The phase-normalized loop is i H².
    When projecting onto a single external species, its off-diagonal
    transitions contribute as positive squares. They are elastic when
    retaining the entire coupled block.
    """
    h = E2.coupled(tree.real)
    gram = h @ h
    inelastic = np.sum((h - np.eye(3)*h)**2, axis=2)
    recovered = np.diagonal(gram, axis1=1, axis2=2) - np.diagonal(h, axis1=1, axis2=2)**2
    return gram, inelastic, float(np.max(np.abs(recovered - inelastic)))


def run_box(alpha):
    factors = _factors()
    rules = [composite_rule(res) for res in (1, 2)]
    meshes = [
        [integrands_at(alpha*f*f, r, weights, spectral)
         for f in factors]
        for (r, weights), spectral in zip(rules, (16, 32))
    ]
    rows = []
    for mass in E2.ALL_MASSES:
        x = mass**2
        energy = mass*math.sqrt(alpha)
        b = E2.radius(energy)*np.array(BOX_B_OVER_RS)
        results = []
        for mesh in meshes:
            tree, planar, all_box, qpm, c3 = [], [], [], [], []
            for f, (q, a, st, sym) in zip(factors, mesh):
                born = x*_hankel(q, a, mass, b)
                shapiro, d2, d3 = _analytic_terms(alpha*f*f, mass, b)
                born[:, :NCH] += shapiro[:, None]
                tree.append(born)
                planar.append(x*x*_hankel(q, st, mass, b))
                all_box.append(x*x*_hankel(q, sym, mass, b))
                qpm.append(d2)
                c3.append(d3)
            results.append((tree, planar, all_box, qpm, c3))
        tree, planar, all_box, qpm, c3 = results[1]
        tree_c, planar_c, box_c, _, _ = results[0]
        drifts = [np.max(abs(f[0]-c[0])/np.maximum(1, abs(f[0])), axis=1)
                  for f,c in ((tree,tree_c),(planar,planar_c),(all_box,box_c))]
        resolution = np.maximum(drifts[0], drifts[2])
        all_resolution = np.maximum.reduce(drifts)
        rem = [bb-_iteration(born) for bb,born in zip(all_box,tree)]
        rem_s = [bb-_iteration(born) for bb,born in zip(planar,tree)]
        # Inherited W50 control includes the analytic 3PM term.
        control = [born+rr+np.pad(d3[:, None]*np.ones(NCH), ((0,0),(0,3)))
                   for born,rr,d3 in zip(tree,rem,c3)]
        phase_s = [born+rr for born,rr in zip(tree,rem_s)]
        phase_sym = [born+rr for born,rr in zip(tree,rem)]
        # Optional toy real part plus a unitary exponent for the retained block.
        # Its strict one-loop imaginary term is the Born Gram, already
        # generated by exponentiation. It supplies no dispersive completion.
        phase_optical = [born.real+rr.real for born,rr in zip(tree,rem)]
        gram, inelastic, error = leading_cut(tree[0])
        coupled_im = np.linalg.eigvalsh(E2.coupled(rem[0].imag))[:,0]
        im_scale = np.maximum(1.0, np.maximum(np.max(abs(tree[0])**2,axis=1),
                                             np.max(abs(all_box[0]),axis=1)))
        diag_qpm_mismatch = abs(rem[0][:,:NCH].real - qpm[0][:,None])/abs(qpm[0][:,None])
        scores = {}
        for key, phase in (("planar_s_exponent",phase_s),
                           ("symmetric_exponent",phase_sym),
                           ("optical_gram_control",phase_optical),
                           ("inherited_w50",control)):
            delay, delay_upper = phase_delay(phase,energy)
            scores[key] = (delay, delay_upper, max_exponent_log_norm(phase[0]), None)
        delay, upper, valid = prefactor_delay(tree,rem,energy)
        scores["symmetric_prefactor"] = (delay, upper, prefactor_log_norm(tree[0],rem[0]), valid)
        for i, eta in enumerate(BOX_B_OVER_RS):
            conventions = {
                name: {"delay": None if ok is not None and not ok[i] else float(d[i]),
                       "upper": None if ok is not None and not ok[i] else float(du[i]),
                       "log_norm_squared": float(norm[i])}
                for name,(d,du,norm,ok) in scores.items()
            }
            rows.append(dict(alpha=alpha,mass=mass,b_over_rs=eta,energy=energy,
                             resolution=float(resolution[i]),all_resolution=float(all_resolution[i]),
                             prefactor_conditioned=bool(valid[i]),conventions=conventions,
                             toy_im_scaled=float(min(coupled_im[i],np.min(rem[0][i,:NCH].imag))/im_scale[i]),
                             tree_im_max=float(np.max(np.abs(tree[0][i].imag))),
                             tree_abs_max=float(np.max(abs(tree[0][i]))),
                             quantum_mismatch_min=float(np.min(diag_qpm_mismatch[i])),
                             quantum_mismatch_max=float(np.max(diag_qpm_mismatch[i])),
                             projected_inelastic_max=float(np.max(inelastic[i])),
                             born_gram_min_eigenvalue=float(np.linalg.eigvalsh(gram[i])[0]),
                             gram_recovery_error=error))
    return {"nodes":[len(rule[0]) for rule in rules],"anchors":rows}


def shapiro_cell(alpha, mu_squared):
    """Two stencils at fixed central b, ranked over the archived impact grid."""
    from scipy.special import k0
    factors = _factors()
    stencil = [alpha*f*f for f in factors]
    if min(stencil) <= mu_squared <= max(stencil):
        return {"alpha":alpha,"mu_squared":mu_squared,"excluded_pole":True}
    previous = W.MU2
    W.MU2 = mu_squared
    try:
        integrands = [E2.kernel(a, order=128) for a in stencil]
        eta = E2.impact_ladder()
        rows = []
        for mass in E2.ALL_MASSES:
            energy = mass*math.sqrt(alpha)
            b = E2.radius(energy)*eta
            k = k0(math.sqrt(mu_squared)*mass*b)
            full = [E2.phases(a,mass,b,integrands=p) for a,p in zip(stencil,integrands)]
            subtracted = []
            for a,v in zip(stencil,full):
                copy = v.copy()
                copy[:,:NCH] -= (E2.GN*a*mass**2*k)[:,None]
                subtracted.append(copy)
            row = {"mass":mass, "shapiro_delay_min":float(np.min(2*E2.GN*energy*k))}
            for label,values in (("full",full),("subtracted",subtracted)):
                raw, err, _, _ = delays_from(values,energy)
                upper = np.min(raw+err,axis=1)
                lower = np.min(raw-err,axis=1)
                index = np.argmin(upper)
                center = values[0].real
                row[label] = {"minimum_raw":float(np.min(raw)),
                              "minimum_upper":float(upper[index]),
                              "binding_b_over_rs":float(eta[index]),
                              "minimum_lower":float(np.min(lower)),
                              "resolved_negative_impacts":int(np.count_nonzero(upper<0)),
                              "resolved_positive_impacts":int(np.count_nonzero(lower>0)),
                              "phase_min":float(np.min(group_min(center))),
                              "phase_max":float(np.max(center[:,:NCH]))}
            rows.append(row)
        return {"alpha":alpha,"mu_squared":mu_squared,"rows":rows}
    finally:
        W.MU2 = previous


def shapiro_grid():
    """Archived scan plus local resolution inside the known regulator window."""
    base = np.round(np.geomspace(1e-4,1000.,240), 13)
    extra = np.r_[np.linspace(1.65,2.45,81), [1.0, 2.5, 25.0, 32.0]]
    alphas = np.unique(np.r_[base,extra])
    return [float(a) for a in alphas]


def run_shapiro(alpha):
    return [shapiro_cell(alpha, float(mu)) for mu in np.geomspace(1e-12,1e-4,17)]
