"""X23B per-matrix analysis built only on the X23B core (ffcore, spectrum, partition).

For one GGSO matrix of the Eq. (11.5) basis this returns: basis and group
rule checks, the massless spectrum counts, physical tree tachyons, the chiral
Pati-Salam index per sector and in total, the gauge algebra (with the sectors
that supply the vectors), the V_i triplet sectors, the S+b_i heavy-Higgs
sectors, neutral scalars, the linear traces of every right-moving U(1) over the
massless Weyl fermions (the Fayet-Iliopoulos input), hidden SU(2) one-loop beta
coefficients, the exact q-expansion compared with the printed one, and the
fundamental-domain integral in the 2408.03928 Eq. (5.1) normalisation.
"""
import collections
from fractions import Fraction as Fr

import mpmath as mp
import numpy as np

from ffcore import Model, NL, survivors
from inputs_x23b import BASIS_11_5, BASIS_ORDER, PAIRS_LL, PAIRS_RR
from spectrum_x23b import (full_spectrum, family_index, gauge_vectors, gauge_group,
                           neutral_scalars, unit_names, HALF)
from partition_x23b import (q_expansion, check_level_matching, physical_tachyons,
                            integral_terms, PREFACTOR_2408_03928)


def build(C):
    return Model(BASIS_11_5, BASIS_ORDER, C, extra_units=PAIRS_LL + PAIRS_RR)


def sector_name(model, a):
    if a == 0:
        return "NS"
    return "+".join(model.order[k] for k in range(model.n) if a >> k & 1)


def mask(model, names):
    m = 0
    for nm in names:
        m ^= 1 << model.order.index(nm)
    return m


V_SECTORS = {"V1": ["b2", "b3", "alpha", "beta"], "V2": ["b1", "b3", "alpha", "gamma"],
             "V3": ["b1", "b2", "beta", "gamma"]}   # 2604.07950v2 Sec. 11.1, printed p. 47


def ps_spinor_sectors(model):
    """Sectors (phase independent) whose massless states can be PS spinors:
    psi^mu and all psib^{1..5} periodic, and E_L <= 0, E_R <= 0 with a
    level-matched massless combination available."""
    from ffcore import IDX
    psib = [IDX["psib%d_a" % k] for k in range(1, 6)]
    out = []
    for a in range(model.N):
        v = model.X[a]
        if not v[model.psi] or not all(v[i] for i in psib):
            continue
        EL, ER = model.sector_energies(a)
        ok = any(EL + nl == 0 and ER + nr == 0
                 for nl in (Fr(0), HALF) for nr in (Fr(0), HALF, Fr(1)))
        if ok:
            out.append(sector_name(model, a))
    return out


def u1_traces(model, spec):
    """Sum over massless helicity +1/2 states of each right-moving unit charge."""
    names = unit_names(model)
    right = [k for k, u in enumerate(model.units) if u[1] == -1]
    tr = {names[k]: Fr(0) for k in right}
    for a, blocks in spec["sectors"].items():
        for blk in blocks:
            if not blk["fermion"]:
                continue
            for (Q, h, m, d) in blk["states"]:
                if h != HALF:
                    continue
                for k in right:
                    tr[names[k]] += m * Q[k]
    return {k: str(v) for k, v in tr.items()}


def hidden_su2_b0(model, spec):
    """b0 = 11/3 C2 - 2/3 sum_Weyl T - 1/3 sum_cplx-scalar T for SU(2)_{+-}
    inside each hidden SO(4) = phib^{2j-1}, phib^{2j}; T3 = (q1 +- q2)/2.
    Valid only where that SO(4) is not enhanced (checked by the caller)."""
    names = unit_names(model)
    out = {}
    for j in range(1, 5):
        k1 = names.index("phib%d" % (2 * j - 1))
        k2 = names.index("phib%d" % (2 * j))
        for sgn, lab in ((1, "+"), (-1, "-")):
            sf = Fr(0)
            ss = Fr(0)
            for a, blocks in spec["sectors"].items():
                for blk in blocks:
                    for (Q, h, m, d) in blk["states"]:
                        t3 = (Q[k1] + sgn * Q[k2]) / 2
                        if t3 == 0:
                            continue
                        if blk["fermion"] and h == HALF:
                            sf += m * t3 * t3
                        elif (not blk["fermion"]) and h == 0:
                            ss += m * t3 * t3
            # sum_Weyl T(R) = sum over Weyl states of T3^2; complex scalar = 2 states
            b0 = Fr(22, 3) - Fr(2, 3) * sf - Fr(1, 3) * (ss / 2)
            out["SO4_%d%d_%s" % (2 * j - 1, 2 * j, lab)] = str(b0)
    return out


def lambda_values(coeffs, cuts=(1,)):
    """Raw integral and Lambda/M^4 for each coefficient cut (levels <= cut)."""
    out = {}
    for cut in cuts:
        s, c, per = integral_terms(coeffs, mmax_cut=cut)
        raw = s + c
        out[str(cut)] = {"strip": float(s), "curved": float(c), "raw": float(raw),
                         "Lambda": float(PREFACTOR_2408_03928 * raw)}
    return out


def display_truncated(coeffs, printed):
    """Integral of exactly the printed terms (our coefficients at printed keys)."""
    keys = {(Fr(m), Fr(n)) for (m, n) in printed}
    sub = {k: v for k, v in coeffs.items() if k in keys}
    s, c, per = integral_terms(sub)
    return {"raw": float(s + c), "Lambda": float(PREFACTOR_2408_03928 * (s + c)),
            "per_term": {"%s,%s" % k: v for k, v in per.items()}}


def analyse(C, label, printed_Z=None, lam_cuts=(1, 6), with_b0=True):
    M = build(C)
    rep = {"label": label}
    rep["basis_rule_failures"] = {k: [str(x) for x in v] for k, v in M.check_basis_rules().items()}
    rep["n_fourfold_checked"] = M.n_fourfold
    rep["group_rules"] = M.check_group_rules()
    sp = full_spectrum(M)
    rep["NB"] = sp["NB"]
    rep["NF"] = sp["NF"]
    rep["tachyon_sectors"] = [dict(t, sector=sector_name(M, t["sector"])) for t in sp["tachyons"]]
    per, tot, net = family_index(M, sp)
    rep["family_per_sector"] = {sector_name(M, a): v for a, v in sorted(per.items())}
    rep["family_totals"] = tot
    rep["families"] = list(net)
    vecs, other, rnames = gauge_vectors(M, sp)
    gg = gauge_group(M, sp)
    rep["n_vectors"] = gg["n_vectors"]
    rep["nonabelian"] = gg["nonabelian"]
    rep["n_abelian"] = gg["n_abelian"]
    rep["vectors_by_sector"] = dict(collections.Counter(sector_name(M, a) for (a, q, d) in vecs))
    rep["other_helicity1"] = sum(gg["other_helicity1"].values())
    vi = {}
    for k, nm in V_SECTORS.items():
        a = mask(M, nm)
        vi[k] = sum(sum(r[2] for r in blk["states"]) for blk in sp["sectors"].get(a, []))
    rep["V_states"] = vi            # every massless state in V_i, hidden ones included
    vt = {}
    for k, nm in V_SECTORS.items():   # the colour triplets psib^{1,2,3}|V_i> of p. 47
        a = mask(M, nm)
        vt[k] = sum(r[2] for blk in sp["sectors"].get(a, []) for r in blk["states"]
                    if str(r[3]).startswith(("psib1", "psib2", "psib3")))
    rep["V_triplet_states"] = vt
    hh = {}
    for i in (1, 2, 3):
        a = mask(M, ["S", "b%d" % i])
        hh["S+b%d" % i] = sum(sum(r[2] for r in blk["states"]) for blk in sp["sectors"].get(a, []))
    rep["heavy_higgs_states"] = hh
    ns = neutral_scalars(M, sp)
    rep["neutral_scalars"] = sorted("%s:%s:%d" % (sector_name(M, a), d, m) for (a, d), m in ns.items())
    rep["u1_traces"] = u1_traces(M, sp)
    if with_b0:
        rep["hidden_su2_b0"] = hidden_su2_b0(M, sp)
    coeffs = q_expansion(M, mmax=max(lam_cuts))
    rep["level_matching_violations"] = len(check_level_matching(coeffs))
    rep["physical_tachyon_terms"] = len(physical_tachyons(coeffs))
    low = {"%s,%s" % k: v for k, v in sorted(coeffs.items()) if k[0] <= 1 and k[1] <= 1}
    rep["Z_low"] = low
    if printed_Z is not None:
        pr = {"%s,%s" % (Fr(m), Fr(n)): v for (m, n), v in printed_Z.items()}
        rep["Z_printed_match"] = all(low.get(k) == v for k, v in pr.items())
        rep["Z_extra_terms_at_level_le_1"] = sorted(set(low) - set(pr))
        rep["Lambda_display_truncated"] = display_truncated(coeffs, printed_Z)
    rep["Lambda_by_cut"] = lambda_values(coeffs, cuts=lam_cuts)
    return M, sp, coeffs, rep


def curved_cell_gauss(coeffs, order=160, cut=None):
    """Independent 2D Gauss-Legendre evaluation of the curved cell
    sqrt(1-x^2) <= y <= 1, |x| <= 1/2, of y^-3 sum a q^m qbar^n (real part)."""
    xg, wg = np.polynomial.legendre.leggauss(order)
    total = 0.0
    xs = 0.25 * (xg + 1.0)          # x in [0, 1/2]; integrand even in x
    wx = 0.25 * wg
    terms = [(float(m), float(n), a) for (m, n), a in coeffs.items()
             if cut is None or (m <= cut and n <= cut)]
    for x, w in zip(xs, wx):
        ylo = np.sqrt(1.0 - x * x)
        ys = ylo + (1.0 - ylo) * 0.5 * (xg + 1.0)
        wy = (1.0 - ylo) * 0.5 * wg
        f = np.zeros_like(ys)
        for (m, n, a) in terms:
            f += a * np.exp(-2 * np.pi * (m + n) * ys) * np.cos(2 * np.pi * (m - n) * x)
        total += w * float(np.sum(wy * f * ys ** -3))
    return 2.0 * total
