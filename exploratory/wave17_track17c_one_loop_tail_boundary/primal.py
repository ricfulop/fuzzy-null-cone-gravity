"""Task 1/2: inside endpoints on the continuum-transfer model (exact primal witnesses).

The explicit-state model CS(beta, j0) has, on every 16C 4x mass node x, the states with
J <= J_cap(x) <= J_A(x), whose rows are computed with csmodel.fine_rule(x, J_A(x)). No Bessel
surrogate blocks. Source and contact columns are 16C's (vendored ircore.build, cut_matched).
A witness found here is exact on this float model; extra spins or masses only add columns,
so it stays feasible in every spin completion.
"""
from __future__ import annotations

import time
from fractions import Fraction

import numpy as np

import csmodel as cs
import separator as sep

ic = cs.ic
import reproduce as rp16  # noqa: E402  vendored 16C (repair, check, find helpers)
import solver as solver16  # noqa: E402
import exact as ex16  # noqa: E402


def rays_model(beta, j0, jcap_fn, case=sep.CASE, per_period=1.0, masses=None):
    """Return an ircore.Rays-compatible object with CS rows for J <= jcap_fn(x, J_A(x))."""
    x, dx = ic.mass_nodes(case["factor"])
    idx = range(len(x)) if masses is None else masses
    nn, cn, bn, meta_n = [], [], [], []
    psd, cp, bp, meta_b = [], [], [], []
    rules = {}
    for k in idx:
        xv, dxv = x[k], dx[k]
        ja = sep.j_cut(xv, beta, j0)
        jc = min(ja, jcap_fn(xv, ja))
        p, w = cs.fine_rule(xv, ja, p_min=case["p_min"], per_period=per_period)
        rules[float(xv)] = (len(p), ja)
        js = list(range(jc + 1))
        out = cs.rows_at_mass(xv, js, cs.Smear(p, w, r=case["r"]), case["q0"])
        s_eq, s_op, blk = cs.helicity_states(js)
        for j in s_eq:
            nn.append(out["eq"][j]); cn.append(cs.cap(j, dxv, xv)); bn.append(2 * j / np.sqrt(xv)); meta_n.append(("eq", j, xv))
        for j in s_op:
            nn.append(out["opp"][j]); cn.append(cs.cap(j, dxv, xv)); bn.append(2 * j / np.sqrt(xv)); meta_n.append(("opp", j, xv))
        for j in blk:
            psd.append(np.stack([out["eq"][j], out["opp"][j], out["mix"][j]]))
            cp.append(cs.cap(j, dxv, xv)); bp.append(2 * j / np.sqrt(xv)); meta_b.append(("pair", j, xv))
    R = ic.Rays(np.array(nn), np.array(psd), np.array(cn), np.array(cp), np.array(bn), np.array(bp), meta_n, meta_b)
    return R, rules


def model_dict(R, case=sep.CASE):
    src, C = sep.source_and_contacts(case)
    return dict(rays=R, source=src, C=C, config=dict(case))


def max_t(model, center, d, ids=None, max_iter=200):
    """Numerical primal maximum of t along g = center + t d (Clarabel, 16C joint solver)."""
    R = model["rays"]
    ns_ids = np.arange(len(R.nn)) if ids is None else ids[0]
    nb_ids = np.arange(len(R.psd)) if ids is None else ids[1]
    Cd = (model["C"] @ np.array(d, dtype=float))[:, None]
    b = np.array([float(v) for v in rp16.target(model, {i: v for i, v in enumerate(center)})])
    info, x = solver16.joint(R.nn[ns_ids], R.psd[nb_ids], R.cn[ns_ids], R.cp[nb_ids], b, Cd, phase=False,
                             objective=np.array([-1.0]), max_iter=max_iter)
    return info


def exact_witness(model, g, tries):
    """16C's find (phase-1 + exact repair), accepted only by the independent checker in certify.py."""
    fixed = {i: v for i, v in enumerate(g)}
    return rp16.find(model, fixed=fixed, screen=False, tries=tries)


def absorber_rays(xs_idx, js, case=sep.CASE, per_period=1.0):
    """Explicit high-spin states (x_k, J) for k in xs_idx and J in js, each row computed with a rule
    resolving its own spin (csmodel.fine_rule(x, max(js)))."""
    x, dx = ic.mass_nodes(case["factor"])
    nn, cn, bn, meta_n = [], [], [], []
    psd, cp, bp, meta_b = [], [], [], []
    js = sorted(js)
    for k in xs_idx:
        xv, dxv = x[k], dx[k]
        p, w = cs.fine_rule(xv, max(js), p_min=case["p_min"], per_period=per_period)
        out = cs.rows_at_mass(xv, js, cs.Smear(p, w, r=case["r"]), case["q0"])
        for i, j in enumerate(js):
            if j % 2:
                nn.append(out["opp"][i]); cn.append(cs.cap(j, dxv, xv)); bn.append(2 * j / np.sqrt(xv)); meta_n.append(("opp", j, xv))
            else:
                psd.append(np.stack([out["eq"][i], out["opp"][i], out["mix"][i]]))
                cp.append(cs.cap(j, dxv, xv)); bp.append(2 * j / np.sqrt(xv)); meta_b.append(("pair", j, xv))
    return dict(nn=nn, cn=cn, bn=bn, meta_n=meta_n, psd=psd, cp=cp, bp=bp, meta_b=meta_b)


def merge(R, extra):
    nn = np.vstack([R.nn] + ([np.array(extra["nn"])] if extra["nn"] else []))
    psd = np.concatenate([R.psd] + ([np.array(extra["psd"])] if extra["psd"] else []))
    return ic.Rays(nn, psd, np.r_[R.cn, extra["cn"]], np.r_[R.cp, extra["cp"]], np.r_[R.bn, extra["bn"]],
                   np.r_[R.bp, extra["bp"]], list(R.meta_n) + extra["meta_n"], list(R.meta_b) + extra["meta_b"])
