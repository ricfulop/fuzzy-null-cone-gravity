"""Audit X24F probe C: V2 (T/U dynamical) and D-flatness, written for this audit.

* Moduli dependence (arXiv:1107.2137 Rule 5; hep-th/9211027 Sec. 2-3): a Z2 plane i carries
  worldsheet instantons, hence T_i/U_i dependence of the holomorphic coupling, only if the
  coupling has t_i >= 3 fields twisted in that plane.  Trilinears here have t_i <= 2 in every
  plane, so they are moduli-independent constants (U1 U2 U3: the gauge coupling).
* For each of the 16 retained rows: its leading terms (minimal dressing order), their degree and
  instanton planes, and the first Rule-5-allowed term of higher order (the first place where a
  second monomial and any T/U dependence can enter a row led by a single trilinear).
* 24F's "eight-equation block" uses trilinears dressed by phi1 phi2 and phi6 phi7; every such
  term is Rule-5 forbidden (probe_v1 output), so that block has no T/U or neutral-product
  dependence at that order.
* D-flatness: (i) exact: the X24B witness rotated by a compact SU(2) in the x4/x5 plane to the
  aligned chart satisfies sum_c |v_c|^2 w_c = -T with all 26 chart weights strictly positive, so
  -T lies in the relative interior of the chart weight cone; (ii) Kempf-Ness/convexity then gives
  one D-flat point on the complexified torus orbit of every all-nonzero chart point, shown
  numerically at seeded random points by minimising Phi(t) = sum |z_c|^2 exp(2 w_c.t) + 2 T.t.
"""
import json
import os
import sys
from fractions import Fraction as F

import numpy as np
from scipy.optimize import Bounds, LinearConstraint, milp

sys.dont_write_bytecode = True
HERE = os.path.dirname(os.path.abspath(__file__))
if os.path.join(HERE, "engine") not in sys.path:
    sys.path.insert(0, os.path.join(HERE, "engine"))

import audit_core as A  # noqa: E402
import fixed_space as FS  # noqa: E402
import fsystem as FSY  # noqa: E402
import probe_v1 as P1  # noqa: E402
import probe_vacuum as PV  # noqa: E402


def next_rule5_dressing(core, min_order, bigM=200, nmax=15, need_instanton=False, floor=None):
    """Minimal-degree Rule-5-compliant dressing with order >= min_order + 1 (or >= floor when given).
    need_instanton: at least one plane with t_i >= 3, i.e. a term that can carry T_i/U_i dependence."""
    act = P1.S()["active"]
    nk = len(act)
    fl = A.fields()

    def tr(fields):
        t, r = [0, 0, 0], [0, 0, 0]
        for f in fields:
            for i in range(3):
                Ri = fl[f]["R"][i]
                r[i] += int(Ri)
                t[i] += 1 if Ri == 1 else 0
        return t, r
    tc, rc = tr(core["gen"])
    tk = [tr(a["gen"]) for a in act]
    cost, cons, _, _ = P1._milp_base(core["chi"])
    nv = nk + 9 + 3
    cost = np.concatenate([cost, np.zeros(3)])
    cost[:nk] = [len(a["gen"]) for a in act]      # minimise the number of fields (degree), not the order
    cons2 = []
    for c in cons:
        Am = np.zeros((c.A.shape[0], nv))
        Am[:, :nk + 9] = c.A
        cons2.append(LinearConstraint(Am, c.lb, c.ub))
    o = np.zeros(nv)
    o[:nk] = 1
    cons2.append(LinearConstraint(o[None, :], min_order + 1 if floor is None else floor, np.inf))
    if need_instanton:
        bsum = np.zeros(nv)
        bsum[nk + 9:] = 1
        cons2.append(LinearConstraint(bsum[None, :], 1, np.inf))
    for i in range(3):
        rr, tt = np.zeros(nv), np.zeros(nv)
        for k in range(nk):
            rr[k] = tk[k][1][i]
            tt[k] = tk[k][0][i]
        cons2.append(LinearConstraint(rr[None, :], 2 - rc[i], np.inf))
        r2 = rr.copy()
        r2[nk + 9 + i] = -bigM
        cons2.append(LinearConstraint(r2[None, :], -np.inf, 2 - rc[i]))
        t2 = tt.copy()
        t2[nk + 9 + i] = -3
        cons2.append(LinearConstraint(t2[None, :], -tc[i], np.inf))
    lb = np.concatenate([np.zeros(nk), -400 * np.ones(9), np.zeros(3)])
    ub = np.concatenate([nmax * np.ones(nk), 400 * np.ones(9), np.ones(3)])
    res = milp(cost, constraints=cons2, integrality=np.ones(nv), bounds=Bounds(lb, ub))
    if res.status != 0:
        return None
    n = tuple(int(round(x)) for x in res.x[:nk])
    assert P1.allowed(core, n) and P1.rule5(P1.term_fields(core, n))[0]
    if need_instanton:
        assert P1.moduli_planes(P1.term_fields(core, n))
    return n


def sigma_odd_self(ci, n):
    """True if the D4 swap maps the term to minus itself, so its coefficient vanishes."""
    c2, n2, sg = P1.sigma_term(ci, n)
    return c2 == ci and tuple(n2) == tuple(n) and sg == -1


def leading_terms(ci, c, max_extra=8, cap_extra=60):
    """Lowest-order non-vanishing terms of one core: Rule-5 allowed and not sigma-odd self-conjugate.
    The minimal order is enumerated completely (cap 400, asserted); higher orders, reached only when
    every minimal term vanishes, use cap_extra and record whether the cap was hit."""
    o0 = sum(P1.min_rule5_dressing(c))
    out, skipped, capped = [], [], False
    for o in range(o0, o0 + max_extra + 1):
        ns, cap = P1.enumerate_dressings(c, o, cap=400 if o == o0 else cap_extra)
        if o == o0:
            assert not cap
        capped = capped or cap
        for m in ns:
            fl = P1.term_fields(c, m)
            if not P1.rule5(fl)[0]:
                continue
            if sigma_odd_self(ci, m):
                skipped.append({"order": o, "degree": len(fl)})
                continue
            out.append({"core": P1.gname(c["gen"]), "order": o, "degree": len(fl),
                        "moduli_planes": P1.moduli_planes(fl)})
        if out:
            break
    return out, skipped, capped


def row_table():
    st = P1.S()
    cores = st["cores"]
    names = [P1.gname(a["gen"]) for a in st["active"]]
    out = {}
    for r in P1.rows16():
        lead, sigma_skipped, capped = [], [], False
        for ci, c in enumerate(cores):
            if r not in c["lin"]:
                continue
            got, skip, cap = leading_terms(ci, c)
            lead += got
            sigma_skipped += [dict(x, core=P1.gname(c["gen"])) for x in skip]
            capped = capped or cap
        mindeg = min(x["degree"] for x in lead)
        lead_min = [x for x in lead if x["degree"] == mindeg]
        out["%s[%d]" % r] = {"leading_degree": mindeg, "n_leading_terms": len(lead_min),
                             "leading_moduli_planes": sorted({p for x in lead_min for p in x["moduli_planes"]}),
                             "leading_cores": sorted({x["core"] for x in lead_min}),
                             "all_cores_min_degree": {x["core"]: min(y["degree"] for y in lead
                                                                      if y["core"] == x["core"]) for x in lead},
                             "sigma_odd_skipped": sigma_skipped, "higher_order_cap_hit": capped}
    # first higher-order Rule-5 term for rows led by trilinears
    for r, d in out.items():
        if d["leading_degree"] != 3:
            continue
        best = None
        for ci, c in enumerate(cores):
            if (r.split("[")[0], int(r.split("[")[1][:-1])) not in c["lin"]:
                continue
            n0 = P1.min_rule5_dressing(c)
            n = next_rule5_dressing(c, sum(n0))
            if n is None:
                continue
            fl = P1.term_fields(c, n)
            cand = {"core": P1.gname(c["gen"]), "order": sum(n), "degree": len(fl),
                    "moduli_planes": P1.moduli_planes(fl),
                    "dressing": " ".join("%s^%d" % (names[k], p) if p > 1 else names[k]
                                         for k, p in enumerate(n) if p)}
            if best is None or cand["degree"] < best["degree"]:
                best = cand
        d["first_higher_rule5_term"] = best
        tu = None
        for ci, c in enumerate(cores):
            if (r.split("[")[0], int(r.split("[")[1][:-1])) not in c["lin"]:
                continue
            n = next_rule5_dressing(c, 0, need_instanton=True, floor=0)
            if n is None:
                continue
            fl = P1.term_fields(c, n)
            cand = {"core": P1.gname(c["gen"]), "order": sum(n), "degree": len(fl),
                    "moduli_planes": P1.moduli_planes(fl), "sigma_odd_self": sigma_odd_self(ci, n),
                    "dressing": " ".join("%s^%d" % (names[k], p) if p > 1 else names[k]
                                         for k, p in enumerate(n) if p)}
            if tu is None or cand["degree"] < tu["degree"]:
                tu = cand
        d["first_tu_term"] = tu
    return out


def aligned_witness():
    """X24B witness with x4, x5 rotated by a compact SU(2) to x4 = |x4| e1, x5 = |x5| e2.  The
    rotation is unitary, so the Cartan moment map of the rotated point is computed directly."""
    _, pts = A.load_witness()
    x4 = pts["x4"][1]
    x5 = pts["x5"][1]
    assert x4[0] == 0 and x5[0] == 0
    assert x4[1] * x5[1] + x4[2] * x5[2] == 0 and pts["x4"][0] == pts["x5"][0]
    al = dict(pts)
    al["x4"] = (pts["x4"][0], (F(0), F(1), F(0)))
    al["x5"] = (pts["x5"][0], (F(0), F(0), F(1)))
    return pts, al


def dflat_exact():
    pts, al = aligned_witness()
    d0 = A.dflat_check(pts)
    d1 = A.dflat_check(al)
    chart = P1.S()["coords"]
    # chart coordinates' |v|^2 at the aligned witness (each field one nonzero axis)
    norms = {}
    for (n, i) in chart:
        n2, d = al[n]
        norms["%s[%d]" % (n, i)] = str(n2 * d[i] * d[i] if A.block_of(n) else n2)
    return {"witness_cartan_residual_zero": all(x == 0 for x in d0["cartan_residual"]),
            "aligned_cartan_residual_zero": all(x == 0 for x in d1["cartan_residual"]),
            "aligned_offdiag_zero": all(not v for v in d1["offdiag_nonzero"].values()),
            "aligned_hidden_scalar": d1["traceless_zero"],
            "chart_norms_all_positive": all(F(v) > 0 for v in norms.values()),
            "n_chart": len(chart), "chart_norms": norms}


def dflat_numeric(seeds=(24071, 24072, 24073, 24074, 24075)):
    st = P1.S()
    chart = st["coords"]
    W = np.array([[float(x) for x in FS.comp_weights(n)[i]] for (n, i) in chart])   # 26 x 16
    T = np.array([float(x) for x in A.model()["T"]])
    # basis of the span of the chart weights (11-dim)
    U, s, Vt = np.linalg.svd(W, full_matrices=False)
    r = int((s > 1e-9 * s.max()).sum())
    B = Vt[:r].T                                   # 16 x r
    Tproj_resid = float(np.linalg.norm(T - B @ (B.T @ T)))
    out = {"torus_rank": r, "T_outside_span_norm": Tproj_resid, "runs": []}
    for sd in seeds:
        rng = np.random.default_rng(sd)
        a = np.exp(rng.normal(size=len(chart)) * 1.5)    # |z_c|^2, log-normal
        Wb = W @ B
        c = B.T @ T

        def phi(t):
            with np.errstate(over="ignore"):
                return float(np.sum(a * np.exp(2 * Wb @ t)) + 2 * c @ t)

        # Phi is strictly convex on the span (Hessian 4 Wb^T diag(e) Wb, Wb of full rank r): damped
        # Newton with backtracking far from the minimum, full Newton steps once the residual is below
        # 1e-6 (Armijo tests on Phi stall at its floating-point floor).
        t = np.zeros(r)
        it = 0
        for it in range(200):
            e = a * np.exp(2 * Wb @ t)
            res = W.T @ e + T
            if np.abs(res).max() < 1e-11 * max(1.0, np.abs(T).max()):
                break
            g = 2 * Wb.T @ e + 2 * c
            H = 4 * (Wb.T * e) @ Wb
            step = np.linalg.solve(H, -g)
            f0, sl = phi(t), 1.0
            if np.abs(res).max() > 1e-6:          # damped phase; near the minimum take full steps
                while not phi(t + sl * step) <= f0 + 1e-4 * sl * (g @ step) and sl > 1e-12:
                    sl /= 2
            t = t + sl * step
        e = a * np.exp(2 * Wb @ t)
        m = W.T @ e + T                               # Cartan residual in all 16 directions
        out["runs"].append({"seed": sd, "newton_iterations": it,
                            "converged": bool(np.abs(m).max() < 1e-11 * max(1.0, np.abs(T).max())),
                            "cartan_residual_max": float(np.abs(m).max()),
                            "T_max_abs": float(np.abs(T).max()),
                            "min_norm2": float(e.min())})
    return out


def main():
    rows = row_table()
    lead_indep = sorted(r for r, d in rows.items() if not d["leading_moduli_planes"])
    lead_dep = sorted(r for r, d in rows.items() if d["leading_moduli_planes"])
    single_tri = sorted(r for r, d in rows.items() if d["leading_degree"] == 3 and d["n_leading_terms"] == 1)
    out = {"rows": rows, "rows_leading_moduli_independent": lead_indep,
           "rows_leading_moduli_dependent": lead_dep,
           "rows_single_trilinear_leading": single_tri,
           "dflat_exact": dflat_exact(), "dflat_numeric": dflat_numeric()}
    return out


if __name__ == "__main__":
    res = main()
    os.makedirs(os.path.join(HERE, "outputs"), exist_ok=True)
    with open(os.path.join(HERE, "outputs", "v2_probe.json"), "w", encoding="utf-8") as fh:
        json.dump(res, fh, indent=1, allow_nan=False, default=str)
    print(json.dumps({k: v for k, v in res.items() if k != "rows"}, indent=1, default=str)[:6000])
    for r, d in res["rows"].items():
        print(r, d["leading_degree"], d["n_leading_terms"], d["leading_moduli_planes"], d["leading_cores"],
              d.get("first_higher_rule5_term"))
