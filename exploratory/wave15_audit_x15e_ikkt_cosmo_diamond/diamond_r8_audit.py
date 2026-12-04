"""Independent R=8 diamond-mask audit: phase-1 distances, label bisection and exact Farkas.

Cone: main's Attack 1 builder (R=8, coupled, p_max=0.995, p_IR=0.01), one full equilibration.
Mask: P_b keeps a state when its label <= b, with the Casimir label 2 sqrt(J(J+1)/m^2) on discrete
rows, the impact parameter on r2_/b_ tails, infinity on J->inf / b->inf rays and 0 on forward rays.

Primal (per sign s): sum_i w_i c_i + sum_k <X_k, C_k> + r = s*pole + g g0 + f f0 + a a3 + q a3sq,
w >= 0, X_k PSD, g >= 0, q >= a^2, phase-1 minimises ||r||.
Farkas certificate: y with y.f0 = 0, y.c_i >= 0, y.C_k PSD, y.g0 <= 0, y.a3sq <= 0, t >= 0,
-4 (y.a3sq) t >= (y.a3)^2 and s (y.pole) + t < 0. Verified in exact integer arithmetic on raw rows.
"""

from __future__ import annotations

import math
import time

import clarabel
import numpy as np
from scipy import sparse

import r8_cache
from audit_common import TRACK15E_MIRROR, merge_section, read_json

DISCRETE = ("h0+", "h0-", "h4+", "h4-", "2x2")


def label(meta, casimir=True):
    kind = meta[0]
    if kind in DISCRETE:
        m2, j = float(meta[1]), float(meta[2])
        return 2 * math.sqrt(j * (j + 1) / m2) if casimir else 2 * j / math.sqrt(m2)
    if kind.startswith("r2_"):
        return float(meta[2])
    if kind.startswith("b_"):
        return float(meta[1])
    if kind.startswith("binf") or kind.startswith("ray_Jinf"):
        return math.inf
    if kind.startswith("fwd") or kind == "ray_dB3_pure":
        return 0.0
    raise ValueError(meta)


def masks(meta, b, casimir=True):
    sc = np.array([label(m, casimir) <= b for m in meta["sc_metas"]])
    pb = np.array([label(m, casimir) <= b for m in meta["psd_metas"]])
    return sc, pb


def _settings(iters=500):
    st = clarabel.DefaultSettings()
    st.verbose = False
    st.max_threads = 2
    st.max_iter = iters
    st.tol_gap_abs = st.tol_gap_rel = st.tol_feas = 1e-9
    return st


def phase1(arr, keep, sign, objective="distance"):
    """Own primal SOCP. Variable order: w, (u, v, x) per block, g, f, a, q, r(57), tau."""
    sc, pb = keep
    Msc = arr["eq_M_sc_s"][sc]
    M0, M4, M04 = (arr["eq_" + k][pb] for k in ("M_0p_s", "M_4p_s", "M_04_s"))
    nv = Msc.shape[1]
    ns, nb = len(Msc), len(M0)
    ig = ns + 3 * nb
    nfree = 4
    dist = objective == "distance"
    n = ig + nfree + (nv + 1 if dist else 0)
    vec = lambda k: arr["eq_" + k]
    cols = [sparse.csc_matrix(Msc.T), sparse.csc_matrix(M0.T), sparse.csc_matrix(M4.T), sparse.csc_matrix(M04.T),
            sparse.csc_matrix(np.column_stack([-vec("v_g0_s"), -vec("v_f0_s"), -vec("v_a3_s"), -vec("v_a3sq_s")]))]
    if dist:
        cols += [sparse.identity(nv, format="csc"), sparse.csc_matrix((nv, 1))]
    Aeq = sparse.hstack(cols).tocsc()
    # reorder block columns: hstack gives all u, then all v, then all x
    target = sign * vec("v_pole_s")
    A, b, cones = [Aeq], [target], [clarabel.ZeroConeT(nv)]
    nn = list(range(ns)) + [ig]
    A.append(sparse.csc_matrix((-np.ones(len(nn)), (np.arange(len(nn)), nn)), shape=(len(nn), n)))
    b.append(np.zeros(len(nn)))
    cones.append(clarabel.NonnegativeConeT(len(nn)))
    k = np.arange(nb)
    iu, iv, ix = ns + k, ns + nb + k, ns + 2 * nb + k
    rows = np.concatenate([3 * k, 3 * k, 3 * k + 1, 3 * k + 1, 3 * k + 2])
    cidx = np.concatenate([iu, iv, iu, iv, ix])
    vals = np.concatenate([-np.ones(nb), -np.ones(nb), -np.ones(nb), np.ones(nb), -2 * np.ones(nb)])
    A.append(sparse.csc_matrix((vals, (rows, cidx)), shape=(3 * nb, n)))
    b.append(np.zeros(3 * nb))
    cones += [clarabel.SecondOrderConeT(3)] * nb
    ia, iq = ig + 2, ig + 3
    # (q + 1, q - 1, 2a) in SOC  <=>  q >= a^2
    A.append(sparse.csc_matrix((np.array([-1.0, -1.0, -2.0]), (np.array([0, 1, 2]), np.array([iq, iq, ia]))),
                               shape=(3, n)))
    b.append(np.array([1.0, -1.0, 0.0]))
    cones.append(clarabel.SecondOrderConeT(3))
    if dist:
        it = n - 1
        A.append(sparse.csc_matrix((-np.ones(nv + 1), (np.arange(nv + 1),
                                                        np.concatenate([[it], ig + nfree + np.arange(nv)]))),
                                   shape=(nv + 1, n)))
        b.append(np.zeros(nv + 1))
        cones.append(clarabel.SecondOrderConeT(nv + 1))
    q = np.zeros(n)
    if dist:
        q[n - 1] = 1.0
    elif objective == "max_a3":
        q[ia] = -1.0
    t0 = time.time()
    sol = clarabel.DefaultSolver(sparse.csc_matrix((n, n)), q, sparse.vstack(A).tocsc(), np.concatenate(b),
                                 cones, _settings()).solve()
    out = {"status": str(sol.status), "n_scalar": int(ns), "n_blocks": int(nb), "seconds": time.time() - t0}
    x = np.asarray(sol.x)
    if dist:
        out["rel_distance"] = float(x[n - 1] / np.linalg.norm(target))
    elif objective == "max_a3":
        out["a3_max"] = float(x[ia])
        out["a3sq_at_max"] = float(x[iq])
    return out


def farkas_search(arr, keep, sign, box=1e4):
    """Own max-margin dual: unit-norm rows, eigenvalue margin on blocks, infinity-norm box on y."""
    sc, pb = keep
    Msc = arr["eq_M_sc_s"][sc]
    M0, M4, M04 = (arr["eq_" + k][pb] for k in ("M_0p_s", "M_4p_s", "M_04_s"))
    nv = Msc.shape[1]
    vec = lambda k: arr["eq_" + k]
    # variables: y (nv), t, m ; minimise -m
    n = nv + 2
    row = lambda v, t=0.0, m=0.0: np.r_[v, t, m]
    A, b, cones = [], [], []
    A.append(np.array([row(vec("v_f0_s")), row(sign * vec("v_pole_s"), 1.0)]))
    b.append(np.array([0.0, -1.0]))
    cones.append(clarabel.ZeroConeT(2))
    lin = [row(-c, 0, 1) for c in Msc] + [row(vec("v_g0_s"), 0, 1), row(np.zeros(nv), -1, 1)]
    A.append(np.array(lin))
    b.append(np.zeros(len(lin)))
    cones.append(clarabel.NonnegativeConeT(len(lin)))
    for u, v, w in zip(M0, M4, M04):           # (A + B - 2m, A - B, C) in SOC
        A.append(np.array([row(-u - v, 0, 2), row(-u + v), row(-w)]))
        b.append(np.zeros(3))
        cones.append(clarabel.SecondOrderConeT(3))
    # (t - aa - 2m, t + aa, a) in SOC  <=>  -4 aa t >= a^2 (+ margin) and t - aa >= 2m
    aa, a3 = vec("v_a3sq_s"), vec("v_a3_s")
    A.append(np.array([row(aa, -1, 2), row(-aa, -1), row(-a3)]))
    b.append(np.zeros(3))
    cones.append(clarabel.SecondOrderConeT(3))
    # box |y_k| <= box, 0 <= m <= 1
    A.append(np.vstack([np.eye(n)[:nv], -np.eye(n)[:nv], row(np.zeros(nv), 0, 1)]))
    b.append(np.r_[np.full(2 * nv, box), 1.0])
    cones.append(clarabel.NonnegativeConeT(2 * nv + 1))
    qv = np.zeros(n)
    qv[-1] = -1.0
    sol = clarabel.DefaultSolver(sparse.csc_matrix((n, n)), qv, sparse.csc_matrix(np.vstack(A)), np.concatenate(b),
                                 cones, _settings(400)).solve()
    x = np.asarray(sol.x)
    return str(sol.status), x[:nv], float(x[nv]), float(x[nv + 1])


def _ints(values, e0):
    out = []
    for v in values:
        mnt, ex = math.frexp(float(v))
        mi = int(mnt * (1 << 53))
        sh = ex - 53 - e0
        out.append(mi << sh if sh >= 0 else None)
    if any(o is None for o in out):
        raise ArithmeticError("exponent below common base")
    return out


def exact_verify(arr, keep, sign, y_s, t):
    """Exact integer verification on the raw binary64 rows of the kept cone."""
    sc, pb = keep
    y = np.asarray(y_s) * arr["eq_inv_c"]                 # functional on raw rows (dyadic after float)
    f0 = arr["v_f0_f"]
    k = int(np.argmax(np.abs(f0)))
    # exact f0-orthogonalisation of one component, in Fractions
    from fractions import Fraction
    yf = [Fraction(float(v)) for v in y]
    ff = [Fraction(float(v)) for v in f0]
    yf[k] -= sum(a * c for a, c in zip(yf, ff)) / ff[k]
    tf = Fraction(float(t))
    den = 1
    for v in yf + [tf]:
        den = den * v.denominator // math.gcd(den, v.denominator)
    Y = [int(v * den) for v in yf]
    T = int(tf * den)
    rawmats = [arr["M_sc_raw"][sc], arr["M_0p_raw"][pb], arr["M_4p_raw"][pb], arr["M_04_raw"][pb]]
    vecs = {key: arr[key] for key in ("v_pole_f", "v_g0_f", "v_a3_f", "v_a3sq_f", "v_f0_f")}
    allv = np.concatenate([m.ravel() for m in rawmats] + list(vecs.values()))
    nz = allv[allv != 0]
    e0 = min(math.frexp(float(v))[1] for v in nz) - 53
    dot = lambda r: sum(a * c for a, c in zip(Y, _ints(r, e0)) if c)
    # scale: true dot = dot(r) / (den * 2^-e0) -> same sign; products compare with same scaling
    unit = 1 << (-e0) if e0 < 0 else 1
    if e0 > 0:
        raise ArithmeticError("unexpected positive base exponent")
    f0dot = dot(vecs["v_f0_f"])
    pole = dot(vecs["v_pole_f"])
    g = dot(vecs["v_g0_f"])
    a = dot(vecs["v_a3_f"])
    aa = dot(vecs["v_a3sq_f"])
    # t is in functional units: compare s*pole/unit + T  (both over den)
    sc_vals = [dot(r) for r in rawmats[0]]
    blk = []
    for u, v, w in zip(rawmats[1], rawmats[2], rawmats[3]):
        A_, B_, C_ = dot(u), dot(v), dot(w)
        blk.append((A_, B_, 4 * A_ * B_ - C_ * C_))
    checks = {
        "f0_orthogonal_exact": f0dot == 0,
        "pole_plus_t_negative": sign * pole + T * unit < 0,
        "g0_nonpositive": g <= 0,
        "a3sq_nonpositive": aa <= 0,
        "t_nonnegative": T >= 0,
        "schur_a3": -4 * aa * T * unit >= a * a,
        "scalar_rows_nonnegative": min(sc_vals) >= 0 if sc_vals else True,
        "block_diagonals_nonnegative": min(min(x[0], x[1]) for x in blk) >= 0 if blk else True,
        "block_determinants_nonnegative": min(x[2] for x in blk) >= 0 if blk else True,
    }
    # robustness to binary64 rounding of the exact (mpmath) rows: normalized margins
    yfl = np.array([float(v) for v in yf])
    ny = np.linalg.norm(yfl)
    scm = (rawmats[0] @ yfl) / (ny * np.linalg.norm(rawmats[0], axis=1))
    A_ = rawmats[1] @ yfl
    B_ = rawmats[2] @ yfl
    C_ = rawmats[3] @ yfl
    lam = 0.5 * (A_ + B_ - np.sqrt((A_ - B_) ** 2 + C_ ** 2))
    bn = np.maximum.reduce([np.linalg.norm(rawmats[i], axis=1) for i in (1, 2, 3)])
    margins = {"scalar_min_normalized": float(scm.min()),
               "block_min_eig_normalized": float((lam / (ny * bn)).min()) if len(lam) else None,
               "pole_plus_t_normalized": float((sign * float(yfl @ vecs["v_pole_f"]) + float(t)) /
                                               (ny * np.linalg.norm(vecs["v_pole_f"])))}
    return {"verified": all(checks.values()), "checks": checks, "normalized_margins": margins,
            "binary64_rounding_scale": 2.0 ** -52 * math.sqrt(len(Y))}


def certify(arr, meta, b, sign, casimir=True, boxes=(1e4, 1e2, 1e3, 30.0, 1e5)):
    """Try several box sizes (interior-point conditioning varies); keep the first exact pass."""
    keep = masks(meta, b, casimir)
    attempts = []
    for box in boxes:
        status, y, t, m = farkas_search(arr, keep, sign, box=box)
        attempts.append({"box": box, "status": status, "margin": m})
        if m <= 0:
            continue
        res = exact_verify(arr, keep, sign, y, t)
        if res["verified"]:
            out = {"b_D": None if math.isinf(b) else b, "sign": sign, "box": box, "search_status": status,
                   "margin": m, "attempts": attempts}
            out.update(res)
            return out
    return {"b_D": None if math.isinf(b) else b, "sign": sign, "verified": False, "attempts": attempts}


def bisect_threshold(arr, meta, lo_b, hi_b, sign=1.0):
    """Bisection over the distinct label values in (lo_b, hi_b] using the phase-1 distance."""
    labs = sorted({label(m) for m in meta["sc_metas"] + meta["psd_metas"] if lo_b < label(m) <= hi_b})
    lo, hi = 0, len(labs) - 1        # invariant: labs[hi] feasible, value lo_b infeasible
    trace = []
    lo_val = lo_b
    while lo <= hi:
        mid = (lo + hi) // 2
        r = phase1(arr, masks(meta, labs[mid]), sign)
        trace.append((labs[mid], r["rel_distance"], r["status"]))
        if r["rel_distance"] <= 1e-6:
            hi = mid - 1
        elif r["rel_distance"] >= 1e-4:
            lo_val = labs[mid]
            lo = mid + 1
        else:
            trace.append(("ambiguous", labs[mid]))
            break
    feasible_at = labs[lo] if lo < len(labs) else None
    return {"distinct_labels_in_window": len(labs), "trace": trace,
            "largest_infeasible_label": lo_val, "smallest_feasible_label": feasible_at}


def run():
    arr, meta = r8_cache.load()
    out = {"cone": {"n_scalar": len(meta["sc_metas"]), "n_blocks": len(meta["psd_metas"]), "nvar": meta["nvar"],
                    "builder_sha256": meta["builder_sha256"]}}
    kinds = sorted({m[0] for m in meta["sc_metas"] + meta["psd_metas"]})
    out["cone"]["kinds"] = kinds
    rows = []
    for b in (35.0, 40.0, 41.0, 42.0, 45.0, 50.0, math.inf):
        keep = masks(meta, b)
        phys = phase1(arr, keep, 1.0)
        inv = phase1(arr, keep, -1.0)
        rows.append({"b_D": None if math.isinf(b) else b, "n_scalar": int(keep[0].sum()),
                     "n_blocks": int(keep[1].sum()), "physical": phys, "inverted": inv})
        print("b", b, phys["rel_distance"], inv["rel_distance"], round(phys["seconds"] + inv["seconds"], 1), flush=True)
    out["phase1_casimir"] = rows
    gate3 = []
    for b in (40.0, 42.0, 45.0):
        keep = masks(meta, b, casimir=False)
        gate3.append({"b_D": b, "physical": phase1(arr, keep, 1.0)})
    out["phase1_2J_over_m_labels"] = gate3
    out["certificates"] = {
        "physical_b40": certify(arr, meta, 40.0, 1.0),
        "inverted_b45": certify(arr, meta, 45.0, -1.0),
        "inverted_full_cone": certify(arr, meta, math.inf, -1.0),
    }
    print("certificates", {k: v.get("verified") for k, v in out["certificates"].items()}, flush=True)
    out["bisection_physical"] = bisect_threshold(arr, meta, 40.0, 42.0)
    lab = out["bisection_physical"]["largest_infeasible_label"]
    if lab and lab > 40.0:
        out["certificates"]["physical_at_largest_infeasible_label"] = certify(arr, meta, lab, 1.0)
    out["schur_upper_b45"] = phase1(arr, masks(meta, 45.0), 1.0, objective="max_a3")
    ref = read_json(TRACK15E_MIRROR / "diamond_results.json")["tree"]["rows"]
    out["fifteen_e_reference"] = [{"b_D": r["b_D"], "physical": r["physical_phase1"].get("rel_distance"),
                                   "inverted": r["inverted_phase1"].get("rel_distance"),
                                   "n_scalar": r["n_scalar"], "n_blocks": r["n_blocks"]} for r in ref]
    merge_section("diamond_r8", out)
    return out


if __name__ == "__main__":
    import json
    res = run()
    print(json.dumps({k: v for k, v in res.items() if k != "phase1_casimir"}, indent=1, default=str)[:4000])
