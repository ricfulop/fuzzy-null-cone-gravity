"""Calibrate Q = chi2(nonphantom) - chi2(CPL) with A_L free: CAMB grid in (w0, wa), linear nuisances.

Extends the X16F audit calibration (commit 847b6f4, exploratory/wave16_audit_x16f_cosmo_echo/cosmo_grid.py):
at each node of the X16F (w0, wa) grid the whitened residual of every block and its Jacobian with respect to
all other parameters (six LCDM parameters, A_L and every likelihood nuisance) are stored. The profile over
those parameters is a linear projection (nuisances profiled linearly, as registered); the dependence on
(w0, wa) is exact at the nodes and bicubic between them. Simulated data are drawn at 9 null points on the
non-phantom boundary (Lambda corner, 4 on the face w0 + wa = -1, 3 on the face w0 = -1, the constrained
best fit), 20,000 each, in the span of the model vectors (block-diagonal reduction; the orthogonal noise
adds the same constant to every node and cancels in Q).

Groups share CAMB calls: g3000 (C1-C5, CAMB lmax 3000) and g6400 (C6, lmax 6400).

Stages:  build <group> | seeds <combos> | calibrate <combos> | validate <combos>
"""
import json
import os
import sys
import time

import numpy as np
from scipy.interpolate import RectBivariateSpline
from scipy.stats import beta, chi2 as chi2_dist, norm

from common import CACHE, HERE, SCRATCH, load, save, sha256
from cosmo_like import CAMSPEC_FAST, COMBOS, FAST, SLOW, SLOW_STEP, SN_SAMPLES, Likelihood

W0 = np.round(np.arange(-1.30, -0.5499, 0.05), 4)
WA = np.round(np.arange(-1.95, 0.7501, 0.15), 4)
WSUM_MAX = -0.02
NSIM = int(os.environ.get("W17F_NSIM", "20000"))
SEED = 20261203
CHUNK = 500
GROUPS = {
    "g3000": {"combos": ("C1", "C2", "C3", "C4", "C5"), "lmax": 3000,
              "blocks": ("plik", "lowTT", "lowEE", "pr4lens_a", "pr4lens_b", "actplancklens_a", "camspec"),
              "fast": ("A_planck",) + CAMSPEC_FAST},
    "g6400": {"combos": ("C6",), "lmax": 6400,
              "blocks": ("actlite", "plik_actcut", "lowTT", "lowEE", "actlens_a"), "fast": ("A_planck", "A_act", "P_act")},
}
X16F_FITS = SCRATCH / "wave16-audit-x16f-cosmo-echo-2026-12-03" / "cosmo_fit_results.json"
NULLS = {"Lambda_corner": (-1.0, 0.0),
         "face_sum_a": (-0.925, -0.075), "face_sum_b": (-0.85, -0.15), "face_sum_c": (-0.70, -0.30),
         "face_sum_d": (-0.55, -0.45),
         "face_w0_a": (-1.0, 0.15), "face_w0_b": (-1.0, 0.30), "face_w0_c": (-1.0, 0.60)}
VALIDATION_POINTS = ((-0.90, -0.40), (-1.10, 0.35), (-0.80, -0.90), (-0.95, -0.05))


def group_of(combo):
    return next(g for g, v in GROUPS.items() if combo in v["combos"])


def fits():
    return load("cosmo_fit_results.json")


def expansion(group):
    """Slow parameters: mean A_L-free LCDM fit (DES-SN5YR) of the group's combinations, moved across (w0, wa)
    with the plane through X16F's A_L-free DES-SN5YR LCDM, CPL and nonphantom fits. Fast: mean LCDM fits."""
    f = fits()
    combos = GROUPS[group]["combos"]
    lc = [f[f"{c}|DES-SN5YR|AL_free=True"]["LCDM"] for c in combos]
    slow0 = np.mean([[r["slow"][k] for k in SLOW] for r in lc], axis=0)
    fast0 = {}
    for k in GROUPS[group]["fast"]:
        vals = [r["fast"][k] for r in lc if k in r["fast"]]
        fast0[k] = float(np.mean(vals)) if vals else FAST[k][0]
    x = json.loads(X16F_FITS.read_text())["DES-SN5YR|TTTEEE|AL_free=True|wave15|acc=1.0"]
    pts = [(-1.0, 0.0), tuple(x["CPL"]["w0_wa"]), tuple(x["nonphantom"]["w0_wa"])]
    order = ("ombh2", "omch2", "theta100", "tau", "logA", "ns")
    vals = [np.array([x[m]["nuisance"][k] for k in order] + [x[m]["A_L"]]) for m in ("LCDM", "CPL", "nonphantom")]
    coef = np.linalg.solve(np.array([[1.0, a, b] for a, b in pts]), np.array(vals))
    slope = coef[1:]                                                     # (2, 7)

    def slow_at(w0, wa):
        return slow0 + (w0 + 1.0) * slope[0] + wa * slope[1]
    meta = {"slow_at_Lambda": slow0.tolist(), "slope_w0": slope[0].tolist(), "slope_wa": slope[1].tolist(),
            "fast": fast0, "x16f_fits_sha256": sha256(X16F_FITS)}
    return slow_at, fast0, meta


def node_rows(like, group, slow, de, nu):
    g = GROUPS[group]
    th = like.theory(slow, de, g["lmax"])
    parts = [like.block(b, th, nu) for b in g["blocks"]] + [th["BAO"]] + [th["SN_" + s] for s in SN_SAMPLES]
    pri = [(nu["A_planck"] - 1.0) / 0.0025]
    if "calTE" in nu:
        pri += [(nu["calTE"] - 1.0) / 0.01, (nu["calEE"] - 1.0) / 0.01]
    return np.concatenate(parts + [np.array(pri)]), [p.size for p in parts] + [len(pri)]


def evaluate(like, group, slow, de, nu):
    """Residual and Jacobian (slow: 7 CAMB calls; fast: no CAMB call) at one point."""
    r0, sizes = node_rows(like, group, slow, de, nu)
    names = list(SLOW) + list(GROUPS[group]["fast"])
    jac = np.empty((r0.size, len(names)))
    for i in range(7):
        s = np.array(slow, float)
        s[i] += SLOW_STEP[i]
        jac[:, i] = (node_rows(like, group, s, de, nu)[0] - r0) / SLOW_STEP[i]
    for j, k in enumerate(GROUPS[group]["fast"]):
        n2 = dict(nu)
        n2[k] += FAST[k][1]
        jac[:, 7 + j] = (node_rows(like, group, slow, de, n2)[0] - r0) / FAST[k][1]
    like.cache.clear()
    return r0, jac, sizes


def layout(group, sizes):
    names = list(GROUPS[group]["blocks"]) + ["BAO"] + ["SN_" + s for s in SN_SAMPLES] + ["priors"]
    starts = np.cumsum([0] + sizes)
    return {n: (int(starts[i]), int(starts[i + 1])) for i, n in enumerate(names)}


def combo_index(combo, sn, lay):
    group = group_of(combo)
    rows = [np.arange(*lay[b]) for b in COMBOS[combo]["cmb"]] + [np.arange(*lay["BAO"])]
    sn_rows = np.arange(*lay["SN_" + sn])
    a, b = lay["priors"]
    pri = np.arange(a, b if "calTE" in COMBOS[combo]["fast"] else a + 1)
    cols = list(range(7)) + [7 + GROUPS[group]["fast"].index(k) for k in COMBOS[combo]["fast"]]
    cmb_rows = np.concatenate(rows + [pri])
    return cmb_rows, sn_rows, np.array(cols)


def build(group):
    like = Likelihood(cmb=GROUPS[group]["blocks"])
    slow_at, fast0, meta = expansion(group)
    path = CACHE / "cosmo" / f"grid_{group}.npz"
    done = dict(np.load(path)) if path.exists() else {}
    r0, jac = done.get("r0"), done.get("jac")
    filled = done.get("filled", np.zeros((len(W0), len(WA)), bool))
    sizes = done.get("sizes")
    t0 = time.time()
    for i, w0 in enumerate(W0):
        for j, wa in enumerate(WA):
            if filled[i, j] or w0 + wa > WSUM_MAX:
                continue
            r, jj, sz = evaluate(like, group, slow_at(w0, wa), (w0, wa), fast0)
            if r0 is None:
                r0 = np.zeros((len(W0), len(WA), r.size))
                jac = np.zeros((len(W0), len(WA), r.size, jj.shape[1]))
                sizes = np.array(sz)
            r0[i, j], jac[i, j], filled[i, j] = r, jj, True
        np.savez(path, r0=r0, jac=jac, filled=filled, sizes=sizes, w0=W0, wa=WA)
        print(group, "row", i, w0, "nodes", int(filled.sum()), "calls", like.calls, "t", round(time.time() - t0),
              flush=True)
    invalid = np.array([[w0 + wa > WSUM_MAX for wa in WA] for w0 in W0])
    for i in range(len(W0)):
        for j in range(len(WA)):
            if invalid[i, j]:                       # spline support only; no fit or minimum may use this region
                r0[i, j] = 2 * r0[i, j - 1] - r0[i, j - 2]
                jac[i, j] = 2 * jac[i, j - 1] - jac[i, j - 2]
                filled[i, j] = True
    np.savez(path, r0=r0, jac=jac, filled=filled, sizes=sizes, w0=W0, wa=WA, invalid=invalid)
    meta.update({"group": group, "nodes_computed": int((~invalid).sum()), "camb_calls": like.calls,
                 "grid_sha256": sha256(path), "lmax": GROUPS[group]["lmax"]})
    out = load("cosmo_grid_meta.json") if (HERE / "cosmo_grid_meta.json").exists() else {}
    out[group] = meta
    save("cosmo_grid_meta.json", out)


def spline_weights(points):
    n = len(W0) * len(WA)
    w = np.empty((len(points), n))
    for k in range(n):
        e = np.zeros(n)
        e[k] = 1.0
        s = RectBivariateSpline(W0, WA, e.reshape(len(W0), len(WA)), kx=3, ky=3, s=0)
        w[:, k] = s.ev(points[:, 0], points[:, 1])
    return w


def point_sets():
    fw0 = np.round(np.arange(W0[0], W0[-1] + 1e-9, 0.01), 4)
    fwa = np.round(np.arange(WA[0], WA[-1] + 1e-9, 0.025), 4)
    box = np.array([(a, b) for a in fw0 for b in fwa])
    box = box[box[:, 0] + box[:, 1] <= WSUM_MAX]
    f1 = np.array([(-1.0, b) for b in np.linspace(0.0, WA[-1], 121)])
    f2 = np.array([(a, -1.0 - a) for a in np.linspace(-1.0, W0[-1], 181)])
    inside = box[(box[:, 0] >= -1.0) & (box[:, 0] + box[:, 1] >= -1.0)]
    npset = np.vstack([inside, f1, f2])
    npset = npset[npset[:, 0] + npset[:, 1] <= WSUM_MAX]
    fr = np.vstack([box[(box[:, 0] >= -1.0) & (box[:, 1] >= 0.0)], f1,
                    np.array([(a, 0.0) for a in np.linspace(-1.0, W0[-1], 181)])])
    th = np.vstack([box[(box[:, 0] >= -1.0) & (box[:, 1] <= 0.0) & (box[:, 0] + box[:, 1] >= -1.0)], f2,
                    np.array([(a, 0.0) for a in np.linspace(-1.0, W0[-1], 181)])])
    return {"box": box, "nonphantom": npset, "freezing": fr[fr[:, 0] + fr[:, 1] <= WSUM_MAX], "thawing": th}


class Emulator:
    """Linear nuisance profile at every node for one (combination, SN sample)."""

    def __init__(self, combo, sn):
        group = group_of(combo)
        g = np.load(CACHE / "cosmo" / f"grid_{group}.npz")
        if not g["filled"].all():
            raise ValueError("grid incomplete")
        self.lay = layout(group, [int(s) for s in g["sizes"]])
        cmb_rows, sn_rows, cols = combo_index(combo, sn, self.lay)
        self.rows = np.concatenate([cmb_rows, sn_rows])
        self.split = cmb_rows.size
        nn = len(W0) * len(WA)
        self.nn = nn
        self.r0 = g["r0"].reshape(nn, -1)[:, self.rows]
        self.jac = g["jac"].reshape(nn, -1, g["jac"].shape[-1])[:, self.rows][:, :, cols]
        self.cols = cols
        self.q = np.stack([orth(self.jac[k]) for k in range(nn)])
        self.obs_nodes = np.array([float(np.sum(self.perp(k, self.r0[k]) ** 2)) for k in range(nn)])

    def perp(self, k, v):
        return v - self.q[k] @ (self.q[k].T @ v)

    def profile_shift(self, k):
        """Linear nuisance solution at node k: delta = -(J^T J)^-1 J^T r0."""
        return -np.linalg.lstsq(self.jac[k], self.r0[k], rcond=None)[0]


def seeds(combos):
    """Emulator minima of every model, used only to start the exact fits."""
    sets = point_sets()
    w = {name: spline_weights(pts) for name, pts in sets.items()}
    out = load("cosmo_seeds.json") if (HERE / "cosmo_seeds.json").exists() else {}
    for combo in combos:
        group = group_of(combo)
        slow_at, fast0, _ = expansion(group)
        for sn in SN_SAMPLES:
            em = Emulator(combo, sn)
            rec = {}
            for model, region in (("CPL", "box"), ("nonphantom", "nonphantom"), ("freezing", "freezing"),
                                  ("thawing", "thawing")):
                vals = w[region] @ em.obs_nodes
                p = sets[region][int(np.argmin(vals))]
                k = int(np.argmin(np.abs(W0 - p[0]))) * len(WA) + int(np.argmin(np.abs(WA - p[1])))
                delta = em.profile_shift(k)
                kw0, kwa = W0[k // len(WA)], WA[k % len(WA)]
                slow = slow_at(kw0, kwa) + delta[:7]
                fast = {name: fast0[name] + delta[7 + i] for i, name in enumerate(COMBOS[combo]["fast"])}
                rec[model] = {"w0_wa": p.tolist(), "chi2_emulator": float(vals.min()), "slow": slow.tolist(),
                              "fast": fast}
            out[f"{combo}|{sn}"] = rec
            print(combo, sn, {m: (np.round(v["w0_wa"], 3).tolist(), round(v["chi2_emulator"], 2)) for m, v in rec.items()},
                  flush=True)
            save("cosmo_seeds.json", out)


def reduced_basis(vectors, tol=1e-9):
    """Orthonormal basis of the span of the columns (columns normalised first)."""
    norms = np.linalg.norm(vectors, axis=0)
    v = vectors[:, norms > 0] / norms[norms > 0]
    u, s, _ = np.linalg.svd(v, full_matrices=False)
    keep = s > tol * s[0]
    return u[:, keep], {"columns": int(v.shape[1]), "rank_kept": int(keep.sum()),
                        "largest_dropped_singular_value": float(s[~keep][0]) if (~keep).any() else 0.0}


def orth(jac):
    """Orthonormal basis of the Jacobian's column space; every nuisance must be constrained (full rank)."""
    q, r = np.linalg.qr(jac)
    d = np.abs(np.diag(r))
    if d.min() <= 1e-10 * d.max():
        raise ValueError("rank-deficient nuisance Jacobian")
    return q


def null_vectors(like, combo, em, points):
    """Exact residual and Jacobian at off-node null points, in emulator rows.

    points: name -> ((w0, wa), slow, nu). The residual is then profiled linearly from that expansion point."""
    group = group_of(combo)
    out = {}
    for name, (w, slow, nu) in points.items():
        r, jac, _ = evaluate(like, group, slow, tuple(w), nu)
        out[name] = (r[em.rows], jac[em.rows][:, em.cols])
    return out


def calibrate(combos):
    sets = point_sets()
    wbox, wnp = spline_weights(sets["box"]), spline_weights(sets["nonphantom"])
    box = sets["box"]
    edge = (np.abs(box[:, 0] - W0[0]) < 1e-9) | (np.abs(box[:, 0] - W0[-1]) < 1e-9) | \
           (np.abs(box[:, 1] - WA[0]) < 1e-9) | (np.abs(box[:, 1] - WA[-1]) < 1e-9)
    f = fits()
    path = HERE / "cosmo_calibration_results.json"
    out = load("cosmo_calibration_results.json") if path.exists() else {}
    out["_settings"] = {"grid_w0": W0.tolist(), "grid_wa": WA.tolist(), "nsim": NSIM, "seed": SEED,
                        "nuisance_treatment": "linear (Jacobian at the expansion point of every node), not re-profiled",
                        "fine_box_points": int(len(box)), "fine_nonphantom_points": int(len(sets["nonphantom"]))}
    rng = np.random.default_rng(SEED)
    for combo in combos:
        group = group_of(combo)
        like = Likelihood(cmb=GROUPS[group]["blocks"])
        slow_at, fast0, _ = expansion(group)
        for sn in SN_SAMPLES:
            t0 = time.time()
            em = Emulator(combo, sn)
            nn = em.nn
            fit = f[f"{combo}|{sn}|AL_free=True"]
            q_exact = fit["summary"]["Q"]
            obs_box, obs_np = wbox @ em.obs_nodes, wnp @ em.obs_nodes
            q_emu = float(obs_np.min() - min(obs_box.min(), obs_np.min()))
            cf = fit["nonphantom"]
            off = {"face_sum_a": NULLS["face_sum_a"], "constrained_fit": tuple(cf["w0_wa"])}
            pts = {"face_sum_a": (off["face_sum_a"], slow_at(*off["face_sum_a"]), fast0),
                   "constrained_fit": (off["constrained_fit"], np.array([cf["slow"][k] for k in SLOW]),
                                       {**fast0, **cf["fast"]})}
            extra = null_vectors(like, combo, em, pts)
            # null "truth" residuals: linear profile at the null point
            rnull = {}
            for name, (w0, wa) in NULLS.items():
                if name in extra:
                    r, jj = extra[name]
                    qq = orth(jj)
                    rnull[name] = r - qq @ (qq.T @ r)
                else:
                    k = int(np.argmin(np.abs(W0 - w0))) * len(WA) + int(np.argmin(np.abs(WA - wa)))
                    rnull[name] = em.perp(k, em.r0[k])
            r, jj = extra["constrained_fit"]
            qq = orth(jj)
            rnull["constrained_fit"] = r - qq @ (qq.T @ r)
            # reduced basis, block-diagonal in (CMB + BAO + priors, SN)
            pieces, info = [], {}
            for label, sl in (("cmb_bao_priors", slice(0, em.split)), ("sn", slice(em.split, None))):
                cols = [em.r0[:, sl].T, em.jac[:, sl, :].transpose(1, 0, 2).reshape(em.r0[:, sl].shape[1], -1)]
                cols += [v[sl][:, None] for v in rnull.values()]
                u, inf = reduced_basis(np.hstack(cols))
                pieces.append((sl, u))
                info[label] = inf

            def red(v):
                return np.concatenate([u.T @ v[sl] for sl, u in pieces])
            m = sum(u.shape[1] for _, u in pieces)
            jr = np.stack([np.concatenate([u.T @ em.jac[k][sl] for sl, u in pieces]) for k in range(nn)])
            qr = np.stack([orth(jr[k]) for k in range(nn)])                       # (nn, m, p)
            qflat = qr.transpose(0, 2, 1).reshape(-1, m)
            r0r = np.stack([red(em.r0[k]) for k in range(nn)])
            res = {"Q_exact_fit": q_exact, "Q_emulator": q_emu, "reduced_dimension": m, "reduction": info,
                   "emulator_argmin_box": box[int(np.argmin(obs_box))].tolist(),
                   "emulator_argmin_nonphantom": sets["nonphantom"][int(np.argmin(obs_np))].tolist(), "nulls": {}}
            # chi-bar^2 (approximate) at the corner, for comparison only
            i0, j0 = int(np.argmin(np.abs(W0 + 1.0))), int(np.argmin(np.abs(WA)))
            k0 = i0 * len(WA) + j0
            d0 = (em.perp(k0 + len(WA), em.r0[k0 + len(WA)]) - em.perp(k0 - len(WA), em.r0[k0 - len(WA)])) / (2 * 0.05)
            d1 = (em.perp(k0 + 1, em.r0[k0 + 1]) - em.perp(k0 - 1, em.r0[k0 - 1])) / (2 * 0.15)
            fisher = np.array([[d0 @ d0, d0 @ d1], [d1 @ d0, d1 @ d1]])
            u_, v_ = np.array([0.0, 1.0]), np.array([1.0, -1.0])
            alpha = float(np.arccos(np.clip((u_ @ fisher @ v_) / np.sqrt((u_ @ fisher @ u_) * (v_ @ fisher @ v_)), -1, 1)))
            wts = (alpha / (2 * np.pi), 0.5, (np.pi - alpha) / (2 * np.pi))
            p_cb = wts[1] * chi2_dist.sf(q_exact, 1) + wts[2] * chi2_dist.sf(q_exact, 2)
            res["chibar2_corner_approximate"] = {"cone_angle_rad": alpha, "weights_0_1_2": list(wts), "p": float(p_cb),
                                                 "z_one_sided": float(norm.isf(p_cb))}
            qsims = {}
            for name, rn in rnull.items():
                a = r0r - red(rn)[None, :]
                b = np.stack([a[k] - qr[k] @ (qr[k].T @ a[k]) for k in range(nn)])
                c = np.sum(b * a, axis=1)
                qsim = np.empty(NSIM)
                edge_hits = 0
                for s0 in range(0, NSIM, CHUNK):
                    e = rng.standard_normal((m, CHUNK))
                    proj = (qflat @ e).reshape(nn, -1, CHUNK)
                    nodes = c[:, None] - 2.0 * (b @ e) - np.sum(proj ** 2, axis=1)
                    vb, vn = wbox @ nodes, wnp @ nodes
                    mb, mn = vb.min(axis=0), vn.min(axis=0)
                    qsim[s0:s0 + CHUNK] = mn - np.minimum(mb, mn)
                    edge_hits += int(np.sum(edge[np.argmin(vb, axis=0)] & (mb < mn)))
                w = NULLS.get(name, off.get(name))
                entry = {"w0_wa": [float(w[0]), float(w[1])], "Q_median": float(np.median(qsim)),
                         "Q_quantiles_90_95_99_999": np.quantile(qsim, [0.9, 0.95, 0.99, 0.999]).tolist(),
                         "frac_Q_zero": float(np.mean(qsim < 1e-9)), "box_argmin_on_grid_edge": edge_hits}
                for label, qobs in (("Q_exact", q_exact), ("Q_emulator", q_emu)):
                    k_ex = int(np.sum(qsim >= qobs))
                    lo = float(beta.ppf(0.025, k_ex, NSIM - k_ex + 1)) if k_ex > 0 else 0.0
                    hi = float(beta.ppf(0.975, k_ex + 1, NSIM - k_ex)) if k_ex < NSIM else 1.0
                    p = (k_ex + 1) / (NSIM + 1)
                    entry[label] = {"exceed": k_ex, "p": p, "p95": [lo, hi],
                                    "z_one_sided": float(norm.isf(p)),
                                    "z_one_sided_95_interval": [float(norm.isf(min(hi, 1 - 1e-12))),
                                                                float(norm.isf(max(lo, 1e-300)))]}
                res["nulls"][name] = entry
                qsims[name] = qsim
            np.savez(CACHE / "cosmo" / f"qsim_{combo}_{sn}.npz", box_points=box, obs_box=obs_box,
                     nonphantom_points=sets["nonphantom"], obs_nonphantom=obs_np, **qsims)
            sup = max(res["nulls"], key=lambda n: res["nulls"][n]["Q_exact"]["p"])
            res["sup_p_null"] = sup
            res["sup_p"] = res["nulls"][sup]["Q_exact"]
            out[f"{combo}|{sn}"] = res
            print(combo, sn, "Q", round(q_exact, 3), "emu", round(q_emu, 3), "m", m, "sup p", res["sup_p"]["p"],
                  "at", sup, "t", round(time.time() - t0), flush=True)
            save("cosmo_calibration_results.json", out)


def validate(combos):
    from cosmo_fit import Problem, best_of
    out = load("cosmo_validation_results.json") if (HERE / "cosmo_validation_results.json").exists() else {}
    for combo in combos:
        group = group_of(combo)
        like = Likelihood(cmb=GROUPS[group]["blocks"])
        em = Emulator(combo, "DES-SN5YR")
        spl = RectBivariateSpline(W0, WA, em.obs_nodes.reshape(len(W0), len(WA)), kx=3, ky=3, s=0)
        slow_at, fast0, _ = expansion(group)
        rows = []
        for w in VALIDATION_POINTS:
            k = int(np.argmin(np.abs(W0 - w[0]))) * len(WA) + int(np.argmin(np.abs(WA - w[1])))
            delta = em.profile_shift(k)
            x0 = list(slow_at(*w) + delta[:7]) + [fast0[n] + delta[7 + i] for i, n in enumerate(COMBOS[combo]["fast"])]
            prob = Problem(like, combo, "DES-SN5YR", "LCDM", fixed_de=w)
            fit = best_of(prob, [x0])
            rows.append({"w0_wa": list(w), "exact_profile_chi2": fit["chi2"], "emulator_chi2": float(spl.ev(*w)),
                         "difference_emulator_minus_exact": float(spl.ev(*w) - fit["chi2"]), "A_L": fit["A_L"]})
            print(combo, rows[-1], flush=True)
        out[combo] = {"sn": "DES-SN5YR", "points": rows,
                      "max_abs_difference": max(abs(r["difference_emulator_minus_exact"]) for r in rows)}
        save("cosmo_validation_results.json", out)


def supplement(combos, nsim=200_000, seed=SEED + 7):
    """Supplementary diagnostics at the Lambda corner (the sup-p null in every registered calibration):
    (i) 200,000 fresh simulations (independent seed) to tighten the Monte Carlo interval;
    (ii) grid-box sensitivity: the same simulations with the CPL alternative restricted to a box one node smaller
    on every side, and the number of exceedances whose CPL minimum lies on the grid edge. The calibrated
    statistic restricts the CPL alternative to the grid box; the observed CPL minima lie inside it."""
    sets = point_sets()
    box = sets["box"]
    wbox, wnp = spline_weights(box), spline_weights(sets["nonphantom"])
    edge = (np.abs(box[:, 0] - W0[0]) < 1e-9) | (np.abs(box[:, 0] - W0[-1]) < 1e-9) | \
           (np.abs(box[:, 1] - WA[0]) < 1e-9) | (np.abs(box[:, 1] - WA[-1]) < 1e-9)
    inner = (box[:, 0] >= W0[1] - 1e-9) & (box[:, 0] <= W0[-2] + 1e-9) & (box[:, 1] >= WA[1] - 1e-9) & \
            (box[:, 1] <= WA[-2] + 1e-9)
    f = fits()
    out = load("cosmo_calibration_supplement.json") if (HERE / "cosmo_calibration_supplement.json").exists() else {}
    out["_settings"] = {"null": "Lambda_corner", "nsim": nsim, "seed": seed,
                        "inner_box": {"w0": [float(W0[1]), float(W0[-2])], "wa": [float(WA[1]), float(WA[-2])]},
                        "note": "supplementary; the registered headline is the 20,000-simulation calibration"}
    rng = np.random.default_rng(seed)
    for combo in combos:
        for sn in SN_SAMPLES:
            t0 = time.time()
            em = Emulator(combo, sn)
            nn = em.nn
            q_exact = f[f"{combo}|{sn}|AL_free=True"]["summary"]["Q"]
            obs_box, obs_np = wbox @ em.obs_nodes, wnp @ em.obs_nodes
            q_emu = float(obs_np.min() - min(obs_box.min(), obs_np.min()))
            q_emu_inner = float(obs_np.min() - min(obs_box[inner].min(), obs_np.min()))
            k0 = int(np.argmin(np.abs(W0 + 1.0))) * len(WA) + int(np.argmin(np.abs(WA)))
            rn = em.perp(k0, em.r0[k0])
            pieces = []
            for sl in (slice(0, em.split), slice(em.split, None)):
                cols = [em.r0[:, sl].T, em.jac[:, sl, :].transpose(1, 0, 2).reshape(em.r0[:, sl].shape[1], -1),
                        rn[sl][:, None]]
                pieces.append((sl, reduced_basis(np.hstack(cols))[0]))

            def red(v):
                return np.concatenate([u.T @ v[sl] for sl, u in pieces])
            m = sum(u.shape[1] for _, u in pieces)
            jr = np.stack([np.concatenate([u.T @ em.jac[k][sl] for sl, u in pieces]) for k in range(nn)])
            qr = np.stack([orth(jr[k]) for k in range(nn)])
            qflat = qr.transpose(0, 2, 1).reshape(-1, m)
            a = np.stack([red(em.r0[k]) for k in range(nn)]) - red(rn)[None, :]
            b = np.stack([a[k] - qr[k] @ (qr[k].T @ a[k]) for k in range(nn)])
            c = np.sum(b * a, axis=1)
            q_full, q_inner, on_edge = np.empty(nsim), np.empty(nsim), np.zeros(nsim, bool)
            for s0 in range(0, nsim, CHUNK):
                e = rng.standard_normal((m, CHUNK))
                proj = (qflat @ e).reshape(nn, -1, CHUNK)
                nodes = c[:, None] - 2.0 * (b @ e) - np.sum(proj ** 2, axis=1)
                vb, vn = wbox @ nodes, wnp @ nodes
                mn = vn.min(axis=0)
                q_full[s0:s0 + CHUNK] = mn - np.minimum(vb.min(axis=0), mn)
                q_inner[s0:s0 + CHUNK] = mn - np.minimum(vb[inner].min(axis=0), mn)
                on_edge[s0:s0 + CHUNK] = edge[np.argmin(vb, axis=0)] & (vb.min(axis=0) < mn)

            def pval(qs, qobs):
                k = int(np.sum(qs >= qobs))
                lo = float(beta.ppf(0.025, k, nsim - k + 1)) if k > 0 else 0.0
                hi = float(beta.ppf(0.975, k + 1, nsim - k)) if k < nsim else 1.0
                p = (k + 1) / (nsim + 1)
                return {"exceed": k, "p": p, "p95": [lo, hi], "z_one_sided": float(norm.isf(p))}
            res = {"Q_exact_fit": q_exact, "Q_emulator": q_emu, "Q_emulator_inner_box": q_emu_inner,
                   "reduced_dimension": m,
                   "full_box": {"Q_exact": pval(q_full, q_exact), "Q_emulator": pval(q_full, q_emu)},
                   "inner_box": {"Q_exact": pval(q_inner, q_exact), "Q_emulator": pval(q_inner, q_emu_inner)},
                   "fraction_cpl_min_on_grid_edge": float(on_edge.mean()),
                   "exceedances_with_cpl_min_on_grid_edge": int(np.sum(on_edge & (q_full >= q_exact)))}
            pf, pi = res["full_box"]["Q_exact"]["p"], res["inner_box"]["Q_exact"]["p"]
            res["box_sensitivity_ratio_full_over_inner"] = pf / pi
            res["p_extrapolated_one_box_step_outward"] = pf * pf / pi
            out[f"{combo}|{sn}"] = res
            print(combo, sn, "p", round(pf, 6), "inner", round(pi, 6), "edge frac", round(res["fraction_cpl_min_on_grid_edge"], 3),
                  "edge exceed", res["exceedances_with_cpl_min_on_grid_edge"], "t", round(time.time() - t0), flush=True)
            save("cosmo_calibration_supplement.json", out)


if __name__ == "__main__":
    stage = sys.argv[1]
    arg = sys.argv[2] if len(sys.argv) > 2 else ""
    if stage == "build":
        build(arg)
    else:
        combos = arg.split(",") if arg else list(COMBOS)
        {"seeds": seeds, "calibrate": calibrate, "validate": validate, "supplement": supplement}[stage](combos)
