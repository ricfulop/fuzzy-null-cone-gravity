"""X16F probe 2: calibrate Q = chi2(nonphantom) - chi2(CPL) with a null that is nonlinear in dark energy.

16F's null is a tangent (linear-in-w0/wa) Gaussian model at two null points. Here the model is
evaluated with CAMB on a grid in (w0, wa); at each node the residual vector and its Jacobian with
respect to the seven nuisances (LCDM parameters + A_planck) are stored, so the profile over the
nuisances is a linear projection while the dependence on (w0, wa) is exact at the nodes and
bicubic between them. Simulated data are drawn at several null points on the non-phantom boundary.

Stages:
  build     CAMB grid (cached outside the repository, ~2,500 CAMB calls)
  calibrate null simulations for DES-SN5YR and Pantheon+ with TTTEEE+low
  validate  exact nuisance re-profiles at off-node points vs the interpolated emulator
"""
import os
import sys
import time
from pathlib import Path

import numpy as np
from scipy.interpolate import RectBivariateSpline
from scipy.stats import beta, chi2 as chi2_dist, norm

from audit_common import DOWNLOADS, HERE, load, save
from cosmo_like import NUIS_BOUNDS, NUIS_STEP, Likelihood

W0 = np.round(np.arange(-1.30, -0.5499, 0.05), 4)
WA = np.round(np.arange(-1.95, 0.7501, 0.15), 4)
CACHE = Path(os.environ.get("X16F_CACHE", str(DOWNLOADS.parent / "wave16-audit-x16f-cache")))
BLOCKS = ("highl_TTTEEE", "lowTT", "lowEE", "cal", "BAO", "SN_DES-SN5YR", "SN_Pantheon+")
NULLS = {"Lambda_corner": (-1.0, 0.0), "face_w0+wa=-1_a": (-0.85, -0.15), "face_w0+wa=-1_b": (-0.70, -0.30),
         "face_w0=-1": (-1.0, 0.30)}
NSIM = int(os.environ.get("X16F_NSIM", "20000"))
# CAMB rejects w0 + wa > 0 (w > 0 at high redshift); keep a margin. Nodes beyond it are filled by
# linear extrapolation along wa for the spline only, and no fit or simulation minimum may use that region.
WSUM_MAX = -0.02
CHUNK = 1000
SEED = 160116


def rows(b):
    return np.concatenate([b[k] for k in BLOCKS])


def row_index(b, sn):
    sizes = [len(b[k]) for k in BLOCKS]
    starts = np.cumsum([0] + sizes)
    keep = [k for k in BLOCKS if not k.startswith("SN_") or k == "SN_" + sn]
    return np.concatenate([np.arange(starts[i], starts[i + 1]) for i, k in enumerate(BLOCKS) if k in keep])


def evaluate(like, nu, de):
    b0 = like.blocks(nu, de)
    r0 = rows(b0)
    jac = np.empty((len(r0), 7))
    for i in range(7):
        x = np.array(nu, float)
        x[i] += NUIS_STEP[i]
        jac[:, i] = (rows(like.blocks(x, de)) - r0) / NUIS_STEP[i]
    return r0, jac, b0


def nuisance_plane(fits):
    pts = [(-1.0, 0.0), tuple(fits["CPL"]["w0_wa"]), tuple(fits["nonphantom"]["w0_wa"])]
    vals = [np.array(list(fits[m]["nuisance"].values())) for m in ("LCDM", "CPL", "nonphantom")]
    a = np.array([[1.0, w0, wa] for w0, wa in pts])
    coef = np.linalg.solve(a, np.array(vals))
    return lambda w0, wa: np.clip(np.array([1.0, w0, wa]) @ coef, NUIS_BOUNDS[0], NUIS_BOUNDS[1])


def build():
    fits = load("cosmo_fit_results.json")["DES-SN5YR|TTTEEE|AL_free=False|wave15|acc=1.0"]
    guess = nuisance_plane(fits)
    like = Likelihood()
    CACHE.mkdir(parents=True, exist_ok=True)
    path = CACHE / "grid.npz"
    done = dict(np.load(path)) if path.exists() else {}
    r0 = done.get("r0")
    jac = done.get("jac")
    filled = done.get("filled", np.zeros((len(W0), len(WA)), bool))
    nus = done.get("nu", np.zeros((len(W0), len(WA), 7)))
    t0 = time.time()
    for i, w0 in enumerate(W0):
        for j, wa in enumerate(WA):
            if filled[i, j] or w0 + wa > WSUM_MAX:
                continue
            nu = guess(w0, wa)
            r, jj, _ = evaluate(like, nu, (w0, wa))
            if r0 is None:
                r0 = np.zeros((len(W0), len(WA), len(r)))
                jac = np.zeros((len(W0), len(WA), len(r), 7))
            r0[i, j], jac[i, j], nus[i, j], filled[i, j] = r, jj, nu, True
            like.cache.clear()
        np.savez(path, r0=r0, jac=jac, filled=filled, nu=nus, w0=W0, wa=WA)
        print("row", i, w0, "nodes", int(filled.sum()), "calls", like.calls, "t", round(time.time() - t0), flush=True)
    invalid = np.array([[w0 + wa > WSUM_MAX for wa in WA] for w0 in W0])
    for i in range(len(W0)):
        for j in range(len(WA)):
            if invalid[i, j]:
                r0[i, j] = 2 * r0[i, j - 1] - r0[i, j - 2]
                jac[i, j] = 2 * jac[i, j - 1] - jac[i, j - 2]
                nus[i, j] = nus[i, j - 1]
                filled[i, j] = True
    np.savez(path, r0=r0, jac=jac, filled=filled, nu=nus, w0=W0, wa=WA, invalid=invalid)
    # extra null points: the exact constrained (non-phantom) fits for both SN samples
    full = load("cosmo_fit_results.json")
    extra = {}
    for sn in ("DES-SN5YR", "Pantheon+"):
        f = full[f"{sn}|TTTEEE|AL_free=False|wave15|acc=1.0"]["nonphantom"]
        r, jj, _ = evaluate(like, np.array(list(f["nuisance"].values())), tuple(f["w0_wa"]))
        extra[sn] = (r, jj, f["w0_wa"])
    np.savez(CACHE / "constrained.npz", **{f"r_{k}": v[0] for k, v in extra.items()},
             **{f"j_{k}": v[1] for k, v in extra.items()}, **{f"w_{k}": np.array(v[2]) for k, v in extra.items()})
    b = like.blocks(np.array(list(fits["LCDM"]["nuisance"].values())), None)
    np.savez(CACHE / "layout.npz", **{"idx_" + sn: row_index(b, sn) for sn in ("DES-SN5YR", "Pantheon+")})


def spline_weights(points):
    """Linear map from node values (len(W0)*len(WA)) to bicubic-interpolated values at points."""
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
    inside = box[(box[:, 0] >= -1.0) & (box[:, 0] + box[:, 1] >= -1.0)]
    f1 = np.array([(-1.0, b) for b in np.linspace(0.0, WA[-1], 121)])
    f2 = np.array([(a, -1.0 - a) for a in np.linspace(-1.0, W0[-1], 181)])
    npset = np.vstack([inside, f1, f2])
    npset = npset[npset[:, 0] + npset[:, 1] <= WSUM_MAX]
    return box, npset


def projectors(jac):
    q, _ = np.linalg.qr(jac)
    return q


def calibrate():
    g = np.load(CACHE / "grid.npz")
    assert g["filled"].all()
    lay = np.load(CACHE / "layout.npz")
    con = np.load(CACHE / "constrained.npz")
    fits = load("cosmo_fit_results.json")
    box, npset = point_sets()
    wbox, wnp = spline_weights(box), spline_weights(npset)
    edge = (np.abs(box[:, 0] - W0[0]) < 1e-9) | (np.abs(box[:, 0] - W0[-1]) < 1e-9) | \
           (np.abs(box[:, 1] - WA[0]) < 1e-9) | (np.abs(box[:, 1] - WA[-1]) < 1e-9)
    out = {"grid_w0": W0.tolist(), "grid_wa": WA.tolist(), "nsim": NSIM, "seed": SEED, "fine_box_points": len(box),
           "fine_nonphantom_points": len(npset)}
    rng = np.random.default_rng(SEED)
    for sn in ("DES-SN5YR", "Pantheon+"):
        idx = lay["idx_" + sn]
        nn = len(W0) * len(WA)
        r0 = g["r0"].reshape(nn, -1)[:, idx]
        jac = g["jac"].reshape(nn, -1, 7)[:, idx, :]
        qs = np.stack([projectors(jac[k]) for k in range(nn)])            # (nn, rows, 7)
        perp = lambda k, v: v - qs[k] @ (qs[k].T @ v)
        obs_nodes = np.array([float(np.sum(perp(k, r0[k]) ** 2)) for k in range(nn)])
        obs_box, obs_np = wbox @ obs_nodes, wnp @ obs_nodes
        q_emu = float(obs_np.min() - min(obs_box.min(), obs_np.min()))
        fitkey = f"{sn}|TTTEEE|AL_free=False|wave15|acc=1.0"
        q_exact = fits[fitkey]["Q"]
        # Fisher in (w0, wa) of the nuisance-profiled residual at the Lambda corner (for the chi-bar^2 check)
        i0, j0 = int(np.argmin(np.abs(W0 + 1.0))), int(np.argmin(np.abs(WA)))
        k0 = i0 * len(WA) + j0
        d0 = (perp(k0 + len(WA), r0[k0 + len(WA)]) - perp(k0 - len(WA), r0[k0 - len(WA)])) / (2 * (W0[1] - W0[0]))
        d1 = (perp(k0 + 1, r0[k0 + 1]) - perp(k0 - 1, r0[k0 - 1])) / (2 * (WA[1] - WA[0]))
        fisher = np.array([[d0 @ d0, d0 @ d1], [d1 @ d0, d1 @ d1]])
        # cone {w0 >= -1, w0 + wa >= -1} at the corner: angle between the face directions in the Fisher metric
        u, v = np.array([0.0, 1.0]), np.array([1.0, -1.0])
        cosang = (u @ fisher @ v) / np.sqrt((u @ fisher @ u) * (v @ fisher @ v))
        alpha = float(np.arccos(np.clip(cosang, -1, 1)))
        wts = (alpha / (2 * np.pi), 0.5, (np.pi - alpha) / (2 * np.pi))
        chibar = lambda q: wts[1] * chi2_dist.sf(q, 1) + wts[2] * chi2_dist.sf(q, 2)
        res = {"Q_exact_fit": q_exact, "Q_emulator": q_emu,
               "emulator_argmin_box": box[int(np.argmin(obs_box))].tolist(),
               "emulator_argmin_nonphantom": npset[int(np.argmin(obs_np))].tolist(),
               "fisher_w0wa_profiled_at_corner": fisher.tolist(), "cone_angle_rad": alpha,
               "chibar2_weights_0_1_2": list(wts),
               "chibar2_p_corner": {"Q_exact": float(chibar(q_exact)), "Q_emulator": float(chibar(q_emu))},
               "face_p_half_chi2_1": {"Q_exact": float(0.5 * chi2_dist.sf(q_exact, 1)),
                                      "Q_emulator": float(0.5 * chi2_dist.sf(q_emu, 1))},
               "nulls": {}}
        nulls = {name: ("node", int(np.argmin(np.abs(W0 - w)) * len(WA) + np.argmin(np.abs(WA - a))), (w, a))
                 for name, (w, a) in NULLS.items()}
        nulls["constrained_fit"] = ("extra", None, tuple(con["w_" + sn]))
        for name, (kind, k, w) in nulls.items():
            if kind == "node":
                rnull = perp(k, r0[k])
            else:
                rr, jj = con["r_" + sn][idx], con["j_" + sn][idx]
                qq = projectors(jj)
                rnull = rr - qq @ (qq.T @ rr)
            a = r0 - rnull[None, :]
            b = np.stack([perp(kk, a[kk]) for kk in range(nn)])          # P_perp a_j
            c = np.sum(b * a, axis=1)                                     # |P_perp a_j|^2
            qsim = np.empty(NSIM)
            edge_hits = 0
            qflat = qs.transpose(0, 2, 1).reshape(nn * 7, -1)
            for s0 in range(0, NSIM, CHUNK):
                e = rng.standard_normal((len(idx), CHUNK))
                proj = (qflat @ e).reshape(nn, 7, CHUNK)
                nodes = c[:, None] - 2.0 * (b @ e) - np.sum(proj ** 2, axis=1)
                vb, vn = wbox @ nodes, wnp @ nodes
                mb, mn = vb.min(axis=0), vn.min(axis=0)
                qsim[s0:s0 + CHUNK] = mn - np.minimum(mb, mn)
                edge_hits += int(np.sum(edge[np.argmin(vb, axis=0)] & (mb < mn)))
            entry = {"w0_wa": list(map(float, w)), "Q_median": float(np.median(qsim)),
                     "Q_quantiles_90_95_99_999": np.quantile(qsim, [0.9, 0.95, 0.99, 0.999]).tolist(),
                     "frac_Q_zero": float(np.mean(qsim < 1e-9)), "box_argmin_on_grid_edge": edge_hits}
            for label, qobs in (("Q_exact", q_exact), ("Q_emulator", q_emu)):
                k_ex = int(np.sum(qsim >= qobs))
                lo = beta.ppf(0.025, k_ex, NSIM - k_ex + 1) if k_ex > 0 else 0.0
                hi = beta.ppf(0.975, k_ex + 1, NSIM - k_ex) if k_ex < NSIM else 1.0
                p = (k_ex + 1) / (NSIM + 1)
                entry[label] = {"exceed": k_ex, "p": p, "p95": [float(lo), float(hi)],
                                "z_one_sided": float(norm.isf(p)) if p < 1 else None,
                                "z_two_sided": float(norm.isf(p / 2))}
            res["nulls"][name] = entry
            print(sn, name, entry["Q_exact"], entry["Q_quantiles_90_95_99_999"], "edge", edge_hits, flush=True)
        res["sup_p_over_tested_nulls"] = max(v["Q_exact"]["p"] for v in res["nulls"].values())
        res["sup_p_null"] = max(res["nulls"], key=lambda n: res["nulls"][n]["Q_exact"]["p"])
        out[sn] = res
        save("cosmo_calibration_results.json", out)


def validate():
    from cosmo_fit import Problem, best_of
    g = np.load(CACHE / "grid.npz")
    lay = np.load(CACHE / "layout.npz")
    like = Likelihood()
    points = [(-0.90, -0.40), (-1.10, 0.35), (-0.80, -0.90), (-0.95, -0.05)]
    nn = len(W0) * len(WA)
    out = load("cosmo_calibration_results.json")
    rows_out = []
    for sn in ("DES-SN5YR",):
        idx = lay["idx_" + sn]
        r0 = g["r0"].reshape(nn, -1)[:, idx]
        jac = g["jac"].reshape(nn, -1, 7)[:, idx, :]
        obs = []
        for k in range(nn):
            q = projectors(jac[k])
            v = r0[k] - q @ (q.T @ r0[k])
            obs.append(float(v @ v))
        spl = RectBivariateSpline(W0, WA, np.array(obs).reshape(len(W0), len(WA)), kx=3, ky=3, s=0)
        for w in points:
            prob = Problem(like, "LCDM", sn, "TTTEEE", fixed_de=w)
            g0 = np.array(list(g["nu"][int(np.argmin(np.abs(W0 - w[0]))), int(np.argmin(np.abs(WA - w[1])))]))
            fit = best_of(prob, [g0])
            rows_out.append({"sn": sn, "w0_wa": list(w), "exact_profile_chi2": fit["chi2"],
                             "emulator_chi2": float(spl.ev(w[0], w[1])),
                             "difference": float(spl.ev(w[0], w[1]) - fit["chi2"])})
            print(rows_out[-1], flush=True)
    out["validation"] = rows_out
    save("cosmo_calibration_results.json", out)


if __name__ == "__main__":
    stages = set(sys.argv[1:]) or {"build", "calibrate"}
    if "build" in stages:
        build()
    if "calibrate" in stages:
        calibrate()
    if "validate" in stages:
        validate()
