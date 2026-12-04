"""Track 21E: DR3-precision emulator of 17F's A_L-free Q statistic, and the simulation kernels.

Provenance. Items marked [17F] are copied, with only cosmetic changes, from Track 17F commit
7623682c05750d4c246947bbdcd9064ef79a4e57, exploratory/wave17_track17f_calibrated_echo_cosmo/cosmo_grid.py
(sha256 fa712b682c89c6caa5874b3d98fc00e434f58095fb45b15719337159ba484cc6) and cosmo_like.py
(sha256 93f91e1e4a03aa177b45ea2d8eb05c6d37b7e8f00c02f0fe0dfdf8d866ff9c36), audited by X17F ef74368.
They read 17F's cached CAMB grids read-only (sha256-pinned below). No code from quarantined commits.

New in 21E:
* the DR3 BAO row map: in DR2-whitened units u = L^-1 (model - data), the DR3 residual is u_DR3 / sqrt(f)
  with C3 = f C2, f = V2/V3, because chol(f C2) = sqrt(f) chol(C2);
* the three simulation modes of prereg_21e.json (U fresh, C DR2-conditioned, F fresh BAO only);
* Q_Lambda = chi2(Lambda node) - min CPL chi2 (the nested Lambda-exhaustion variant);
* truth vectors at off-node points from the emulator's own bicubic node weights.
"""
import hashlib
import json
import os
from pathlib import Path

for _key, _val in (("OMP_NUM_THREADS", "2"), ("OPENBLAS_NUM_THREADS", "2"), ("MKL_NUM_THREADS", "2"),
                   ("TORCH_NUM_THREADS", "4"), ("ELAN_OFFLINE", "1"), ("PYTHONDONTWRITEBYTECODE", "1"),
                   ("VECLIB_MAXIMUM_THREADS", "1")):
    os.environ.setdefault(_key, _val)

import numpy as np  # noqa: E402
from scipy.interpolate import RectBivariateSpline  # noqa: E402
from scipy.optimize import brentq  # noqa: E402
from scipy.stats import chi2 as chi2_dist  # noqa: E402

HERE = Path(__file__).resolve().parent
SCRATCH = Path("/Users/ricfulop/.local/share/openresearch/files/scratch-db17dab4")
T17F = SCRATCH / "wave17-track17f-calibrated-echo-cosmo-2026-12-03"
GRID_DIR = SCRATCH / "wave17-track17f-cache" / "cosmo"
CACHE = Path(os.environ.get("W21E_CACHE", str(SCRATCH / "wave21-track21e-cache")))
GRID_SHA = {"g3000": "c6c53f3f1b9a2492dcbfc4f54f755942bc9e7e41c2a896f1f7b66bd692306478",
            "g6400": "779af98d423f619cfd36e3371ac2a5bb258375e06dd90f14115ce2b1ab865d6a"}
FITS_SHA = "7456a7aff38342cbec97ab3b23b6b02a210a2ec92b4d809fa63a417c6b92e312"
CALIB17F_SHA = None  # informational; checked in the DR2 stage

# [17F] cosmo_like.py constants
SLOW = ("ombh2", "omch2", "theta100", "tau", "logA", "ns", "A_L")
CAMSPEC_FAST = ("amp_143", "amp_217", "amp_143x217", "n_143", "n_217", "n_143x217", "calTE", "calEE")
COMBOS = {
    "C1": {"cmb": ("plik", "lowTT", "lowEE"), "fast": ("A_planck",)},
    "C2": {"cmb": ("plik", "lowTT", "lowEE", "pr4lens_a"), "fast": ("A_planck",)},
    "C3": {"cmb": ("plik", "lowTT", "lowEE", "actplancklens_a"), "fast": ("A_planck",)},
    "C4": {"cmb": ("plik", "lowTT", "lowEE", "pr4lens_b"), "fast": ("A_planck",)},
    "C5": {"cmb": ("camspec", "lowTT", "lowEE", "pr4lens_a"), "fast": ("A_planck",) + CAMSPEC_FAST},
    "C6": {"cmb": ("actlite", "plik_actcut", "lowTT", "lowEE", "actlens_a"), "fast": ("A_planck", "A_act", "P_act")},
}
SN_SAMPLES = ("DES-SN5YR", "Pantheon+", "Union3")
DECISION = ("C2", "C3", "C4", "C5", "C6")

# [17F] cosmo_grid.py constants
W0 = np.round(np.arange(-1.30, -0.5499, 0.05), 4)
WA = np.round(np.arange(-1.95, 0.7501, 0.15), 4)
WSUM_MAX = -0.02
GROUPS = {
    "g3000": {"combos": ("C1", "C2", "C3", "C4", "C5"),
              "blocks": ("plik", "lowTT", "lowEE", "pr4lens_a", "pr4lens_b", "actplancklens_a", "camspec"),
              "fast": ("A_planck",) + CAMSPEC_FAST},
    "g6400": {"combos": ("C6",), "blocks": ("actlite", "plik_actcut", "lowTT", "lowEE", "actlens_a"),
              "fast": ("A_planck", "A_act", "P_act")},
}
NULLS = {"Lambda_corner": (-1.0, 0.0),
         "face_sum_a": (-0.925, -0.075), "face_sum_b": (-0.85, -0.15), "face_sum_c": (-0.70, -0.30),
         "face_sum_d": (-0.55, -0.45),
         "face_w0_a": (-1.0, 0.15), "face_w0_b": (-1.0, 0.30), "face_w0_c": (-1.0, 0.60)}
NN = len(W0) * len(WA)
K0 = int(np.argmin(np.abs(W0 + 1.0))) * len(WA) + int(np.argmin(np.abs(WA)))   # Lambda node index
CHUNK = 500


def sha256(path):
    with Path(path).open("rb") as handle:
        return hashlib.file_digest(handle, "sha256").hexdigest()


def strict(value):
    """numpy -> plain Python for RFC-8259 JSON; rejects non-finite floats."""
    if isinstance(value, dict):
        return {str(k): strict(v) for k, v in value.items()}
    if isinstance(value, (list, tuple)):
        return [strict(v) for v in value]
    if isinstance(value, np.ndarray):
        return strict(value.tolist())
    if isinstance(value, np.bool_):
        return bool(value)
    if isinstance(value, np.integer):
        return int(value)
    if isinstance(value, np.floating):
        value = float(value)
    if isinstance(value, float) and (value != value or value in (float("inf"), float("-inf"))):
        raise ValueError("non-finite number in strict JSON output")
    return value


def dumps(value):
    return json.dumps(strict(value), allow_nan=False, indent=1)


def save(name, value):
    (HERE / name).write_text(dumps(value) + "\n")


def load(name):
    return json.loads((HERE / name).read_text())


def fits17f():
    path = T17F / "cosmo_fit_results.json"
    if sha256(path) != FITS_SHA:
        raise ValueError("17F cosmo_fit_results.json hash mismatch")
    return json.loads(path.read_text())


_GRIDS = {}


def grid(group):
    if group not in _GRIDS:
        path = GRID_DIR / f"grid_{group}.npz"
        if sha256(path) != GRID_SHA[group]:
            raise ValueError(f"grid {group} hash mismatch")
        g = np.load(path)
        if not g["filled"].all():
            raise ValueError("grid incomplete")
        _GRIDS[group] = {k: g[k] for k in ("r0", "jac", "sizes", "invalid")}
    return _GRIDS[group]


def group_of(combo):  # [17F]
    return next(g for g, v in GROUPS.items() if combo in v["combos"])


def layout(group, sizes):  # [17F]
    names = list(GROUPS[group]["blocks"]) + ["BAO"] + ["SN_" + s for s in SN_SAMPLES] + ["priors"]
    starts = np.cumsum([0] + list(sizes))
    return {n: (int(starts[i]), int(starts[i + 1])) for i, n in enumerate(names)}


def combo_index(combo, sn, lay):  # [17F]
    group = group_of(combo)
    rows = [np.arange(*lay[b]) for b in COMBOS[combo]["cmb"]] + [np.arange(*lay["BAO"])]
    sn_rows = np.arange(*lay["SN_" + sn])
    a, b = lay["priors"]
    pri = np.arange(a, b if "calTE" in COMBOS[combo]["fast"] else a + 1)
    cols = list(range(7)) + [7 + GROUPS[group]["fast"].index(k) for k in COMBOS[combo]["fast"]]
    cmb_rows = np.concatenate(rows + [pri])
    return cmb_rows, sn_rows, np.array(cols)


def spline_weights(points):  # [17F]
    w = np.empty((len(points), NN))
    for k in range(NN):
        e = np.zeros(NN)
        e[k] = 1.0
        s = RectBivariateSpline(W0, WA, e.reshape(len(W0), len(WA)), kx=3, ky=3, s=0)
        w[:, k] = s.ev(points[:, 0], points[:, 1])
    return w


def point_sets():  # [17F]
    fw0 = np.round(np.arange(W0[0], W0[-1] + 1e-9, 0.01), 4)
    fwa = np.round(np.arange(WA[0], WA[-1] + 1e-9, 0.025), 4)
    box = np.array([(a, b) for a in fw0 for b in fwa])
    box = box[box[:, 0] + box[:, 1] <= WSUM_MAX]
    f1 = np.array([(-1.0, b) for b in np.linspace(0.0, WA[-1], 121)])
    f2 = np.array([(a, -1.0 - a) for a in np.linspace(-1.0, W0[-1], 181)])
    inside = box[(box[:, 0] >= -1.0) & (box[:, 0] + box[:, 1] >= -1.0)]
    npset = np.vstack([inside, f1, f2])
    npset = npset[npset[:, 0] + npset[:, 1] <= WSUM_MAX]
    return {"box": box, "nonphantom": npset}


_W = {}


def weights():
    """Bicubic node weights on the fine box and the fine non-phantom set (cached on disk)."""
    if not _W:
        CACHE.mkdir(parents=True, exist_ok=True)
        path = CACHE / "spline_weights.npz"
        sets = point_sets()
        if path.exists():
            z = np.load(path)
            wb, wn = z["wbox"], z["wnp"]
        else:
            wb, wn = spline_weights(sets["box"]), spline_weights(sets["nonphantom"])
            np.savez(path, wbox=wb, wnp=wn)
        box = sets["box"]
        edge = (np.abs(box[:, 0] - W0[0]) < 1e-9) | (np.abs(box[:, 0] - W0[-1]) < 1e-9) | \
               (np.abs(box[:, 1] - WA[0]) < 1e-9) | (np.abs(box[:, 1] - WA[-1]) < 1e-9)
        _W.update({"wbox": np.ascontiguousarray(wb), "wnp": np.ascontiguousarray(wn), "box": box,
                   "npset": sets["nonphantom"], "edge": edge})
    return _W


def reduced_basis(vectors, tol=1e-9):  # [17F]
    norms = np.linalg.norm(vectors, axis=0)
    v = vectors[:, norms > 0] / norms[norms > 0]
    u, s, _ = np.linalg.svd(v, full_matrices=False)
    keep = s > tol * s[0]
    return u[:, keep]


def orth(jac):  # [17F]
    q, r = np.linalg.qr(jac)
    d = np.abs(np.diag(r))
    if d.min() <= 1e-10 * d.max():
        raise ValueError("rank-deficient nuisance Jacobian")
    return q


def minima(nodes):
    """Q, Q_Lambda and the CPL-minimum edge flag from node chi2 values (rows = nodes, columns = draws)."""
    w = weights()
    vb, vn = w["wbox"] @ nodes, w["wnp"] @ nodes
    mb, mn = vb.min(axis=0), vn.min(axis=0)
    mcpl = np.minimum(mb, mn)
    q = mn - mcpl
    ql = nodes[K0] - np.minimum(mcpl, nodes[K0])
    edge = w["edge"][np.argmin(vb, axis=0)] & (mb < mn)
    return q, ql, edge


class Cell:
    """One decision cell (combination, SN sample) at DR3 volume ratio V3/V2 = 1/f.

    r0 (DR2-whitened, observed data) and jac (DR2 units) come from 17F's grid; sc is the DR3 row scale
    (1 off BAO rows, 1/sqrt(f) on BAO rows). Q-perp projectors use the DR3 Jacobian sc * jac."""

    def __init__(self, combo, sn, f=0.6):
        group = group_of(combo)
        g = grid(group)
        self.combo, self.sn, self.f, self.group = combo, sn, float(f), group
        lay = layout(group, [int(s) for s in g["sizes"]])
        cmb_rows, sn_rows, cols = combo_index(combo, sn, lay)
        rows = np.concatenate([cmb_rows, sn_rows])
        self.split = cmb_rows.size
        self.r0 = g["r0"].reshape(NN, -1)[:, rows]
        self.jac = g["jac"].reshape(NN, -1, g["jac"].shape[-1])[:, rows][:, :, cols]
        b0, b1 = lay["BAO"]
        self.bao = np.where((rows >= b0) & (rows < b1))[0]
        if self.bao.size != 13:
            raise ValueError("BAO rows")
        self.sc = np.ones(rows.size)
        self.sc[self.bao] = 1.0 / np.sqrt(self.f)
        self.jac3 = self.jac * self.sc[None, :, None]
        self.q3 = np.stack([orth(self.jac3[k]) for k in range(NN)])            # (NN, R, p)
        self.p = self.q3.shape[2]

    # --- truths -----------------------------------------------------------------------------------
    def truth(self, w0wa):
        """Residual of the truth model against the observed data, DR2-whitened (17F null convention):
        the linear profile of this cell's observed data at fixed (w0, wa)."""
        wt = spline_weights(np.array([w0wa], float))[0]
        r = wt @ self.r0
        j = np.einsum("k,krp->rp", wt, self.jac)
        q = orth(j)
        return r - q @ (q.T @ r)

    def perp3(self, k, v):
        return v - self.q3[k] @ (self.q3[k].T @ v)

    # --- DR2 observed chi2 (f = 1 check) ------------------------------------------------------------
    def nodes_dr2(self):
        out = np.empty(NN)
        for k in range(NN):
            q = orth(self.jac[k])
            v = self.r0[k] - q @ (q.T @ self.r0[k])
            out[k] = v @ v
        return out

    # --- modes C and F: only the 13 BAO entries are random --------------------------------------------
    def bao_kernel(self, rT, beta, gamma):
        """chi2_k(eps) = c_k - 2 gamma g_k . eps - gamma^2 |QB_k^T eps|^2 (+ gamma^2 |eps|^2, common)."""
        shift = np.zeros(self.r0.shape[1])
        shift[self.bao] = beta * rT[self.bao]
        x0 = (self.r0 - shift[None, :]) * self.sc[None, :]
        c = np.empty(NN)
        g = np.empty((NN, 13))
        for k in range(NN):
            v = self.perp3(k, x0[k])
            c[k] = v @ v
            g[k] = v[self.bao]
        qb = self.q3[:, self.bao, :]                                           # (NN, 13, p)
        return {"c": c, "g": g, "qbflat": np.ascontiguousarray(qb.transpose(0, 2, 1).reshape(-1, 13)),
                "gamma": float(gamma)}

    # --- mode U: every row random, in 17F's reduced basis -------------------------------------------
    def reduced(self, truth_vectors):
        pieces = []
        for sl in (slice(0, self.split), slice(self.split, None)):
            cols = [(self.r0[:, sl] * self.sc[None, sl]).T,
                    self.jac3[:, sl, :].transpose(1, 0, 2).reshape(self.r0[:, sl].shape[1], -1)]
            cols += [(v[sl] * self.sc[sl])[:, None] for v in truth_vectors]
            pieces.append((sl, reduced_basis(np.hstack(cols))))
        self._pieces = pieces
        self.m = sum(u.shape[1] for _, u in pieces)
        jr = np.stack([self.red(self.jac3[k]) for k in range(NN)])
        self.qr = np.stack([orth(jr[k]) for k in range(NN)])                   # (NN, m, p)
        self.qflat = np.ascontiguousarray(self.qr.transpose(0, 2, 1).reshape(-1, self.m))
        self.r0r = np.stack([self.red(self.r0[k] * self.sc) for k in range(NN)])

    def red(self, v):
        return np.concatenate([u.T @ v[sl] for sl, u in self._pieces], axis=0)

    def u_kernel(self, rT):
        a = self.r0r - self.red(rT * self.sc)[None, :]
        b = np.stack([a[k] - self.qr[k] @ (self.qr[k].T @ a[k]) for k in range(NN)])
        return {"b": np.ascontiguousarray(b), "c": np.sum(b * a, axis=1)}

    def cone(self):
        """Fisher cone angle at the Lambda corner on the DR3 likelihood (textbook form D^T P D)."""
        dw0 = (self.r0[K0 + len(WA)] - self.r0[K0 - len(WA)]) * self.sc / (2 * 0.05)
        dwa = (self.r0[K0 + 1] - self.r0[K0 - 1]) * self.sc / (2 * 0.15)
        d = np.stack([self.perp3(K0, dw0), self.perp3(K0, dwa)], axis=1)
        fisher = d.T @ d
        u, v = np.array([0.0, 1.0]), np.array([1.0, -1.0])
        cosang = (u @ fisher @ v) / np.sqrt((u @ fisher @ u) * (v @ fisher @ v))
        return float(np.arccos(np.clip(cosang, -1, 1))), fisher


def sim_bao(ker, eps):
    """Node chi2 (NN x n) for BAO draws eps (13 x n), common gamma^2 |eps|^2 dropped."""
    gam = ker["gamma"]
    proj = (ker["qbflat"] @ eps).reshape(NN, -1, eps.shape[1])
    return ker["c"][:, None] - 2.0 * gam * (ker["g"] @ eps) - gam * gam * np.sum(proj ** 2, axis=1)


def sim_u(cell, ker, e):
    """Node chi2 (NN x n) for full-noise draws e (m x n) in the reduced basis, common |e|^2 dropped."""
    proj = (cell.qflat @ e).reshape(NN, -1, e.shape[1])
    return ker["c"][:, None] + 2.0 * (ker["b"] @ e) - np.sum(proj ** 2, axis=1)


def chibar_p(q, angle):
    """Asymptotic chi-bar-squared tail at the Lambda corner (cone angle in Fisher metric)."""
    w2 = (np.pi - angle) / (2 * np.pi)
    return 0.5 * chi2_dist.sf(q, 1) + w2 * chi2_dist.sf(q, 2)


def chibar_crit(alpha, angle):
    return brentq(lambda x: chibar_p(x, angle) - alpha, 1e-6, 200.0, xtol=1e-12)


def chi2_2_crit(alpha):
    return float(chi2_dist.isf(alpha, 2))
