#!/usr/bin/env python3
"""Probe 1: independent re-derivation of the Wave 14 Gate 5a IKKT checks.

No module from the audited Gate 5/6 folder is imported. Everything here is
built from scratch: an octonion SO(9) Clifford algebra under a random
orthogonal similarity, a randomly rotated orthonormal su(N) basis, a
Parlett-Reid Pfaffian, an SU(2) spectral quadrature in a different variable
set, a raw-coordinate importance sampler, an SU(4) saddle gradient and
Hessian, and a numerical one-dimensional Lefschetz-thimble integral.

Usage: python3 p1_ikkt_independent.py   (writes p1_ikkt_results.json, about 3 min)
"""

from __future__ import annotations

import json
import math
import time
from pathlib import Path

import numpy as np
from scipy.integrate import quad, solve_ivp
from scipy.special import roots_legendre

HERE = Path(__file__).resolve().parent
OUT = HERE / "p1_ikkt_results.json"
RNG = np.random.default_rng(20261215)

# Contour phases quoted in the audited report: time row -3 pi/16, spatial rows +pi/16.
TILT = np.exp(1j * np.pi * np.array([-3] + [1] * 9) / 16)


# ---------------------------------------------------------------- algebra
def octonion_left_mult():
    """Left multiplication by e1..e7 on R^8 for the cyclic Fano rule e_i e_{i+1} = e_{i+3}."""
    table = {}
    for i in range(7):
        a, b, c = i + 1, (i + 1) % 7 + 1, (i + 3) % 7 + 1
        for (x, y, z) in ((a, b, c), (b, c, a), (c, a, b)):
            table[(x, y)] = (1, z)
            table[(y, x)] = (-1, z)
    mats = []
    for i in range(1, 8):
        L = np.zeros((8, 8))
        L[i, 0] = 1.0           # e_i * 1 = e_i
        L[0, i] = -1.0          # e_i * e_i = -1
        for j in range(1, 8):
            if j == i:
                continue
            s, k = table[(i, j)]
            L[k, j] = s
        mats.append(L)
    return mats


def so9_gammas(rng):
    L = octonion_left_mult()
    Z, I8 = np.zeros((8, 8)), np.eye(8)
    g = [np.block([[Z, Li], [-Li, Z]]) for Li in L]
    g.append(np.block([[Z, I8], [I8, Z]]))
    g.append(np.block([[I8, Z], [Z, -I8]]))
    O, _ = np.linalg.qr(rng.normal(size=(16, 16)))
    g = [O @ x @ O.T for x in g]
    for i in range(9):
        assert np.allclose(g[i], g[i].T)
        for j in range(9):
            ac = g[i] @ g[j] + g[j] @ g[i]
            assert np.allclose(ac, 2 * np.eye(16) * (i == j), atol=1e-12)
    return g


def su_basis(N, rng):
    mats = []
    for j in range(N):
        for k in range(j + 1, N):
            S = np.zeros((N, N), complex); S[j, k] = S[k, j] = 1 / math.sqrt(2); mats.append(S)
            A = np.zeros((N, N), complex); A[j, k] = -1j / math.sqrt(2); A[k, j] = 1j / math.sqrt(2); mats.append(A)
    for l in range(1, N):
        D = np.zeros((N, N), complex)
        D[:l, :l] = np.eye(l); D[l, l] = -l
        mats.append(D / math.sqrt(l * (l + 1)))
    T = np.array(mats)
    O, _ = np.linalg.qr(rng.normal(size=(len(T), len(T))))
    T = np.einsum("ab,bij->aij", O, T)          # random orthonormal rotation of the basis
    G = np.einsum("aij,bji->ab", T, T)
    assert np.allclose(G, np.eye(len(T)), atol=1e-12)
    return T


class IKKT:
    """S_b = -(N/4) sum_{mu,nu} c_{mu nu} Tr[X_mu,X_nu]^2 + (N/2) m^2 sum Tr X^2, c = 1-i (space-space), 1+i (time).

    Fermion matrix M = sum_mu s_mu (x) ad(X_mu), s_0 = I_16 (Lorentzian), s_i = SO(9) gammas.
    """

    def __init__(self, N, rng, damping=1.0, mass2=1.0):
        self.N, self.rank = N, N * N - 1
        self.T = su_basis(N, rng)
        comm = np.einsum("aij,bjk->abik", self.T, self.T) - np.einsum("bij,ajk->abik", self.T, self.T)
        self.f = (-1j * np.einsum("abik,cki->abc", comm, self.T)).real   # [Ta,Tb] = i f_abc Tc
        self.sig = [np.eye(16)] + so9_gammas(rng)
        self.c = np.full((10, 10), damping - 1j, complex)
        self.c[0, :] = self.c[:, 0] = damping + 1j
        self.m2 = mass2
        self.P = 8 * self.rank
        # derivative blocks dM/dx_{mu a}
        self.adT = np.einsum("acb->abc", self.f)  # ad(T_a)_{bc} = f_{a c b}
        self.adT = np.array([self.f[a].T for a in range(self.rank)])

    def mats(self, x):
        return np.einsum("ma,aij->mij", x, self.T)

    def fermion(self, x):
        ad = np.einsum("ma,abc->mbc", x, self.adT)
        return sum(np.kron(self.sig[m], ad[m]) for m in range(10))

    def boson(self, x):
        X = self.mats(x)
        S = 0j
        for m in range(10):
            for n in range(10):
                if m != n:
                    C = X[m] @ X[n] - X[n] @ X[m]
                    S += -(self.N / 4) * self.c[m, n] * np.trace(C @ C)
        S += (self.N / 2) * self.m2 * np.sum(x * x)
        return S

    def boson_grad(self, x):
        X = self.mats(x)
        g = np.zeros_like(x, dtype=complex)
        for m in range(10):
            G = self.N * self.m2 * X[m]
            for n in range(10):
                if n != m:
                    inner = X[m] @ X[n] - X[n] @ X[m]
                    G = G - self.N * self.c[m, n] * (X[n] @ inner - inner @ X[n])
            g[m] = np.einsum("ij,aji->a", G, self.T)
        return g

    def logpf_grad(self, x):
        Minv = np.linalg.inv(self.fermion(x))
        g = np.zeros_like(x, dtype=complex)
        R = self.rank
        for m in range(10):
            # 0.5 tr(Minv (s_m kron adT_a)) = 0.5 sum_{s,s',b,c} Minv[(s',c),(s,b)] s_m[s,s'] adT_a[b,c]
            Mb = Minv.reshape(16, R, 16, R)
            K = np.einsum("pcsb,sp->cb", Mb, self.sig[m])
            g[m] = 0.5 * np.einsum("cb,abc->a", K, self.adT)
        return g


def pfaffian_log(A):
    """Parlett-Reid with partial pivoting; returns (phase, log|Pf|)."""
    A = np.array(A, dtype=complex, copy=True)
    n = A.shape[0]
    phase, logabs = 1 + 0j, 0.0
    for k in range(0, n - 1, 2):
        kp = k + 1 + int(np.argmax(np.abs(A[k + 1:, k])))
        if kp != k + 1:
            A[[k + 1, kp], :] = A[[kp, k + 1], :]
            A[:, [k + 1, kp]] = A[:, [kp, k + 1]]
            phase = -phase
        piv = A[k, k + 1]
        if piv == 0:
            return 0j, -np.inf
        phase *= piv / abs(piv)
        logabs += math.log(abs(piv))
        if k + 2 < n:
            tau = A[k, k + 2:] / piv
            col = A[k + 2:, k + 1].copy()
            A[k + 2:, k + 2:] += np.outer(tau, col) - np.outer(col, tau)
    return phase, logabs


def pfaffian(A):
    ph, la = pfaffian_log(A)
    return ph * math.exp(la)


# ---------------------------------------------------------------- 1a: P/r bound
def probe_pole_bound():
    out = {"derivation": (
        "M(x) is linear in x, so sum_i x_i dM/dx_i = M and y.grad log Pf = (1/2) tr(M^-1 M) = dim(M)/2 = 8(N^2-1) = P "
        "exactly wherever Pf != 0 (Euler). Cauchy-Schwarz with real y gives |grad log Pf| >= P/|y|. The radial log drift "
        "y_hat.grad(log Pf - S_b) = P/r - y_hat.grad S_b, and |grad S_b| <= C1 r + C3 r^3, so |radial drift| >= P/r - O(r).")}
    # sanity: Pfaffian vs determinant
    rows = []
    for n in (4, 8, 16):
        B = RNG.normal(size=(n, n)) + 1j * RNG.normal(size=(n, n))
        A = B - B.T
        rows.append(abs(pfaffian(A) ** 2 - np.linalg.det(A)) / abs(np.linalg.det(A)))
    out["pfaffian_squared_vs_det_max_rel"] = float(max(rows))
    results = {}
    for N in (2, 3):
        mdl = IKKT(N, RNG)
        dims = 10 * mdl.rank
        euler, ratio_min, fd_err, near = [], [], [], []
        for trial in range(6):
            y = RNG.normal(size=(10, mdl.rank))
            x = TILT[:, None] * y
            g = TILT[:, None] * mdl.logpf_grad(x)       # d/dy of log Pf(TILT*y)
            euler.append(abs(np.sum(y * g) - mdl.P))
            ratio_min.append(float(np.linalg.norm(g) * np.linalg.norm(y) / mdl.P))
            if trial < 2:
                # finite-difference check of the gradient formula with the independent Pfaffian
                for _ in range(4):
                    mu, a = RNG.integers(10), RNG.integers(mdl.rank)
                    h = 1e-6
                    yp, ym = y.copy(), y.copy(); yp[mu, a] += h; ym[mu, a] -= h
                    pp, lp = pfaffian_log(mdl.fermion(TILT[:, None] * yp))
                    pm, lm = pfaffian_log(mdl.fermion(TILT[:, None] * ym))
                    d = (lp - lm + 1j * np.angle(pp / pm)) / (2 * h)
                    fd_err.append(abs(d - g[mu, a]) / max(1.0, abs(g[mu, a])))
        # approach the pole along a fixed ray: radial drift * r -> P
        yhat = RNG.normal(size=(10, mdl.rank)); yhat /= np.linalg.norm(yhat)
        for r in (1e-1, 1e-2, 1e-3, 1e-4, 1e-6):
            y = r * yhat
            x = TILT[:, None] * y
            gl = TILT[:, None] * mdl.logpf_grad(x)
            gb = TILT[:, None] * mdl.boson_grad(x)
            radial = np.sum(yhat * (gl - gb))
            near.append({"r": r, "r_times_radial_full_drift_re": float((r * radial).real),
                         "r_times_radial_full_drift_im": float((r * radial).imag),
                         "r_times_norm_full_drift": float(r * np.linalg.norm(gl - gb)),
                         "lower_bound_check_norm_ge_P_over_r_minus_bosonic": bool(
                             np.linalg.norm(gl - gb) >= mdl.P / r - np.linalg.norm(gb) - 1e-9 * mdl.P / r)})
        results[f"SU{N}"] = {"P": mdl.P, "D": dims, "D_plus_P": dims + mdl.P,
                             "max_abs_euler_residual": float(max(euler)),
                             "min_norm_grad_times_r_over_P": float(min(ratio_min)),
                             "max_rel_finite_difference_error": float(max(fd_err)),
                             "approach_to_pole": near}
    # generic random antisymmetric pencils
    pen = []
    for (n, k) in ((6, 12), (10, 20)):
        A = RNG.normal(size=(k, 2 * n, 2 * n)) + 1j * RNG.normal(size=(k, 2 * n, 2 * n))
        A = A - A.transpose(0, 2, 1)
        for _ in range(5):
            y = RNG.normal(size=k)
            M = np.einsum("i,ijk->jk", y, A)
            Minv = np.linalg.inv(M)
            g = 0.5 * np.einsum("jk,ikj->i", Minv, A)
            pen.append({"n": n, "euler_residual": float(abs(np.sum(y * g) - n)),
                        "norm_grad_times_r_over_n": float(np.linalg.norm(g) * np.linalg.norm(y) / n)})
    out["per_group"] = results
    out["random_pencils"] = {"max_euler_residual": max(p["euler_residual"] for p in pen),
                             "min_norm_grad_times_r_over_n": min(p["norm_grad_times_r_over_n"] for p in pen)}
    out["tail_exponent_note"] = (
        "Under a density ~ r^(D+P-1) near the origin the bound gives P(|drift|>K) >~ K^-(D+P): exponent 54 for SU(2) "
        "and 144 for SU(3); under the softened proposal (density ~ r^(D-1)) exponent D = 30 / 80.")
    return out


# ---------------------------------------------------------------- 1b: SU(2)
def su2_closed_form_check():
    """Check Pf(M) = c * det(G_s - t t^T)^4 for SU(2) with the independent construction."""
    mdl = IKKT(2, RNG)
    # map back to the adjoint-vector picture: coordinates in the rotated basis are an O(3) image of Pauli coordinates,
    # and det of the color Gram is O(3)-invariant, so use the coordinates directly.
    ratios = []
    for _ in range(12):
        x = (RNG.normal(size=(10, 3)) + 1j * RNG.normal(size=(10, 3))) * 0.7
        G = x[1:].T @ x[1:] - np.outer(x[0], x[0])
        ratios.append(pfaffian(mdl.fermion(x)) / np.linalg.det(G) ** 4)
    ratios = np.array(ratios)
    # check also S_b closed form: 2(1-i) e2(G_s) + 2(1+i) sum_i |t x y_i|^2 + sum x^2
    s_err = []
    for _ in range(6):
        x = RNG.normal(size=(10, 3)) * 0.8
        y, t = x[1:], x[0]
        Gs = y.T @ y
        e2 = 0.5 * (np.trace(Gs) ** 2 - np.trace(Gs @ Gs))
        cr = sum(np.sum(np.cross(t, yi) ** 2) for yi in y)
        closed = 2 * (1 - 1j) * e2 + 2 * (1 + 1j) * cr + np.sum(x * x)
        s_err.append(abs(closed - mdl.boson(x)))
    return {"pf_over_detGL4_mean_abs": float(np.mean(abs(ratios))),
            "pf_over_detGL4_rel_spread": float(np.max(abs(ratios / ratios[0] - 1))),
            "boson_closed_form_max_abs_err": float(max(s_err))}


def t_moments(alpha, beta):
    """E[(1-W)^4] and E[T(1-W)^4] for W=sum alpha_k z_k^2, T=sum beta_k z_k^2, z_k iid N(0,1) (analytic continuation).

    Uses the moment generating function M(s)=prod(1-2 s alpha_k)^(-1/2) as a truncated power series.
    """
    L = [None] + [sum((2 * a) ** n / (2 * n) for a in alpha) for n in range(1, 5)]
    M = [np.ones_like(alpha[0])]
    for n in range(1, 5):
        M.append(sum(m * L[m] * M[n - m] for m in range(1, n + 1)) / n)
    Q = [sum(b * (2 * a) ** n for a, b in zip(alpha, beta)) for n in range(0, 5)]
    MQ = [sum(M[i] * Q[n - i] for i in range(n + 1)) for n in range(5)]
    EW = [math.factorial(j) * M[j] for j in range(5)]
    ETW = [math.factorial(j) * MQ[j] for j in range(5)]
    den = sum(math.comb(4, j) * (-1) ** j * EW[j] for j in range(5))
    num = sum(math.comb(4, j) * (-1) ** j * ETW[j] for j in range(5))
    return den, num


def su2_quadrature(order, vmax):
    """Ordered eigenvalues a>=b>=c of the 3x3 spatial color Gram: c=v1^2, b=c+v2^2, a=b+v3^2."""
    x, w = roots_legendre(order)
    v = (x + 1) * vmax / 2
    wv = w * vmax / 2
    D_tot, N_tot = 0j, 0j
    for i in range(order):                      # slice along v1 to bound memory
        v2, v3 = np.meshgrid(v, v, indexing="ij")
        v1 = np.full_like(v2, v[i])
        W = wv[i] * np.outer(wv, wv) * 8 * v1 * v2 * v3   # dw_i = 2 v_i dv_i
        c = v1 ** 2; b = c + v2 ** 2; a = b + v3 ** 2
        d_, n_ = _su2_slice(a, b, c, W)
        D_tot += d_; N_tot += n_
    return N_tot / D_tot, D_tot


def _su2_slice(a, b, c, W):
    g = [a, b, c]
    tr = a + b + c
    e2 = a * b + a * c + b * c
    vdm = (a - b) * (a - c) * (b - c)
    p = [1 + 2 * (1 + 1j) * (tr - gk) for gk in g]
    with np.errstate(divide="ignore", invalid="ignore"):
        alpha = [1 / (2 * pk * gk) for pk, gk in zip(p, g)]
    beta = [1 / (2 * pk) for pk in p]
    den_t, num_t = t_moments(alpha, beta)
    log_base = 6.5 * np.log(a * b * c) - tr
    base = np.exp(log_base - 2 * (1 - 1j) * e2) * vdm * p[0] ** -0.5 * p[1] ** -0.5 * p[2] ** -0.5
    base = np.where(c > 0, base, 0)
    den_t = np.where(c > 0, den_t, 0)
    num_t = np.where(c > 0, num_t, 0)
    D = np.sum(W * base * den_t)
    Nn = np.sum(W * base * num_t) / 2        # x0sq = |t|^2 / N with N = 2
    return D, Nn


def su2_raw_contour_mc(nsamp, batches, seed):
    """End-to-end importance sampling in raw coordinates on the tilted contour with the closed-form Pfaffian."""
    rng = np.random.default_rng(seed)
    ph_s, ph_t = np.exp(1j * np.pi / 16), np.exp(-3j * np.pi / 16)
    jac = ph_s ** 27 * ph_t ** 3
    sy, st = 0.40, 0.25
    nums, dens = [], []
    for _ in range(batches):
        y = rng.normal(scale=sy, size=(nsamp, 9, 3))
        t = rng.normal(scale=st, size=(nsamp, 3))
        logq = -0.5 * (np.sum(y * y, axis=(1, 2)) / sy ** 2 + np.sum(t * t, axis=1) / st ** 2)
        X = ph_s * y; x0 = ph_t * t
        Gs = np.einsum("nia,nib->nab", X, X)
        GL = Gs - np.einsum("na,nb->nab", x0, x0)
        detGL = np.linalg.det(GL)
        trG = np.einsum("naa->n", Gs)
        e2 = 0.5 * (trG ** 2 - np.einsum("nab,nba->n", Gs, Gs))
        x0x0 = np.sum(x0 * x0, axis=1)
        # sum_i |t x y_i|^2 (bilinear) = (t.t) tr Gs - t^T Gs t
        cr = x0x0 * trG - np.einsum("na,nab,nb->n", x0, Gs, x0)
        S = 2 * (1 - 1j) * e2 + 2 * (1 + 1j) * cr + trG + x0x0
        w = jac * detGL ** 4 * np.exp(-S - logq)
        dens.append(np.sum(w)); nums.append(np.sum(w * x0x0 / 2))
    dens, nums = np.array(dens), np.array(nums)
    est = nums.sum() / dens.sum()
    jk = (nums.sum() - nums) / (dens.sum() - dens)
    se = math.sqrt(len(jk) - 1) * (np.std(jk.real) + 1j * np.std(jk.imag))
    return est, se


def su2_semiraw_mc(nsamp, batches, seed, sig=0.42):
    """Raw 27-dim spatial sampling on the tilted contour (no Wishart Jacobian), time Gaussian integrated analytically."""
    rng = np.random.default_rng(seed)
    ph = np.exp(1j * np.pi / 16)
    jac = ph ** 27
    nums, dens = [], []
    for _ in range(batches):
        y = rng.normal(scale=sig, size=(nsamp, 9, 3))
        logq = -0.5 * np.sum(y * y, axis=(1, 2)) / sig ** 2
        lam = np.linalg.eigvalsh(np.einsum("nia,nib->nab", y, y))      # eigenvalues of Y^T Y
        g = [ph ** 2 * lam[:, k] for k in range(3)]
        tr = g[0] + g[1] + g[2]
        e2 = g[0] * g[1] + g[0] * g[2] + g[1] * g[2]
        p = [1 + 2 * (1 + 1j) * (tr - gk) for gk in g]
        den_t, num_t = t_moments([1 / (2 * pk * gk) for pk, gk in zip(p, g)], [1 / (2 * pk) for pk in p])
        w = jac * (g[0] * g[1] * g[2]) ** 4 * np.exp(-2 * (1 - 1j) * e2 - tr - logq) * p[0] ** -0.5 * p[1] ** -0.5 * p[2] ** -0.5
        dens.append(np.sum(w * den_t)); nums.append(np.sum(w * num_t) / 2)
    dens, nums = np.array(dens), np.array(nums)
    est = nums.sum() / dens.sum()
    jk = (nums.sum() - nums) / (dens.sum() - dens)
    se = math.sqrt(len(jk) - 1) * (np.std(jk.real) + 1j * np.std(jk.imag))
    return est, se


def t_moments_gauss_hermite_check():
    """Check the MGF power-series Gaussian moments against 3D Gauss-Hermite quadrature (exact for these polynomials)."""
    from numpy.polynomial.hermite import hermgauss
    xs, ws = hermgauss(8)
    worst = 0.0
    for _ in range(5):
        g = (RNG.uniform(0.2, 2.0, 3) * np.exp(1j * np.pi / 8)).astype(complex)
        tr = g.sum()
        p = 1 + 2 * (1 + 1j) * (tr - g)
        den, num = t_moments([1 / (2 * p[k] * g[k]) for k in range(3)], [1 / (2 * p[k]) for k in range(3)])
        # int d^3t (1 - sum t^2/g)^4 (.) exp(-sum p t^2) / (pi^{3/2} prod p^{-1/2}); t = s / sqrt(p)
        T = np.array(np.meshgrid(xs, xs, xs, indexing="ij")).reshape(3, -1)
        W = np.prod(np.array(np.meshgrid(ws, ws, ws, indexing="ij")).reshape(3, -1), axis=0) / np.pi ** 1.5
        t = T / np.sqrt(p)[:, None]
        poly = (1 - np.sum(t * t / g[:, None], axis=0)) ** 4
        d2 = np.sum(W * poly)
        n2 = np.sum(W * poly * np.sum(t * t, axis=0))
        worst = max(worst, abs(d2 - den) / abs(den), abs(n2 - num) / abs(num))
    return worst


def probe_su2():
    out = {"closed_form": su2_closed_form_check()}
    out["t_moment_series_vs_gauss_hermite_max_rel"] = float(t_moments_gauss_hermite_check())
    conv = []
    for order, vmax in ((80, 4.0), (110, 4.0), (140, 4.0), (140, 4.6), (170, 4.6)):
        val, _ = su2_quadrature(order, vmax)
        conv.append({"order": order, "vmax": vmax, "x0sq_re": float(val.real), "x0sq_im": float(val.imag)})
    out["quadrature_convergence"] = conv
    best = conv[-1]
    spread = max(abs(r["x0sq_re"] - best["x0sq_re"]) for r in conv[2:])
    out["exact_x0sq"] = {"re": best["x0sq_re"], "im": best["x0sq_im"], "conv_spread_last3_re": spread}
    est, se = su2_raw_contour_mc(1 << 16, 48, 77)
    out["raw_contour_mc"] = {"re": float(est.real), "im": float(est.imag), "se_re": float(se.real), "se_im": float(se.imag),
                             "draws": (1 << 16) * 48,
                             "note": "fully raw 30-dim sampler; low efficiency, end-to-end consistency only"}
    est2, se2 = su2_semiraw_mc(1 << 16, 64, 91)
    out["semiraw_spatial_mc"] = {"re": float(est2.real), "im": float(est2.imag), "se_re": float(se2.real),
                                 "se_im": float(se2.imag), "draws": (1 << 16) * 64,
                                 "note": "raw 27-dim spatial sampling (tests the Wishart reduction), time integrated analytically"}
    audited_ref, audited_spec, audited_se = 0.053836297887434895, 0.05383298053410646, 3.279150114382661e-05
    out["audited"] = {"reference_re": audited_ref, "spectral_importance_re": audited_spec, "spectral_se_re": audited_se,
                      "reference_im": -0.0401134225706902, "spectral_importance_im": -0.040122195426987105,
                      "spectral_se_im": 1.3590555810469806e-05}
    ex = best["x0sq_re"]
    out["comparison"] = {
        "reference_minus_exact": audited_ref - ex,
        "spectral_minus_exact": audited_spec - ex,
        "spectral_minus_exact_in_se": (audited_spec - ex) / audited_se,
        "spectral_im_minus_exact_in_se": (-0.040122195426987105 - best["x0sq_im"]) / 1.3590555810469806e-05,
        "raw_mc_minus_exact_in_se": (est.real - ex) / se.real,
        "semiraw_mc_minus_exact_in_se": (est2.real - ex) / se2.real,
        "semiraw_mc_im_minus_exact_in_se": (est2.imag - best["x0sq_im"]) / se2.imag,
    }
    # HMC arms: is the 2 % point criterion informative given their SE?
    hmc = {"0.16": (0.05225407758769507, 0.011036318571766427), "0.30": (0.05410610046373912, 0.008783507854634416)}
    from scipy.stats import norm
    rows = {}
    for k, (m, s) in hmc.items():
        tol = 0.02 * ex
        rows[k] = {"rel_err": abs(m - ex) / ex, "se_over_mean": s / ex,
                   "prob_unbiased_estimator_lands_within_2pct": float(norm.cdf(tol / s) - norm.cdf(-tol / s))}
    out["hmc_2pct_criterion_power"] = rows
    return out


# ---------------------------------------------------------------- 1c: SU(4) saddle
def spin_matrices(n):
    j = (n - 1) / 2
    m = j - np.arange(n)
    Jp = np.zeros((n, n))
    for k in range(1, n):
        Jp[k - 1, k] = math.sqrt(j * (j + 1) - m[k] * (m[k] + 1))
    Jx = (Jp + Jp.T) / 2
    Jy = (Jp - Jp.T) / 2j
    Jz = np.diag(m)
    return [Jx.astype(complex), Jy, Jz.astype(complex)]


def probe_su4():
    mdl = IKKT(4, RNG)
    J = spin_matrices(4)
    cas = np.trace(J[2] @ J[2]).real
    # radial reduction derived here: S_b(r) = 2*(3*cas) r^2 [mass] + 6*cas*(1-i) r^4 ; for cas = 5 -> 30[r^2 + (1-i) r^4]
    mass_coef = (4 / 2) * 3 * cas
    quart_coef = -(4 / 4) * (1 - 1j) * 6 * (-cas)
    roots = np.roots([2 * quart_coef, mass_coef, -mdl.P / 2])   # d/du [mass u + quart u^2 - (P/2) log u] * u
    Jcoord = np.array([[np.trace(Ji @ Ta).real for Ta in mdl.T] for Ji in J])   # J_i = sum_a x_a T_a, x_a = Tr(J_i T_a)
    rows = []
    for u in roots:
        x = np.zeros((10, mdl.rank), complex)
        x[1:4] = np.sqrt(u) * Jcoord
        X = mdl.mats(x)
        assert np.allclose(X[1:4], np.sqrt(u) * np.array(J), atol=1e-12)
        grad = mdl.boson_grad(x) - mdl.logpf_grad(x)
        ph, la = pfaffian_log(mdl.fermion(x))
        Seff = mdl.boson(x) - (la + 1j * np.angle(ph))
        # Hessian by central differences of the analytic holomorphic gradient
        h = 1e-5
        n = x.size
        H = np.empty((n, n), complex)
        for i in range(n):
            d = np.zeros(n); d[i] = h
            d = d.reshape(x.shape)
            gp = (mdl.boson_grad(x + d) - mdl.logpf_grad(x + d)).ravel()
            gm = (mdl.boson_grad(x - d) - mdl.logpf_grad(x - d)).ravel()
            H[:, i] = (gp - gm) / (2 * h)
        s = np.linalg.svd(H, compute_uv=False)
        rows.append({"u": [float(u.real), float(u.imag)],
                     "full_gradient_rms": float(np.sqrt(np.mean(abs(grad) ** 2))),
                     "gradient_max_component": float(np.max(abs(grad))),
                     "radial_reduction_gradient_rms_if_u_perturbed_1e-3": None,
                     "max_commutator_frobenius": float(max(np.linalg.norm(X[i] @ X[j] - X[j] @ X[i])
                                                       for i in range(10) for j in range(i))),
                     "S_eff_principal": [float(Seff.real), float(Seff.imag)],
                     "hessian_sv_below_1e-7": int(np.sum(s < 1e-7)),
                     "hessian_min_resolved_sv": float(np.min(s[s >= 1e-7])),
                     "hessian_largest_unresolved_sv": float(np.max(s[s < 1e-7])) if np.any(s < 1e-7) else None,
                     "hessian_gap_ratio": float(np.min(s[s >= 1e-7]) / max(np.max(s[s < 1e-7]), 1e-300)),
                     "hessian_asymmetry": float(np.max(abs(H - H.T)))})
        # control: a perturbed radius must NOT be stationary
        xp = x * np.sqrt(1 + 1e-3)
        gp = mdl.boson_grad(xp) - mdl.logpf_grad(xp)
        rows[-1]["radial_reduction_gradient_rms_if_u_perturbed_1e-3"] = float(np.sqrt(np.mean(abs(gp) ** 2)))
    order = np.argsort([r["u"][0] for r in rows])
    rows = [rows[i] for i in order]
    return {"casimir_Tr_Jz2": cas, "bosonic_radial_coefficients": {"r2": mass_coef, "r4": [quart_coef.real, quart_coef.imag]},
            "quadratic": "2(1-i)u^2 + u - 2 = 0", "saddles": rows,
            "delta_re_S_eff_second_minus_first": rows[1]["S_eff_principal"][0] - rows[0]["S_eff_principal"][0],
            "orbit_dimension_derived": 15 + 36 - 15 - 3}


# ---------------------------------------------------------------- 1d: 1D thimble
def S1(u, s):
    return 30 * ((1 - 1j * s) * u * u + u) - 60 * np.log(u)


def dS1(u, s):
    return 30 * (2 * (1 - 1j * s) * u + 1) - 60 / u


def probe_thimble():
    out = {}
    # (i) root tracking along s in [0,1] on the log cover and the imaginary-action gap
    ss = np.linspace(0, 1, 2001)
    up, um = [], []
    for s in ss:
        r = np.roots([2 * (1 - 1j * s), 1, -2])
        if not up:
            r = sorted(r, key=lambda z: z.real)
            um.append(r[0]); up.append(r[1])
        else:
            ia = int(np.argmin(np.abs(r - up[-1])))
            up.append(r[ia]); um.append(r[1 - ia])
    up, um = np.array(up), np.array(um)
    # continuous argument (log cover)
    def cont_log(z):
        ang = np.unwrap(np.angle(z))
        return np.log(abs(z)) + 1j * ang
    Lp, Lm = cont_log(up), cont_log(um)
    if Lm[0].imag < 0:
        Lm = Lm + 2j * np.pi   # start the negative root at arg = +pi; any sheet shift is a multiple of 120 pi in Im S
    Sp = 30 * ((1 - 1j * ss) * up ** 2 + up) - 60 * Lp
    Sm = 30 * ((1 - 1j * ss) * um ** 2 + um) - 60 * Lm
    gap = (Sp - Sm).imag
    # minimum over all sheets k: |gap + 120 pi k|
    gk = np.min(np.abs(gap[:, None] + 120 * np.pi * np.arange(-3, 4)[None, :]), axis=1)
    out["max_abs_root"] = float(max(abs(up).max(), abs(um).max()))
    out["min_over_s_and_sheets_abs_ImS_gap"] = float(gk.min())
    out["ImS_gap_at_s0"] = float(gap[0]); out["ImS_gap_at_s1"] = float(gap[-1])
    out["max_change_of_gap"] = float(abs(gap - gap[0]).max())
    out["audited_bound_change"] = 101.4
    out["u_plus_s1"] = [float(up[-1].real), float(up[-1].imag)]
    out["u_minus_s1"] = [float(um[-1].real), float(um[-1].imag)]

    # (ii) numerical thimble integral at s = 1 vs the original positive half-line
    s = 1.0
    def integrand(u):
        # u^{-1/2} exp(-S) with the principal branch near the positive axis
        return np.exp(-S1(u, s) - 0.5 * np.log(u))
    Sref = S1(up[-1], s)
    scale = np.exp(-Sref.real)
    re = quad(lambda u: (integrand(u) / scale).real, 0, 6, limit=400, epsabs=0, epsrel=1e-12)[0]
    im = quad(lambda u: (integrand(u) / scale).imag, 0, 6, limit=400, epsabs=0, epsrel=1e-12)[0]
    line = re + 1j * im
    # steepest-descent path through u_+ : flow du/dtau = conj(dS) (Re S increases away from the saddle)
    u0 = up[-1]
    d2 = 60 * (1 - 1j * s) + 60 / u0 ** 2
    v = np.exp(-0.5j * np.angle(d2))      # direction where (d2 v^2) is real positive
    branches = []
    for sign in (+1, -1):
        def rhs(tau, z):
            u = z[0] + 1j * z[1]
            g = np.conj(dS1(u, s))
            g = g / abs(g)
            return [g.real, g.imag]
        start = u0 + sign * 1e-4 * v
        def stop_small(tau, z): return np.hypot(z[0], z[1]) - 1e-3
        def stop_big(tau, z): return np.hypot(z[0], z[1]) - 8.0
        stop_small.terminal = True; stop_big.terminal = True
        sol = solve_ivp(rhs, (0, 60), [start.real, start.imag], events=(stop_small, stop_big),
                        max_step=2e-3, rtol=1e-11, atol=1e-13, dense_output=False)
        path = sol.y[0] + 1j * sol.y[1]
        path = np.concatenate([[u0], path])
        branches.append(path)
    # orient: from small |u| end to large |u| end
    b0, b1 = branches
    if abs(b0[-1]) < abs(b1[-1]):
        path = np.concatenate([b0[::-1], b1[1:]])
    else:
        path = np.concatenate([b1[::-1], b0[1:]])
    f = integrand(path) / scale
    thimble = np.sum(0.5 * (f[1:] + f[:-1]) * np.diff(path))
    ImS_on_path = (S1(path, s)).imag
    out["thimble_endpoints_abs"] = [float(abs(path[0])), float(abs(path[-1]))]
    out["thimble_ImS_variation"] = float(np.max(abs(ImS_on_path - Sref.imag)))
    out["line_integral_scaled"] = [float(line.real), float(line.imag)]
    out["thimble_integral_scaled"] = [float(thimble.real), float(thimble.imag)]
    out["line_over_thimble_minus_1"] = float(abs(line / thimble - 1))
    # Same check for the negative saddle: its thimble integral (for scale) and whether it contributes
    out["Re_S_minus_minus_Re_S_plus_s1"] = float((S1(um[-1], s) - S1(up[-1], s)).real)
    return out


def main():
    t0 = time.time()
    res = {"probe": "P1 Gate 5a independent re-derivation", "imports_from_audited_code": 0}
    res["pole_bound"] = probe_pole_bound(); print("pole bound done", time.time() - t0, flush=True)
    res["su2"] = probe_su2(); print("su2 done", time.time() - t0, flush=True)
    res["su4"] = probe_su4(); print("su4 done", time.time() - t0, flush=True)
    res["thimble_1d"] = probe_thimble(); print("thimble done", time.time() - t0, flush=True)
    res["elapsed_s"] = time.time() - t0
    OUT.write_text(json.dumps(res, indent=2, allow_nan=False) + "\n")
    print(json.dumps(res, indent=1)[:6000])


if __name__ == "__main__":
    main()
