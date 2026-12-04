"""Track 17C core: the continuum-transfer, complete-spin capped relaxation.

Kernels, smearing functions, caps, source and contact columns are those of Track 16C
(vendored byte-identically from 0983877 under vendor16c/, see vendor16c/MANIFEST.tsv).
What is new here:

* heavy rows for one mass node and any spin range, on a per-mass momentum rule whose
  Gauss-Legendre panels are uniform in the scattering angle theta = 2 arcsin(p/sqrt(x)),
  so the rule resolves P_J(cos theta) up to the stated spin J_A(x);
* the tail-summable separator subspace V: no cf3/cf5 component, the b3 smearing tied to
  the b2 smearing by Phi_b3 = -p^4 Phi_b2 (this removes every unsmeared reference term
  P_J(z0), and with it every bare contact), and every smearing combination vanishing to a
  stated order at p_min;
* the operator form of each heavy row, a_J = int h(z) d^J(z) dz with d^J = d^J_{00},
  d^J_{44} or d^J_{04}, which gives the exact Parseval identity used for the spin tail
  (see tail.py).

Row layout (16C): b2[0:9] f2[9:18] b3[18:27] mixed[27:36] cf3[36] cf5[37].
Units: heavy threshold M_gap = 1, x = m^2 / M_gap^2, q = p^2 the smeared transfer.
"""
from __future__ import annotations

import sys
from math import pi, sqrt
from pathlib import Path

import numpy as np
from numpy.polynomial import chebyshev as Ch
from numpy.polynomial import polynomial as Pw
from numpy.polynomial.legendre import leggauss

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE / "vendor16c"))
import ircore as ic  # noqa: E402  (vendored 16C kernels, sha256 in vendor16c/MANIFEST.tsv)

LAM = ic.LAM
PMAX = 0.995
NROW_R8 = 38


# --------------------------------------------------------------------------- momentum rules

def theta_of_p(p, x):
    return 2.0 * np.arcsin(np.asarray(p) / sqrt(x))


def p_of_theta(th, x):
    return sqrt(x) * np.sin(np.asarray(th) / 2.0)


def fine_rule(x, jmax, p_min=0.01, p_max=PMAX, per_period=1.0, order=24, base=48):
    """Composite Gauss-Legendre rule on [p_min, p_max] with panels uniform in theta.

    The number of panels is max(base, ceil(nu_max * dtheta / (2 pi) / per_period)), nu_max = jmax + 9/2,
    so each panel spans at most `per_period` oscillation periods of the largest retained spin.
    Returns nodes p and weights for the measure dp."""
    t0, t1 = theta_of_p(p_min, x), theta_of_p(p_max, x)
    nu = jmax + 4.5
    npan = max(base, int(np.ceil(nu * (t1 - t0) / (2 * pi) / per_period)))
    xs, ws = leggauss(order)
    edges = np.linspace(t0, t1, npan + 1)
    mid, half = (edges[:-1] + edges[1:]) / 2, (edges[1:] - edges[:-1]) / 2
    th = (mid[:, None] + half[:, None] * xs).ravel()
    wt = (half[:, None] * ws).ravel()
    p = p_of_theta(th, x)
    dpdth = sqrt(x) * np.cos(th / 2) / 2
    return p, wt * dpdth


class Smear:
    """16C smearing functions T_k(2p/p_max - 1)(p_max - p)^4 times the measure p dp, on a given rule."""

    def __init__(self, p, w, r=8, p_max=PMAX):
        self.p, self.w, self.r = p, w, r
        self.q = p * p
        self.width = r + 1
        self.phi = ic.chebyshev_rows(p, p_max, r) * (p * w)
        self.phi2 = self.phi * self.q


# --------------------------------------------------------------------------- heavy rows

def _jacobi_block_iter(jmax, a, b, z, start):
    """Yield (n, P_n^{(a,b)}(z)) for n = 0..jmax, same recurrence as ircore.jacobi_iter."""
    yield from ic.jacobi_iter(jmax, a, b, z)


def rows_at_mass(x, js, sm, q0, chunk=512):
    """Heavy rows at one mass node for the spins in `js` (sorted list).

    Returns dict with arrays eq (nJ,38), opp (nJ,38), mix (nJ,38) holding the 16C row vectors of
    the equal-helicity, opposite-helicity and mixed parts for every listed J (entries for J < 4 in
    opp/mix are zero). Identical formulas to ircore.heavy_rays (equal_rows, opposite_rows, off)."""
    js = list(js)
    jset = {j: i for i, j in enumerate(js)}
    jmax = max(js)
    w = sm.width
    nrow = 4 * w + 2
    q = sm.q
    z = 1 - 2 * q / x
    z0 = np.array([1 - 2 * q0 / x])
    out = {k: np.zeros((len(js), nrow)) for k in ("eq", "opp", "mix")}
    # kernels
    k_eq_b2 = x / (x - q)
    k_eq_f2 = -1.0 / x + 0 * q
    k_eq_b3 = 1.0 / x ** 2 + 0 * q
    r_eq_b2 = (-(q ** 3) / (x * x * (x - q))) @ sm.phi.T
    r_eq_b3 = (-q / (x * x * (x - q))) @ sm.phi.T
    c = q0 - x
    k_op_b2 = ((x - q) / x) ** 2
    k_op_f2 = 1.0 / x + 0 * q
    k_op_b3 = 1.0 / (x * (x - q))
    r_op_b2 = ((q ** 3) / (x * c * (c - q))) @ sm.phi.T
    r_op_b3 = (q / (x * c * (c - q))) @ sm.phi.T
    k_mix = (2 * x - q) / x ** 3
    PHI_T = sm.phi.T
    PHI2_T = sm.phi2.T
    gens = dict(leg=ic.jacobi_iter(jmax, 0, 0, z), leg0=ic.jacobi_iter(jmax, 0, 0, z0))
    if jmax >= 4:
        gens.update(opp=ic.jacobi_iter(jmax - 4, 0, 8, z), opp0=ic.jacobi_iter(jmax - 4, 0, 8, z0),
                    mix=ic.jacobi_iter(jmax - 4, 4, 4, z))
    buf = {k: [] for k in ("leg", "leg0", "opp", "opp0", "mix", "J")}

    def flush():
        if not buf["J"]:
            return
        idx = np.array([jset[j] for j in buf["J"]])
        L = np.array(buf["leg"])
        L0 = np.array(buf["leg0"])[:, 0]
        eq = out["eq"]
        eq[idx, 0:w] = (L * k_eq_b2) @ PHI_T + L0[:, None] * r_eq_b2[None, :]
        eq[idx, w:2 * w] = (L * k_eq_f2) @ PHI_T
        eq[idx, 2 * w:3 * w] = (L * k_eq_b3) @ PHI_T + L0[:, None] * r_eq_b3[None, :]
        eq[idx, 4 * w] = L0 / x ** 2
        eq[idx, 4 * w + 1] = L0 / x ** 4
        jarr = np.array(buf["J"])
        sel = jarr >= 4
        if sel.any():
            O = np.array([v for v, s in zip(buf["opp"], sel) if s])
            O0 = np.array([v for v, s in zip(buf["opp0"], sel) if s])[:, 0]
            Mx = np.array([v for v, s in zip(buf["mix"], sel) if s])
            ii = idx[sel]
            jj = jarr[sel].astype(float)
            pref = np.sqrt((jj + 1) * (jj + 2) * (jj + 3) * (jj + 4) / ((jj - 3) * (jj - 2) * (jj - 1) * jj))
            op = out["opp"]
            op[ii, 0:w] = (O * k_op_b2) @ PHI_T + O0[:, None] * r_op_b2[None, :]
            op[ii, w:2 * w] = (O * k_op_f2) @ PHI_T
            op[ii, 2 * w:3 * w] = (O * k_op_b3) @ PHI_T + O0[:, None] * r_op_b3[None, :]
            op[ii, 4 * w] = -O0 / (x * c)
            op[ii, 4 * w + 1] = -O0 / (x * c ** 3)
            out["mix"][ii, 3 * w:4 * w] = ((Mx * k_mix) * pref[:, None]) @ PHI2_T
        for k in buf:
            buf[k] = []

    cur = {}
    for j in range(jmax + 1):
        cur["leg"] = next(gens["leg"])[1]
        cur["leg0"] = next(gens["leg0"])[1]
        if j >= 4:
            for key in ("opp", "opp0", "mix"):
                cur[key] = next(gens[key])[1]
        if j in jset:
            buf["J"].append(j)
            buf["leg"].append(cur["leg"])
            buf["leg0"].append(cur["leg0"])
            if j >= 4:
                buf["opp"].append(cur["opp"]); buf["opp0"].append(cur["opp0"]); buf["mix"].append(cur["mix"])
            else:
                buf["opp"].append(None); buf["opp0"].append(None); buf["mix"].append(None)
            if len(buf["J"]) >= chunk:
                flush()
    flush()
    return out


def helicity_states(js):
    """Split spins into (scalar_eq, scalar_opp, block) lists by 16C's Bose/helicity rules."""
    s_eq = [j for j in js if j < 4 and j % 2 == 0]
    s_op = [j for j in js if j >= 4 and j % 2 == 1]
    blk = [j for j in js if j >= 4 and j % 2 == 0]
    return s_eq, s_op, blk


def cap(j, dx, x):
    return ic.cap_value(j, dx, x, 4)


# --------------------------------------------------------------------------- separator subspace V

def _u_of_p(p, p_max=PMAX):
    return 2 * p / p_max - 1


def p4_cheb(p_max=PMAX):
    """(p)^4 written in the T_k(u) basis, u = 2p/p_max - 1, p = p_max (u+1)/2."""
    return Ch.chebpow(np.array([p_max / 2, p_max / 2]), 4)


def vanishing_rows(k_max, order, p_min=0.01, p_max=PMAX):
    """Rows of the linear map c -> (d/du)^m sum_k c_k T_k(u) at u_min, m < order."""
    u0 = _u_of_p(p_min, p_max)
    rows = []
    for m in range(order):
        row = []
        for k in range(k_max + 1):
            ck = np.zeros(k + 1); ck[k] = 1
            row.append(Ch.chebval(u0, Ch.chebder(ck, m)) if m else Ch.chebval(u0, ck))
        rows.append(row)
    return np.array(rows).reshape(order, k_max + 1)


def nullspace(A, tol=1e-12):
    if A.size == 0:
        return np.eye(A.shape[1])
    u, s, vt = np.linalg.svd(A)
    rank = int((s > tol * max(s[0], 1.0)).sum())
    return vt[rank:].T


def separator_basis(order_b2=2, order_f2=2, order_mix=4, p_min=0.01, use_mix=True, r=8):
    """Columns span V(order): y in R^38 with y_cf3 = y_cf5 = 0, Phi_b3 = -p^4 Phi_b2, and each
    family's polynomial part vanishing to the stated order at p_min. Returns (B, labels, parts)
    where parts maps each column to its (b2 coeffs, f2 coeffs, mix coeffs) in the T_k basis."""
    w = r + 1
    p4 = p4_cheb()
    cols, labels = [], []
    # b2 family: degree <= r-4 so that p^4 times it stays within degree r
    kb = r - 4
    Nb = nullspace(vanishing_rows(kb, order_b2, p_min))
    for i in range(Nb.shape[1]):
        c = Nb[:, i]
        y = np.zeros(4 * w + 2)
        y[0:kb + 1] = c
        prod = Ch.chebmul(c, p4)
        y[2 * w:2 * w + len(prod)] = -prod
        cols.append(y); labels.append(f"b2b3_{i}")
    Nf = nullspace(vanishing_rows(r, order_f2, p_min))
    for i in range(Nf.shape[1]):
        y = np.zeros(4 * w + 2); y[w:2 * w] = Nf[:, i]
        cols.append(y); labels.append(f"f2_{i}")
    if use_mix:
        Nm = nullspace(vanishing_rows(r, order_mix, p_min))
        for i in range(Nm.shape[1]):
            y = np.zeros(4 * w + 2); y[3 * w:4 * w] = Nm[:, i]
            cols.append(y); labels.append(f"mix_{i}")
    return np.array(cols).T, labels


# --------------------------------------------------------------------------- operator form (for the tail)

def family_polys(y, r=8, p_max=PMAX):
    """Return power-basis polynomials in p (numpy.polynomial.polynomial coefficient arrays)
    Pi_b2(p), Pi_f2(p), Pi_b3(p), Pi_mix(p) with Pi = sum_k y_k T_k(2p/p_max - 1) (p_max - p)^4."""
    w = r + 1
    # T_k(2p/p_max - 1) in power basis of p
    def fam(c):
        poly_u = Ch.cheb2poly(np.asarray(c, dtype=float))  # in u
        # substitute u = 2p/p_max - 1
        out = np.zeros(1)
        upow = np.array([1.0])
        lin = np.array([-1.0, 2.0 / p_max])
        for a in poly_u:
            out = Pw.polyadd(out, a * upow)
            upow = Pw.polymul(upow, lin)
        return Pw.polymul(out, Pw.polypow(np.array([p_max, -1.0]), 4))
    return dict(b2=fam(y[0:w]), f2=fam(y[w:2 * w]), b3=fam(y[2 * w:3 * w]), mix=fam(y[3 * w:4 * w]))
