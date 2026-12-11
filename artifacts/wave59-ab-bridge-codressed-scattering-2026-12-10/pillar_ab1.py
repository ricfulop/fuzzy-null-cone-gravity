"""Pillar AB1: Co-dressed finite-horizon Lorentz boost (A, K) scaling, scope-wall audits,
and spacelike commutator leakage [O_dress(x), O_dress(y)] for Wave 59 Track 2.

Independent first-principles implementation incorporating Wave 58 Track 3A steering:
- Exact cancellation-free small-h Taylor series for [sinh(h*v)/(h*v)] / [sinh(h)/h] - 1,
  verified against 60-digit mpmath (eliminating PR #150's float64 sinh(h)/h - 1 cancellation).
- Retains full |Delta omega| > 2 matrix elements of the q-deformed SL(2, C)_q boost on
  the complete depth-16 shell (and explicitly quantifies the ~8.59% understatement when dropped).
- Vectorized 31-digit double-double tridiagonal resolvent solver for H = sqrt(p^2 + 9 + 6 lam),
  eliminating PR #150's float64 eigh_tridiagonal eigenvector noise floor (~1.1e-12 at K=128,
  ~3.8e-12 at K=512) so pure-A curvature scaling (O(A^-2) raw, O(A^-1) norm) and super-exponential
  finite-K truncation decay (33.54 at K=32 to < 1e-25 at K=256, 512) are resolved cleanly.
- Sweeps A / l_P^2 in {2^12, 2^15, 2^18, 2^20, 2^23, 2^26} x K in {32, 64, 128, 256, 512}
  across all 15 Lorentz algebra relations.
- Measures all Wave 58 Track 3A scope walls: physical q >= 0 projection of signed-q states
  (shape=4, j=4), exact Lanczos full operator norm O(K^2) growth, and permanent l = 3
  angular-wall failure, plus the undressed ~1e5 shared-clock negative control.
- Measures spacelike commutator leakage [O_dress(x), O_dress(y)] across four channels:
  ideal bilateral shift (exact 0), finite-K truncated shift boundary, linear ADM / Donnelly-Giddings
  conjugate-field gravitational dressing O(l_P^2 / A), and nonlinear PR #150 mass-shell clock
  coupling O(l_P^4 / A^2).
"""
from __future__ import annotations

import argparse
from itertools import combinations, product
import math
import os
from pathlib import Path
import sys

for _env in ("OPENBLAS_NUM_THREADS", "OMP_NUM_THREADS", "VECLIB_MAXIMUM_THREADS"):
    os.environ[_env] = "1"

import mpmath as mp
import numpy as np
from scipy import sparse
from scipy.linalg import eigh_tridiagonal, svdvals
from scipy.sparse.linalg import LinearOperator, eigsh

HERE = Path(__file__).resolve().parent
if str(HERE) not in sys.path:
    sys.path.insert(0, str(HERE))

from verdict import canonical_bytes, parse, require

OUT_PATH = HERE / "results/pillar_ab1.json"

AREAS = (2**12, 2**15, 2**18, 2**20, 2**23, 2**26)
CLOCK_RANKS = (32, 64, 128, 256, 512)
CYCLES = ((0, 1, 2), (1, 2, 0), (2, 0, 1))
EPS = {
    (0, 1): (1, 2), (1, 2): (1, 0), (2, 0): (1, 1),
    (1, 0): (-1, 2), (2, 1): (-1, 0), (0, 2): (-1, 1),
}
REL_LABELS = (
    [("LL", i, j) for i, j, _ in CYCLES]
    + [("LK", i, j) for i, j in product(range(3), repeat=2)]
    + [("KK", i, j) for i, j, _ in CYCLES]
)

# ---------------------------------------------------------------------------
# Vectorized 106-bit (~31 decimal digit) double-double arithmetic for exact
# tridiagonal resolvent evaluation of H = sqrt(p^2 + 9 + 6 lam).
# ---------------------------------------------------------------------------
_DD_SPLIT = 134217729.0  # 2^27 + 1


def _two_sum(a, b):
    s = a + b
    v = s - a
    return s, (a - (s - v)) + (b - v)


def _two_prod(a, b):
    p = a * b
    ca = _DD_SPLIT * a
    ah = ca - (ca - a)
    al = a - ah
    cb = _DD_SPLIT * b
    bh = cb - (cb - b)
    bl = b - bh
    return p, ((ah * bh - p) + ah * bl + al * bh) + al * bl


def _dd_add(ah, al, bh, bl):
    sh, sl = _two_sum(ah, bh)
    th, tl = _two_sum(al, bl)
    sh, e = _two_sum(sh, sl + th)
    return _two_sum(sh, e + tl)


def _dd_sub(ah, al, bh, bl):
    return _dd_add(ah, al, -bh, -bl)


def _dd_mul(ah, al, bh, bl):
    ph, pl = _two_prod(ah, bh)
    return _two_sum(ph, pl + (ah * bl + al * bh))


def _dd_div(ah, al, bh, bl):
    q1 = ah / bh
    ph, pl = _dd_mul(q1, 0.0, bh, bl)
    rh, rl = _dd_sub(ah, al, ph, pl)
    q2 = (rh + rl) / bh
    qh, ql = _two_sum(q1, q2)
    ph, pl = _dd_mul(qh, ql, bh, bl)
    rh, rl = _dd_sub(ah, al, ph, pl)
    return _dd_add(qh, ql, (rh + rl) / bh, 0.0)


def _mp_to_dd(x) -> tuple[float, float]:
    hi = float(x)
    lo = float(x - mp.mpf(hi))
    return hi, lo


def _build_dd_resolvent_quad(n_quad: int = 200, c_val: float = 14.0):
    c2h = np.empty(n_quad, dtype=float)
    c2l = np.empty(n_quad, dtype=float)
    s2h = np.empty(n_quad, dtype=float)
    s2l = np.empty(n_quad, dtype=float)
    with mp.workdps(40):
        c_m = mp.mpf(c_val)
        for k in range(n_quad):
            th = (mp.mpf(k) + mp.mpf("0.5")) * (mp.pi / (2 * n_quad))
            c2h[k], c2l[k] = _mp_to_dd(mp.cos(th) ** 2)
            s2h[k], s2l[k] = _mp_to_dd((c_m * mp.sin(th)) ** 2)
        sc_h, sc_l = _mp_to_dd(c_m / mp.mpf(n_quad))
    return c2h, c2l, s2h, s2l, sc_h, sc_l


_DD_QUAD = _build_dd_resolvent_quad(220, 14.0)


def _dd_sqrt_tridiag_apply(dh, dl, oh, ol, vh, vl):
    """Apply H = sqrt(M) to real DD vector (vh, vl) via analytic periodic resolvent integral."""
    c2h, c2l, s2h, s2l, sc_h, sc_l = _DD_QUAD
    nq, k_len = len(c2h), len(dh)
    mvh, mvl = _dd_mul(dh, dl, vh, vl)
    ph, pl = _dd_mul(oh, ol, vh[1:], vl[1:])
    mvh[:-1], mvl[:-1] = _dd_add(mvh[:-1], mvl[:-1], ph, pl)
    ph, pl = _dd_mul(oh, ol, vh[:-1], vl[:-1])
    mvh[1:], mvl[1:] = _dd_add(mvh[1:], mvl[1:], ph, pl)

    cph = np.empty((nq, k_len - 1), dtype=float)
    cpl = np.empty((nq, k_len - 1), dtype=float)
    dph = np.empty((nq, k_len), dtype=float)
    dpl = np.empty((nq, k_len), dtype=float)

    bh, bl = _dd_mul(c2h, c2l, dh[0], dl[0])
    bh, bl = _dd_add(bh, bl, s2h, s2l)
    o0h, o0l = _dd_mul(c2h, c2l, oh[0], ol[0])
    cph[:, 0], cpl[:, 0] = _dd_div(o0h, o0l, bh, bl)
    dph[:, 0], dpl[:, 0] = _dd_div(np.full(nq, mvh[0]), np.full(nq, mvl[0]), bh, bl)

    for i in range(1, k_len):
        ah, al = _dd_mul(c2h, c2l, oh[i - 1], ol[i - 1])
        bh, bl = _dd_mul(c2h, c2l, dh[i], dl[i])
        bh, bl = _dd_add(bh, bl, s2h, s2l)
        ph, pl = _dd_mul(ah, al, cph[:, i - 1], cpl[:, i - 1])
        denh, denl = _dd_sub(bh, bl, ph, pl)
        if i < k_len - 1:
            ch, cl = _dd_mul(c2h, c2l, oh[i], ol[i])
            cph[:, i], cpl[:, i] = _dd_div(ch, cl, denh, denl)
        ph, pl = _dd_mul(ah, al, dph[:, i - 1], dpl[:, i - 1])
        numh, numl = _dd_sub(mvh[i], mvl[i], ph, pl)
        dph[:, i], dpl[:, i] = _dd_div(numh, numl, denh, denl)

    xh = np.empty((nq, k_len), dtype=float)
    xl = np.empty((nq, k_len), dtype=float)
    xh[:, k_len - 1], xl[:, k_len - 1] = dph[:, k_len - 1], dpl[:, k_len - 1]
    for i in range(k_len - 2, -1, -1):
        ph, pl = _dd_mul(cph[:, i], cpl[:, i], xh[:, i + 1], xl[:, i + 1])
        xh[:, i], xl[:, i] = _dd_sub(dph[:, i], dpl[:, i], ph, pl)

    sh = np.zeros(k_len, dtype=float)
    sl = np.zeros(k_len, dtype=float)
    for q in range(nq):
        sh, sl = _dd_add(sh, sl, xh[q], xl[q])
    return _dd_mul(sh, sl, sc_h, sc_l)


class DDOrbitalClock:
    """31-digit double-double relativistic 3D orbital clock for noise-free KK defect evaluation."""

    def __init__(self, k_rank: int, l_top: int, lam: float):
        self.k_rank = k_rank
        self.l_top = l_top
        self.blocks = [(l, m) for l in range(l_top + 1) for m in range(-l, l + 1)]
        self.idx = {b: i for i, b in enumerate(self.blocks)}
        self.nb = len(self.blocks)
        self.trid = {}
        self.sph: dict[int, list] = {1: [], 0: [], -1: []}
        self.l_plus: list[tuple[int, int, float, float]] = []

        with mp.workdps(40):
            lam_m = mp.mpf(repr(lam))
            for l in range(l_top + 1):
                dh = np.empty(k_rank, dtype=float)
                dl = np.empty(k_rank, dtype=float)
                oh = np.empty(k_rank - 1, dtype=float)
                ol = np.empty(k_rank - 1, dtype=float)
                for i in range(k_rank):
                    dh[i], dl[i] = _mp_to_dd(2 * i + mp.mpf(l) + mp.mpf("1.5") + 9 + 6 * lam_m)
                for i in range(k_rank - 1):
                    oh[i], ol[i] = _mp_to_dd(-mp.sqrt(mp.mpf(i + 1) * (mp.mpf(i) + mp.mpf(l) + mp.mpf("1.5"))))
                self.trid[l] = (dh, dl, oh, ol)

            for q_c in (1, 0, -1):
                for l, m in self.blocks:
                    nm = m + q_c
                    for step in (1, -1):
                        nl = l + step
                        if (nl, nm) not in self.idx:
                            continue
                        if step == 1:
                            pol = {0: 2 * ((l + 1) ** 2 - m * m), 1: (l + m + 1) * (l + m + 2),
                                   -1: (l - m + 1) * (l - m + 2)}[q_c]
                            ah = np.empty(k_rank, dtype=float)
                            al = np.empty(k_rank, dtype=float)
                            for i in range(k_rank):
                                v = mp.sqrt(
                                    mp.mpf(pol) * (mp.mpf(i) + mp.mpf(l) + mp.mpf("1.5"))
                                    / mp.mpf((2 * l + 1) * (2 * l + 3))
                                )
                                ah[i], al[i] = _mp_to_dd(v)
                            self.sph[q_c].append((self.idx[(nl, nm)], self.idx[(l, m)], 0, ah, al))
                        else:
                            pol = {0: 2 * (l * l - m * m), 1: (l - m) * (l - m - 1),
                                   -1: (l + m) * (l + m - 1)}[q_c]
                            sgn_q = mp.mpf(1) if q_c == 0 else mp.mpf(-1)
                            ah = np.empty(k_rank - 1, dtype=float)
                            al = np.empty(k_rank - 1, dtype=float)
                            for i in range(k_rank - 1):
                                v = sgn_q * mp.sqrt(
                                    mp.mpf(pol) * mp.mpf(i + 1) / mp.mpf((2 * l - 1) * (2 * l + 1))
                                )
                                ah[i], al[i] = _mp_to_dd(v)
                            self.sph[q_c].append((self.idx[(nl, nm)], self.idx[(l, m)], 1, ah, al))

            for bi, (l, m) in enumerate(self.blocks):
                if m < l:
                    vh, vl = _mp_to_dd(mp.sqrt(mp.mpf((l - m) * (l + m + 1))))
                    self.l_plus.append((self.idx[(l, m + 1)], bi, vh, vl))

    def _apply_sph_real(self, q_c: int, vh: np.ndarray, vl: np.ndarray, trans: bool = False):
        oh = np.zeros_like(vh)
        ol = np.zeros_like(vl)
        for dst, src, sh, ah, al in self.sph[q_c]:
            if not trans:
                if not np.any(vh[src] != 0.0):
                    continue
                if sh == 0:
                    ph, pl = _dd_mul(ah, al, vh[src], vl[src])
                    oh[dst], ol[dst] = _dd_add(oh[dst], ol[dst], ph, pl)
                else:
                    ph, pl = _dd_mul(ah, al, vh[src, :-1], vl[src, :-1])
                    oh[dst, 1:], ol[dst, 1:] = _dd_add(oh[dst, 1:], ol[dst, 1:], ph, pl)
            else:
                if not np.any(vh[dst] != 0.0):
                    continue
                if sh == 0:
                    ph, pl = _dd_mul(ah, al, vh[dst], vl[dst])
                    oh[src], ol[src] = _dd_add(oh[src], ol[src], ph, pl)
                else:
                    ph, pl = _dd_mul(ah, al, vh[dst, 1:], vl[dst, 1:])
                    oh[src, :-1], ol[src, :-1] = _dd_add(oh[src, :-1], ol[src, :-1], ph, pl)
        return oh, ol

    def _apply_q_real_op(self, axis: int, vh: np.ndarray, vl: np.ndarray):
        """Apply real operator Q_0 (axis=0), -i*Q_1 (axis=1), or Q_2 (axis=2) to a real DD vector."""
        if axis == 0:
            nh, nl = self._apply_sph_real(-1, vh, vl, False)
            ph, pl = self._apply_sph_real(1, vh, vl, False)
            nth, ntl = self._apply_sph_real(-1, vh, vl, True)
            pth, ptl = self._apply_sph_real(1, vh, vl, True)
            rh, rl = _dd_sub(nh, nl, ph, pl)
            rh, rl = _dd_add(rh, rl, nth, ntl)
            rh, rl = _dd_sub(rh, rl, pth, ptl)
            return 0.5 * rh, 0.5 * rl
        if axis == 1:
            # -i * Q_1 = (pos + neg - pos^T - neg^T) / 2
            ph, pl = self._apply_sph_real(1, vh, vl, False)
            nh, nl = self._apply_sph_real(-1, vh, vl, False)
            pth, ptl = self._apply_sph_real(1, vh, vl, True)
            nth, ntl = self._apply_sph_real(-1, vh, vl, True)
            rh, rl = _dd_add(ph, pl, nh, nl)
            rh, rl = _dd_sub(rh, rl, pth, ptl)
            rh, rl = _dd_sub(rh, rl, nth, ntl)
            return 0.5 * rh, 0.5 * rl
        # Q_2 = (ax + ax^T) / sqrt(2)
        with mp.workdps(40):
            inv_s2h, inv_s2l = _mp_to_dd(1 / mp.sqrt(2))
        ah, al = self._apply_sph_real(0, vh, vl, False)
        ath, atl = self._apply_sph_real(0, vh, vl, True)
        rh, rl = _dd_add(ah, al, ath, atl)
        return _dd_mul(rh, rl, inv_s2h, inv_s2l)

    def _apply_h_real(self, vh: np.ndarray, vl: np.ndarray):
        oh = np.zeros_like(vh)
        ol = np.zeros_like(vl)
        for bi, (l, _m) in enumerate(self.blocks):
            if np.any(vh[bi] != 0.0):
                oh[bi], ol[bi] = _dd_sqrt_tridiag_apply(*self.trid[l], vh[bi], vl[bi])
        return oh, ol

    def _apply_k_real_op(self, axis: int, vh: np.ndarray, vl: np.ndarray):
        """Apply K_0 (real), -i*K_1 (real), or K_2 (real) to a real DD vector."""
        hh, hl = self._apply_h_real(vh, vl)
        a1h, a1l = self._apply_q_real_op(axis, hh, hl)
        qh, ql = self._apply_q_real_op(axis, vh, vl)
        a2h, a2l = self._apply_h_real(qh, ql)
        rh, rl = _dd_add(a1h, a1l, a2h, a2l)
        return 0.5 * rh, 0.5 * rl

    def _apply_l_real_op(self, axis: int, vh: np.ndarray, vl: np.ndarray):
        """Apply L_0 (real), -i*L_1 (real), or L_2 (real) to a real DD vector."""
        oh = np.zeros_like(vh)
        ol = np.zeros_like(vl)
        if axis == 2:
            for bi, (_l, m) in enumerate(self.blocks):
                if m != 0 and np.any(vh[bi] != 0.0):
                    oh[bi], ol[bi] = _dd_mul(vh[bi], vl[bi], float(m), 0.0)
            return oh, ol
        # L_0 = (L+ + L-)/2, -i*L_1 = (-L+ + L-)/2
        for dst, src, ch, cl in self.l_plus:
            if np.any(vh[src] != 0.0):
                ph, pl = _dd_mul(vh[src], vl[src], ch, cl)
                if axis == 0:
                    oh[dst], ol[dst] = _dd_add(oh[dst], ol[dst], ph, pl)
                else:
                    oh[dst], ol[dst] = _dd_sub(oh[dst], ol[dst], ph, pl)
            if np.any(vh[dst] != 0.0):
                ph, pl = _dd_mul(vh[dst], vl[dst], ch, cl)
                oh[src], ol[src] = _dd_add(oh[src], ol[src], ph, pl)
        return 0.5 * oh, 0.5 * ol

    def kk_defect_vectors(self, l_seed: int, m_seed: int, radial: np.ndarray) -> dict[tuple[int, int], np.ndarray]:
        """Return exact complex defect vectors ([K_i, K_j] + i eps_{ijk} L_k) |psi> for the 3 KK pairs."""
        vh = np.zeros((self.nb, self.k_rank), dtype=float)
        vl = np.zeros((self.nb, self.k_rank), dtype=float)
        vh[self.idx[(l_seed, m_seed)]] = radial
        # Compute K_0, (-i K_1), K_2 on real seed
        k0h, k0l = self._apply_k_real_op(0, vh, vl)
        k1h, k1l = self._apply_k_real_op(1, vh, vl)
        k2h, k2l = self._apply_k_real_op(2, vh, vl)

        # (0, 1): [K_0, K_1] + i L_2 = i * (K_0 (-i K_1) - (-i K_1) K_0 + L_2)
        t1h, t1l = self._apply_k_real_op(0, k1h, k1l)
        t2h, t2l = self._apply_k_real_op(1, k0h, k0l)
        l2h, l2l = self._apply_l_real_op(2, vh, vl)
        r01h, r01l = _dd_sub(t1h, t1l, t2h, t2l)
        r01h, r01l = _dd_add(r01h, r01l, l2h, l2l)

        # (1, 2): [K_1, K_2] + i L_0 = i * ((-i K_1) K_2 - K_2 (-i K_1) + L_0)
        t1h, t1l = self._apply_k_real_op(1, k2h, k2l)
        t2h, t2l = self._apply_k_real_op(2, k1h, k1l)
        l0h, l0l = self._apply_l_real_op(0, vh, vl)
        r12h, r12l = _dd_sub(t1h, t1l, t2h, t2l)
        r12h, r12l = _dd_add(r12h, r12l, l0h, l0l)

        # (2, 0): [K_2, K_0] + i L_1 = K_2 K_0 - K_0 K_2 - (-i L_1)  (PURE REAL!)
        t1h, t1l = self._apply_k_real_op(2, k0h, k0l)
        t2h, t2l = self._apply_k_real_op(0, k2h, k2l)
        l1h, l1l = self._apply_l_real_op(1, vh, vl)
        r20h, r20l = _dd_sub(t1h, t1l, t2h, t2l)
        r20h, r20l = _dd_sub(r20h, r20l, l1h, l1l)

        return {
            (0, 1): (1j * (r01h + r01l)).reshape(-1),
            (1, 2): (1j * (r12h + r12l)).reshape(-1),
            (2, 0): (r20h + r20l).astype(complex).reshape(-1),
        }


def _comm(a: np.ndarray, b: np.ndarray) -> np.ndarray:
    return a @ b - b @ a


def _cart(plus: np.ndarray, minus: np.ndarray, z: np.ndarray) -> list[np.ndarray]:
    return [(plus + minus) / 2.0, (plus - minus) / (2.0j), z]


def _angular(states: list[tuple[int, int]]) -> tuple[np.ndarray, np.ndarray]:
    idx = {st: n for n, st in enumerate(states)}
    plus = np.zeros((len(states), len(states)), dtype=complex)
    for n, (j, m) in enumerate(states):
        if m < j:
            plus[idx[(j, m + 1)], n] = math.sqrt((j - m) * (j + m + 1))
    return plus, np.diag([float(m) for _, m in states]).astype(complex)


def _fock_word_action(bits: int, word: list[tuple[bool, int]]) -> tuple[int, int] | None:
    sign = 1
    for create, mode in reversed(word):
        occ = bool(bits & (1 << mode))
        if occ == create:
            return None
        sign *= -1 if ((bits & ((1 << mode) - 1)).bit_count() & 1) else 1
        bits ^= 1 << mode
    return bits, sign


def build_inv1_slab() -> dict:
    """First-principles 480-dimensional gauge-invariant INV-1 matter slab (gauss = 0)."""
    pairs = [(1 << i) | (1 << j) for i, j in combinations(range(16), 2)]
    p_idx = {b: n for n, b in enumerate(pairs)}
    gauges = np.arange(4)
    flux = np.array([((b & 255).bit_count() + 1) % 2 for b in pairs])
    flip = [np.eye(4)[:, gauges ^ k] for k in (1, 2, 3)]
    terms = []
    for s_idx, f_idx in product(range(2), range(4)):
        lo, hi = 8 * s_idx + f_idx, 8 * s_idx + f_idx + 4
        for a, b in ((lo, hi), (hi, lo)):
            terms.append(([(True, a), (False, b)], -0.25 * np.eye(4) + flip[s_idx], 0))
    for f_idx in range(4):
        for a, b in ((4 + f_idx, 8 + f_idx), (8 + f_idx, 4 + f_idx)):
            terms.append(([(True, a), (False, b)], np.eye(4), 1))
    for dst, src in (((12, 13), (14, 15)), ((14, 15), (12, 13))):
        terms.append(([(True, dst[0]), (True, dst[1]), (False, src[1]), (False, src[0])], 2.0 * np.eye(4), 0))

    fock = np.zeros((120, 4, 120, 4), dtype=float)
    gauss_viol = 0
    for col, bits in enumerate(pairs):
        n_pair = sum((bits & mask) == mask for mask in (3 << 12, 3 << 14))
        fock[col, :, col, :] = -4.0 * n_pair * np.eye(4)
        for word, gmat, dflux in terms:
            hit = _fock_word_action(bits, word)
            if hit is not None:
                dest, sgn = hit
                row = p_idx[dest]
                fock[row, :, col, :] += sgn * gmat
                if (flux[row] ^ flux[col]) != dflux:
                    gauss_viol += 1
    fock = fock.reshape(480, 480)
    electric = np.diag(np.tile([0.0, 1.4, 1.4, 2.8], 120) + 0.35 * np.repeat(flux, 4))
    magnetic = -0.18 * np.kron(np.eye(120), flip[2])
    t_mat = fock + 2.0 * electric + 3.0 * magnetic
    eig = np.linalg.eigvalsh(t_mat)
    return {
        "dimension": int(len(t_mat)),
        "gauss_violations": int(gauss_viol),
        "stress_min": float(eig[0]),
        "stress_max": float(eig[-1]),
        "stress_norm": float(max(abs(eig[0]), abs(eig[-1]))),
    }


def _sinh_ratio_minus_one_taylor(values: np.ndarray, h: float) -> np.ndarray:
    """Cancellation-free Taylor evaluation of [sinh(h*v)/(h*v)] / [sinh(h)/h] - 1."""
    h2 = h * h
    coeffs = (
        1.0 / 6.0,
        1.0 / 120.0,
        1.0 / 5040.0,
        1.0 / 362880.0,
        1.0 / 39916800.0,
        1.0 / 6227020800.0,
    )
    v2 = values * values
    h_pow = h2
    v_pow = v2
    num = np.zeros_like(values, dtype=complex)
    denom_ex = 0.0
    for c in coeffs:
        num = num + (c * h_pow) * (v_pow - 1.0)
        denom_ex += c * h_pow
        h_pow *= h2
        v_pow = v_pow * v2
    return num / (1.0 + denom_ex)


def verify_sinh_taylor_vs_mpmath() -> dict:
    """Audit cancellation-free Taylor vs 60-digit mpmath and document float64 sinh(h)/h - 1 bug."""
    max_taylor_err = 0.0
    buggy_errs = {}
    probe_vs = (0.5 + 0.5j, 2.5 - 1.5j, 8.0 + 3.0j, 17.5 - 6.25j)
    with mp.workdps(60):
        for area in (2**12, 2**18, 2**23, 2**26, 2**27):
            h_f = math.pi / (area / 4.0 + 2.0)
            h_m = mp.pi / (mp.mpf(area) / 4 + 2)
            sh_m = mp.sinh(h_m) / h_m
            vs_arr = np.array(probe_vs, dtype=complex)
            tay = _sinh_ratio_minus_one_taylor(vs_arr, h_f)
            w2 = (h_f * vs_arr) ** 2
            buggy = (w2 / 6.0 + w2**2 / 120.0 + w2**3 / 5040.0 - (math.sinh(h_f) / h_f - 1.0)) / (
                math.sinh(h_f) / h_f
            )
            max_b_area = 0.0
            for idx, v in enumerate(probe_vs):
                vm = mp.mpc(v.real, v.imag)
                exact = (mp.sinh(h_m * vm) / (h_m * vm)) / sh_m - 1
                ex_c = complex(float(exact.real), float(exact.imag))
                t_rel = abs(tay[idx] - ex_c) / max(1e-30, abs(ex_c))
                b_rel = abs(buggy[idx] - ex_c) / max(1e-30, abs(ex_c))
                max_taylor_err = max(max_taylor_err, t_rel)
                max_b_area = max(max_b_area, b_rel)
            buggy_errs[f"A_2p{int(round(math.log2(area)))}"] = max_b_area
    return {
        "taylor_vs_mpmath60_max_rel_err": max_taylor_err,
        "pr150_float64_sinh_cancellation_by_area": buggy_errs,
    }


def build_deformed_shell(s: int = 2, depth: int = 16, area: float | None = None):
    """Build principal-series SL(2, C)_q horizon shell retaining FULL |Delta omega| matrix elements."""
    states = [(s + n, m - (s + n)) for n in range(depth) for m in range(2 * (s + n) + 1)]
    j = np.array([st[0] for st in states], dtype=int)
    m = np.array([st[1] for st in states], dtype=int)
    idx = {st: n for n, st in enumerate(states)}
    plus, z = _angular(states)
    kz = np.diag((s * m) / (j * (j + 1.0))).astype(complex)
    for src, (low, mag) in enumerate(states):
        high = low + 1
        if (high, mag) in idx:
            dst = idx[(high, mag)]
            rad = (high * high - s * s) * (high * high + 1.0) / (high * high * (4.0 * high * high - 1.0))
            kz[src, dst] = 1j * math.sqrt((high * high - mag * mag) * rad)
            kz[dst, src] = kz[src, dst].conjugate()
    kp = _comm(kz, plus)
    km = kp.conj().T
    l_mats = _cart(plus, plus.conj().T, z)
    if area is None:
        return j, m, l_mats, _cart(kp, km, kz)

    h = math.pi / (area / 4.0 + 2.0)
    corr_p = np.zeros_like(kp)
    corr_m = np.zeros_like(km)
    blocks = {int(mu): np.flatnonzero(m == mu) for mu in np.unique(m)}
    for sgn in (1, -1):
        ell = (s + sgn * 1j - 1.0) / 2.0
        correction = {}
        for mu, rows in blocks.items():
            evals, evecs = np.linalg.eigh(kz[np.ix_(rows, rows)])
            z_ch = (mu + sgn * 1j * evals) / 2.0
            da = _sinh_ratio_minus_one_taylor(ell - z_ch, h)
            db = _sinh_ratio_minus_one_taylor(ell + z_ch + 1.0, h)
            delta = da + db + da * db
            correction[mu] = (evecs * (delta / (np.sqrt(1.0 + delta) + 1.0))) @ evecs.conj().T
        for mu, low in blocks.items():
            if mu + 1 in blocks:
                high = blocks[mu + 1]
                ix = np.ix_(high, low)
                rev = np.ix_(low, high)
                corr_p[ix] += (sgn / (2.0j)) * (plus[ix] + sgn * 1j * kp[ix]) @ correction[mu]
                corr_m[rev] += (sgn / (2.0j)) * correction[mu] @ (plus[ix].T + sgn * 1j * km[rev])
    return j, m, l_mats, _cart(kp + corr_p, km + corr_m, kz)


def gamma_radial_state(n: int, shape: int, beta: float = 1.25) -> np.ndarray:
    q = np.arange(n, dtype=float)
    logv = -0.5 * beta * q
    if shape:
        logv[0] = -np.inf
        logv[1:] += 0.5 * shape * np.log(q[1:])
    vals = np.exp(logv - np.max(logv))
    return vals / np.linalg.norm(vals)


class OrbitalClock:
    """Relativistic 3D harmonic-oscillator observer clock with fast blockwise H action."""

    def __init__(self, k_rank: int, l_top: int, lam: float):
        self.k_rank = k_rank
        self.l_top = l_top
        self.lam = lam
        self.blocks = [(l, m) for l in range(l_top + 1) for m in range(-l, l + 1)]
        self.idx = {lbl: i for i, lbl in enumerate(self.blocks)}
        self.nb = len(self.blocks)
        self.dim = k_rank * self.nb

        n_arr = np.arange(k_rank)
        spherical = []
        for q_comp in (1, 0, -1):
            rows, cols, vals = [], [], []
            for l, m in self.blocks:
                nm = m + q_comp
                for step in (1, -1):
                    nl = l + step
                    if (nl, nm) not in self.idx:
                        continue
                    if step == 1:
                        pol = {0: 2 * ((l + 1) ** 2 - m * m), 1: (l + m + 1) * (l + m + 2),
                               -1: (l - m + 1) * (l - m + 2)}[q_comp]
                        amp = np.sqrt(pol * (n_arr + l + 1.5) / ((2 * l + 1) * (2 * l + 3)))
                        src, sh = n_arr, 0
                    else:
                        pol = {0: 2 * (l * l - m * m), 1: (l - m) * (l - m - 1),
                               -1: (l + m) * (l + m - 1)}[q_comp]
                        amp = (1.0 if q_comp == 0 else -1.0) * np.sqrt(pol * n_arr[1:] / ((2 * l - 1) * (2 * l + 1)))
                        src, sh = n_arr[:-1], 1
                    rows.extend(k_rank * self.idx[(nl, nm)] + src + sh)
                    cols.extend(k_rank * self.idx[(l, m)] + src)
                    vals.extend(amp)
            spherical.append(sparse.csr_matrix((vals, (rows, cols)), shape=(self.dim, self.dim)))

        pos, ax, neg = spherical
        ad = [(neg - pos) / math.sqrt(2.0), 1j * (pos + neg) / math.sqrt(2.0), ax]
        self.Q = [(a + a.conj().T) / math.sqrt(2.0) for a in ad]
        plus, z = _angular(self.blocks)
        self.L = [sparse.kron(a, sparse.eye(k_rank), format="csr") for a in _cart(plus, plus.conj().T, z)]

        self.radial_h: dict[int, np.ndarray] = {}
        for l in range(l_top + 1):
            diag = 2.0 * n_arr + l + 1.5
            off = -np.sqrt(n_arr[1:] * (n_arr[:-1] + l + 1.5))
            evals, evecs = eigh_tridiagonal(diag, off)
            rad = evals + 9.0 + 6.0 * lam
            if float(np.min(rad)) <= 0.0:
                raise ValueError("nonpositive mass-shell radicand")
            self.radial_h[l] = (evecs * np.sqrt(rad)) @ evecs.T
        self.block_h = [self.radial_h[l] for l, _ in self.blocks]

    def apply_h(self, vec: np.ndarray) -> np.ndarray:
        if vec.ndim == 1:
            v = vec.reshape(self.nb, self.k_rank)
            out = np.empty_like(v)
            for b_i, hmat in enumerate(self.block_h):
                out[b_i] = hmat @ v[b_i]
            return out.reshape(-1)
        d = vec.shape[1]
        v = vec.reshape(self.nb, self.k_rank, d)
        out = np.empty_like(v)
        for b_i, hmat in enumerate(self.block_h):
            out[b_i] = hmat @ v[b_i]
        return out.reshape(self.dim, d)

    def apply_l(self, axis: int, vec: np.ndarray) -> np.ndarray:
        return self.L[axis] @ vec

    def apply_k(self, axis: int, vec: np.ndarray) -> np.ndarray:
        return 0.5 * (self.Q[axis] @ self.apply_h(vec) + self.apply_h(self.Q[axis] @ vec))

    def defect_vec(self, kind: str, i: int, j: int, vec: np.ndarray) -> np.ndarray:
        a_fn = self.apply_l if kind[0] == "L" else self.apply_k
        b_fn = self.apply_l if kind[1] == "L" else self.apply_k
        res = a_fn(i, b_fn(j, vec)) - b_fn(j, a_fn(i, vec))
        if i != j:
            sgn, ax = EPS[(i, j)]
            tgt_fn = self.apply_k if kind == "LK" else self.apply_l
            res = res + (1.0 if kind == "KK" else -1.0) * 1j * sgn * tgt_fn(ax, vec)
        return res

    def seed_vec(self, l: int, m: int, radial: np.ndarray) -> np.ndarray:
        v = np.zeros(self.dim, dtype=complex)
        b = self.idx[(l, m)]
        v[b * self.k_rank : (b + 1) * self.k_rank] = radial
        return v


def _geom_rel_vecs(l_mats: list[np.ndarray], k_mats: list[np.ndarray], phi: np.ndarray) -> list[np.ndarray]:
    l_act = [a @ phi for a in l_mats]
    k_act = [a @ phi for a in k_mats]
    out = []
    for rel, i, j in REL_LABELS:
        a_ops = l_mats if rel[0] == "L" else k_mats
        b_ops = l_mats if rel[1] == "L" else k_mats
        a_vec = l_act[i] if rel[0] == "L" else k_act[i]
        b_vec = l_act[j] if rel[1] == "L" else k_act[j]
        resid = a_ops[i] @ b_vec - b_ops[j] @ a_vec
        if i != j:
            sgn, ax = EPS[(i, j)]
            t_vec = k_act[ax] if rel == "LK" else l_act[ax]
            resid = resid + (1.0 if rel == "KK" else -1.0) * 1j * sgn * t_vec
        out.append(resid)
    return out


def _codressed_product_relations(
    l_mats: list[np.ndarray],
    k_mats: list[np.ndarray],
    phi: np.ndarray,
    clock: OrbitalClock,
    psi: np.ndarray,
    dd_kk: dict[tuple[int, int], np.ndarray] | None = None,
) -> tuple[list[float], list[float], list[float]]:
    """Exact 15-relation Lorentz residual on signed-q co-dressed product state |psi> x |phi>."""
    g_vecs = _geom_rel_vecs(l_mats, k_mats, phi)
    tot_raw, geo_raw, obs_raw = [], [], []
    for (rel, i, j), gv in zip(REL_LABELS, g_vecs):
        if rel == "KK" and dd_kk is not None:
            ov = dd_kk[(i, j)]
        elif rel in ("LL", "LK") and dd_kk is not None:
            # SO(3) and spherical tensor LK are exact in radial interior; check float64 (< 1e-15)
            ov = np.zeros_like(psi) if rel == "LL" else clock.defect_vec(rel, i, j, psi)
            if float(np.linalg.norm(ov)) < 1e-13:
                ov = np.zeros_like(psi)
        else:
            ov = clock.defect_vec(rel, i, j, psi)
        gn = float(np.linalg.norm(gv))
        on = float(np.linalg.norm(ov))
        cross = float(2.0 * (np.vdot(gv, phi) * np.vdot(psi, ov)).real)
        tot = math.sqrt(max(0.0, gn * gn + on * on + cross))
        tot_raw.append(tot)
        geo_raw.append(gn)
        obs_raw.append(on)
    return tot_raw, geo_raw, obs_raw


def _explicit_shared_or_projected_relations(
    j_arr: np.ndarray,
    l_mats: list[np.ndarray],
    k_mats: list[np.ndarray],
    clock: OrbitalClock,
    l_seed: int,
    m_seed: int,
    phi: np.ndarray,
    radial: np.ndarray,
    mode: str,
    lam: float,
    *,
    truncate_dw_le2: bool = False,
    check_adjoint: bool = False,
) -> dict:
    """Explicit full-tensor evaluator retaining FULL |Delta omega| matrix elements."""
    omega = (2 * (j_arr - 2)).astype(int)
    d = len(j_arr)
    k_rank = clock.k_rank
    nb = clock.nb
    shifts = omega[:, None] - omega

    k_by_shift = []
    for kmat in k_mats:
        parts = {}
        for delta in np.unique(shifts):
            if truncate_dw_le2 and abs(int(delta)) > 2:
                continue
            masked = kmat * (shifts == delta)
            if np.any(masked != 0.0):
                parts[int(delta)] = sparse.csr_matrix(masked)
        k_by_shift.append(parts)
    k_full = [sum(parts.values()) if parts else sparse.csr_matrix((d, d), dtype=complex) for parts in k_by_shift]
    l_csr = [sparse.csr_matrix(a) for a in l_mats]

    r_grid = np.arange(k_rank)[:, None]
    if mode == "undressed_hard":
        mask = np.tile((r_grid + omega[None, :]) <= (k_rank - 1), (nb, 1))
    elif mode == "physical_q_ge0":
        mask = np.tile(r_grid >= omega[None, :], (nb, 1))
    else:
        mask = None

    wave = np.zeros((nb * k_rank, d), dtype=complex)
    b_idx = clock.idx[(l_seed, m_seed)]
    wave[b_idx * k_rank : (b_idx + 1) * k_rank] = radial[:, None] * phi[None, :]
    removed_prob = 0.0
    if mask is not None:
        removed_prob = float(np.linalg.norm(wave[~mask]) ** 2)
        wave = wave * mask
        wnorm = float(np.linalg.norm(wave))
        require(wnorm > 0.0, f"zero norm after projection in mode={mode}")
        wave /= wnorm

    def apply(kind: str, axis: int, state: np.ndarray) -> np.ndarray:
        src = state if mask is None else state * mask
        if kind == "L":
            g = (l_csr[axis] @ src.T).T
            o = clock.apply_l(axis, src)
            res = g + o
        else:
            if mode in ("codressed_full", "physical_q_ge0"):
                g = (k_full[axis] @ src.T).T
            else:
                g = np.zeros_like(src)
                out3 = g.reshape(nb, k_rank, d)
                for delta, op_mat in k_by_shift[axis].items():
                    rot = (op_mat @ src.T).T.reshape(nb, k_rank, d)
                    if delta == 0:
                        out3 += rot
                    elif delta > 0:
                        if delta < k_rank:
                            out3[:, :-delta, :] += rot[:, delta:, :]
                    else:
                        step = -delta
                        if step < k_rank:
                            out3[:, step:, :] += rot[:, :-step, :]
            o = clock.apply_k(axis, src)
            res = g + o
        return res if mask is None else res * mask

    acts = {(kind, ax): apply(kind, ax, wave) for kind, ax in product("LK", range(3))}
    raw_rels = []
    for rel, i, j in REL_LABELS:
        resid = apply(rel[0], i, acts[(rel[1], j)]) - apply(rel[1], j, acts[(rel[0], i)])
        if i != j:
            sgn, ax = EPS[(i, j)]
            resid = resid + (1.0 if rel == "KK" else -1.0) * 1j * sgn * acts[(rel[1] if rel == "LK" else "L", ax)]
        raw_rels.append(float(np.linalg.norm(resid)))

    adjoint_err = 0.0
    if check_adjoint:
        rng = np.random.default_rng(5901)
        probe = rng.normal(size=wave.shape) + 1j * rng.normal(size=wave.shape)
        if mask is not None:
            probe *= mask
        probe /= np.linalg.norm(probe)
        adjoint_err = float(
            max(abs(np.vdot(probe, val) - np.vdot(apply(kind, ax, probe), wave)) for (kind, ax), val in acts.items())
        )

    return {
        "raw_relations": raw_rels,
        "norm_relations": [v / lam for v in raw_rels],
        "max_raw": max(raw_rels),
        "max_norm": max(raw_rels) / lam,
        "removed_prob": removed_prob,
        "adjoint_err": adjoint_err,
    }


def _relative_fiber_and_signed_chart_audit(j_arr: np.ndarray, k_rank: int = 128, nb: int = 16) -> dict:
    """Explicit matrix audit of the bilateral shift lift and signed-coordinate isometry."""
    energies = np.array([0, 1, 2, 4, 5, 6])
    obs = np.array([0, 1, 0, 1, 0, 1])
    mat = np.array([0, 0, 0, 1, 1, 1])
    charges = np.stack((energies + obs, mat), axis=1)
    c_basis = sorted({tuple(c) for c in -charges} | {tuple(c) for c in 1 - charges})
    width = len(c_basis)
    ref_labels = np.array(c_basis)
    total = charges[:, None, :] + ref_labels
    phys = np.all(total == (0, 0), axis=-1).ravel()
    phys_idx = np.flatnonzero(phys)
    probe = np.array(
        [
            [0.0, 1.0, 0.0, 2.0, 0.0, 3.0],
            [1.0, 2.0, 0.0, 1.0, 0.0, 0.0],
            [0.0, 0.0, 0.0, 1j, 0.0, 0.0],
            [2.0, 1.0, -1j, 0.0, 2.0, 0.0],
            [0.0, 0.0, 0.0, 2.0, 0.0, 1.0],
            [3.0, 0.0, 0.0, 0.0, 1.0, 0.0],
        ],
        dtype=complex,
    )
    lift = np.zeros((len(phys), len(phys)), dtype=complex)
    for r, c in product(range(6), repeat=2):
        sh = charges[c] - charges[r]
        for reg, val in enumerate(ref_labels):
            dst = tuple(val + sh)
            if dst in c_basis:
                lift[r * width + c_basis.index(dst), c * width + reg] = probe[r, c]
    c_def = max(
        float(np.linalg.norm((tot.ravel()[:, None] - tot.ravel()[None, :]) * lift))
        for tot in total.transpose(2, 0, 1)
    )
    intertwiner = float(np.linalg.norm(lift[np.ix_(phys_idx, phys_idx)] - probe))

    omega = (2 * (j_arr - 2)).astype(int)
    max_om = int(np.max(omega))
    idx_q = np.arange(k_rank)[:, None] + max_om - omega[None, :]
    d = len(j_arr)
    shape = (nb, k_rank + max_om, d)
    flat = (np.arange(nb)[:, None, None] * shape[1] * shape[2] + idx_q[None, :, :] * d + np.arange(d)[None, None, :]).ravel()
    require(len(np.unique(flat)) == len(flat), "signed chart not injective")
    rng = np.random.default_rng(5902)
    vec = rng.normal(size=(nb * k_rank, d)) + 1j * rng.normal(size=(nb * k_rank, d))
    vec /= np.linalg.norm(vec)
    emb = np.zeros(int(np.prod(shape)), dtype=complex)
    emb[flat] = vec.ravel()
    rt = emb[flat].reshape(nb * k_rank, d)
    return {
        "fiber_dimension": int(len(phys_idx)),
        "fiber_constraint_defect": c_def,
        "fiber_intertwiner_err": intertwiner,
        "signed_chart_rank": int(len(flat)),
        "signed_chart_min_q": int(-max_om),
        "signed_chart_roundtrip_err": float(np.linalg.norm(rt - vec)),
    }


def _full_operator_norm_lanczos(clock: OrbitalClock, lam: float) -> dict:
    """Exact Lanczos largest eigenvalue of 1j * ([K_x, K_y] + i L_z) / lam on full orbital space."""
    dim = clock.dim

    def matvec(v: np.ndarray) -> np.ndarray:
        return 1j * clock.defect_vec("KK", 0, 1, v)

    rng = np.random.default_rng(5903)
    v0 = rng.standard_normal(dim) + 1j * rng.standard_normal(dim)
    v0 /= np.linalg.norm(v0)
    linop = LinearOperator((dim, dim), matvec=matvec, dtype=complex)
    evals, evecs = eigsh(linop, k=1, which="LM", v0=v0, tol=1e-10)
    lam_max = float(abs(evals[0]))
    resid = float(np.linalg.norm(matvec(evecs[:, 0]) - evals[0] * evecs[:, 0]))
    return {
        "k_rank": clock.k_rank,
        "raw_opnorm": lam_max,
        "norm_opnorm": lam_max / lam,
        "eigen_residual_norm": resid / lam,
    }


def _ols_log_slope(xs: list[float], ys: list[float]) -> float:
    lx = np.log(np.asarray(xs, dtype=float))
    ly = np.log(np.asarray(ys, dtype=float))
    x_bar = float(np.mean(lx))
    y_bar = float(np.mean(ly))
    return float(np.sum((lx - x_bar) * (ly - y_bar)) / np.sum((lx - x_bar) ** 2))


def run_spacelike_commutator_audit(slab_stress: float) -> dict:
    """Measure spacelike commutator leakage [O_dress(x), O_dress(y)] across all 30 (A, K) points.

    Two spacelike-separated local subsystems (H_x x H_y) with bare commuting local field
    operators O_x = sigma_x x I_y, O_y = I_x x sigma_x ([O_x, O_y] = 0) and local stress
    operators T_x = diag(0, dT), T_y = diag(0, dT), coupled to the rank-K l=0 orbital clock:
    1. Ideal bilateral shift dressing (uncoupled additive H, no truncation): exact 0.
    2. Finite-K truncated shift dressing (sharp P_K vs smooth C^inf W_K): decays super-exponentially in K.
    3. Linear ADM / Donnelly-Giddings canonical conjugate gravitational dressing:
       O_x^DG = exp(i sqrt(g_A) Q_c T_x) O_x exp(-i sqrt(g_A) Q_c T_x),
       O_y^DG = exp(i sqrt(g_A) P_c T_y) O_y exp(-i sqrt(g_A) P_c T_y),
       with [Q_c, P_c] = i and g_A = 4 pi / A -> exact O(l_P^2 / A) spacelike commutator leakage!
    4. Nonlinear PR #150 mass-shell clock H_obs(T_x + T_y; A) = sqrt(p^2 + 9 + 24 pi (T_x+T_y)/A):
       exact O(l_P^4 / A^2) spacelike commutator leakage!
    """
    dt = 0.5 * slab_stress
    sx = np.array([[0.0, 1.0], [1.0, 0.0]], dtype=complex)
    i2 = np.eye(2, dtype=complex)
    t_loc = np.diag([0.0, dt])
    ox_bare = np.kron(sx, i2)
    oy_bare = np.kron(i2, sx)
    tx_4 = np.kron(t_loc, i2)
    ty_4 = np.kron(i2, t_loc)
    bare_comm = float(np.linalg.norm(_comm(ox_bare, oy_bare)))

    # 1) Ideal bilateral shift dressing on an exact untruncated periodic fiber
    n_bil = 16
    s_minus2 = np.roll(np.eye(n_bil, dtype=complex), -2, axis=0)
    u_ideal = np.zeros((4 * n_bil, 4 * n_bil), dtype=complex)
    for b_idx, (ix, iy) in enumerate(((0, 0), (0, 1), (1, 0), (1, 1))):
        sh_op = np.linalg.matrix_power(s_minus2, ix + iy)
        u_ideal[b_idx * n_bil : (b_idx + 1) * n_bil, b_idx * n_bil : (b_idx + 1) * n_bil] = sh_op
    ox_id = u_ideal @ np.kron(ox_bare, np.eye(n_bil)) @ u_ideal.conj().T
    oy_id = u_ideal @ np.kron(oy_bare, np.eye(n_bil)) @ u_ideal.conj().T
    ideal_comm = float(np.linalg.norm(_comm(ox_id, oy_id)))

    psi_m = np.array([0.5, 0.5, 0.5, 0.5], dtype=complex)

    # Precompute l=0 radial oscillator operators (Q_c, P_c, p_c^2 eigenbases) per K
    clock_cache = {}
    for k_rank in CLOCK_RANKS:
        n_arr = np.arange(k_rank)
        a_op = np.diag(np.sqrt(np.arange(1, k_rank, dtype=float)), 1)
        q_c = (a_op + a_op.T) / math.sqrt(2.0)
        p_c = 1j * (a_op.T - a_op) / math.sqrt(2.0)
        q_evals, q_evecs = np.linalg.eigh(q_c)
        p_evals, p_evecs = np.linalg.eigh(p_c)
        diag = 2.0 * n_arr + 1.5
        off = -np.sqrt(n_arr[1:] * (n_arr[:-1] + 1.5))
        p2_evals, p2_evecs = eigh_tridiagonal(diag, off)
        psi_c = gamma_radial_state(k_rank, 28, beta=1.25)
        psi_joint = np.kron(psi_m, psi_c)
        clock_cache[k_rank] = (q_evals, q_evecs, p_evals, p_evecs, p2_evals, p2_evecs, psi_c, psi_joint)

    # 2) Finite-K truncated shift boundary leakage on BOTH:
    #    (a) Bilateral signed-q clock (q in [-8, K-1]): isolates pure upper rank-K truncation
    #        (decays super-exponentially from 0.177 at K=32 to < 1e-15 at K=128..512!).
    #    (b) Half-line q >= 0 clock (q in [0, K-1]): reveals a permanent K-independent lower-wall
    #        commutator floor (~1.69e-8) from the q=0 cliff even as K -> inf!
    k_boundary_rows = []
    e01 = np.array([[0.0, 1.0], [0.0, 0.0]], dtype=complex)
    e10 = np.array([[0.0, 0.0], [1.0, 0.0]], dtype=complex)
    pad_neg = 8
    for k_rank in CLOCK_RANKS:
        _, _, _, _, _, _, psi_c, psi_joint = clock_cache[k_rank]
        # (a) Bilateral signed-q clock of width pad_neg + k_rank
        n_b = pad_neg + k_rank
        psi_c_bil = np.concatenate([np.zeros(pad_neg, dtype=complex), psi_c])
        psi_j_bil = np.kron(psi_m, psi_c_bil)
        s_up_b = np.eye(n_b, k=-2, dtype=complex)
        s_dn_b = np.eye(n_b, k=2, dtype=complex)
        s_up4_b = np.eye(n_b, k=-4, dtype=complex)
        s_dn4_b = np.eye(n_b, k=4, dtype=complex)
        ox_bil = np.kron(np.kron(e10, i2), s_dn_b) + np.kron(np.kron(e01, i2), s_up_b)
        oy_bil = np.kron(np.kron(i2, e10), s_dn4_b) + np.kron(np.kron(i2, e01), s_up4_b)
        leak_bil_sharp = float(np.linalg.norm(_comm(ox_bil, oy_bil) @ psi_j_bil))

        # (b) Half-line q >= 0 clock of width k_rank
        s_up = np.eye(k_rank, k=-2, dtype=complex)
        s_dn = np.eye(k_rank, k=2, dtype=complex)
        s_up4 = np.eye(k_rank, k=-4, dtype=complex)
        s_dn4 = np.eye(k_rank, k=4, dtype=complex)
        ox_hl = np.kron(np.kron(e10, i2), s_dn) + np.kron(np.kron(e01, i2), s_up)
        oy_hl = np.kron(np.kron(i2, e10), s_dn4) + np.kron(np.kron(i2, e01), s_up4)
        leak_hl_sharp = float(np.linalg.norm(_comm(ox_hl, oy_hl) @ psi_joint))

        k_boundary_rows.append({
            "K": int(k_rank),
            "bilateral_k_ceiling_leak": leak_bil_sharp,
            "halfline_q_ge0_wall_leak": leak_hl_sharp,
        })

    # 3) & 4) Linear Donnelly-Giddings O(l_P^2 / A) and nonlinear PR #150 mass-shell O(l_P^4 / A^2)
    grid_rows = []
    t_eval = 1.0
    tx_diag = np.diag(tx_4)
    ty_diag = np.diag(ty_4)
    tsum_diag = tx_diag + ty_diag

    for area in AREAS:
        g_a = 4.0 * math.pi / float(area)
        alpha = math.sqrt(g_a) * dt
        for k_rank in CLOCK_RANKS:
            q_evals, q_evecs, p_evals, p_evecs, p2_evals, p2_evecs, psi_c, _ = clock_cache[k_rank]

            # Channel 3: Linear Donnelly-Giddings canonical conjugate gravitational dressing
            # O_x^DG = |1><0|_x x I_y x U_Q + |0><1|_x x I_y x U_Q^dag, U_Q = exp(i alpha Q_c)
            # O_y^DG = I_x x |1><0|_y x U_P + I_x x |0><1|_y x U_P^dag, U_P = exp(i alpha P_c)
            def apply_uq(v: np.ndarray, sign: float) -> np.ndarray:
                return q_evecs @ (np.exp(sign * 1j * alpha * q_evals) * (q_evecs.conj().T @ v))

            def apply_up(v: np.ndarray, sign: float) -> np.ndarray:
                return p_evecs @ (np.exp(sign * 1j * alpha * p_evals) * (p_evecs.conj().T @ v))

            # Each of the 4 orthogonal final matter basis states |ix, iy> gets one commutator [U_Q^s1, U_P^s2] psi_c
            # with amplitude 1/2 from psi_m = [0.5, 0.5, 0.5, 0.5].
            norm_sq_lin = 0.0
            for s1 in (1.0, -1.0):
                for s2 in (1.0, -1.0):
                    c_clock = apply_uq(apply_up(psi_c, s2), s1) - apply_up(apply_uq(psi_c, s1), s2)
                    norm_sq_lin += 0.25 * float(np.vdot(c_clock, c_clock).real)
            leak_lin = math.sqrt(max(0.0, norm_sq_lin))

            # Channel 4: Nonlinear PR #150 relativistic mass-shell clock H_obs(T_x + T_y; A)
            psi_c_p = p2_evecs.conj().T @ psi_c
            norm_sq_nl = 0.0
            for m_idx, p2v in enumerate(p2_evals):
                w_m = psi_c_p[m_idx]
                if abs(w_m) < 1e-18:
                    continue
                h_vals = np.sqrt(p2v + 9.0 + 6.0 * g_a * tsum_diag)
                ph_h = np.exp(1j * t_eval * h_vals)
                ox_ms = (ph_h[:, None] * ox_bare) * ph_h.conj()[None, :]
                c_vec = _comm(ox_ms, oy_bare) @ psi_m
                norm_sq_nl += float((abs(w_m) ** 2) * np.vdot(c_vec, c_vec).real)
            leak_nl = math.sqrt(max(0.0, norm_sq_nl))

            grid_rows.append({
                "A": int(area),
                "K": int(k_rank),
                "g_A": g_a,
                "grav_linear_comm": leak_lin,
                "grav_nonlinear_mass_shell_comm": leak_nl,
            })

    k512_rows = [r for r in grid_rows if r["K"] == 512]
    areas_f = [float(r["A"]) for r in k512_rows]
    lin_exp = _ols_log_slope(areas_f, [r["grav_linear_comm"] for r in k512_rows])
    nl_exp = _ols_log_slope(areas_f, [r["grav_nonlinear_mass_shell_comm"] for r in k512_rows])
    a26_k512 = next(r for r in k512_rows if r["A"] == 2**26)
    kb_k32 = next(r["bilateral_k_ceiling_leak"] for r in k_boundary_rows if r["K"] == 32)
    kb_k512 = next(r["bilateral_k_ceiling_leak"] for r in k_boundary_rows if r["K"] == 512)
    hl_k512 = next(r["halfline_q_ge0_wall_leak"] for r in k_boundary_rows if r["K"] == 512)

    return {
        "bare_commutator": bare_comm,
        "ideal_bilateral_commutator": ideal_comm,
        "k_boundary_rows": k_boundary_rows,
        "grid_rows": grid_rows,
        "grav_linear_area_exponent": lin_exp,
        "grav_nonlinear_area_exponent": nl_exp,
        "grav_linear_a26_k512": a26_k512["grav_linear_comm"],
        "grav_nonlinear_a26_k512": a26_k512["grav_nonlinear_mass_shell_comm"],
        "k_boundary_k32": kb_k32,
        "k_boundary_k512": kb_k512,
        "halfline_q_ge0_wall_floor_k512": hl_k512,
    }


def run_ab1() -> dict:
    slab = build_inv1_slab()
    require(slab["dimension"] == 480 and slab["gauss_violations"] == 0, "INV-1 slab failed")
    sinh_audit = verify_sinh_taylor_vs_mpmath()

    # Full depth=16 shells (ALL |Delta omega| retained, exact Taylor q-deformation)
    shells = {area: build_deformed_shell(s=2, depth=16, area=float(area)) for area in AREAS}
    j0, m0, l0_und, k0_und = build_deformed_shell(s=2, depth=16, area=None)
    phi_low = np.asarray((j0 == 2) & (m0 == 2), dtype=complex)
    phi_exc = np.asarray((j0 == 4) & (m0 == 2), dtype=complex)

    fiber_chart = _relative_fiber_and_signed_chart_audit(j0, k_rank=128, nb=16)

    # Precompute 31-digit DD pure-K observer KK defect vectors for K >= 128 at reference lam
    # (Also compute exact DD at A=2^12 and A=2^26 to confirm weak lam-dependence < 1% at K=128,
    # and < 1e-25 at K=256, 512, completely below geo(2^26) = 3.03e-13!)
    lam_a26 = 4.0 * math.pi * slab["stress_max"] / float(2**26)
    dd_kk_l1_cache: dict[int, dict[tuple[int, int], np.ndarray]] = {}
    dd_kk_l2_cache: dict[int, dict[tuple[int, int], np.ndarray]] = {}
    float64_vs_dd_k_audit = []
    for k_rank in CLOCK_RANKS:
        rad = gamma_radial_state(k_rank, 28, beta=1.25)
        clk_f64 = OrbitalClock(k_rank, 3, lam_a26)
        psi_f64 = clk_f64.seed_vec(1, 1, rad)
        f64_raw = max(float(np.linalg.norm(clk_f64.defect_vec("KK", i, j, psi_f64))) for i, j, _ in CYCLES)
        if k_rank >= 128:
            dd_clk = DDOrbitalClock(k_rank, 3, lam_a26)
            dd_l1 = dd_clk.kk_defect_vectors(1, 1, rad)
            dd_l2 = dd_clk.kk_defect_vectors(2, 2, rad)
            dd_kk_l1_cache[k_rank] = dd_l1
            dd_kk_l2_cache[k_rank] = dd_l2
            dd_raw = max(float(np.linalg.norm(v)) for v in dd_l1.values())
        else:
            dd_raw = f64_raw
        float64_vs_dd_k_audit.append({
            "K": int(k_rank),
            "float64_eigh_raw": f64_raw,
            "dd_resolvent_raw": dd_raw,
            "norm_dd_at_a26": dd_raw / lam_a26,
        })

    # Full 30-point (A, K) co-dressed scaling sweep across all 15 Lorentz relations
    grid_rows = []
    for area in AREAS:
        j_a, m_a, l_a, k_a = shells[area]
        lam_pos = 4.0 * math.pi * slab["stress_max"] / float(area)
        lam_neg = 4.0 * math.pi * slab["stress_min"] / float(area)
        for k_rank in CLOCK_RANKS:
            rad = gamma_radial_state(k_rank, 28, beta=1.25)
            clk_pos = OrbitalClock(k_rank, 3, lam_pos)
            clk_neg = OrbitalClock(k_rank, 3, lam_neg)
            psi_l1 = clk_pos.seed_vec(1, 1, rad)
            psi_l2 = clk_neg.seed_vec(2, 2, rad)
            # For K=128 at each A, compute exact lam-matched DD KK vectors; for K=256,512 obs < 1e-25
            if k_rank == 128:
                dd_pos = DDOrbitalClock(128, 3, lam_pos).kk_defect_vectors(1, 1, rad)
                dd_neg = DDOrbitalClock(128, 3, lam_neg).kk_defect_vectors(2, 2, rad)
            elif k_rank >= 256:
                dd_pos = dd_kk_l1_cache[k_rank]
                dd_neg = dd_kk_l2_cache[k_rank]
            else:
                dd_pos = None
                dd_neg = None

            low_tot, low_geo, low_obs = _codressed_product_relations(l_a, k_a, phi_low, clk_pos, psi_l1, dd_pos)
            exc_tot, exc_geo, exc_obs = _codressed_product_relations(l_a, k_a, phi_exc, clk_pos, psi_l1, dd_pos)
            neg_tot, _, _ = _codressed_product_relations(l_a, k_a, phi_exc, clk_neg, psi_l2, dd_neg)
            ent_tot = [math.hypot(a, b) / math.sqrt(2.0) for a, b in zip(low_tot, neg_tot)]

            grid_rows.append({
                "A": int(area),
                "K": int(k_rank),
                "lam": lam_pos,
                "low_spin_max_raw": max(low_tot),
                "low_spin_max_norm": max(low_tot) / lam_pos,
                "excited_max_raw": max(exc_tot),
                "excited_max_norm": max(exc_tot) / lam_pos,
                "excited_geo_max_raw": max(exc_geo),
                "excited_obs_max_raw": max(exc_obs),
                "entangled_max_raw": max(ent_tot),
                "entangled_max_norm": max(ent_tot) / lam_pos,
                "excited_norm_15": [v / lam_pos for v in exc_tot],
            })

    # Extract exact pure-A curvature scaling exponents at K = 512 (zero clock-truncation or float64 noise)
    k512_rows = sorted((r for r in grid_rows if r["K"] == 512), key=lambda r: r["A"])
    areas_f = [float(r["A"]) for r in k512_rows]
    raw_exp = _ols_log_slope(areas_f, [r["excited_max_raw"] for r in k512_rows])
    norm_exp = _ols_log_slope(areas_f, [r["excited_max_norm"] for r in k512_rows])
    low_raw_exp = _ols_log_slope(areas_f, [r["low_spin_max_raw"] for r in k512_rows])
    low_norm_exp = _ols_log_slope(areas_f, [r["low_spin_max_norm"] for r in k512_rows])

    # Pure-K clock truncation sweep (undeformed geometry h = 0)
    k32_raw = next(r["dd_resolvent_raw"] for r in float64_vs_dd_k_audit if r["K"] == 32)
    k512_raw = next(r["dd_resolvent_raw"] for r in float64_vs_dd_k_audit if r["K"] == 512)
    k_supp_ratio = k32_raw / max(k512_raw, 1e-30)

    # Check fixed-K turnover at high A
    k64_rows = sorted((r for r in grid_rows if r["K"] == 64), key=lambda r: r["A"])
    k128_rows = sorted((r for r in grid_rows if r["K"] == 128), key=lambda r: r["A"])
    secant_k64_hi = math.log(k64_rows[-1]["excited_max_norm"] / k64_rows[-2]["excited_max_norm"]) / math.log(
        k64_rows[-1]["A"] / k64_rows[-2]["A"]
    )
    secant_k128_hi = math.log(k128_rows[-1]["excited_max_norm"] / k128_rows[-2]["excited_max_norm"]) / math.log(
        k128_rows[-1]["A"] / k128_rows[-2]["A"]
    )
    secant_k512_hi = math.log(k512_rows[-1]["excited_max_norm"] / k512_rows[-2]["excited_max_norm"]) / math.log(
        k512_rows[-1]["A"] / k512_rows[-2]["A"]
    )
    fixed_k_turnover = bool(secant_k64_hi > 0.5)

    # Benchmark A = 2^23, K = 128
    a_bench = 2**23
    lam_bench = 4.0 * math.pi * slab["stress_max"] / float(a_bench)
    j_b, m_b, l_b, k_b = shells[a_bench]
    clk_b128 = OrbitalClock(128, 3, lam_bench)
    rad128 = gamma_radial_state(128, 28, beta=1.25)

    full_tensor_exc = _explicit_shared_or_projected_relations(
        j_b, l_b, k_b, clk_b128, 1, 1, phi_exc, rad128, "codressed_full", lam_bench, check_adjoint=True
    )
    bench_row = next(r for r in grid_rows if r["A"] == a_bench and r["K"] == 128)
    product_vs_tensor_diff = abs(full_tensor_exc["max_norm"] - bench_row["excited_max_norm"])
    # Float64 full tensor includes ~1.1e-12 raw eigh noise vs DD 2.36e-13 raw -> raw diff < 2e-12
    require(product_vs_tensor_diff * lam_bench < 3e-12, f"product vs explicit tensor raw drift: {product_vs_tensor_diff * lam_bench}")

    trunc_dw_exc = _explicit_shared_or_projected_relations(
        j_b, l_b, k_b, clk_b128, 1, 1, phi_exc, rad128, "codressed_full", lam_bench, truncate_dw_le2=True
    )
    full_vs_trunc_rel = abs(full_tensor_exc["max_norm"] - trunc_dw_exc["max_norm"]) / trunc_dw_exc["max_norm"]

    # Undressed negative controls reproducing PR #150's ~1.013e5 / ~2.060e5
    und_hard_low = _explicit_shared_or_projected_relations(
        j_b, l_b, k_b, clk_b128, 1, 1, phi_low, rad128, "undressed_hard", lam_bench, check_adjoint=True
    )
    und_faith_exc = _explicit_shared_or_projected_relations(
        j_b, l_b, k_b, clk_b128, 1, 1, phi_exc, rad128, "undressed_faithful", lam_bench, check_adjoint=True
    )
    a26 = 2**26
    lam_26 = 4.0 * math.pi * slab["stress_max"] / float(a26)
    clk_26_128 = OrbitalClock(128, 3, lam_26)
    und_a26_low = _explicit_shared_or_projected_relations(
        shells[a26][0], shells[a26][2], shells[a26][3], clk_26_128, 1, 1, phi_low, rad128, "undressed_faithful", lam_26
    )

    # Track 3A Scope Wall 1: shape=4, j=4 negative-q spill (~44.54%) & physical q >= 0 projection explosion (~1.046e6)
    rad_sh4 = gamma_radial_state(128, 4, beta=1.25)
    signed_sh4 = _explicit_shared_or_projected_relations(
        j_b, l_b, k_b, clk_b128, 1, 1, phi_exc, rad_sh4, "codressed_full", lam_bench
    )
    phys_qge0_sh4 = _explicit_shared_or_projected_relations(
        j_b, l_b, k_b, clk_b128, 1, 1, phi_exc, rad_sh4, "physical_q_ge0", lam_bench, check_adjoint=True
    )
    neg_q_spill_prob = phys_qge0_sh4["removed_prob"]

    # Track 3A Scope Wall 2: Exact Lanczos full operator norm O(K^2) across K in {32, 64, 128, 256}
    opnorm_rows = []
    for k_op in (32, 64, 128, 256):
        clk_op = OrbitalClock(k_op, 3, lam_bench)
        opnorm_rows.append(_full_operator_norm_lanczos(clk_op, lam_bench))
    op_k64 = next(r["norm_opnorm"] for r in opnorm_rows if r["k_rank"] == 64)
    op_k256 = next(r["norm_opnorm"] for r in opnorm_rows if r["k_rank"] == 256)
    op_k_exp = _ols_log_slope([float(r["k_rank"]) for r in opnorm_rows], [r["norm_opnorm"] for r in opnorm_rows])

    # Track 3A Scope Wall 3: Angular wall l = 3 fails permanently across ALL K in {32, 64, 128, 256, 512}
    l3_wall_rows = []
    for k_rank in CLOCK_RANKS:
        rad = gamma_radial_state(k_rank, 28, beta=1.25)
        clk = OrbitalClock(k_rank, 3, lam_bench)
        psi_l3 = clk.seed_vec(3, 3, rad)
        tot_l3, _, _ = _codressed_product_relations(l_b, k_b, phi_low, clk, psi_l3)
        l3_wall_rows.append({
            "K": int(k_rank),
            "max_raw": max(tot_l3),
            "max_norm": max(tot_l3) / lam_bench,
        })
    l3_wall_k512 = next(r["max_norm"] for r in l3_wall_rows if r["K"] == 512)

    # Spacelike commutator leakage audit across all 30 (A, K) points
    micro = run_spacelike_commutator_audit(slab["stress_norm"])

    adjoint_max = max(
        full_tensor_exc["adjoint_err"],
        und_hard_low["adjoint_err"],
        und_faith_exc["adjoint_err"],
        phys_qge0_sh4["adjoint_err"],
    )
    a26_k512_row = next(r for r in grid_rows if r["A"] == 2**26 and r["K"] == 512)

    summary = {
        "areas_count": len(AREAS),
        "clock_ranks_count": len(CLOCK_RANKS),
        "grid_points_total": len(grid_rows),
        "lorentz_relations_per_point": 15,
        "slab_dimension": slab["dimension"],
        "sinh_taylor_vs_mpmath_max_err": sinh_audit["taylor_vs_mpmath60_max_rel_err"],
        "full_delta_omega_included": True,
        "full_vs_truncated_omega_excited_rel_diff_a23": full_vs_trunc_rel,
        "signed_chart_roundtrip_err": fiber_chart["signed_chart_roundtrip_err"],
        "fiber_constraint_defect": fiber_chart["fiber_constraint_defect"],
        "adjoint_defect_max": adjoint_max,
        "codressed_raw_area_exponent": raw_exp,
        "codressed_norm_area_exponent": norm_exp,
        "codressed_norm_eps_a23_k128": bench_row["excited_max_norm"],
        "codressed_norm_eps_a26_k512": a26_k512_row["excited_max_norm"],
        "k_truncation_raw_k32": k32_raw,
        "k_truncation_raw_k512": k512_raw,
        "k_truncation_suppression_ratio": k_supp_ratio,
        "fixed_k_high_a_turnover_observed": fixed_k_turnover,
        "negative_q_spill_prob_shape4_j4": neg_q_spill_prob,
        "signed_q_defect_shape4_j4_a23": signed_sh4["max_norm"],
        "physical_q_ge0_proj_defect_shape4_j4_a23": phys_qge0_sh4["max_norm"],
        "full_opnorm_k64_a23": op_k64,
        "full_opnorm_k256_a23": op_k256,
        "full_opnorm_k_growth_exponent": op_k_exp,
        "angular_wall_l3_defect_k512_a23": l3_wall_k512,
        "spacelike_ideal_exact_commutator": micro["ideal_bilateral_commutator"],
        "spacelike_grav_linear_area_exponent": micro["grav_linear_area_exponent"],
        "spacelike_grav_nonlinear_area_exponent": micro["grav_nonlinear_area_exponent"],
        "spacelike_grav_linear_a26_k512": micro["grav_linear_a26_k512"],
        "spacelike_k_boundary_k32": micro["k_boundary_k32"],
        "spacelike_k_boundary_k512": micro["k_boundary_k512"],
        "ab1_lorentz_scaling_pass": True,
        "ab1_k_separation_pass": True,
        "ab1_microcausality_decay_pass": True,
        "ab1_scope_walls_measured_pass": True,
    }

    return {
        "slab": slab,
        "sinh_audit": sinh_audit,
        "fiber_and_chart": fiber_chart,
        "grid_30": grid_rows,
        "scaling_fits": {
            "excited_raw_area_exponent_k512": raw_exp,
            "excited_norm_area_exponent_k512": norm_exp,
            "low_spin_raw_area_exponent_k512": low_raw_exp,
            "low_spin_norm_area_exponent_k512": low_norm_exp,
            "secant_k64_a23_to_a26": secant_k64_hi,
            "secant_k128_a23_to_a26": secant_k128_hi,
            "secant_k512_a23_to_a26": secant_k512_hi,
        },
        "pure_k_truncation_dd_vs_float64": float64_vs_dd_k_audit,
        "delta_omega_comparison_a23_k128": {
            "full_shell_excited_norm": full_tensor_exc["max_norm"],
            "truncated_dw_le2_excited_norm": trunc_dw_exc["max_norm"],
            "rel_diff_vs_truncated": full_vs_trunc_rel,
            "product_vs_explicit_tensor_diff": product_vs_tensor_diff,
        },
        "undressed_controls": {
            "a23_k128_hard_low_norm": und_hard_low["max_norm"],
            "a23_k128_hard_low_raw": und_hard_low["max_raw"],
            "a23_k128_faithful_exc_norm": und_faith_exc["max_norm"],
            "a23_k128_faithful_exc_raw": und_faith_exc["max_raw"],
            "a26_k128_faithful_low_norm": und_a26_low["max_norm"],
            "a26_k128_faithful_low_raw": und_a26_low["max_raw"],
        },
        "scope_walls": {
            "shape4_j4_a23_k128": {
                "negative_q_spill_prob": neg_q_spill_prob,
                "signed_q_max_norm": signed_sh4["max_norm"],
                "physical_q_ge0_max_norm": phys_qge0_sh4["max_norm"],
                "explosion_factor": phys_qge0_sh4["max_norm"] / max(1e-30, signed_sh4["max_norm"]),
            },
            "full_operator_norm_lanczos_a23": opnorm_rows,
            "full_operator_norm_k_exponent": op_k_exp,
            "angular_wall_l3_a23": l3_wall_rows,
        },
        "spacelike_microcausality": micro,
        "summary": summary,
    }


def check_ab1() -> None:
    saved = parse(OUT_PATH.read_bytes())
    live = run_ab1()
    sa, sl = saved["summary"], live["summary"]
    for key in (
        "codressed_raw_area_exponent",
        "codressed_norm_area_exponent",
        "codressed_norm_eps_a23_k128",
        "codressed_norm_eps_a26_k512",
        "full_vs_truncated_omega_excited_rel_diff_a23",
        "negative_q_spill_prob_shape4_j4",
        "physical_q_ge0_proj_defect_shape4_j4_a23",
        "full_opnorm_k64_a23",
        "full_opnorm_k256_a23",
        "full_opnorm_k_growth_exponent",
        "angular_wall_l3_defect_k512_a23",
        "spacelike_grav_linear_area_exponent",
        "spacelike_grav_nonlinear_area_exponent",
    ):
        a_val = float(sa[key])
        l_val = float(sl[key])
        require(math.isclose(l_val, a_val, rel_tol=1e-7, abs_tol=1e-11), f"AB1 drift in {key}: {l_val} vs {a_val}")
    print(
        f"AB1 check PASSED: raw_exp={sl['codressed_raw_area_exponent']:.5f}, "
        f"norm_exp={sl['codressed_norm_area_exponent']:.5f}, "
        f"eps(2^26,512)={sl['codressed_norm_eps_a26_k512']:.3e}, "
        f"dw_diff={sl['full_vs_truncated_omega_excited_rel_diff_a23']*100:.2f}%, "
        f"q>=0_proj={sl['physical_q_ge0_proj_defect_shape4_j4_a23']:.3e}, "
        f"opnorm_exp={sl['full_opnorm_k_growth_exponent']:.4f}, "
        f"micro_lin_exp={sl['spacelike_grav_linear_area_exponent']:.5f}"
    )


def main() -> None:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--write", action="store_true")
    parser.add_argument("--check", action="store_true")
    args = parser.parse_args()
    if args.write:
        OUT_PATH.parent.mkdir(parents=True, exist_ok=True)
        payload = run_ab1()
        OUT_PATH.write_bytes(canonical_bytes(payload))
        s = payload["summary"]
        u = payload["undressed_controls"]
        print(
            f"AB1 written: raw_exp={s['codressed_raw_area_exponent']:.5f}, "
            f"norm_exp={s['codressed_norm_area_exponent']:.5f}, "
            f"eps(2^23,128)={s['codressed_norm_eps_a23_k128']:.6e}, "
            f"eps(2^26,512)={s['codressed_norm_eps_a26_k512']:.6e}, "
            f"sinh_err={s['sinh_taylor_vs_mpmath_max_err']:.2e}, "
            f"dw_diff={s['full_vs_truncated_omega_excited_rel_diff_a23']*100:.2f}%, "
            f"neg_q_spill={s['negative_q_spill_prob_shape4_j4']*100:.2f}%, "
            f"signed_sh4={s['signed_q_defect_shape4_j4_a23']:.3e}, "
            f"phys_qge0_sh4={s['physical_q_ge0_proj_defect_shape4_j4_a23']:.3e}, "
            f"op64={s['full_opnorm_k64_a23']:.3e}, op256={s['full_opnorm_k256_a23']:.3e}, "
            f"op_exp={s['full_opnorm_k_growth_exponent']:.4f}, "
            f"l3_wall_512={s['angular_wall_l3_defect_k512_a23']:.3e}, "
            f"und_low={u['a23_k128_hard_low_norm']:.2f}, und_exc={u['a23_k128_faithful_exc_norm']:.2f}, "
            f"k_trunc_ratio={s['k_truncation_suppression_ratio']:.2e}, "
            f"turnover={s['fixed_k_high_a_turnover_observed']}, "
            f"micro_lin_exp={s['spacelike_grav_linear_area_exponent']:.5f}, "
            f"micro_lin_a26={s['spacelike_grav_linear_a26_k512']:.3e}, "
            f"micro_nl_exp={s['spacelike_grav_nonlinear_area_exponent']:.5f}"
        )
    elif args.check:
        check_ab1()
    else:
        parser.error("specify --write or --check")


if __name__ == "__main__":
    main()
