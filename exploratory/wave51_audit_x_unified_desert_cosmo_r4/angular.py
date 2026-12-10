"""Independent unit-sphere certificate for the quartic scalar potential V4 (audit lane, probe B).

Built in this lane from the operator definitions only; no audited formula is imported or copied.

Fields and real coordinates (the unit sphere is the sum of squares of the ACTIVE real coordinates):
  H    complex doublet  x0..x3   H   = ((x0 + i x2), (x1 + i x3)) / sqrt2
  S    real singlet     x4
  PQ   complex singlet  x5, x6   P   = (x5 + i x6) / sqrt2
  Phi1 complex doublet  x7..x10  (same embedding as H)
  Phi2 complex doublet  x11..x14

Bilinears: rH = H^dag H, rS = S^2/2, rP = |P|^2, r1 = Phi1^dag Phi1, r2 = Phi2^dag Phi2,
h1 = H^dag Phi1, h2 = H^dag Phi2, z = Phi1^dag Phi2.  Writing lX = lX_r + i lX_i:

  V4 = lH rH^2 + lHS rH rS + lS rS^2 + lPQ rP^2 + lHPQ rH rP + lSPQ rS rP
     + lP1 r1^2 + lHP1_3 rH r1 + lHP1_4 |h1|^2 + lSP1 rS r1 + lPQP1 rP r1
     + lP2 r2^2 + lHP2_3 rH r2 + lHP2_4 |h2|^2 + lSP2 rS r2 + lPQP2 rP r2
     + lP12_3 r1 r2 + lP12_4 |z|^2 + Re(conj(lP12_5) z^2)
     + 2 Re(conj(lP12_6 r1 + lP12_7 r2 + lHP12_3 rH + lSP12 rS + lPQP12 rP) z)
     + 2 Re(conj(lHP12_4) conj(h1) h2).

Lower bound (rigorous).  On the unit sphere, s_a = 2 r_a lies on the simplex sum_a s_a = 1 and
V4 = W(s, orbit) / 4.  The normalised doublet overlaps eta1 = h1/sqrt(rH r1), eta2 = h2/sqrt(rH r2),
zeta = z/sqrt(r1 r2) are confined to the closed unit disc (Cauchy-Schwarz; the joint 3x3 Gram
condition is dropped, which only weakens the bound).  Each orbit-dependent group is bounded below by
an exact inequality valid on its whole range:
  lHP1_4 |eta1|^2 s_H s_1 + lHP2_4 |eta2|^2 s_H s_2 + 2 Re(...) s_H sqrt(s_1 s_2)
      >= s_H [min(0, lHP1_4 - |lHP12_4|) s_1 + min(0, lHP2_4 - |lHP12_4|) s_2]          (2uv <= u^2+v^2)
  s_1 s_2 [lP12_4 |zeta|^2 + Re(conj(lP12_5) zeta^2)] >= s_1 s_2 min(0, lP12_4 - |lP12_5|)
  2 sqrt(s_1 s_2) Re(conj(c(s)) zeta) >= -(s_1 + s_2) sum_k |c_k| s_k                     (AM-GM)
so W >= s^T A s with a symmetric matrix A.  The exact minimum of s^T A s on the simplex is computed by
enumerating every face F: on a face, a minimiser in the relative interior solves the bordered KKT
system [A_F, -1; 1^T, 0][s; mu] = [0; 1] with value mu; a face whose bordered matrix is singular attains
its minimum on a smaller face (the null direction d has d^T A d = 0 and constant directional
derivative, which must vanish at an interior minimiser), and vertices are never singular.  All of this
is done in exact rational arithmetic (floats converted exactly; the moduli |l| enter through rigorous
upward-rounded square roots), and the final value is rounded DOWN to a float.  Hence
lower_bound(...) <= min over the active unit sphere of V4, as long as the input couplings are exact.

Upper bound (feasible).  V4 is evaluated exactly (float) at explicit field configurations built from
the face minimisers with several doublet alignments, at dense seeded random points, and after a local
polish (L-BFGS on the scale-invariant ratio V4(x)/|x|^4); the smallest value found is attained by an
explicit configuration, so it is >= the true minimum up to float evaluation rounding.
"""
from __future__ import annotations

from fractions import Fraction
from itertools import combinations
import math

import numpy as np
from scipy.optimize import minimize

FIELDS = ("H", "S", "PQ", "Phi1", "Phi2")
DIMS = (4, 1, 2, 4, 4)
OFFSETS = (0, 4, 5, 7, 11)
NREAL = 15

QUARTIC_NAMES = (
    "lH", "lHS", "lS", "lPQ", "lHPQ", "lSPQ",
    "lP1", "lHP1_3", "lHP1_4", "lSP1", "lPQP1",
    "lP2", "lHP2_3", "lHP2_4", "lSP2", "lPQP2",
    "lP12_3", "lP12_4", "lP12_5r", "lP12_5i",
    "lP12_6r", "lP12_6i", "lP12_7r", "lP12_7i",
    "lHP12_3r", "lHP12_3i", "lHP12_4r", "lHP12_4i",
    "lSP12_r", "lSP12_i", "lPQP12_r", "lPQP12_i",
)

# Which fields each coupling involves (a coupling is used only when all its fields are active).
_FIELDS_OF = {
    "lH": (0,), "lHS": (0, 1), "lS": (1,), "lPQ": (2,), "lHPQ": (0, 2), "lSPQ": (1, 2),
    "lP1": (3,), "lHP1_3": (0, 3), "lHP1_4": (0, 3), "lSP1": (1, 3), "lPQP1": (2, 3),
    "lP2": (4,), "lHP2_3": (0, 4), "lHP2_4": (0, 4), "lSP2": (1, 4), "lPQP2": (2, 4),
    "lP12_3": (3, 4), "lP12_4": (3, 4), "lP12_5r": (3, 4), "lP12_5i": (3, 4),
    "lP12_6r": (3, 4), "lP12_6i": (3, 4), "lP12_7r": (3, 4), "lP12_7i": (3, 4),
    "lHP12_3r": (0, 3, 4), "lHP12_3i": (0, 3, 4), "lHP12_4r": (0, 3, 4), "lHP12_4i": (0, 3, 4),
    "lSP12_r": (1, 3, 4), "lSP12_i": (1, 3, 4), "lPQP12_r": (2, 3, 4), "lPQP12_i": (2, 3, 4),
}


def active_from_phase_key(key) -> tuple[bool, bool, bool, bool, bool]:
    """Phase key (has_S, nD, nQ, has_PQ, has_Phi1, has_Phi2) -> active (H, S, PQ, Phi1, Phi2)."""
    has_s, _nd, _nq, has_pq, has_p1, has_p2 = key
    return (True, bool(has_s), bool(has_pq), bool(has_p1), bool(has_p2))


def _masked(c: dict, active) -> dict[str, float]:
    out = {}
    for name in QUARTIC_NAMES:
        val = float(c.get(name, 0.0))
        if not math.isfinite(val):
            raise ValueError(f"non-finite coupling {name}")
        out[name] = val if all(active[i] for i in _FIELDS_OF[name]) else 0.0
    return out


# ---------------------------------------------------------------------------
# Exact rational lower bound
# ---------------------------------------------------------------------------
def _abs_up(a: float, b: float) -> Fraction:
    """Rigorous rational upper bound on sqrt(a^2 + b^2)."""
    exact = Fraction(a) ** 2 + Fraction(b) ** 2
    if exact == 0:
        return Fraction(0)
    f = math.hypot(a, b)
    while Fraction(f) ** 2 < exact:
        f = math.nextafter(f, math.inf)
    return Fraction(f)


def relaxed_matrix(c: dict, active) -> dict[tuple[int, int], Fraction]:
    """Exact rational coefficients P[(i, j)] of W_lb(s) = sum_{i<=j} P[(i, j)] s_i s_j (W = 4 V4)."""
    m = _masked(c, active)
    F = Fraction
    P: dict[tuple[int, int], Fraction] = {}

    def add(i: int, j: int, v: Fraction) -> None:
        key = (i, j) if i <= j else (j, i)
        P[key] = P.get(key, F(0)) + v

    diag = {0: "lH", 1: "lS", 2: "lPQ", 3: "lP1", 4: "lP2"}
    for i, nm in diag.items():
        if active[i]:
            add(i, i, F(m[nm]))
    for (i, j), nm in {
        (0, 1): "lHS", (0, 2): "lHPQ", (1, 2): "lSPQ", (0, 3): "lHP1_3", (1, 3): "lSP1",
        (2, 3): "lPQP1", (0, 4): "lHP2_3", (1, 4): "lSP2", (2, 4): "lPQP2", (3, 4): "lP12_3",
    }.items():
        if active[i] and active[j]:
            add(i, j, F(m[nm]))
    both = active[3] and active[4]
    h4 = _abs_up(m["lHP12_4r"], m["lHP12_4i"]) if both else F(0)
    if active[3]:
        add(0, 3, min(F(0), F(m["lHP1_4"]) - h4))
    if active[4]:
        add(0, 4, min(F(0), F(m["lHP2_4"]) - h4))
    if both:
        add(3, 4, min(F(0), F(m["lP12_4"]) - _abs_up(m["lP12_5r"], m["lP12_5i"])))
        # -(s1 + s2) * |c_k| s_k for the five linear-in-zeta couplings
        lin = {
            3: _abs_up(m["lP12_6r"], m["lP12_6i"]),
            4: _abs_up(m["lP12_7r"], m["lP12_7i"]),
            0: _abs_up(m["lHP12_3r"], m["lHP12_3i"]),
            1: _abs_up(m["lSP12_r"], m["lSP12_i"]),
            2: _abs_up(m["lPQP12_r"], m["lPQP12_i"]),
        }
        for k, ck in lin.items():
            if ck and active[k]:
                add(3, k, -ck)
                add(4, k, -ck)
    return P


def _solve_bordered(B: list[list[int]]) -> list[Fraction] | None:
    """Solve [B, -1; 1^T, 0] y = e_last exactly (Bareiss); None if singular."""
    n = len(B) + 1
    M = [list(row) + [-1, 0] for row in B]
    M.append([1] * (n - 1) + [0, 1])
    prev = 1
    for k in range(n - 1):
        if M[k][k] == 0:
            for r in range(k + 1, n):
                if M[r][k] != 0:
                    M[k], M[r] = M[r], M[k]
                    break
            else:
                return None
        pk = M[k][k]
        rowk = M[k]
        for i in range(k + 1, n):
            rowi = M[i]
            mik = rowi[k]
            for j in range(k + 1, n + 1):
                rowi[j] = (rowi[j] * pk - mik * rowk[j]) // prev
            rowi[k] = 0
        prev = pk
    if M[n - 1][n - 1] == 0:
        return None
    y: list[Fraction] = [Fraction(0)] * n
    for i in range(n - 1, -1, -1):
        acc = Fraction(M[i][n])
        for j in range(i + 1, n):
            if M[i][j]:
                acc -= M[i][j] * y[j]
        y[i] = acc / M[i][i]
    return y


def exact_simplex_min(P: dict[tuple[int, int], Fraction], idx: list[int]) -> tuple[Fraction, list[int], list[Fraction]]:
    """Exact min over the simplex on coordinates idx of sum_{i<=j} P_ij s_i s_j, by face enumeration."""
    # A = symmetric matrix with A_ii = P_ii, A_ij = P_ij / 2; scale 2A to integers.
    ent = {}
    for a in idx:
        for b in idx:
            i, j = (a, b) if a <= b else (b, a)
            v = P.get((i, j), Fraction(0))
            ent[(a, b)] = 2 * v if a == b else v
    den = 1
    for v in ent.values():
        den = den * v.denominator // math.gcd(den, v.denominator)
    Bi = {key: int(v * den) for key, v in ent.items()}
    # B = den * 2A  ->  A s = mu 1  <=>  B s = (2 den mu) 1
    best: tuple[Fraction, list[int], list[Fraction]] | None = None
    for size in range(1, len(idx) + 1):
        for face in combinations(idx, size):
            B = [[Bi[(a, b)] for b in face] for a in face]
            y = _solve_bordered(B)
            if y is None:
                continue
            s = y[:-1]
            if any(v < 0 for v in s):
                continue
            mu = y[-1] / (2 * den)
            if best is None or mu < best[0]:
                best = (mu, list(face), s)
    if best is None:  # cannot happen: vertices are always nonsingular
        raise RuntimeError("no feasible face")
    return best


def _round_down(q: Fraction) -> float:
    f = float(q)
    while Fraction(f) > q:
        f = math.nextafter(f, -math.inf)
    return f


def lower_bound(c: dict, active) -> dict:
    """Rigorous lower bound on min V4 over the unit sphere of the active fields."""
    active = tuple(bool(a) for a in active)
    if not active[0]:
        raise ValueError("H is always active")
    idx = [i for i in range(5) if active[i]]
    P = relaxed_matrix(c, active)
    mu, face, s = exact_simplex_min(P, idx)
    v4 = mu / 4
    return {
        "lb": _round_down(v4),
        "face": [FIELDS[i] for i in face],
        "face_idx": face,
        "s": [float(v) for v in s],
    }


# ---------------------------------------------------------------------------
# Exact V4 evaluation (float) and feasible upper bound
# ---------------------------------------------------------------------------
def _bilinear_mats() -> np.ndarray:
    M = np.zeros((11, NREAL, NREAL))
    for b, f in ((0, 0), (1, 1), (2, 2), (3, 3), (4, 4)):
        o, d = OFFSETS[f], DIMS[f]
        M[b, o:o + d, o:o + d] = 0.5 * np.eye(d)

    def re_dot(b: int, fa: int, fb: int) -> None:
        a0, b0 = OFFSETS[fa], OFFSETS[fb]
        for k in range(4):
            M[b, a0 + k, b0 + k] += 0.25
            M[b, b0 + k, a0 + k] += 0.25

    def im_dot(b: int, fa: int, fb: int) -> None:
        a0, b0 = OFFSETS[fa], OFFSETS[fb]
        for i, j, sg in ((0, 2, 1.0), (2, 0, -1.0), (1, 3, 1.0), (3, 1, -1.0)):
            M[b, a0 + i, b0 + j] += 0.25 * sg
            M[b, b0 + j, a0 + i] += 0.25 * sg

    re_dot(5, 0, 3)
    im_dot(6, 0, 3)
    re_dot(7, 0, 4)
    im_dot(8, 0, 4)
    re_dot(9, 3, 4)
    im_dot(10, 3, 4)
    return M


BILINEARS = _bilinear_mats()


def coefficient_matrix(c: dict, active) -> np.ndarray:
    """Symmetric C with V4 = b^T C b for the bilinear vector b (rH, rS, rP, r1, r2, Re/Im h1, h2, z)."""
    m = _masked(c, active)
    C = np.zeros((11, 11))

    def put(i: int, j: int, kappa: float) -> None:  # adds kappa * b_i * b_j to V4
        if i == j:
            C[i, i] += kappa
        else:
            C[i, j] += 0.5 * kappa
            C[j, i] += 0.5 * kappa

    put(0, 0, m["lH"]); put(0, 1, m["lHS"]); put(1, 1, m["lS"])
    put(2, 2, m["lPQ"]); put(0, 2, m["lHPQ"]); put(1, 2, m["lSPQ"])
    put(3, 3, m["lP1"]); put(0, 3, m["lHP1_3"]); put(5, 5, m["lHP1_4"]); put(6, 6, m["lHP1_4"])
    put(1, 3, m["lSP1"]); put(2, 3, m["lPQP1"])
    put(4, 4, m["lP2"]); put(0, 4, m["lHP2_3"]); put(7, 7, m["lHP2_4"]); put(8, 8, m["lHP2_4"])
    put(1, 4, m["lSP2"]); put(2, 4, m["lPQP2"])
    put(3, 4, m["lP12_3"]); put(9, 9, m["lP12_4"]); put(10, 10, m["lP12_4"])
    put(9, 9, m["lP12_5r"]); put(10, 10, -m["lP12_5r"]); put(9, 10, 2.0 * m["lP12_5i"])
    for k, (re, im) in {3: ("lP12_6r", "lP12_6i"), 4: ("lP12_7r", "lP12_7i"),
                        0: ("lHP12_3r", "lHP12_3i"), 1: ("lSP12_r", "lSP12_i"),
                        2: ("lPQP12_r", "lPQP12_i")}.items():
        put(k, 9, 2.0 * m[re])
        put(k, 10, 2.0 * m[im])
    put(5, 7, 2.0 * m["lHP12_4r"]); put(6, 8, 2.0 * m["lHP12_4r"])
    put(5, 8, 2.0 * m["lHP12_4i"]); put(6, 7, -2.0 * m["lHP12_4i"])
    return C


def active_coords(active) -> np.ndarray:
    return np.array([OFFSETS[f] + k for f in range(5) if active[f] for k in range(DIMS[f])], dtype=int)


class Quartic:
    """V4 restricted to the active real coordinates."""

    def __init__(self, c: dict, active):
        self.active = tuple(bool(a) for a in active)
        self.coords = active_coords(self.active)
        self.M = BILINEARS[:, self.coords][:, :, self.coords]
        self.C = coefficient_matrix(c, self.active)
        self.n = len(self.coords)

    def values(self, X: np.ndarray) -> np.ndarray:
        b = np.einsum("Na,iab,Nb->Ni", X, self.M, X)
        return np.einsum("Ni,ij,Nj->N", b, self.C, b)

    def ratio_and_grad(self, x: np.ndarray) -> tuple[float, np.ndarray]:
        b = np.einsum("a,iab,b->i", x, self.M, x)
        cb = self.C @ b
        v = float(b @ cb)
        gv = 4.0 * np.einsum("i,iab,b->a", cb, self.M, x)
        nn = float(x @ x)
        return v / nn ** 2, gv / nn ** 2 - 4.0 * v * x / nn ** 3

    def embed(self, X15: np.ndarray) -> np.ndarray:
        return X15[..., self.coords]


def _unit_doublet(theta: float, phase: float) -> np.ndarray:
    # D = ((x0 + i x2), (x1 + i x3)) / sqrt2 with |D|^2 = 1/2 sum x^2; returns real 4-vector of norm 1
    c0 = math.cos(theta)
    c1 = math.sin(theta) * complex(math.cos(phase), math.sin(phase))
    return np.array([c0, c1.real, 0.0, c1.imag])


def _rotate_phase(v: np.ndarray, phase: float) -> np.ndarray:
    z0 = complex(v[0], v[2]) * complex(math.cos(phase), math.sin(phase))
    z1 = complex(v[1], v[3]) * complex(math.cos(phase), math.sin(phase))
    return np.array([z0.real, z1.real, z0.imag, z1.imag])


def _seed_configs(active, face_idx: list[int], s_face: list[float]) -> list[np.ndarray]:
    """Explicit 15-vectors (norm 1) built from the relaxed minimiser with doublet alignments."""
    out: list[np.ndarray] = []
    for f in range(5):
        if active[f]:
            x = np.zeros(NREAL)
            x[OFFSETS[f]] = 1.0
            out.append(x)
    weights = {f: max(0.0, w) for f, w in zip(face_idx, s_face)}
    tot = sum(weights.values())
    if tot <= 0.0:
        return out
    amp = {f: math.sqrt(w / tot) for f, w in weights.items()}
    e1 = np.array([1.0, 0.0, 0.0, 0.0])
    e2 = np.array([0.0, 1.0, 0.0, 0.0])
    phases = [k * math.pi / 4.0 for k in range(8)]
    patterns = []
    for p1 in phases:
        for p2 in phases:
            patterns.append((e1, _rotate_phase(e1, p1), _rotate_phase(e1, p2)))
    for p in phases:
        patterns.append((e1, e2, _rotate_phase(e2, p)))
        patterns.append((e2, e1, _rotate_phase(e1, p)))
        patterns.append((e1, _rotate_phase(e1, p), e2))
    for dh, d1, d2 in patterns:
        x = np.zeros(NREAL)
        for f, a in amp.items():
            o = OFFSETS[f]
            if f == 0:
                x[o:o + 4] = a * dh
            elif f == 3:
                x[o:o + 4] = a * d1
            elif f == 4:
                x[o:o + 4] = a * d2
            else:
                x[o] = a
        out.append(x)
    return out


def upper_bound(c: dict, active, lb_info: dict | None = None, *, seed: int = 0,
                n_random: int = 96, polish: bool = True) -> dict:
    """Feasible upper bound: min of V4 over explicit unit-norm configurations."""
    active = tuple(bool(a) for a in active)
    q = Quartic(c, active)
    if lb_info is None:
        lb_info = lower_bound(c, active)
    seeds15 = _seed_configs(active, lb_info["face_idx"], lb_info["s"])
    X = np.array([q.embed(x) for x in seeds15])
    rng = np.random.default_rng(seed)
    R = rng.standard_normal((n_random, q.n))
    X = np.vstack([X, R])
    X /= np.linalg.norm(X, axis=1, keepdims=True)
    vals = q.values(X)
    order = np.argsort(vals, kind="stable")
    best_v = float(vals[order[0]])
    best_x = X[order[0]].copy()
    if polish and sum(active) > 1:  # a single active field has a constant V4 on its sphere
        n_seed = len(seeds15)
        starts = [int(k) for k in order[:2]]
        starts += [int(k) for k in order if k >= n_seed and int(k) not in starts][:2]
        for k in starts:
            res = minimize(lambda y: q.ratio_and_grad(y), X[k], jac=True, method="L-BFGS-B",
                           options={"maxiter": 200, "gtol": 1e-14, "ftol": 1e-15})
            y = np.asarray(res.x, dtype=float)
            nrm = float(np.linalg.norm(y))
            if nrm > 0.0 and np.all(np.isfinite(y)):
                y = y / nrm
                v = float(q.values(y[None, :])[0])
                if v < best_v:
                    best_v, best_x = v, y
    full = np.zeros(NREAL)
    full[q.coords] = best_x
    return {"ub": _round_up(exact_ratio(c, active, full)), "ub_float": best_v, "x": full}


def _round_up(q: Fraction) -> float:
    f = float(q)
    while Fraction(f) < q:
        f = math.nextafter(f, math.inf)
    return f


def exact_ratio(c: dict, active, x15) -> Fraction:
    """Exact rational V4(x) / |x|^4 at a float configuration (inactive components dropped).

    Evaluated straight from the operator definitions in the module docstring (a second,
    independent path to the bilinear-matrix evaluation used for the search).
    """
    m = {k: Fraction(v) for k, v in _masked(c, active).items()}
    act = tuple(bool(a) for a in active)
    xs = [Fraction(float(x15[i])) if act[f] else Fraction(0)
          for f in range(5) for i in range(OFFSETS[f], OFFSETS[f] + DIMS[f])]
    h, s, p, f1, f2 = xs[0:4], xs[4], xs[5:7], xs[7:11], xs[11:15]
    half = Fraction(1, 2)

    def norm2(v):
        return half * sum(a * a for a in v)

    def cdot(a, b):  # A^dag B for the doublet embedding ((a0 + i a2), (a1 + i a3)) / sqrt2
        re = half * (a[0] * b[0] + a[1] * b[1] + a[2] * b[2] + a[3] * b[3])
        im = half * (a[0] * b[2] - a[2] * b[0] + a[1] * b[3] - a[3] * b[1])
        return re, im

    rH, rS, rP, r1, r2 = norm2(h), half * s * s, norm2(p), norm2(f1), norm2(f2)
    h1r, h1i = cdot(h, f1)
    h2r, h2i = cdot(h, f2)
    zr, zi = cdot(f1, f2)
    lin = (m["lP12_6r"] * r1 + m["lP12_7r"] * r2 + m["lHP12_3r"] * rH + m["lSP12_r"] * rS
           + m["lPQP12_r"] * rP, m["lP12_6i"] * r1 + m["lP12_7i"] * r2 + m["lHP12_3i"] * rH
           + m["lSP12_i"] * rS + m["lPQP12_i"] * rP)
    v = (
        m["lH"] * rH * rH + m["lHS"] * rH * rS + m["lS"] * rS * rS + m["lPQ"] * rP * rP
        + m["lHPQ"] * rH * rP + m["lSPQ"] * rS * rP
        + m["lP1"] * r1 * r1 + m["lHP1_3"] * rH * r1 + m["lHP1_4"] * (h1r * h1r + h1i * h1i)
        + m["lSP1"] * rS * r1 + m["lPQP1"] * rP * r1
        + m["lP2"] * r2 * r2 + m["lHP2_3"] * rH * r2 + m["lHP2_4"] * (h2r * h2r + h2i * h2i)
        + m["lSP2"] * rS * r2 + m["lPQP2"] * rP * r2
        + m["lP12_3"] * r1 * r2 + m["lP12_4"] * (zr * zr + zi * zi)
        + m["lP12_5r"] * (zr * zr - zi * zi) + m["lP12_5i"] * 2 * zr * zi
        + 2 * (lin[0] * zr + lin[1] * zi)
        # 2 Re(conj(l) conj(h1) h2): conj(h1) h2 = (h1r h2r + h1i h2i) + i (h1r h2i - h1i h2r)
        + 2 * (m["lHP12_4r"] * (h1r * h2r + h1i * h2i) + m["lHP12_4i"] * (h1r * h2i - h1i * h2r))
    )
    nn = sum(a * a for a in xs)
    if nn == 0:
        raise ValueError("zero configuration")
    return v / (nn * nn)


def certify(c: dict, active, *, seed: int = 0, n_random: int = 96, polish: bool = True) -> dict:
    lb = lower_bound(c, active)
    ub = upper_bound(c, active, lb, seed=seed, n_random=n_random, polish=polish)
    return {"lb": lb["lb"], "ub": ub["ub"], "face": lb["face"], "x_ub": ub["x"]}


def evaluate_v4(c: dict, active, x15: np.ndarray) -> float:
    """V4 at a 15-vector (inactive components ignored); no normalisation."""
    q = Quartic(c, active)
    return float(q.values(q.embed(np.asarray(x15, dtype=float))[None, :])[0])
