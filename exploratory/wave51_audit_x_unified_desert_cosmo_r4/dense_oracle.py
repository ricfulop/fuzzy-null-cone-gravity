"""Independent colour-explicit dense two-loop RGE oracle (Wave 51 Track 10 audit, probe B).

Source formulas: M. Luo, H. Wang and Y. Xiao, hep-ph/0211440v3 ("LWX"):
  gauge eq. (30)-(31), Yukawa eqs. (33)-(36), quartic eqs. (38)-(61),
  semi-simple substitution rules of Sec. VI (eqs. 106-124),
  dimensionful couplings through the non-propagating dummy scalar of eq. (21)
  (internal sums run over propagating scalars only; the dummy has no gauge charge,
  no Yukawa coupling and no wave-function renormalisation).
Conventions (LWX eq. 2): real scalars phi_a, two-component Weyl fermions (kappa = 1/2),
  L = -1/2 (Y^a_jk psi_j psi_k phi_a + h.c.) - 1/4! lambda_abcd phi^4,
  scalar generators theta (imaginary antisymmetric), fermion generators t (hermitian),
  gauge invariance  Y^b theta_ba + Y^a t + t^* Y^a = 0  (LWX eq. 17).
Every colour and SU(2) component is an explicit tensor index. The field layout, generators,
coupling-tensor construction (polarisation of the written potential) and the beta functions
are this lane's own code; nothing is imported from the audited lane.

Model: the audited C1a-N1 Lagrangian as documented by the audited lane (field content,
Yukawa operators and the 32-quartic + 15-relevant potential basis), rebuilt here from the
written operators in terms of complex fields.
"""
from __future__ import annotations

from dataclasses import dataclass, field
from fractions import Fraction
from itertools import combinations_with_replacement, permutations, product
import math

import numpy as np

KAPPA = 0.5
SQ35 = math.sqrt(3.0 / 5.0)
RT2 = math.sqrt(2.0)
GROUPS = ("U1", "SU2", "SU3")
C2G = (0.0, 2.0, 3.0)
DIMG = (1, 3, 8)
PERMS4 = tuple(permutations(range(4)))

STATE_GAUGE = ("g1", "g2", "g3")
STATE_YUK = (
    "yt", "yQ", "d11", "d12", "d21", "d22", "ytau", "yPQ", "yPQd",
    "yu1_r", "yu1_i", "yu2_r", "yu2_i", "yn1_r", "yn1_i", "yn2_r", "yn2_i",
)
STATE_QUART = (
    "lH", "lHS", "lS", "lPQ", "lHPQ", "lSPQ",
    "lP1", "lHP1_3", "lHP1_4", "lSP1", "lPQP1",
    "lP2", "lHP2_3", "lHP2_4", "lSP2", "lPQP2",
    "lP12_3", "lP12_4", "lP12_5r", "lP12_5i",
    "lP12_6r", "lP12_6i", "lP12_7r", "lP12_7i",
    "lHP12_3r", "lHP12_3i", "lHP12_4r", "lHP12_4i",
    "lSP12_r", "lSP12_i", "lPQP12_r", "lPQP12_i",
)
STATE_RELEVANT = (
    "mu3", "muHS", "muSPQ", "muSP1", "muSP2", "muSP12_r", "muSP12_i",
    "mH2", "mS2", "mP2", "mP12", "mP22", "m12_r", "m12_i", "tS",
)
DIMLESS = STATE_GAUGE + STATE_YUK + STATE_QUART

PHASES = {
    "SM": (False, 0, 0, False, False, False),
    "SM_S": (True, 0, 0, False, False, False),
    "SM_S_Phi1": (True, 0, 0, False, True, False),
    "SM_S_2D": (True, 2, 0, False, False, False),
    "SM_S_2D_Phi1": (True, 2, 0, False, True, False),
    "SM_S_2D_Phi1_Phi2": (True, 2, 0, False, True, True),
    "SM_S_2D_2Q_Phi1_Phi2": (True, 2, 2, False, True, True),
    "FULL_UV": (True, 2, 2, True, True, True),
}


# ---------------------------------------------------------------------------
# Group theory (own)
# ---------------------------------------------------------------------------
def su2_fundamental() -> list[np.ndarray]:
    s1 = np.array([[0, 1], [1, 0]], dtype=complex)
    s2 = np.array([[0, -1j], [1j, 0]], dtype=complex)
    s3 = np.array([[1, 0], [0, -1]], dtype=complex)
    return [0.5 * s for s in (s1, s2, s3)]


def su3_fundamental() -> list[np.ndarray]:
    lam = np.zeros((8, 3, 3), dtype=complex)
    lam[0][0, 1] = lam[0][1, 0] = 1
    lam[1][0, 1], lam[1][1, 0] = -1j, 1j
    lam[2][0, 0], lam[2][1, 1] = 1, -1
    lam[3][0, 2] = lam[3][2, 0] = 1
    lam[4][0, 2], lam[4][2, 0] = -1j, 1j
    lam[5][1, 2] = lam[5][2, 1] = 1
    lam[6][1, 2], lam[6][2, 1] = -1j, 1j
    lam[7] = np.diag([1, 1, -2]) / math.sqrt(3.0)
    return [0.5 * m for m in lam]


def structure_constants(fund: list[np.ndarray]) -> np.ndarray:
    """f^{ABC} = -2 i Tr([T^A, T^B] T^C) for generators normalised to Tr(T^A T^B) = delta/2."""
    n = len(fund)
    f = np.zeros((n, n, n))
    for a in range(n):
        for b in range(n):
            com = fund[a] @ fund[b] - fund[b] @ fund[a]
            for c in range(n):
                f[a, b, c] = float((-2j * np.trace(com @ fund[c])).real)
    return f


@dataclass(frozen=True)
class Weyl:
    name: str
    su3: str        # "1", "3" or "3b"
    su2: int        # 1 or 2
    y: Fraction     # hypercharge (Q = T3 + Y)


@dataclass(frozen=True)
class CScalar:
    name: str
    su2: int
    y: Fraction


@dataclass(frozen=True)
class RScalar:
    name: str


def phase_content(key: tuple) -> tuple[list[Weyl], list]:
    """Field content of one threshold phase key = (has_S, nD, nQ, has_PQ, has_Phi1, has_Phi2)."""
    has_s, n_d, n_q, has_pq, has_p1, has_p2 = key
    F = Fraction
    ferm: list[Weyl] = []
    for gen in (1, 2, 3):
        ferm += [
            Weyl(f"Q{gen}", "3", 2, F(1, 6)), Weyl(f"uc{gen}", "3b", 1, F(-2, 3)),
            Weyl(f"dc{gen}", "3b", 1, F(1, 3)), Weyl(f"L{gen}", "1", 2, F(-1, 2)),
            Weyl(f"ec{gen}", "1", 1, F(1)), Weyl(f"nc{gen}", "1", 1, F(0)),
        ]
    for i in range(1, n_d + 1):
        ferm += [Weyl(f"DL{i}", "3", 1, F(-1, 3)), Weyl(f"DRc{i}", "3b", 1, F(1, 3))]
    for i in range(1, n_q + 1):
        ferm += [Weyl(f"QL{i}", "3", 2, F(1, 6)), Weyl(f"QRc{i}", "3b", 2, F(-1, 6))]
    scal: list = [CScalar("H", 2, F(1, 2))]
    if has_p1:
        scal.append(CScalar("Phi1", 2, F(1, 2)))
    if has_p2:
        scal.append(CScalar("Phi2", 2, F(1, 2)))
    if has_s:
        scal.append(RScalar("S"))
    if has_pq:
        scal.append(CScalar("P", 1, F(0)))
    return ferm, scal


# ---------------------------------------------------------------------------
# Exact rational pure-gauge coefficients (GUT-normalised g1)
# ---------------------------------------------------------------------------
def _dyn_c2(rep: str, n2: int, y: Fraction) -> tuple[list[Fraction], list[Fraction]]:
    """Per-group (Dynkin index per complex/Weyl multiplet, quadratic Casimir)."""
    n3 = 1 if rep == "1" else 3
    t3 = Fraction(0) if rep == "1" else Fraction(1, 2)
    c3 = Fraction(0) if rep == "1" else Fraction(4, 3)
    t2 = Fraction(1, 2) if n2 == 2 else Fraction(0)
    c2 = Fraction(3, 4) if n2 == 2 else Fraction(0)
    q2 = Fraction(3, 5) * y * y
    dyn = [q2 * n3 * n2, t2 * n3, t3 * n2]
    cas = [q2, c2, c3]
    return dyn, cas


def exact_gauge_coefficients(key: tuple) -> tuple[list[Fraction], list[list[Fraction]]]:
    """Exact one-loop b_i and two-loop pure-gauge b_ij (beta_gi = g_i^3 [b_i + sum_j b_ij g_j^2 /(16pi^2)] /(16pi^2))."""
    ferm, scal = phase_content(key)
    kap = Fraction(1, 2)
    c2g = [Fraction(0), Fraction(2), Fraction(3)]
    s2f = [Fraction(0)] * 3
    s2s = [Fraction(0)] * 3
    cross_f = [[Fraction(0)] * 3 for _ in range(3)]   # sum C2_l(R) S2_k(R)
    cross_s = [[Fraction(0)] * 3 for _ in range(3)]
    for w in ferm:
        dyn, cas = _dyn_c2(w.su3, w.su2, w.y)
        for k in range(3):
            s2f[k] += dyn[k]
            for l in range(3):
                cross_f[k][l] += cas[l] * dyn[k]
    for s in scal:
        if isinstance(s, RScalar):
            continue
        dyn, cas = _dyn_c2("1", s.su2, s.y)
        for k in range(3):
            s2s[k] += 2 * dyn[k]          # real-scalar Dynkin index = 2 x complex
            for l in range(3):
                cross_s[k][l] += cas[l] * 2 * dyn[k]
    b1 = [
        -Fraction(11, 3) * c2g[k] + Fraction(4, 3) * kap * s2f[k] + Fraction(1, 6) * s2s[k]
        for k in range(3)
    ]
    b2 = [[Fraction(0)] * 3 for _ in range(3)]
    for k in range(3):
        for l in range(3):
            v = 4 * kap * cross_f[k][l] + 2 * cross_s[k][l]
            if k == l:
                v += (
                    -Fraction(34, 3) * c2g[k] ** 2
                    + kap * Fraction(20, 3) * c2g[k] * s2f[k]
                    + Fraction(1, 3) * c2g[k] * s2s[k]
                )
            b2[k][l] = v
    return b1, b2


# ---------------------------------------------------------------------------
# Dense model: explicit components, generators, coupling bases
# ---------------------------------------------------------------------------
def _realify_generator(T: np.ndarray) -> np.ndarray:
    """Real-scalar generator theta for a complex multiplet with hermitian T.

    Layout: phi_j = (r_{2j} + i r_{2j+1}) / sqrt(2).  delta phi = i eps T phi  <=>  delta r = i eps theta r.
    """
    d = T.shape[0]
    C = np.zeros((d, 2 * d), dtype=complex)
    for j in range(d):
        C[j, 2 * j] = 1.0 / RT2
        C[j, 2 * j + 1] = 1j / RT2
    M = np.zeros((2 * d, 2 * d))
    for m in range(2 * d):
        w = 1j * (T @ C[:, m])
        M[0::2, m] = RT2 * w.real
        M[1::2, m] = RT2 * w.imag
    return -1j * M


@dataclass
class DenseModel:
    key: tuple
    with_dummy: bool = True
    ferm: list = field(default_factory=list)
    scal: list = field(default_factory=list)

    def __post_init__(self) -> None:
        self.ferm, self.scal = phase_content(self.key)
        # ---- fermion components (colour-major, then SU(2)) ----
        self.f_off: dict[str, int] = {}
        nf = 0
        for w in self.ferm:
            self.f_off[w.name] = nf
            nf += (1 if w.su3 == "1" else 3) * w.su2
        self.nf = nf
        # ---- scalar components ----
        self.s_off: dict[str, int] = {}
        ns = 0
        for s in self.scal:
            self.s_off[s.name] = ns
            ns += 1 if isinstance(s, RScalar) else 2 * s.su2
        self.ns = ns
        self.ne = ns + (1 if self.with_dummy else 0)
        self.dummy = ns if self.with_dummy else None
        self._build_generators()
        self._build_yukawa_basis()
        self._build_scalar_basis()

    # ---------------- generators ----------------
    def _build_generators(self) -> None:
        t2f = su2_fundamental()
        t3f = su3_fundamental()
        t3b = [-m.conj() for m in t3f]
        nf, ns = self.nf, self.ns
        tf = [np.zeros((1, nf, nf), complex), np.zeros((3, nf, nf), complex), np.zeros((8, nf, nf), complex)]
        for w in self.ferm:
            o = self.f_off[w.name]
            n3 = 1 if w.su3 == "1" else 3
            d = n3 * w.su2
            sl = slice(o, o + d)
            tf[0][0, sl, sl] = SQ35 * float(w.y) * np.eye(d)
            if w.su2 == 2:
                for A in range(3):
                    tf[1][A, sl, sl] = np.kron(np.eye(n3), t2f[A])
            if n3 == 3:
                gens = t3f if w.su3 == "3" else t3b
                for A in range(8):
                    tf[2][A, sl, sl] = np.kron(gens[A], np.eye(w.su2))
        th = [np.zeros((1, ns, ns), complex), np.zeros((3, ns, ns), complex), np.zeros((8, ns, ns), complex)]
        for s in self.scal:
            if isinstance(s, RScalar):
                continue
            o = self.s_off[s.name]
            d = 2 * s.su2
            sl = slice(o, o + d)
            th[0][0, sl, sl] = _realify_generator(SQ35 * float(s.y) * np.eye(s.su2))
            if s.su2 == 2:
                for A in range(3):
                    th[1][A, sl, sl] = _realify_generator(t2f[A])
        self.tf = tf
        self.th = th
        self.fstruct = [np.zeros((1, 1, 1)), structure_constants(t2f), structure_constants(t3f)]
        # group invariants over the full content (unabsorbed generators)
        self.c2f_k = [np.einsum("Aij,Ajk->ik", t, t).real for t in tf]
        self.c2s_k = [np.einsum("Aij,Ajk->ik", t, t).real for t in th]
        self.s2f = [float(np.trace(self.c2f_k[k]) / DIMG[k]) for k in range(3)]
        self.s2s = [float(np.trace(self.c2s_k[k]) / DIMG[k]) for k in range(3)]

    # ---------------- Yukawa operators ----------------
    def _scalar_form(self, sname: str, comp: str) -> dict[int, complex]:
        """Linear form of a complex scalar component in the real fields: e.g. H0 = (r2 + i r3)/sqrt2."""
        o = self.s_off[sname]
        conj = comp.endswith("*")
        c = comp.rstrip("*")
        j = {"up": 0, "dn": 1, "s": 0}[c]
        sgn = -1.0 if conj else 1.0
        return {o + 2 * j: 1.0 / RT2, o + 2 * j + 1: sgn * 1j / RT2}

    def _f_index(self, fname: str, colour: int, iso: int) -> int:
        w = next(x for x in self.ferm if x.name == fname)
        return self.f_off[fname] + colour * w.su2 + iso

    def _yuk_op(self, kind: str, left: str, right: str, sname: str) -> np.ndarray:
        """Tensor Y^a_jk of the operator  O psi psi  with L = -(coupling) O + h.c."""
        Y = np.zeros((self.ns, self.nf, self.nf), complex)
        wl = next(x for x in self.ferm if x.name == left)
        n_col = 1 if wl.su3 == "1" else 3
        terms = []
        if kind == "up":      # (u_L X^0 - d_L X^+) f^c
            terms = [(0, "dn", 1.0), (1, "up", -1.0)]
        elif kind == "dn":    # (u_L X^{+*} + d_L X^{0*}) f^c
            terms = [(0, "up*", 1.0), (1, "dn*", 1.0)]
        elif kind == "pq":    # P^* D_L f^c
            terms = [(0, "s*", 1.0)]
        for c in range(n_col):
            jr = self._f_index(right, c, 0)
            for iso, comp, sg in terms:
                jl = self._f_index(left, c, iso)
                for a, wa in self._scalar_form(sname, comp).items():
                    Y[a, jl, jr] += sg * wa
                    Y[a, jr, jl] += sg * wa
        return Y

    def _build_yukawa_basis(self) -> None:
        has_s, n_d, n_q, has_pq, has_p1, has_p2 = self.key
        ops: dict[str, np.ndarray] = {}
        ops["yt"] = self._yuk_op("up", "Q3", "uc3", "H")
        ops["d11"] = self._yuk_op("dn", "Q3", "dc3", "H")
        ops["ytau"] = self._yuk_op("dn", "L3", "ec3", "H")
        if n_d:
            ops["d12"] = self._yuk_op("dn", "Q3", "DRc1", "H")
        if n_q:
            ops["yQ"] = self._yuk_op("up", "QL1", "uc3", "H")
            ops["d21"] = self._yuk_op("dn", "QL1", "dc3", "H")
            if n_d:
                ops["d22"] = self._yuk_op("dn", "QL1", "DRc1", "H")
        if has_pq and n_d:
            ops["yPQ"] = self._yuk_op("pq", "DL1", "DRc1", "P")
            ops["yPQd"] = self._yuk_op("pq", "DL1", "dc3", "P")
        for tag, nm, on in (("1", "Phi1", has_p1), ("2", "Phi2", has_p2)):
            if on:
                yu = self._yuk_op("up", "Q2", "uc2", nm)
                yn = self._yuk_op("up", "L2", "nc2", nm)
                ops[f"yu{tag}_r"], ops[f"yu{tag}_i"] = yu, 1j * yu
                ops[f"yn{tag}_r"], ops[f"yn{tag}_i"] = yn, 1j * yn
        self.yuk_names = [n for n in STATE_YUK if n in ops]
        self.yuk_basis = np.stack([ops[n] for n in self.yuk_names])
        support = np.any(np.abs(self.yuk_basis) > 0, axis=(0, 1, 2)) | np.any(np.abs(self.yuk_basis) > 0, axis=(0, 1, 3))
        self.fy = np.flatnonzero(support)
        # projection: real least squares on stacked real/imag parts
        B = self.yuk_basis.reshape(len(self.yuk_names), -1)
        self._yuk_design = np.concatenate([B.real, B.imag], axis=1).T
        self._yuk_pinv = np.linalg.pinv(self._yuk_design)

    # ---------------- scalar potential operators ----------------
    def _fields(self, X: np.ndarray) -> dict:
        """Complex/real fields from a batch of real field vectors X (N, ne)."""
        def cplx(name: str, n: int) -> list[np.ndarray] | None:
            if name not in self.s_off:
                return None
            o = self.s_off[name]
            return [(X[:, o + 2 * j] + 1j * X[:, o + 2 * j + 1]) / RT2 for j in range(n)]
        out = {
            "H": cplx("H", 2), "Phi1": cplx("Phi1", 2), "Phi2": cplx("Phi2", 2),
            "P": cplx("P", 1),
            "S": X[:, self.s_off["S"]] if "S" in self.s_off else None,
            "d": X[:, self.dummy] if self.with_dummy else None,
        }
        return out

    @staticmethod
    def _dot(u, v):
        return sum(np.conj(a) * b for a, b in zip(u, v))

    def _operator_values(self, X: np.ndarray) -> dict[str, np.ndarray]:
        f = self._fields(X)
        H, P1, P2, S, P, d = f["H"], f["Phi1"], f["Phi2"], f["S"], f["P"], f["d"]
        dot = self._dot
        HH = dot(H, H).real
        v: dict[str, np.ndarray] = {"lH": HH ** 2}
        if S is not None:
            v["lHS"] = 0.5 * HH * S ** 2
            v["lS"] = 0.25 * S ** 4
        if P is not None:
            PP = (np.conj(P[0]) * P[0]).real
            v["lPQ"] = PP ** 2
            v["lHPQ"] = HH * PP
            if S is not None:
                v["lSPQ"] = 0.5 * S ** 2 * PP
        for tag, Phi in (("1", P1), ("2", P2)):
            if Phi is None:
                continue
            pp = dot(Phi, Phi).real
            hp = dot(H, Phi)
            v[f"lP{tag}"] = pp ** 2
            v[f"lHP{tag}_3"] = HH * pp
            v[f"lHP{tag}_4"] = (np.conj(hp) * hp).real
            if S is not None:
                v[f"lSP{tag}"] = 0.5 * S ** 2 * pp
            if P is not None:
                v[f"lPQP{tag}"] = (np.conj(P[0]) * P[0]).real * pp
        if P1 is not None and P2 is not None:
            p11, p22 = dot(P1, P1).real, dot(P2, P2).real
            z12 = dot(P1, P2)
            h1, h2 = dot(H, P1), dot(H, P2)
            v["lP12_3"] = p11 * p22
            v["lP12_4"] = (np.conj(z12) * z12).real
            v["lP12_5r"] = (z12 * z12).real
            v["lP12_5i"] = (z12 * z12).imag
            v["lP12_6r"] = 2.0 * p11 * z12.real
            v["lP12_6i"] = 2.0 * p11 * z12.imag
            v["lP12_7r"] = 2.0 * p22 * z12.real
            v["lP12_7i"] = 2.0 * p22 * z12.imag
            v["lHP12_3r"] = 2.0 * HH * z12.real
            v["lHP12_3i"] = 2.0 * HH * z12.imag
            v["lHP12_4r"] = 2.0 * (np.conj(h1) * h2).real
            v["lHP12_4i"] = 2.0 * (np.conj(h1) * h2).imag
            if S is not None:
                v["lSP12_r"] = S ** 2 * z12.real
                v["lSP12_i"] = S ** 2 * z12.imag
            if P is not None:
                PP = (np.conj(P[0]) * P[0]).real
                v["lPQP12_r"] = 2.0 * PP * z12.real
                v["lPQP12_i"] = 2.0 * PP * z12.imag
        if d is not None:
            # dimensionful couplings, made homogeneous of degree four with the dummy d
            if S is not None:
                v["mu3"] = S ** 3 * d / 6.0
                v["muHS"] = S * HH * d
                if P is not None:
                    v["muSPQ"] = S * (np.conj(P[0]) * P[0]).real * d
                if P1 is not None:
                    v["muSP1"] = S * dot(P1, P1).real * d
                if P2 is not None:
                    v["muSP2"] = S * dot(P2, P2).real * d
                if P1 is not None and P2 is not None:
                    z12 = dot(P1, P2)
                    v["muSP12_r"] = 2.0 * S * z12.real * d
                    v["muSP12_i"] = 2.0 * S * z12.imag * d
            v["mH2"] = HH * d ** 2
            if S is not None:
                v["mS2"] = 0.5 * S ** 2 * d ** 2
            if P is not None:
                v["mP2"] = (np.conj(P[0]) * P[0]).real * d ** 2
            if P1 is not None:
                v["mP12"] = dot(P1, P1).real * d ** 2
            if P2 is not None:
                v["mP22"] = dot(P2, P2).real * d ** 2
            if P1 is not None and P2 is not None:
                z12 = dot(P1, P2)
                v["m12_r"] = 2.0 * z12.real * d ** 2
                v["m12_i"] = 2.0 * z12.imag * d ** 2
            if S is not None:
                v["tS"] = S * d ** 3
        return {k: np.asarray(val, dtype=float) for k, val in v.items()}

    def _build_scalar_basis(self) -> None:
        """lambda_abcd = d^4 V / dphi_a dphi_b dphi_c dphi_d by exact polarisation of each operator."""
        ne = self.ne
        tuples = list(combinations_with_replacement(range(ne), 4))
        signs = np.array([(1,) + s for s in product((1, -1), repeat=3)], dtype=float)  # (8, 4)
        prod_sign = np.prod(signs, axis=1)
        T = np.array(tuples)
        X = np.zeros((len(tuples), 8, ne))
        for slot in range(4):
            np.add.at(X, (np.arange(len(tuples))[:, None], np.arange(8)[None, :], T[:, slot][:, None]),
                      signs[None, :, slot])
        vals = self._operator_values(X.reshape(-1, ne))
        order = [n for n in STATE_QUART + STATE_RELEVANT if n in vals]
        self.sc_names = order
        basis = np.zeros((len(order), ne, ne, ne, ne))
        for i, nm in enumerate(order):
            lam_t = (vals[nm].reshape(len(tuples), 8) @ prod_sign) / 8.0
            for t, val in zip(tuples, lam_t):
                if val != 0.0:
                    for p in set(permutations(t)):
                        basis[(i,) + p] = val
        self.sc_basis = basis
        flat = basis.reshape(len(order), -1)
        mask = np.ones(ne ** 4, dtype=bool)
        n_dummy = np.zeros((ne,) * 4, dtype=int)
        if self.with_dummy:
            mask[np.ravel_multi_index((ne - 1,) * 4, (ne,) * 4)] = False   # cosmological constant entry
            for ax in range(4):
                idx = [slice(None)] * 4
                idx[ax] = ne - 1
                n_dummy[tuple(idx)] += 1
        self._sc_mask = mask
        self._sc_quartic_entries = (n_dummy.reshape(-1) == 0)[mask]
        self._sc_pinv = np.linalg.pinv(flat[:, mask].T)
        self.n_dimless_sc = sum(1 for n in order if n in STATE_QUART)

    # ---------------- state <-> tensors ----------------
    def tensors(self, state: dict[str, float]) -> tuple[np.ndarray, np.ndarray, np.ndarray]:
        g = np.array([float(state.get(n, 0.0)) for n in STATE_GAUGE])
        cy = np.array([float(state.get(n, 0.0)) for n in self.yuk_names])
        Y = np.tensordot(cy, self.yuk_basis, axes=(0, 0))
        cs = np.array([float(state.get(n, 0.0)) for n in self.sc_names])
        lam = np.tensordot(cs, self.sc_basis, axes=(0, 0))
        return g, Y, lam

    @staticmethod
    def _rel(res: np.ndarray, ref: np.ndarray) -> float:
        if res.size == 0:
            return 0.0
        scale = float(np.max(np.abs(ref)))
        return float(np.max(np.abs(res))) / scale if scale > 0.0 else float(np.max(np.abs(res)))

    def project_yukawa(self, bY: np.ndarray) -> tuple[dict[str, float], dict[str, float]]:
        """Least-squares coupling betas; closure = part of the tensor outside the coupling basis."""
        vec = bY.reshape(-1)
        rhs = np.concatenate([vec.real, vec.imag])
        coef = self._yuk_pinv @ rhs
        res = self._yuk_design @ coef - rhs
        return dict(zip(self.yuk_names, map(float, coef))), {"yukawa_rel": self._rel(res, rhs)}

    def project_scalar(self, blam: np.ndarray) -> tuple[dict[str, float], dict[str, float]]:
        vec = blam.reshape(-1)[self._sc_mask]
        coef = self._sc_pinv @ vec
        flat = self.sc_basis.reshape(len(self.sc_names), -1)[:, self._sc_mask]
        res = flat.T @ coef - vec
        q = self._sc_quartic_entries
        return dict(zip(self.sc_names, map(float, coef))), {
            "quartic_rel": self._rel(res[q], vec[q]),
            "relevant_rel": self._rel(res[~q], vec[~q]),
        }


# ---------------------------------------------------------------------------
# LWX two-loop beta functions in dense form
# ---------------------------------------------------------------------------
def trpair(X: np.ndarray, Z: np.ndarray) -> np.ndarray:
    """out[a, b, c, d] = Tr(X[a, b] @ Z[c, d]) as one matrix product."""
    p, q = X.shape[:2], Z.shape[:2]
    n = X.shape[-1]
    out = X.reshape(p[0] * p[1], n * n) @ np.swapaxes(Z, -1, -2).reshape(q[0] * q[1], n * n).T
    return out.reshape(p + q)


def sandwich(Lb: np.ndarray, Ma: np.ndarray, Rb: np.ndarray) -> np.ndarray:
    """out[a] = sum_b Lb[b] @ Ma[a] @ Rb[b] (batched matmul)."""
    return np.matmul(np.matmul(Lb[:, None], Ma[None]), Rb[:, None]).sum(axis=0)


def sym4(T: np.ndarray) -> np.ndarray:
    """Sum over all 24 permutations of the four indices."""
    out = np.zeros_like(T)
    for p in PERMS4:
        out = out + np.transpose(T, p)
    return out


def _legs(M: np.ndarray, lam: np.ndarray) -> np.ndarray:
    """sum_i X(i) lam_abcd = M_ae lam_ebcd + M_be lam_aecd + M_ce lam_abed + M_de lam_abce."""
    return (
        np.einsum("ae,ebcd->abcd", M, lam) + np.einsum("be,aecd->abcd", M, lam)
        + np.einsum("ce,abed->abcd", M, lam) + np.einsum("de,abce->abcd", M, lam)
    )


def _pad2(M: np.ndarray, ne: int) -> np.ndarray:
    out = np.zeros((ne, ne), dtype=M.dtype)
    out[:M.shape[0], :M.shape[1]] = M
    return out


def _pad4(T: np.ndarray, ne: int) -> np.ndarray:
    out = np.zeros((ne,) * 4, dtype=T.dtype)
    out[:T.shape[0], :T.shape[1], :T.shape[2], :T.shape[3]] = T
    return out


def lwx_betas(
    model: DenseModel, g: np.ndarray, Y: np.ndarray, lam: np.ndarray,
    *, compact: bool = True, drop: frozenset = frozenset(),
) -> dict:
    """One- and two-loop LWX beta functions (no 1/(16 pi^2) factors), dense in every index.

    ``drop`` names two-loop term classes to omit (mutation controls only; empty in every measurement).
    """
    ns, ne = model.ns, model.ne
    kap = KAPPA
    g = np.asarray(g, dtype=float)
    g2 = g * g
    ps = slice(0, ns)

    # ---------------- group objects (absorbed couplings and per-group pieces) ----------------
    th_k = [model.th[k] for k in range(3)]
    tf_k = [model.tf[k] for k in range(3)]
    fsel = model.fy if compact else np.arange(model.nf)
    if compact:
        for k in range(3):
            off = np.delete(np.arange(model.nf), fsel)
            assert np.max(np.abs(tf_k[k][:, fsel][:, :, off]), initial=0.0) == 0.0
    th = np.concatenate([g[k] * th_k[k] for k in range(3)], axis=0)             # (12, ns, ns)
    tt = np.concatenate([g[k] * tf_k[k][:, fsel][:, :, fsel] for k in range(3)], axis=0)
    ttc = tt.conj()
    C2S = np.einsum("Aij,Ajk->ik", th, th).real
    C2F = np.einsum("Aij,Ajk->ik", tt, tt).real
    C2S_k = model.c2s_k
    C2F_kc = [m[np.ix_(fsel, fsel)] for m in model.c2f_k]
    s2f, s2s = model.s2f, model.s2s

    # ---------------- gauge (eq. 30 + Sec. VI rules 106-110) ----------------
    Yf = Y[:, fsel][:, :, fsel]
    Yc = Yf.conj()
    YYd_sum = np.einsum("aij,ajk->ik", Yf, Yc)          # Y^a Y^{+a}
    bg1 = np.zeros(3)
    bg2 = np.zeros(3)
    for k in range(3):
        bg1[k] = g[k] ** 3 * (-11.0 / 3.0 * C2G[k] + 4.0 / 3.0 * kap * s2f[k] + 1.0 / 6.0 * s2s[k])
        v = g2[k] * (-34.0 / 3.0 * C2G[k] ** 2 + kap * 20.0 / 3.0 * C2G[k] * s2f[k] + 1.0 / 3.0 * C2G[k] * s2s[k])
        for l in range(3):
            v += g2[l] * (
                4.0 * kap * float(np.trace(model.c2f_k[l] @ model.c2f_k[k]))
                + 2.0 * float(np.trace(C2S_k[l] @ C2S_k[k]))
            ) / DIMG[k]
        y4 = float(np.trace(C2F_kc[k] @ YYd_sum).real) / DIMG[k]
        bg2[k] = g[k] ** 3 * ((0.0 if "G2_pure" in drop else v) - (0.0 if "G2_y4" in drop else 2.0 * kap * y4))

    # ---------------- Yukawa building blocks ----------------
    Y2F = np.einsum("bij,bjk->ik", Yc, Yf)              # Y^{+b} Y^b
    Y2Fp = np.einsum("bij,bjk->ik", Yf, Yc)             # Y^b Y^{+b}
    N = np.einsum("aij,bjk->abik", Yf, Yc)              # Y^a Y^{+b}
    Nd = np.einsum("aij,bjk->abik", Yc, Yf)             # Y^{+a} Y^b
    trNd = np.einsum("abii->ab", Nd)
    Y2S = (0.5 * (trNd + trNd.T)).real
    H2S = (0.5 * (np.einsum("abij,ji->ab", N, Y2Fp) + np.einsum("abij,ji->ab", Nd, Y2F))).real
    Hb2S = (0.5 * (np.einsum("acij,bcji->ab", N, N) + np.einsum("acij,bcji->ab", Nd, Nd))).real
    trCN = np.einsum("ij,abji->ab", C2F, N)
    Y2FS = (0.5 * (trCN + trCN.T)).real
    lam_p = lam[ps, ps, ps, ps]
    L2S = np.einsum("acde,bcde->ab", lam_p, lam_p) / 6.0
    T = sandwich(Yf, Yc, Yf)                            # sum_b Y^b Y^{+c} Y^b

    def ac(Mat, Yt):
        return np.einsum("ij,ajk->aik", Mat, Yt) + np.einsum("aij,jk->aik", Yt, Mat)

    def lmul(Mat, Yt):
        return np.einsum("ij,ajk->aik", Mat, Yt)

    def rmul(Yt, Mat):
        return np.einsum("aij,jk->aik", Yt, Mat)

    def smix(Ms, Yt):
        return np.einsum("ab,bij->aij", Ms, Yt)

    # one loop (eq. 33)
    bY1 = (
        0.5 * (lmul(Y2Fp, Yf) + rmul(Yf, Y2F)) + 2.0 * T + 2.0 * kap * smix(Y2S, Yf) - 3.0 * ac(C2F, Yf)
    )

    # two loops (eq. 35 with Sec. VI rules)
    D = Nd - np.transpose(Nd, (1, 0, 2, 3))             # D_cb = Y^{+c}Y^b - Y^{+b}Y^c
    nsq = ns * ns
    t01 = 2.0 * sandwich(N.reshape(nsq, *N.shape[2:]), Yf, D.reshape(nsq, *D.shape[2:]))
    Mmid = lmul(Y2F, Yc) + rmul(Yc, Y2Fp)
    t02 = -sandwich(Yf, Mmid, Yf)
    P1 = np.einsum("bij,jk,bkl->il", Yf, Y2F, Yc)
    P2 = np.einsum("bij,jk,bkl->il", Yc, Y2Fp, Yf)
    t03 = -0.125 * (lmul(P1, Yf) + rmul(Yf, P2))
    t04 = -4.0 * kap * smix(Y2S, T)
    t05 = -2.0 * kap * smix(Hb2S, Yf)
    Q1 = np.einsum("bc,bcij->ij", Y2S, N)
    Q2 = np.einsum("bc,cbij->ij", Y2S, Nd)
    t06 = -1.5 * kap * (lmul(Q1, Yf) + rmul(Yf, Q2))
    t07 = -3.0 * kap * smix(H2S, Yf)
    t08 = -2.0 * np.einsum("abcd,bcik,dkl->ail", lam_p, N, Yf, optimize=True)
    t09 = 0.5 * smix(L2S, Yf)
    t10 = 3.0 * ac(C2F, T)
    acYd = ac(C2F, Yc)
    t11 = 5.0 * sandwich(Yf, acYd, Yf)
    t12 = -1.75 * (lmul(C2F @ Y2Fp, Yf) + rmul(Yf, Y2F @ C2F))
    P3 = np.einsum("bij,jk,bkl->il", Yf, C2F, Yc)
    P4 = np.einsum("bij,jk,bkl->il", Yc, C2F, Yf)
    t13 = -0.25 * (lmul(P3, Yf) + rmul(Yf, P4))
    # H_2t^a = t^{A*} Y^a (Y^{+b} t^{A*} Y^b) + (Y^b t^A Y^{+b}) Y^a t^A   (LWX eq. 36)
    K_A = sandwich(Yc, ttc, Yf)
    J_A = sandwich(Yf, tt, Yc)
    h2t = (
        sandwich(ttc, Yf, K_A) + sandwich(J_A, Yf, tt)
    )
    t14 = 6.0 * h2t
    t15 = 10.0 * kap * smix(Y2FS, Yf)
    t16 = 6.0 * (sandwich(Yf, Yc, smix(C2S, Yf)) - 2.0 * smix(C2S, T))
    R1 = np.einsum("bc,bcij->ij", C2S, N)
    R2 = np.einsum("bc,cbij->ij", C2S, Nd)
    t17 = 4.5 * (lmul(R1, Yf) + rmul(Yf, R2))
    t18 = -1.5 * ac(C2F @ C2F, Yf)
    t19 = 6.0 * smix(C2S, ac(C2F, Yf))
    XF = sum(
        g2[k] ** 2 * (-97.0 / 6.0 * C2G[k] + 10.0 / 3.0 * kap * s2f[k] + 11.0 / 12.0 * s2s[k]) * C2F_kc[k]
        for k in range(3)
    )
    t20 = ac(XF, Yf)
    t21 = -10.5 * smix(C2S @ C2S, Yf)
    WS = sum(
        g2[k] ** 2 * (49.0 / 4.0 * C2G[k] - 2.0 * kap * s2f[k] - 0.25 * s2s[k]) * C2S_k[k]
        for k in range(3)
    )
    t22 = smix(WS, Yf)
    y_terms = {
        "t01": t01, "t02": t02, "t03": t03, "t04": t04, "t05": t05, "t06": t06, "t07": t07, "t08": t08,
        "t09": t09, "t10": t10, "t11": t11, "t12": t12, "t13": t13, "t14": t14, "t15": t15, "t16": t16,
        "t17": t17, "t18": t18, "t19": t19, "t20": t20, "t21": t21, "t22": t22,
    }
    bY2c = sum(v for k, v in y_terms.items() if "Y2_" + k not in drop)

    def unc(Yt):
        out = np.zeros((ns, model.nf, model.nf), complex)
        out[np.ix_(np.arange(ns), fsel, fsel)] = Yt
        return out

    bY1_full, bY2_full = unc(bY1), unc(bY2c)

    # ---------------- quartic (eqs. 38, 44 with Sec. VI rules; dummy only external) ----------------
    lam_ee_pp = lam[:, :, ps, ps]
    lam_e_ppp = lam[:, ps, ps, ps]
    AC = np.einsum("Aij,Bjk->ABik", th, th)
    AC = (AC + np.transpose(AC, (1, 0, 2, 3)))          # {theta^A, theta^B} (absorbed)

    L2 = 0.125 * sym4(np.einsum("abef,efcd->abcd", lam_ee_pp, lam[ps, ps, :, :]))
    Hq_p = 0.25 * sym4(trpair(N, N)).real
    Hq = _pad4(Hq_p, ne)
    LY = _legs(_pad2(Y2S, ne), lam)
    LS = _legs(_pad2(C2S, ne), lam)
    Aabs = _pad4(0.125 * sym4(np.einsum("ABab,ABcd->abcd", AC, AC)).real, ne)
    blam1 = L2 - 8.0 * kap * Hq + 2.0 * kap * LY - 3.0 * LS + 3.0 * Aabs

    t_L2S = 0.5 * _legs(_pad2(L2S, ne), lam)
    Tcd = np.einsum("cegh,dfgh->cdef", lam_e_ppp, lam_e_ppp, optimize=True)
    L3 = 0.25 * sym4(np.einsum("abef,cdef->abcd", lam_ee_pp, Tcd, optimize=True))
    L2Y = 0.125 * sym4(np.einsum("fg,abef,cdeg->abcd", Y2S, lam_ee_pp, lam_ee_pp, optimize=True))
    Kc = (trpair(N, N) + trpair(Nd, Nd)).real
    Hlam_raw = np.zeros((ne,) * 4)
    Hlam_raw[:, :, :ns, :ns] = np.einsum("abef,cedf->abcd", lam_ee_pp, Kc, optimize=True)
    Hlam = 0.125 * sym4(Hlam_raw)
    t_H = -_legs(_pad2(3.0 * H2S + 2.0 * Hb2S, ne), lam)
    HY = _pad4(sym4(np.einsum("ij,abjk,cdki->abcd", Y2F, Nd, Nd, optimize=True)).real, ne)
    U = np.einsum("eaij,ebjk->abik", N, N, optimize=True)
    Ud = np.einsum("eaij,ebjk->abik", Nd, Nd, optimize=True)
    HbY = _pad4(0.5 * sym4(trpair(U, N) + trpair(Ud, Nd)).real, ne)
    V = np.einsum("ecij,dejk->cdik", N, N, optimize=True)
    H3 = _pad4(0.5 * sym4(trpair(N, V)).real, ne)
    L2Sb = 0.125 * sym4(np.einsum("fg,abef,cdeg->abcd", C2S, lam_ee_pp, lam_ee_pp, optimize=True))
    L2g = 0.125 * sym4(np.einsum("abef,cdgh,Aeg,Afh->abcd", lam_ee_pp, lam_ee_pp, th, th, optimize=True).real)
    HS = _legs(_pad2(C2S, ne), Hq)
    G = np.einsum("ij,abjk->abik", C2F, N) + np.einsum("aij,jk,bkl->abil", Yf, C2F, Yc, optimize=True)
    HF = _pad4(sym4(trpair(G, N)).real, ne)
    t_Y2F = 10.0 * kap * _legs(_pad2(Y2FS, ne), lam)
    QS = sum(
        g2[k] ** 2 * (35.0 / 3.0 * C2G[k] - 10.0 / 3.0 * kap * s2f[k] - 11.0 / 12.0 * s2s[k]) * C2S_k[k]
        for k in range(3)
    )
    LS4 = _legs(_pad2(QS, ne), lam)
    LSS = _legs(_pad2(C2S @ C2S, ne), lam)
    Alam_raw = np.zeros((ne,) * 4)
    Alam_raw[:, :, :ns, :ns] = np.einsum("abef,ABef,ABcd->abcd", lam_ee_pp, AC, AC, optimize=True).real
    Alam = 0.25 * sym4(Alam_raw)
    Ablam_raw = np.zeros((ne,) * 4)
    Ablam_raw[:, :, :ns, :ns] = np.einsum("abef,ABce,ABdf->abcd", lam_ee_pp, AC, AC, optimize=True).real
    Ablam = 0.25 * sym4(Ablam_raw)
    trBY = (
        np.einsum("Aij,Bjk,cdki->ABcd", ttc, ttc, N, optimize=True)
        + np.einsum("Aij,Bjk,dcki->ABcd", tt, tt, Nd, optimize=True)
    )
    BY = _pad4(0.25 * sym4(np.einsum("ABab,ABcd->abcd", AC, trBY, optimize=True)).real, ne)
    tY = np.einsum("Aij,cjk->Acik", ttc, Yf)            # t^{A*} Y^c
    tYd = np.einsum("Bij,djk->Bdik", tt, Yc)            # t^B Y^{+d}
    trBb = np.transpose(trpair(tY, tYd), (0, 2, 1, 3))
    BbY = _pad4(0.25 * sym4(np.einsum("ABab,ABcd->abcd", AC, trBb, optimize=True)).real, ne)
    A6 = np.zeros((ne,) * 4)
    for k in range(3):
        ck = 161.0 / 6.0 * C2G[k] - 32.0 / 3.0 * kap * s2f[k] - 7.0 / 3.0 * s2s[k]
        for l in range(3):
            ACkl = np.einsum("Aij,Bjk->ABik", th_k[k], th_k[l]) + np.einsum("Bij,Ajk->ABik", th_k[l], th_k[k])
            Akl = 0.125 * sym4(np.einsum("ABab,ABcd->abcd", ACkl, ACkl)).real
            A6 += g2[k] ** 2 * g2[l] * ck * _pad4(Akl, ne)
    AS = _legs(_pad2(C2S, ne), Aabs)
    Ag = np.zeros((ne,) * 4)
    for k in (1, 2):
        ACk = np.einsum("Aij,Bjk->ABik", th_k[k], th_k[k])
        ACk = ACk + np.transpose(ACk, (1, 0, 2, 3))
        fk = model.fstruct[k]
        raw = np.einsum("ACE,BDE,ABab,CDcd->abcd", fk, fk, ACk, ACk, optimize=True).real
        Ag += g2[k] ** 3 * _pad4(0.125 * sym4(raw), ne)

    # eq. (44): term classes with their coefficients
    q_terms = {
        "L2S": t_L2S, "L3": -L3, "L2Y": -4.0 * kap * L2Y,
        "Hlam": 8.0 * kap * Hlam, "H2legs": kap * t_H,
        "HY": 4.0 * kap * HY, "HbY": 8.0 * kap * HbY, "H3": 8.0 * kap * H3,
        "L2Sb": 2.0 * L2Sb, "L2g": -6.0 * L2g, "HS": 4.0 * kap * HS, "HF": -4.0 * kap * HF, "Y2Flegs": t_Y2F,
        "LS4": -LS4, "LSS": 1.5 * LSS, "Alam": 2.5 * Alam, "Ablam": 0.5 * Ablam,
        "BY": -4.0 * kap * BY, "BbY": 40.0 * kap * BbY,
        "A6": A6, "AS": -7.5 * AS, "Ag": 27.0 * Ag,
    }
    blam2 = sum(v for k, v in q_terms.items() if "Q2_" + k not in drop)
    return {
        "g1": bg1, "g2": bg2,
        "Y1": bY1_full, "Y2": bY2_full,
        "lam1": np.asarray(blam1.real, dtype=float), "lam2": np.asarray(blam2.real, dtype=float),
    }


Y2_TERMS = tuple(f"Y2_t{i:02d}" for i in range(1, 23))
Q2_TERMS = tuple("Q2_" + k for k in (
    "L2S", "L3", "L2Y", "Hlam", "H2legs", "HY", "HbY", "H3", "L2Sb", "L2g", "HS", "HF", "Y2Flegs",
    "LS4", "LSS", "Alam", "Ablam", "BY", "BbY", "A6", "AS", "Ag",
))
G2_TERMS = ("G2_pure", "G2_y4")


def oracle_state_betas(
    model: DenseModel, state: dict[str, float], *, compact: bool = True, drop: frozenset = frozenset(),
) -> dict:
    """Named-coupling one- and two-loop betas of the dense oracle at one state, with closure residuals."""
    g, Y, lam = model.tensors(state)
    raw = lwx_betas(model, g, Y, lam, compact=compact, drop=drop)
    out = {"beta1": {}, "beta2": {}, "closure": {}}
    for loop, gk, yk, lk in ((1, "g1", "Y1", "lam1"), (2, "g2", "Y2", "lam2")):
        b = {n: float(v) for n, v in zip(STATE_GAUGE, raw[gk])}
        by, ry = model.project_yukawa(raw[yk])
        bs, rs = model.project_scalar(raw[lk])
        b.update(by)
        b.update(bs)
        out[f"beta{loop}"] = b
        for name, val in list(ry.items()) + list(rs.items()):
            out["closure"][f"{name}_{loop}loop"] = val
    return out


# ---------------------------------------------------------------------------
# Textbook SM two-loop RGEs: Buttazzo et al., arXiv:1307.3536v4, app. B, eqs. (96)-(103)
# (d/dln mu^2 forms converted to beta = d/dln mu, no 1/(16 pi^2) factors; lambda: V = lambda |H|^4)
# ---------------------------------------------------------------------------
def sm_reference(g1, g2, g3, yt, yb, yta, lam) -> dict:
    a1, a2, a3 = g1 * g1, g2 * g2, g3 * g3
    t, b, u = yt * yt, yb * yb, yta * yta
    r1 = {
        "g1": g1 ** 3 * 41.0 / 10.0,
        "g2": g2 ** 3 * (-19.0 / 6.0),
        "g3": g3 ** 3 * (-7.0),
        "yt": yt * (4.5 * t + 1.5 * b + u - 8 * a3 - 9 / 4 * a2 - 17 / 20 * a1),
        "d11": yb * (1.5 * t + 4.5 * b + u - 8 * a3 - 9 / 4 * a2 - 1 / 4 * a1),
        "ytau": yta * (3 * t + 3 * b + 2.5 * u - 9 / 4 * a2 - 9 / 4 * a1),
        "lH": 2.0 * (lam * (12 * lam + 6 * t + 6 * b + 2 * u - 4.5 * a2 - 0.9 * a1)
                     - 3 * t * t - 3 * b * b - u * u + 9 / 16 * a2 * a2 + 27 / 400 * a1 * a1 + 9 / 40 * a2 * a1),
    }
    r2 = {
        "g1": g1 ** 3 * (199 / 50 * a1 + 27 / 10 * a2 + 44 / 5 * a3 - 17 / 10 * t - 0.5 * b - 1.5 * u),
        "g2": g2 ** 3 * (9 / 10 * a1 + 35 / 6 * a2 + 12 * a3 - 1.5 * t - 1.5 * b - 0.5 * u),
        "g3": g3 ** 3 * (11 / 10 * a1 + 4.5 * a2 - 26 * a3 - 2 * t - 2 * b),
        "yt": yt * (
            t * (-12 * t - 11 / 4 * b - 9 / 4 * u - 12 * lam + 36 * a3 + 225 / 16 * a2 + 393 / 80 * a1)
            + b * (-0.25 * b + 5 / 4 * u + 4 * a3 + 99 / 16 * a2 + 7 / 80 * a1)
            + u * (-9 / 4 * u + 15 / 8 * a2 + 15 / 8 * a1)
            + 6 * lam * lam - 108 * a3 * a3 - 23 / 4 * a2 * a2 + 1187 / 600 * a1 * a1
            + 9 * a3 * a2 + 19 / 15 * a3 * a1 - 9 / 20 * a2 * a1
        ),
        "d11": yb * (
            t * (-0.25 * t - 11 / 4 * b + 5 / 4 * u + 4 * a3 + 99 / 16 * a2 + 91 / 80 * a1)
            + b * (-12 * b - 9 / 4 * u - 12 * lam + 36 * a3 + 225 / 16 * a2 + 237 / 80 * a1)
            + u * (-9 / 4 * u + 15 / 8 * a2 + 15 / 8 * a1)
            + 6 * lam * lam - 108 * a3 * a3 - 23 / 4 * a2 * a2 - 127 / 600 * a1 * a1
            + 9 * a3 * a2 + 31 / 15 * a3 * a1 - 27 / 20 * a2 * a1
        ),
        "ytau": yta * (
            6 * lam * lam - 23 / 4 * a2 * a2 + 1371 / 200 * a1 * a1 + 27 / 20 * a2 * a1
            + t * (-27 / 4 * t + 1.5 * b - 27 / 4 * u + 20 * a3 + 45 / 8 * a2 + 17 / 8 * a1)
            + b * (-27 / 4 * b - 27 / 4 * u + 20 * a3 + 45 / 8 * a2 + 5 / 8 * a1)
            + u * (-3 * u - 12 * lam + 165 / 16 * a2 + 537 / 80 * a1)
        ),
        "lH": 2.0 * (
            lam * lam * (-156 * lam - 72 * t - 72 * b - 24 * u + 54 * a2 + 54 / 5 * a1)
            + lam * t * (-1.5 * t - 21 * b + 40 * a3 + 45 / 4 * a2 + 17 / 4 * a1)
            + lam * b * (-1.5 * b + 40 * a3 + 45 / 4 * a2 + 5 / 4 * a1)
            + lam * u * (-0.5 * u + 15 / 4 * a2 + 15 / 4 * a1)
            + lam * (-73 / 16 * a2 * a2 + 1887 / 400 * a1 * a1 + 117 / 40 * a2 * a1)
            + t * t * (15 * t - 3 * b - 16 * a3 - 4 / 5 * a1)
            + t * (-9 / 8 * a2 * a2 - 171 / 200 * a1 * a1 + 63 / 20 * a2 * a1)
            + b * b * (-3 * t + 15 * b - 16 * a3 + 2 / 5 * a1)
            + b * (-9 / 8 * a2 * a2 + 9 / 40 * a1 * a1 + 27 / 20 * a2 * a1)
            + u * u * (5 * u - 6 / 5 * a1)
            + u * (-3 / 8 * a2 * a2 - 9 / 8 * a1 * a1 + 33 / 20 * a2 * a1)
            + 305 / 32 * a2 ** 3 - 3411 / 4000 * a1 ** 3 - 289 / 160 * a2 * a2 * a1 - 1677 / 800 * a2 * a1 * a1
        ),
    }
    return {"beta1": r1, "beta2": r2}
