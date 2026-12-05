"""Clean-room universal symbolic Chow-ring pushforward engine for the resolved
SU(5) x Z_2 tau_{4,1} F-theory fourfold (arXiv:1408.6831v4 Eq. 4.3).

Computes exact pushforwards pi_*(alpha * [X5] * [P_canon]) over the generic
symbolic base Chow ring Q[K, S, B2, C2] (where K = c_1(TB), S = [S_GUT],
B2 = [b_2], C2 = c_2(TB)) with NO assumption on the base threefold B.
"""
from __future__ import annotations

from fractions import Fraction
from itertools import combinations
from typing import Any

from sympy.polys.domains import QQ
from sympy.polys.matrices import DomainMatrix

# 10 toric rays of the tau_{4,1} top over polygon 4 (1408.6831v4 Eq. 4.3)
TAU41_RAYS: dict[str, tuple[int, int, int]] = {
    "e0": (0, 0, 1),
    "e1": (-1, -1, 1),
    "e2": (-1, 0, 1),
    "e3": (0, 2, 1),
    "e4": (0, 1, 1),
    "inf": (0, 0, -1),
    "u": (1, 0, 0),
    "v": (-1, -2, 0),
    "w": (0, 1, 0),
    "s": (0, -1, 0),
}

# Exact 16 unimodular 3-cones of the smooth star triangulation of tau_{4,1}
TAU41_CONES: tuple[tuple[str, str, str], ...] = (
    ("e0", "e1", "e2"),
    ("e0", "e1", "s"),
    ("e0", "e2", "e4"),
    ("e0", "e4", "u"),
    ("e0", "s", "u"),
    ("e1", "e2", "v"),
    ("e1", "s", "v"),
    ("e2", "e3", "e4"),
    ("e2", "e3", "w"),
    ("e2", "v", "w"),
    ("e3", "e4", "u"),
    ("e3", "u", "w"),
    ("inf", "s", "u"),
    ("inf", "s", "v"),
    ("inf", "u", "w"),
    ("inf", "v", "w"),
)

TAU41_DUALS: dict[str, tuple[int, int, int]] = {
    "w2": (-1, 1, -1),
    "b0": (1, 0, 0),
    "b1": (0, 0, -1),
    "b2": (-1, 0, -1),
    "c0": (3, -1, 2),
    "c1": (2, -1, 1),
    "c2": (1, -1, 1),
    "c3": (0, -1, 1),
    "c4": (-1, -1, 1),
}

TAU41_EQ43_EXPONENTS: dict[str, dict[str, int]] = {
    "w2": {"e2": 1, "e3": 2, "e4": 1, "w": 2, "inf": 2},
    "b0": {"e0": 1, "e3": 1, "e4": 1, "u": 2, "w": 1, "s": 1, "inf": 1},
    "b1": {"u": 1, "v": 1, "w": 1, "s": 1, "inf": 2},
    "b2": {"e1": 1, "e2": 1, "v": 2, "w": 1, "s": 1, "inf": 2},
    "c0": {"e0": 3, "e1": 1, "e3": 1, "e4": 2, "u": 4, "s": 2, "inf": -1},
    "c1": {"e0": 2, "e1": 1, "e4": 1, "u": 3, "v": 1, "s": 2},
    "c2": {"e0": 2, "e1": 2, "e2": 1, "e4": 1, "u": 2, "v": 2, "s": 2},
    "c3": {"e0": 2, "e1": 3, "e2": 2, "e4": 1, "u": 1, "v": 3, "s": 2},
    "c4": {"e0": 2, "e1": 4, "e2": 3, "e4": 1, "v": 4, "s": 2},
}

# Eliminated variables: u, w, inf; remaining 7 fiber variables:
REM_VARS: tuple[str, ...] = ("e0", "e1", "e2", "e3", "e4", "s", "v")
# Base monomial key = (pK, pS, pB2, pC2), total base degree = pK + pS + pB2 + 2*pC2 <= 3
BASE_ZERO = (0, 0, 0, 0)
BASE_K = (1, 0, 0, 0)
BASE_S = (0, 1, 0, 0)
BASE_B2 = (0, 0, 1, 0)
BASE_C2 = (0, 0, 0, 1)


def _det3(a: tuple[int, int, int], b: tuple[int, int, int], c: tuple[int, int, int]) -> int:
    return (
        a[0] * (b[1] * c[2] - b[2] * c[1])
        - a[1] * (b[0] * c[2] - b[2] * c[0])
        + a[2] * (b[0] * c[1] - b[1] * c[0])
    )


def _monomials(nvars: int, deg: int) -> list[tuple[int, ...]]:
    out: list[tuple[int, ...]] = []

    def _rec(idx: int, rem: int, cur: list[int]) -> None:
        if idx == nvars - 1:
            out.append(tuple(cur + [rem]))
            return
        for k in range(rem + 1):
            cur.append(k)
            _rec(idx + 1, rem - k, cur)
            cur.pop()

    _rec(0, deg, [])
    return out


def verify_tau41_fan() -> dict[str, Any]:
    """Verify unimodularity, closed orientation, link Euler=2, SR ideal, and Eq. 4.3 dual match."""
    dets = [_det3(TAU41_RAYS[a], TAU41_RAYS[b], TAU41_RAYS[c]) for a, b, c in TAU41_CONES]
    assert all(abs(d) == 1 for d in dets), f"Non-unimodular cones: {dets}"

    walls: dict[tuple[str, str], list[int]] = {}
    for a, b, c in TAU41_CONES:
        for x, y, opp in ((a, b, c), (b, c, a), (c, a, b)):
            key = (x, y) if x < y else (y, x)
            walls.setdefault(key, []).append(_det3(TAU41_RAYS[key[0]], TAU41_RAYS[key[1]], TAU41_RAYS[opp]))
    assert all(len(v) == 2 and v[0] * v[1] == -1 for v in walls.values())
    euler_link = len(TAU41_RAYS) - len(walls) + len(TAU41_CONES)
    assert euler_link == 2

    cone_sets = [frozenset(c) for c in TAU41_CONES]
    sr: list[frozenset[str]] = []
    ray_names = sorted(TAU41_RAYS)
    for k in range(2, 5):
        for comb in combinations(ray_names, k):
            cs = frozenset(comb)
            if any(cs.issubset(c) for c in cone_sets):
                continue
            if any(prev.issubset(cs) for prev in sr):
                continue
            sr.append(cs)
    sr_sorted = sorted(tuple(sorted(g)) for g in sr)

    for mname, mvec in TAU41_DUALS.items():
        comp = {}
        for rname, rvec in TAU41_RAYS.items():
            val = mvec[0] * rvec[0] + mvec[1] * rvec[1] + mvec[2] * rvec[2] + 1
            if val != 0:
                comp[rname] = val
        assert comp == TAU41_EQ43_EXPONENTS[mname], f"Eq. 4.3 mismatch on {mname}"

    return {
        "n_rays": len(TAU41_RAYS),
        "n_cones": len(TAU41_CONES),
        "n_walls": len(walls),
        "link_euler": euler_link,
        "all_unimodular": True,
        "n_sr_generators": len(sr_sorted),
        "sr_max_degree": max(len(g) for g in sr_sorted),
        "sr_generators": sr_sorted,
        "eq43_dual_match": True,
    }


def _bdeg(b: tuple[int, int, int, int]) -> int:
    return b[0] + b[1] + b[2] + 2 * b[3]


def _badd(a: tuple[int, int, int, int], b: tuple[int, int, int, int]) -> tuple[int, int, int, int]:
    return (a[0] + b[0], a[1] + b[1], a[2] + b[2], a[3] + b[3])


def _fadd(a: tuple[int, ...], b: tuple[int, ...]) -> tuple[int, ...]:
    return tuple(x + y for x, y in zip(a, b))


class Tau41UniversalRing:
    """Universal Chow ring of the resolved tau_{4,1} ambient bundle Y6 -> B over Q[K, S, B2, C2]."""

    def __init__(self) -> None:
        self.fan_info = verify_tau41_fan()
        self.sr_gens: list[tuple[str, ...]] = self.fan_info["sr_generators"]
        self.idx = {r: i for i, r in enumerate(REM_VARS)}
        self.n_fib = len(REM_VARS)
        self.zero_fib = (0,) * self.n_fib

        # Linear equivalence from toric rays (u, w, inf eliminated):
        # x-coord: u - v - e1 - e2 = -beta_u = K - B2  => u = v + e1 + e2 + (B2 - K)
        # y-coord: w - s - 2v - e1 + 2e3 + e4 = -beta_w => w = s + 2v + e1 - 2e3 - e4 + B2
        # z-coord: e0 + e1 + e2 + e3 + e4 - inf = S     => inf = e0 + e1 + e2 + e3 + e4 - S
        def _ft(**kw: int) -> tuple[int, ...]:
            arr = [0] * self.n_fib
            for k, v in kw.items():
                arr[self.idx[k]] = v
            return tuple(arr)

        self.fib_sub: dict[str, dict[tuple[int, ...], Any]] = {}
        for r in REM_VARS:
            self.fib_sub[r] = {_ft(**{r: 1}): QQ(1)}
        self.fib_sub["u"] = {_ft(v=1): QQ(1), _ft(e1=1): QQ(1), _ft(e2=1): QQ(1)}
        self.fib_sub["w"] = {
            _ft(s=1): QQ(1),
            _ft(v=1): QQ(2),
            _ft(e1=1): QQ(1),
            _ft(e3=1): QQ(-2),
            _ft(e4=1): QQ(-1),
        }
        self.fib_sub["inf"] = {
            _ft(e0=1): QQ(1),
            _ft(e1=1): QQ(1),
            _ft(e2=1): QQ(1),
            _ft(e3=1): QQ(1),
            _ft(e4=1): QQ(1),
        }

        # Base twist for each ray (in terms of K, S, B2)
        self.base_twist: dict[str, dict[tuple[int, int, int, int], Any]] = {r: {} for r in REM_VARS}
        self.base_twist["u"] = {BASE_B2: QQ(1), BASE_K: QQ(-1)}   # B2 - K = K - beta
        self.base_twist["w"] = {BASE_B2: QQ(1)}                   # B2 = 2K - beta
        self.base_twist["inf"] = {BASE_S: QQ(-1)}                 # -S

        self._build_fiber_pushforward()
        self._build_deg4_reduction()

    def _fib_mul(self, a: dict[tuple[int, ...], Any], b: dict[tuple[int, ...], Any]) -> dict[tuple[int, ...], Any]:
        out: dict[tuple[int, ...], Any] = {}
        for fa, ca in a.items():
            for fb, cb in b.items():
                k = _fadd(fa, fb)
                val = out.get(k, QQ(0)) + ca * cb
                if val == 0:
                    out.pop(k, None)
                else:
                    out[k] = val
        return out

    def _build_fiber_pushforward(self) -> None:
        """Build exact integration functional on degree-3 fiber monomials A^3(F) ~= Q."""
        mons3 = _monomials(self.n_fib, 3)
        m3_idx = {m: i for i, m in enumerate(mons3)}
        mons1 = _monomials(self.n_fib, 1)

        rows: list[list[Any]] = []
        for g in self.sr_gens:
            assert len(g) == 2
            p2 = self._fib_mul(self.fib_sub[g[0]], self.fib_sub[g[1]])
            for m1 in mons1:
                row = [QQ(0)] * len(mons3)
                for f2, c2 in p2.items():
                    row[m3_idx[_fadd(f2, m1)]] += c2
                if any(x != 0 for x in row):
                    rows.append(row)

        dm = DomainMatrix(rows, (len(rows), len(mons3)), QQ)
        ns = dm.nullspace()
        assert ns.shape[0] == 1, f"Expected dim A^3(F)=1, got {ns.shape[0]}"
        vec = [ns[0, j].element for j in range(len(mons3))]

        # Normalize on unimodular cone ('inf', 's', 'v') => integral = 1
        norm_poly = self._fib_mul(
            self._fib_mul(self.fib_sub["inf"], self.fib_sub["s"]),
            self.fib_sub["v"],
        )
        norm_val = sum(c * vec[m3_idx[m]] for m, c in norm_poly.items())
        assert norm_val != 0
        self.fib_int3: dict[tuple[int, ...], Any] = {
            mons3[j]: vec[j] / norm_val for j in range(len(mons3)) if vec[j] != 0
        }

        # Verify ALL 16 unimodular cones integrate to 1
        for a, b, c in TAU41_CONES:
            cp = self._fib_mul(self._fib_mul(self.fib_sub[a], self.fib_sub[b]), self.fib_sub[c])
            val = sum(cf * self.fib_int3.get(m, QQ(0)) for m, cf in cp.items())
            assert val == QQ(1), f"Cone {(a, b, c)} integrated to {val} != 1"

    def _sr_full(self, g: tuple[str, ...]) -> dict[tuple[tuple[int, ...], tuple[int, int, int, int]], Any]:
        """Full (fiber + base-twist) product for quadratic SR generator g = (a, b)."""
        return self.mul(self.div_class(g[0]), self.div_class(g[1]), max_tot=2)

    def _build_deg4_reduction(self) -> None:
        """Express every degree-4 fiber monomial in terms of strictly lower fiber degrees (<=3) * base."""
        mons4 = _monomials(self.n_fib, 4)
        m4_idx = {m: i for i, m in enumerate(mons4)}
        mons2 = _monomials(self.n_fib, 2)

        sr_fulls = [self._sr_full(g) for g in self.sr_gens]
        # Build matrix M on degree-4 fiber part + RHS storing lower-fiber-degree terms
        # Each SR multiple: (deg4_fiber_part) + (lower_fiber_part) = 0  =>  deg4_fiber_part = -lower_fiber_part
        # First find independent pivot rows covering all 210 deg-4 monomials!
        cand_rows: list[tuple[list[Any], dict[tuple[tuple[int, ...], tuple[int, int, int, int]], Any]]] = []
        for srf in sr_fulls:
            for m2 in mons2:
                f4_row = [QQ(0)] * len(mons4)
                low_terms: dict[tuple[tuple[int, ...], tuple[int, int, int, int]], Any] = {}
                for (ff, bb), coeff in srf.items():
                    nf = _fadd(ff, m2)
                    if bb == BASE_ZERO:
                        f4_row[m4_idx[nf]] += coeff
                    else:
                        k = (nf, bb)
                        val = low_terms.get(k, QQ(0)) - coeff
                        if val == 0:
                            low_terms.pop(k, None)
                        else:
                            low_terms[k] = val
                if any(x != 0 for x in f4_row):
                    cand_rows.append((f4_row, low_terms))

        # Incremental exact Gaussian elimination over QQ to select 210 pivot rows
        ncols = len(mons4)
        pivots: dict[int, tuple[dict[int, Any], dict[tuple[tuple[int, ...], tuple[int, int, int, int]], Any]]] = {}
        for f4_row, low_terms in cand_rows:
            cur_l = {j: v for j, v in enumerate(f4_row) if v != 0}
            cur_r = dict(low_terms)
            while cur_l:
                col = min(cur_l)
                if col not in pivots:
                    inv = QQ(1) / cur_l[col]
                    cur_l = {j: v * inv for j, v in cur_l.items()}
                    cur_r = {k: v * inv for k, v in cur_r.items()}
                    pivots[col] = (cur_l, cur_r)
                    break
                factor = cur_l[col]
                pl, pr = pivots[col]
                for j, pv in pl.items():
                    nv = cur_l.get(j, QQ(0)) - factor * pv
                    if nv == 0:
                        cur_l.pop(j, None)
                    else:
                        cur_l[j] = nv
                for k, pv in pr.items():
                    nv = cur_r.get(k, QQ(0)) - factor * pv
                    if nv == 0:
                        cur_r.pop(k, None)
                    else:
                        cur_r[k] = nv
            if len(pivots) == ncols:
                break

        assert len(pivots) == ncols, f"Deg-4 SR reduction incomplete: {len(pivots)}/{ncols}"

        # Back-substitute from highest pivot down to 0 so every deg-4 monomial maps directly to lower fiber degree
        self.deg4_red: dict[tuple[int, ...], dict[tuple[tuple[int, ...], tuple[int, int, int, int]], Any]] = {}
        for col in range(ncols - 1, -1, -1):
            pl, pr = pivots[col]
            res = dict(pr)
            for j, coeff in pl.items():
                if j == col:
                    continue
                sub = self.deg4_red[mons4[j]]
                for k, sv in sub.items():
                    nv = res.get(k, QQ(0)) - coeff * sv
                    if nv == 0:
                        res.pop(k, None)
                    else:
                        res[k] = nv
            self.deg4_red[mons4[col]] = res

    def one(self) -> dict[tuple[tuple[int, ...], tuple[int, int, int, int]], Any]:
        return {(self.zero_fib, BASE_ZERO): QQ(1)}

    def div_class(self, name: str) -> dict[tuple[tuple[int, ...], tuple[int, int, int, int]], Any]:
        out: dict[tuple[tuple[int, ...], tuple[int, int, int, int]], Any] = {}
        for f, c in self.fib_sub[name].items():
            out[(f, BASE_ZERO)] = c
        for b, c in self.base_twist[name].items():
            out[(self.zero_fib, b)] = c
        return out

    def base_poly(self, coeffs: dict[tuple[int, int, int, int], Any]) -> dict[tuple[tuple[int, ...], tuple[int, int, int, int]], Any]:
        return {(self.zero_fib, b): QQ(c) for b, c in coeffs.items() if c != 0}

    def add(self, a: dict, b: dict, scale_b: Any = QQ(1)) -> dict:
        out = dict(a)
        for k, v in b.items():
            nv = out.get(k, QQ(0)) + scale_b * v
            if nv == 0:
                out.pop(k, None)
            else:
                out[k] = nv
        return out

    def mul(self, a: dict, b: dict, max_tot: int = 6) -> dict:
        out: dict = {}
        for (fa, ba), ca in a.items():
            da = sum(fa) + _bdeg(ba)
            for (fb, bb), cb in b.items():
                nb = _badd(ba, bb)
                bd = _bdeg(nb)
                if bd > 3:
                    continue
                if da + sum(fb) + _bdeg(bb) > max_tot:
                    continue
                k = (_fadd(fa, fb), nb)
                nv = out.get(k, QQ(0)) + ca * cb
                if nv == 0:
                    out.pop(k, None)
                else:
                    out[k] = nv
        return out

    def inv_one_plus(self, x: dict, max_tot: int = 4) -> dict:
        """Compute 1 / (1 + x) truncated to total degree <= max_tot."""
        res = self.one()
        pwr = self.one()
        sign = QQ(-1)
        for _ in range(1, max_tot + 1):
            pwr = self.mul(pwr, x, max_tot=max_tot)
            if not pwr:
                break
            res = self.add(res, pwr, scale_b=sign)
            sign = -sign
        return res

    def pushforward_base(self, poly: dict) -> dict[tuple[int, int, int, int], Any]:
        """Push forward a total-degree-<=6 class on Y6 to A^{<=3}(B) = Q[K, S, B2, C2]_{<=3}."""
        # Iteratively reduce any term with fiber degree >= 4 until all fiber degrees <= 3
        work = dict(poly)
        while True:
            high = [(k, v) for k, v in work.items() if sum(k[0]) >= 4]
            if not high:
                break
            for (ff, bb), _ in high:
                coeff = work.pop((ff, bb), None)
                if coeff is None:
                    continue
                # Peel off a degree-4 sub-monomial f4 <= ff
                rem = list(ff)
                f4 = [0] * self.n_fib
                need = 4
                for i in range(self.n_fib):
                    take = min(rem[i], need)
                    f4[i] = take
                    rem[i] -= take
                    need -= take
                    if need == 0:
                        break
                f_rem = tuple(rem)
                sub = self.deg4_red[tuple(f4)]
                for (sf, sb), sc in sub.items():
                    nb = _badd(bb, sb)
                    if _bdeg(nb) > 3:
                        continue
                    nk = (_fadd(f_rem, sf), nb)
                    nv = work.get(nk, QQ(0)) + coeff * sc
                    if nv == 0:
                        work.pop(nk, None)
                    else:
                        work[nk] = nv

        # Integrate fiber degree == 3 part
        base_out: dict[tuple[int, int, int, int], Any] = {}
        for (ff, bb), coeff in work.items():
            if sum(ff) == 3:
                ival = self.fib_int3.get(ff, QQ(0))
                if ival != 0:
                    nv = base_out.get(bb, QQ(0)) + coeff * ival
                    if nv == 0:
                        base_out.pop(bb, None)
                    else:
                        base_out[bb] = nv
        return base_out

    def compute_universal_invariants(self) -> dict[str, Any]:
        """Derive exact universal tau_{4,1} pi_*(c1), pi_*(c2), pi_*(c4) = chi(Y4) over Q[K,S,B2,C2]."""
        # 1. Verify all 9 Eq. (4.3) monomials have IDENTICAL class in A^1(Y6) symbolically!
        # beta = 2K - B2
        coeffs_b: dict[str, dict[tuple[int, int, int, int], int]] = {
            "w2": {},
            "b0": {BASE_K: 2, BASE_B2: -1, BASE_S: -1},
            "b1": {BASE_K: 1},
            "b2": {BASE_B2: 1},
            "c0": {BASE_K: 4, BASE_B2: -2, BASE_S: -3},
            "c1": {BASE_K: 3, BASE_B2: -1, BASE_S: -2},
            "c2": {BASE_K: 2, BASE_S: -2},
            "c3": {BASE_K: 1, BASE_B2: 1, BASE_S: -2},
            "c4": {BASE_B2: 2, BASE_S: -2},
        }
        mon_classes = []
        for mname, emap in TAU41_EQ43_EXPONENTS.items():
            elt = self.base_poly(coeffs_b[mname])
            for rname, ev in emap.items():
                elt = self.add(elt, self.div_class(rname), QQ(ev))
            mon_classes.append(elt)
        first_P = mon_classes[0]
        assert all(mc == first_P for mc in mon_classes[1:]), "Eq. 4.3 classes disagree symbolically!"

        X5 = self.add(self.base_poly({BASE_S: 1}), self.div_class("inf"))
        P_canon = self.add(first_P, self.div_class("inf"), QQ(-1))

        # Verify exact c1(Y4) == 0 in A^1(Y6)
        c1_amb = self.base_poly({BASE_K: 1})
        for rname in sorted(TAU41_RAYS):
            c1_amb = self.add(c1_amb, self.div_class(rname))
        assert self.add(c1_amb, self.add(X5, P_canon), QQ(-1)) == {}, "c1(Y4) != 0 in A^1(Y6)!"

        # Total Chern class of Y6: c(TB) * prod_r (1 + D_r)
        # c(TB) = 1 + K + C2 + c3(TB); note c3(TB) cannot pair with any positive-degree class
        # on a 3-fold base because degree(c3) = 3, and on Y4 of dim 4 we need fiber degree 3 + base degree 3
        # wait: c3(TB) CAN multiply a degree-1 fiber class to give c4(Y4) = c3(TB)*c1(F_vert)!
        # Let's check! c1(Y4) = c1(TB) + c1_rel = 0 => c1_rel = -K!
        # Wait: in c(Y4) = c(TB) * c_rel(Y4), the c3(TB) contribution to c4(Y4) is c3(TB) * c1_rel = c3(TB) * (-K),
        # which has base degree 4 > 3 => ZERO on a 3-fold base B!
        # Wait: what about c3(TB) * (fiber degree 1)? In c_rel(Y4) = prod(1+Dr)/((1+X5)(1+P_canon)):
        # c1_rel(Y4) = sum(Dr) - X5 - P_canon = -K (PURE BASE CLASS! ZERO FIBER DEGREE!!).
        # Therefore c3(TB) * c1_rel(Y4) = -K * c3(TB) has base degree 4 = 0 IDENTICALLY on EVERY 3-fold base B!!
        # Hence c(TB) = 1 + K + C2 is 100% EXACT for ALL c1..c4(Y4)!
        c_B = self.add(self.one(), self.base_poly({BASE_K: 1, BASE_C2: 1}))
        c_amb = c_B
        for rname in sorted(TAU41_RAYS):
            c_amb = self.mul(c_amb, self.add(self.one(), self.div_class(rname)), max_tot=4)

        c_Y4 = self.mul(
            self.mul(c_amb, self.inv_one_plus(X5, max_tot=4), max_tot=4),
            self.inv_one_plus(P_canon, max_tot=4),
            max_tot=4,
        )
        c1_Y4 = {k: v for k, v in c_Y4.items() if sum(k[0]) + _bdeg(k[1]) == 1}
        c2_Y4 = {k: v for k, v in c_Y4.items() if sum(k[0]) + _bdeg(k[1]) == 2}
        c4_Y4 = {k: v for k, v in c_Y4.items() if sum(k[0]) + _bdeg(k[1]) == 4}

        XP = self.mul(X5, P_canon, max_tot=2)
        pi_c1 = self.pushforward_base(self.mul(c1_Y4, XP, max_tot=6))
        pi_c2 = self.pushforward_base(self.mul(c2_Y4, XP, max_tot=6))
        pi_c4 = self.pushforward_base(self.mul(c4_Y4, XP, max_tot=6))

        assert pi_c1 == {}, f"pi_*(c1(Y4)) != 0: {pi_c1}"

        # Also check Cartan block pi_*(E_i * E_j * [X5] * [P]) on S
        cartan_push = {}
        for i in range(1, 5):
            for j in range(i, 5):
                ei = self.div_class(f"e{i}")
                ej = self.div_class(f"e{j}")
                # Multiply by a generic base class? Better: push forward E_i * E_j * XP to A^1(B)!
                pf = self.pushforward_base(self.mul(self.mul(ei, ej, max_tot=2), XP, max_tot=4))
                cartan_push[f"e{i}_e{j}"] = {k: int(v) if v.denominator == 1 else str(v) for k, v in pf.items()}

        # Check fiber-class pushforwards pi_*(D_a * D_b * XP) for all fiber divisors (e1..e4, u)
        self.X5 = X5
        self.P_canon = P_canon
        self.XP = XP
        self.c2_Y4 = c2_Y4

        return {
            "all_9_monomials_equal": True,
            "c1_Y4_identically_zero": True,
            "pi_c2_universal": {k: Fraction(int(v.numerator), int(v.denominator)) for k, v in sorted(pi_c2.items())},
            "pi_c4_universal": {k: Fraction(int(v.numerator), int(v.denominator)) for k, v in sorted(pi_c4.items())},
            "cartan_push_A1B": cartan_push,
        }

    def compute_universal_flux_tables(self) -> dict[str, Any]:
        """Compute exact universal pushforwards in Q[K, S, B2, C2] for ALL fiber products
        needed to evaluate vertical G4 fluxes, chiralities, and c2(Y4) parities on ANY 3-fold base B.

        Fiber generators: F = ('e1', 'e2', 'e3', 'e4', 'u').
        For any tuple of 0..4 generators from F:
          - quartic_push[tup] = pi_*(prod_{g in tup} D_g * X5 * P_canon) in A^{len(tup)-1}(B)
        For any tuple of 0..2 generators from F:
          - c2_push[tup]      = pi_*(c2(Y4) * prod_{g in tup} D_g * X5 * P_canon) in A^{len(tup)+1}(B)
        And for the universal matter-surface classes in A^4(Y6):
          - matter_push[surf][tup] = pi_*(Surf * prod_{g in tup} D_g) in A^{len(tup)+1}(B) for len(tup) in {0,1,2}.
        """
        if not hasattr(self, "XP"):
            self.compute_universal_invariants()

        fgen = ("e1", "e2", "e3", "e4", "u")
        fdiv = {g: self.div_class(g) for g in fgen}

        def _to_frac_dict(d: dict) -> dict[tuple[int, int, int, int], Fraction]:
            return {k: Fraction(int(v.numerator), int(v.denominator)) for k, v in sorted(d.items()) if v != 0}

        # Build monomial products of degree 0..4 in fgen (sorted tuples)
        prod_poly: dict[tuple[str, ...], dict] = {(): self.one()}
        for deg in range(1, 5):
            for prev_tup, prev_p in list(prod_poly.items()):
                if len(prev_tup) != deg - 1:
                    continue
                start = fgen.index(prev_tup[-1]) if prev_tup else 0
                for g in fgen[start:]:
                    nt = prev_tup + (g,)
                    if nt not in prod_poly:
                        prod_poly[nt] = self.mul(prev_p, fdiv[g], max_tot=4)

        quartic_push: dict[tuple[str, ...], dict[tuple[int, int, int, int], Fraction]] = {}
        for tup, poly in prod_poly.items():
            pf = self.pushforward_base(self.mul(poly, self.XP, max_tot=6))
            quartic_push[tup] = _to_frac_dict(pf)

        c2_push: dict[tuple[str, ...], dict[tuple[int, int, int, int], Fraction]] = {}
        c2_XP = self.mul(self.c2_Y4, self.XP, max_tot=4)
        for tup, poly in prod_poly.items():
            if len(tup) <= 2:
                pf = self.pushforward_base(self.mul(poly, c2_XP, max_tot=6))
                c2_push[tup] = _to_frac_dict(pf)

        # Universal matter-surface classes in A^4(Y6) (from 1408.6831v4 Sec. 4 / XC1-P4 B5b):
        # b1 = K, M5 = 3K + 2B2 - 2S, CH = 5K - 2B2 - 3S
        K_elt = self.base_poly({BASE_K: 1})
        M5_elt = self.base_poly({BASE_K: 3, BASE_B2: 2, BASE_S: -2})
        CH_elt = self.base_poly({BASE_K: 5, BASE_B2: -2, BASE_S: -3})
        d0 = self.div_class("e0")
        d2 = self.div_class("e2")
        d3 = self.div_class("e3")
        d4 = self.div_class("e4")
        du = self.div_class("u")
        dv = self.div_class("v")
        dw = self.div_class("w")

        def _m4(x: dict, a: dict, b: dict, c: dict) -> dict:
            return self.mul(x, self.mul(self.mul(a, b, 3), c, 4), 4)

        h10 = self.add(dw, self.add(self.add({}, d3, QQ(2)), d4))
        S_10b = _m4(self.X5, d0, d2, K_elt)
        S_10 = self.add({}, _m4(self.X5, d0, h10, K_elt), QQ(-1))
        S_5M = _m4(self.X5, d3, self.add(K_elt, du), M5_elt)
        S_5H_uncorr = self.add({}, _m4(self.X5, d2, self.add(K_elt, dv), CH_elt), QQ(-1))

        # For component split on S: Lambda_B(G4) = pi_*(-G4 * E2 * (K + v) * X5) (note: without CH!)
        # Wait: in Y6, for G4 = D_a * D_b * X5? No! G4 is already a 4-cycle in A^2(Y4),
        # and on Y6 we integrate against X5 * [P_canon] or for S_5H = -X5 * E2 * (K + v) * CH
        # (since S_5H is a complete intersection inside X5, NOT multiplied by P_canon!).
        # So pairing G4 = (D_a * D_b) with S_5H is pi_*(D_a * D_b * S_5H) = pi_*(D_a * D_b * (-X5 * E2 * (K+v)) * CH).
        # Thus Lambda_B_kernel = -X5 * E2 * (K + v) (deg 3 in Y6): multiplying by D_a * D_b (deg <= 2 in fiber)
        # gives deg <= 5 in Y6, pushing forward to A^{<=2}(B)!
        # Wait: D_a * D_b * S_5H has deg 6 in Y6! Let's compute pi_*(Surf * prod_f) for len(tup) <= 2!
        # Also compute Lambda_H_kernel = -E2 * (K + v) * X5 (wait: check whether X5 or S is in Lambda_B!).
        # Note: in B5b, pair_elt = D_a * D_b * X5 * P_canon? NO, let's check what pair_elt was in B5b:
        # In B5b: S_5H_raw = X5 * e2 * (b1 + v) * CH (deg 4 in Y6), and pair_elt = D_a * D_b (deg 2 in Y6)!
        # Wait: in B5b L391: pf = ring.pushforward_base(ring.mul(pair_elt, E2_g, 4)) where E2_g = e2 * (b1 + v)
        # had NO X5 because pair_elt ALREADY had X5?! Let's store BOTH:
        #   - Surf_push[name][tup] = pi_*(Surf * prod(tup)) where Surf in {S_10b, S_10, S_5M, S_5H_uncorr}
        #   - E2_ptB_push[tup]     = pi_*(X5 * e2 * prod(tup)) (coefficient of base-degree-0 => pairs with pt_B!)
        #   - Lambda_H_push[tup]   = pi_*(-X5 * e2 * (K + v) * prod(tup)) in A^{len(tup)}(B)
        # Wait: let's check deg of Lambda_H_push! X5 (1) + e2 (1) + (K+v) (1) + prod(tup) (len) = 3 + len!
        # Pushforward subtracts fiber deg 3 => base deg = len!
        # Wait: if G4 = D_a * D_b has base deg b_deg and fib deg f_deg (b_deg + f_deg = 2),
        # then G4 * (-X5 * e2 * (K+v)) pushes forward to base deg = b_deg + f_deg = 2? No,
        # fiber deg <= 3 + f_deg, total deg = 5, pushforward base deg = 5 - 3 = 2! Wait: CH is a curve on S,
        # so CH as a 2-cycle on B is S * [CH_div]! Wait: in Y6, X5 = S + inf, and inf * e2 = 0 in SR!
        # So X5 * e2 = S * e2! Thus X5 * e2 * (K+v) * CH = S * CH_div * e2 * (K+v)!
        # Therefore pi_*(-D_a * D_b * e2 * (K+v) * X5) = S * [Lambda_B(D_a * D_b)] where
        # Lambda_B(D_a * D_b) = pi_*(-D_a * D_b * e2 * (K+v)) in A^1(B)!!
        # Let's verify X5 * e2 == S * e2 right here!
        assert self.pushforward_base(self.mul(self.mul(self.div_class("inf"), d2, 2), self.mul(self.add(K_elt, dv), self.one(), 1), 3)) == {}

        E2_Kv = self.mul(d2, self.add(K_elt, dv), 2)
        matter_surfs = {
            "S_10b": S_10b,
            "S_10": S_10,
            "S_5M": S_5M,
            "S_5H_uncorr": S_5H_uncorr,
        }
        matter_push: dict[str, dict[tuple[str, ...], dict[tuple[int, int, int, int], Fraction]]] = {}
        for mname, mcls in matter_surfs.items():
            matter_push[mname] = {}
            for tup, poly in prod_poly.items():
                if len(tup) <= 2:
                    pf = self.pushforward_base(self.mul(mcls, poly, max_tot=6))
                    matter_push[mname][tup] = _to_frac_dict(pf)

        lambda_H_push: dict[tuple[str, ...], dict[tuple[int, int, int, int], Fraction]] = {}
        e2_ptB_coeff: dict[tuple[str, ...], Fraction] = {}
        for tup, poly in prod_poly.items():
            if len(tup) <= 2:
                # pi_*(-prod(tup) * X5 * e2 * (K+v)) in A^{len(tup)}(B)
                # Wait: since X5*e2 = S*e2, let's compute pi_*(-prod(tup) * e2 * (K+v)) directly in A^{len(tup)-1}(B)!
                # Wait: for len(tup)=2 (e.g. E_i * E_j), deg(poly * e2 * (K+v)) = 4 => pushforward in A^1(B)!
                # For len(tup)=1 (e.g. D_base * E_i), deg(poly * e2 * (K+v)) = 3 => pushforward in A^0(B), times D_base => A^1(B)!
                # For len(tup)=0 (D_b1 * D_b2), deg(e2 * (K+v)) = 2 < 3 => pushforward is 0!
                pf_lam = self.pushforward_base(self.mul(self.add({}, E2_Kv, QQ(-1)), poly, max_tot=5))
                lambda_H_push[tup] = _to_frac_dict(pf_lam)
                # E6 excess: pi_*(prod(tup) * e2 * pt_B) => need deg-3 fiber part of prod(tup) * e2!
                # Since pt_B has base deg 3, ONLY len(tup) == 2 contributes, with base deg 0!
                pf_e2 = self.pushforward_base(self.mul(d2, poly, max_tot=3))
                val0 = pf_e2.get(BASE_ZERO, QQ(0))
                e2_ptB_coeff[tup] = Fraction(int(val0.numerator), int(val0.denominator))

        return {
            "fgen": list(fgen),
            "quartic_push": quartic_push,
            "c2_push": c2_push,
            "matter_push": matter_push,
            "lambda_H_push": lambda_H_push,
            "e2_ptB_coeff": e2_ptB_coeff,
        }


def fmt_base_poly(poly: dict[tuple[int, int, int, int], Fraction]) -> str:
    names = ("K", "S", "B2", "C2")
    terms = []
    for key in sorted(poly.keys()):
        c = poly[key]
        if c == 0:
            continue
        parts = []
        for nm, pw in zip(names, key):
            if pw == 1:
                parts.append(nm)
            elif pw > 1:
                parts.append(f"{nm}^{pw}")
        mon = "*".join(parts) if parts else "1"
        terms.append(f"{c}*{mon}")
    return " + ".join(terms).replace("+ -", "- ")


if __name__ == "__main__":
    ring = Tau41UniversalRing()
    inv = ring.compute_universal_invariants()
    print("FAN:", ring.fan_info["n_rays"], "rays,", ring.fan_info["n_cones"], "cones,", ring.fan_info["n_sr_generators"], "SR")
    print("pi_*(c2(Y4)) =", fmt_base_poly(inv["pi_c2_universal"]))
    print("pi_*(c4(Y4)) = chi(Y4) =", fmt_base_poly(inv["pi_c4_universal"]))
    print("Cartan pushforwards:", inv["cartan_push_A1B"])
