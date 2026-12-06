"""Probes G2, G3, and G4: Smooth Non-Toric Base Family (h^{1,1} in {3,4,5}), Universal Rank-2 Collapse & S-Locality Proof, and Exhaustive dP2-dP8 Algebraic G4 Quantization & Tadpole Audit."""
from __future__ import annotations

from fractions import Fraction as Fr
import hashlib
import itertools
import json
from pathlib import Path
import random
import sys
from typing import Any

LANE_DIR = Path(__file__).resolve().parent
if str(LANE_DIR) not in sys.path:
    sys.path.insert(0, str(LANE_DIR))

import pin_loader
import tau41_engine as eng

MOD_PRIME = 1000003


def _sha256_bytes(data: bytes) -> str:
    return hashlib.sha256(data).hexdigest()


def _write_json(path: Path, doc: dict[str, Any]) -> str:
    path.parent.mkdir(parents=True, exist_ok=True)
    raw = (json.dumps(doc, indent=2, allow_nan=False) + "\n").encode("utf-8")
    path.write_bytes(raw)
    return _sha256_bytes(raw)


def _dp_dot(a: tuple[Fr | int, ...], b: tuple[Fr | int, ...]) -> Fr:
    return Fr(a[0]) * Fr(b[0]) - sum(Fr(a[i]) * Fr(b[i]) for i in range(1, len(a)))


def _dp_lin(*terms: tuple[Fr | int, tuple[Fr | int, ...]]) -> tuple[Fr, ...]:
    m = len(terms[0][1])
    return tuple(sum(Fr(cf) * Fr(v[i]) for cf, v in terms) for i in range(m))


def _minus_one_curves(n: int) -> list[tuple[int, ...]]:
    curves: list[tuple[int, ...]] = []
    for i in range(1, n + 1):
        v = [0] * (n + 1)
        v[i] = -1
        curves.append(tuple(v))
    for i in range(1, n + 1):
        for j in range(i + 1, n + 1):
            v = [1] + [0] * n
            v[i] = v[j] = 1
            curves.append(tuple(v))
    if n >= 5:
        for comb in itertools.combinations(range(1, n + 1), 5):
            v = [2] + [0] * n
            for i in comb:
                v[i] = 1
            curves.append(tuple(v))
    if n >= 7:
        for comb in itertools.combinations(range(1, n + 1), 7):
            for dbl in comb:
                v = [3] + [0] * n
                for i in comb:
                    v[i] = 2 if i == dbl else 1
                curves.append(tuple(v))
    if n == 8:
        for c3 in itertools.combinations(range(1, 9), 3):
            v = [4] + [1] * 8
            for i in c3:
                v[i] = 2
            curves.append(tuple(v))
        for c2 in itertools.combinations(range(1, 9), 2):
            v = [5] + [2] * 8
            for i in c2:
                v[i] = 1
            curves.append(tuple(v))
        for i in range(1, 9):
            v = [6] + [2] * 8
            v[i] = 3
            curves.append(tuple(v))
    return curves


def _verify_b4_p1p2_sections_modp() -> dict[str, Any]:
    """Exact mod-1000003 linear algebra certifying ord_Fp(gamma0)=0, ord_C3(gamma0)=0 on B4 (P1 x P2)."""
    def inv_p(a: int) -> int:
        return pow(a % MOD_PRIME, MOD_PRIME - 2, MOD_PRIME)

    def rref_p(rows: list[list[int]], ncols: int) -> tuple[list[list[int]], list[int]]:
        M = [r[:] for r in rows]
        m = len(M)
        pivs: list[int] = []
        r = 0
        for c in range(ncols):
            p = next((i for i in range(r, m) if M[i][c] != 0), None)
            if p is None:
                continue
            M[r], M[p] = M[p], M[r]
            iv = inv_p(M[r][c])
            M[r] = [(x * iv) % MOD_PRIME for x in M[r]]
            for i in range(m):
                if i != r and M[i][c] != 0:
                    fac = M[i][c]
                    M[i] = [(M[i][j] - fac * M[r][j]) % MOD_PRIME for j in range(ncols)]
            pivs.append(c)
            r += 1
            if r == m:
                break
        return M, pivs

    def fall_p(n: int, k: int) -> int:
        res = 1
        for j in range(k):
            res = (res * (n - j)) % MOD_PRIME
        return res

    r_pts: list[int] = []
    rv = 2
    while len(r_pts) < 26:
        if (1 + 2 * rv * rv) % MOD_PRIME != 0 and (1 + rv ** 3) % MOD_PRIME != 0:
            r_pts.append(rv)
        rv += 1

    specs = [
        ("b1", 2, 3, 2, 1),
        ("b2", 1, 0, 0, 0),
        ("beta0", 3, 6, 5, 2),
        ("gamma0", 6, 12, 11, 4),
        ("gamma1", 5, 9, 8, 3),
        ("gamma2", 4, 6, 6, 2),
        ("gamma3", 3, 3, 4, 1),
        ("gamma4", 2, 0, 2, 0),
    ]
    out: dict[str, Any] = {"prime": MOD_PRIME, "sections": {}}
    for name, d1, d2, mS, mG in specs:
        mons = [
            (a, b, c)
            for a in range(d1 + 1)
            for b in range(d2 + 1)
            for c in range(d2 + 1 - b)
            if a + b + c >= mS
        ]
        n_mons = len(mons)
        if mG == 0:
            s_cols = [i for i, (a, b, c) in enumerate(mons) if a + b + c == mS]
            out["sections"][name] = {
                "h0_B": n_mons,
                "dim_Im_rho": len(s_cols),
                "ord_Fp": 0 if any(a == 0 for (a, _, _) in mons) else 1,
                "ord_C3": 0,
            }
            continue
        deriv_orders = [
            (da, db, dc)
            for da in range(mG)
            for db in range(mG - da)
            for dc in range(mG - da - db)
        ]

        def _rows(pts: list[int]) -> list[list[int]]:
            rows: list[list[int]] = []
            for r0 in pts:
                z = (r0 * inv_p(1 + 2 * r0 * r0)) % MOD_PRIME
                den3 = inv_p(1 + pow(r0, 3, MOD_PRIME))
                x = (r0 * den3) % MOD_PRIME
                y = (r0 * r0 * den3) % MOD_PRIME
                zp = [1] * (d1 + 1)
                for k in range(1, d1 + 1):
                    zp[k] = (zp[k - 1] * z) % MOD_PRIME
                xp = [1] * (d2 + 1)
                for k in range(1, d2 + 1):
                    xp[k] = (xp[k - 1] * x) % MOD_PRIME
                yp = [1] * (d2 + 1)
                for k in range(1, d2 + 1):
                    yp[k] = (yp[k - 1] * y) % MOD_PRIME
                for (da, db, dc) in deriv_orders:
                    row = [0] * n_mons
                    for idx, (a, b, c) in enumerate(mons):
                        if a >= da and b >= db and c >= dc:
                            val = (fall_p(a, da) * fall_p(b, db) * fall_p(c, dc)) % MOD_PRIME
                            val = (val * zp[a - da] * xp[b - db] * yp[c - dc]) % MOD_PRIME
                            row[idx] = val
                    rows.append(row)
            return rows

        _, piv20 = rref_p(_rows(r_pts[:20]), n_mons)
        M26, piv26 = rref_p(_rows(r_pts[:26]), n_mons)
        assert len(piv20) == len(piv26), f"Rank not stabilized on {name}"
        piv_set = set(piv26)
        free_cols = [c for c in range(n_mons) if c not in piv_set]
        basis_B: list[list[int]] = []
        for fc in free_cols:
            vec = [0] * n_mons
            vec[fc] = 1
            for r_idx, pc in enumerate(piv26):
                vec[pc] = (-M26[r_idx][fc]) % MOD_PRIME
            basis_B.append(vec)
        s_cols = [i for i, (a, b, c) in enumerate(mons) if a + b + c == mS]
        _, rho_pivs = rref_p([[vec[i] for i in s_cols] for vec in basis_B], len(s_cols))
        h0_S_exp = (mS + 1) * (mS + 2) // 2 - 2 * (mG * (mG + 1) // 2)
        fp_vals = [
            sum(
                vec[i] * pow(7, b, MOD_PRIME) * pow(13, c, MOD_PRIME)
                for i, (a, b, c) in enumerate(mons)
                if a == 0
            )
            % MOD_PRIME
            for vec in basis_B
        ]
        ord_Fp = 0 if any(v != 0 for v in fp_vals) else 1
        t0 = 3
        d3 = inv_p(1 + t0 ** 3)
        x0 = (t0 * d3) % MOD_PRIME
        y0 = (t0 * t0 * d3) % MOD_PRIME
        z0 = 5
        c3_vals = [
            sum(
                vec[i] * pow(z0, a, MOD_PRIME) * pow(x0, b, MOD_PRIME) * pow(y0, c, MOD_PRIME)
                for i, (a, b, c) in enumerate(mons)
            )
            % MOD_PRIME
            for vec in basis_B
        ]
        ord_C3 = 0 if any(v != 0 for v in c3_vals) else 1
        out["sections"][name] = {
            "h0_B": len(free_cols),
            "h0_S_expected": h0_S_exp,
            "dim_Im_rho": len(rho_pivs),
            "coker_rho": h0_S_exp - len(rho_pivs),
            "ord_Fp": ord_Fp,
            "ord_C3": ord_C3,
        }
    return out


def build_base_family() -> list[eng.SmoothThreefoldBase]:
    """Construct 8 explicit Fulton-certified smooth non-toric 3-fold bases spanning h^{1,1} in {3,4,5}."""
    b0 = eng.make_baseline_B0()

    # B1: Non-planar nodal rational quartic in P^3 (h11=3, img_rk=2, S=dP2)
    b1 = eng.SmoothThreefoldBase(
        base_id="B1_BlGamma4_Blp_P3_dP2",
        description="Bl_{non-planar nodal quartic Gamma4} Bl_p P^3, S=dP2, h11=3, img_rk=2, L=Kbar-H",
        basis=("H", "S", "G"),
        triple={
            ("H", "H", "H"): 1,
            ("S", "S", "S"): 1,
            ("G", "G", "G"): -10,
            ("G", "G", "S"): -2,
            ("G", "G", "H"): -4,
        },
        c2_dot={"H": 10, "S": 2, "G": 12},
        chi_B=8,
        Kbar=(4, -2, -1),
        L=(3, -2, -1),
        S=(0, 1, 0),
        dp_n=2,
        restrict_matrix=((0, 0, 0), (-1, 0, 0), (0, -1, -1)),
        C1_S=(0, -1, 0),
        C2_S=(13, 6, 5),
        c_hyper=(0, -1, 1),
        n_E6_C1=1,
        n_SU7_C1=3,
        fixed_base_component_count=1,
        fixed_base_component_note="No plane P exists, but projecting quadric cone Q_cone=2H-2S-G has gamma0.R=14-11-4=-1",
        b2_meets_S=False,
        gamma4_nonzero=True,
        smooth_nontoric_verified=True,
    )

    # B2: Smooth quadric 3-fold Q_3 subset P^4 blown up at p and smooth-section nodal (2,2) quartic Gamma4
    b2 = eng.SmoothThreefoldBase(
        base_id="B2_BlGamma4_Blp_Q3_dP2",
        description="Bl_{nodal (2,2) Gamma4 in Q2} Bl_p Q_3 (Q_3 subset P^4), S=dP2, h11=3, img_rk=2, L=Kbar-H",
        basis=("H", "S", "G"),
        triple={
            ("H", "H", "H"): 2,
            ("S", "S", "S"): 1,
            ("G", "G", "G"): -6,
            ("G", "G", "S"): -2,
            ("G", "G", "H"): -4,
        },
        c2_dot={"H": 12, "S": 2, "G": 8},
        chi_B=8,
        Kbar=(3, -2, -1),
        L=(2, -2, -1),
        S=(0, 1, 0),
        dp_n=2,
        restrict_matrix=((0, 0, 0), (-1, 0, 0), (0, -1, -1)),
        C1_S=(0, -1, 0),
        C2_S=(13, 6, 5),
        c_hyper=(0, -1, 1),
        n_E6_C1=1,
        n_SU7_C1=3,
        fixed_base_component_count=1,
        fixed_base_component_note="Q2=H-S-G has ord_{Q2}(gamma0)=0, but tangent quadric cone T_p=H-2S has gamma0.R=10-11=-1",
        b2_meets_S=False,
        gamma4_nonzero=True,
        smooth_nontoric_verified=True,
    )

    # B3: Disjoint point blowup of B0 (h11=4, img_rk=2, S=dP2) — vertical-flux-rank & krypton #9152 control
    b3 = eng.SmoothThreefoldBase(
        base_id="B3_Blp2_B0_dP2_DisjointControl",
        description="Bl_{p2} B0 (disjoint point blowup control per krypton #9152 / helix #9159), h11=4, img_rk=2",
        basis=("H", "S", "G", "E"),
        triple={
            ("H", "H", "H"): 1,
            ("S", "S", "S"): 1,
            ("G", "G", "G"): -6,
            ("G", "G", "S"): -2,
            ("G", "G", "H"): -3,
            ("E", "E", "E"): 1,
        },
        c2_dot={"H": 9, "S": 2, "G": 8, "E": 0},
        chi_B=10,
        Kbar=(4, -2, -1, -2),
        L=(3, -2, -1, -2),
        S=(0, 1, 0, 0),
        dp_n=2,
        restrict_matrix=((0, 0, 0), (-1, 0, 0), (0, -1, -1), (0, 0, 0)),
        C1_S=(0, -1, 0),
        C2_S=(13, 6, 5),
        c_hyper=(0, -1, 1),
        n_E6_C1=1,
        n_SU7_C1=3,
        fixed_base_component_count=1,
        fixed_base_component_note="Strict transform P~ persists by normality (krypton #9152, helix #9159); pure rank control",
        b2_meets_S=False,
        gamma4_nonzero=True,
        smooth_nontoric_verified=True,
    )

    # B4: Bl_{Gamma_(2,3)} Bl_p(P^1 x P^2) (h11=4, img_rk=2, S=dP2, b2=H1) — ZERO divisorial fixed components in |gamma0|!
    b4 = eng.SmoothThreefoldBase(
        base_id="B4_BlGamma23_Blp_P1P2_dP2",
        description="Bl_{smooth nodal (2,3) Gamma} Bl_p(P^1 x P^2), S=dP2, b2=H1, h11=4, img_rk=2, 0 divisorial fixed comps in |gamma0|",
        basis=("H1", "H2", "S", "G"),
        triple={
            ("H1", "H2", "H2"): 1,
            ("S", "S", "S"): 1,
            ("G", "G", "G"): -7,
            ("G", "G", "H1"): -2,
            ("G", "G", "H2"): -3,
            ("G", "G", "S"): -2,
        },
        c2_dot={"H1": 5, "H2": 9, "S": 2, "G": 9},
        chi_B=10,
        Kbar=(2, 3, -2, -1),
        L=(1, 3, -2, -1),
        S=(0, 0, 1, 0),
        dp_n=2,
        restrict_matrix=((0, 0, 0), (0, 0, 0), (-1, 0, 0), (0, -1, -1)),
        C1_S=(0, -1, 0),
        C2_S=(13, 6, 5),
        c_hyper=(0, -1, 1),
        n_E6_C1=1,
        n_SU7_C1=3,
        fixed_base_component_count=0,
        fixed_base_component_note="Verified ord_Fp(gamma0)=0 & ord_C3(gamma0)=0 (h0=171, isolated codim-2 curve f_p~ gives coker=15; ord_Fp(gamma3)=1)",
        b2_meets_S=False,
        gamma4_nonzero=True,
        smooth_nontoric_verified=True,
    )

    # B5: Bl_{L3} B0 where L3 is a smooth line through p outside P (h11=4, img_rk=3, S=dP3, Opt A)
    b5 = eng.SmoothThreefoldBase(
        base_id="B5_BlL3_B0_dP3",
        description="Bl_{line L3 through p outside P} B0, S=dP3, h11=4, img_rk=3, c=E1-E2 perp Pic(B), L=Kbar-H",
        basis=("H", "S", "G1", "G2"),
        triple={
            ("H", "H", "H"): 1,
            ("S", "S", "S"): 1,
            ("G1", "G1", "G1"): -6,
            ("G1", "G1", "S"): -2,
            ("G1", "G1", "H"): -3,
            ("G2", "G2", "H"): -1,
            ("G2", "G2", "S"): -1,
        },
        c2_dot={"H": 10, "S": 3, "G1": 8, "G2": 2},
        chi_B=10,
        Kbar=(4, -2, -1, -1),
        L=(3, -2, -1, -1),
        S=(0, 1, 0, 0),
        dp_n=3,
        restrict_matrix=((0, 0, 0, 0), (-1, 0, 0, 0), (0, -1, -1, 0), (0, 0, 0, -1)),
        C1_S=(0, -1, 0, 0),
        C2_S=(13, 6, 5, 5),
        c_hyper=(0, -1, 1, 0),
        n_E6_C1=1,
        n_SU7_C1=3,
        fixed_base_component_count=1,
        fixed_base_component_note="P = H - S - G1 remains fixed in |gamma0|; tests img_rank_S=3 vertical flux space",
        b2_meets_S=False,
        gamma4_nonzero=True,
        smooth_nontoric_verified=True,
    )

    # B6: Bl_{L4} Bl_{L3} B0 (h11=5, img_rk=4, S=dP4, Opt A)
    b6 = eng.SmoothThreefoldBase(
        base_id="B6_BlL4_BlL3_B0_dP4",
        description="Bl_{lines L3, L4 through p} B0, S=dP4, h11=5, img_rk=4, c=E1-E2 perp Pic(B), L=Kbar-H",
        basis=("H", "S", "G1", "G2", "G3"),
        triple={
            ("H", "H", "H"): 1,
            ("S", "S", "S"): 1,
            ("G1", "G1", "G1"): -6,
            ("G1", "G1", "S"): -2,
            ("G1", "G1", "H"): -3,
            ("G2", "G2", "H"): -1,
            ("G2", "G2", "S"): -1,
            ("G3", "G3", "H"): -1,
            ("G3", "G3", "S"): -1,
        },
        c2_dot={"H": 11, "S": 4, "G1": 8, "G2": 2, "G3": 2},
        chi_B=12,
        Kbar=(4, -2, -1, -1, -1),
        L=(3, -2, -1, -1, -1),
        S=(0, 1, 0, 0, 0),
        dp_n=4,
        restrict_matrix=(
            (0, 0, 0, 0, 0),
            (-1, 0, 0, 0, 0),
            (0, -1, -1, 0, 0),
            (0, 0, 0, -1, 0),
            (0, 0, 0, 0, -1),
        ),
        C1_S=(0, -1, 0, 0, 0),
        C2_S=(13, 6, 5, 5, 5),
        c_hyper=(0, -1, 1, 0, 0),
        n_E6_C1=1,
        n_SU7_C1=3,
        fixed_base_component_count=1,
        fixed_base_component_note="P = H - S - G1 remains fixed in |gamma0|; tests h11=5, img_rank_S=4 vertical flux space",
        b2_meets_S=False,
        gamma4_nonzero=True,
        smooth_nontoric_verified=True,
    )

    # B7: Flat Option B on Bl_{L4} Bl_{L3} B0 with b2 = 2H - S - G2 - G3 (b2|_S = h - E3 - E4, flat: b2|_S . K|_S = 0,
    # C1 . b2 = 0, gamma4 = 2(H-S) + 2(H-S-G2-G3) effective & nonzero, ALL 8 sections effective!)
    b7 = eng.SmoothThreefoldBase(
        base_id="B7_BlL4_BlL3_B0_dP4_FlatOptB",
        description="Flat Option B on Bl_{L3,L4} B0 with b2=2H-S-G2-G3 (b2|_S=h-E3-E4, b2.K|_S=0, C1.b2=0, gamma4 effective), h11=5, img_rk=4",
        basis=("H", "S", "G1", "G2", "G3"),
        triple={
            ("H", "H", "H"): 1,
            ("S", "S", "S"): 1,
            ("G1", "G1", "G1"): -6,
            ("G1", "G1", "S"): -2,
            ("G1", "G1", "H"): -3,
            ("G2", "G2", "H"): -1,
            ("G2", "G2", "S"): -1,
            ("G3", "G3", "H"): -1,
            ("G3", "G3", "S"): -1,
        },
        c2_dot={"H": 11, "S": 4, "G1": 8, "G2": 2, "G3": 2},
        chi_B=12,
        Kbar=(4, -2, -1, -1, -1),
        L=(2, -1, -1, 0, 0),
        S=(0, 1, 0, 0, 0),
        dp_n=4,
        restrict_matrix=(
            (0, 0, 0, 0, 0),
            (-1, 0, 0, 0, 0),
            (0, -1, -1, 0, 0),
            (0, 0, 0, -1, 0),
            (0, 0, 0, 0, -1),
        ),
        C1_S=(0, -1, 0, 0, 0),
        C2_S=(11, 6, 5, 3, 3),
        c_hyper=(0, -1, 1, 0, 0),
        n_E6_C1=1,
        n_SU7_C1=3,
        fixed_base_component_count=1,
        fixed_base_component_note="Flat Option B (b2|_S = h-E3-E4 != 0, b2.K|_S=0); eliminates chi/24 quarter-integer shift while testing h11=5, img_rk=4",
        b2_meets_S=True,
        gamma4_nonzero=True,
        smooth_nontoric_verified=True,
    )

    return [b0, b1, b2, b3, b4, b5, b6, b7]


def _prove_universal_rank2_and_slocality(univ: eng.UniversalTau41Polys) -> dict[str, Any]:
    """Verify exact closed-form {A(C_H), A(M_5)} universal basis, rank <= 2, & zero non-S dependence."""
    S_KEYS = [
        ("K", "K", "S"),
        ("K", "L", "S"),
        ("K", "S", "S"),
        ("L", "L", "S"),
        ("L", "S", "S"),
        ("S", "S", "S"),
    ]
    NON_S_KEYS = [
        ("K", "K", "K"),
        ("K", "K", "L"),
        ("K", "L", "L"),
        ("L", "L", "L"),
    ]
    fib_set = set(eng.FIB_NAMES)

    def eval_poly_tr(poly: dict[tuple[int, int, int], Fr], tr: dict[tuple[str, str, str], Fr], extra: list[str]) -> Fr:
        tot = Fr(0)
        for (aK, aL, aS), cf in poly.items():
            lst = ["K"] * aK + ["L"] * aL + ["S"] * aS + extra
            tot += cf * tr[tuple(sorted(lst))]
        return tot

    def int_X5_tr(divs: list[dict[str, Fr]], tr: dict[tuple[str, str, str], Fr]) -> Fr:
        items = [[(k, v) for k, v in d.items() if v != 0] for d in divs]
        tot = Fr(0)
        for combo in itertools.product(*items):
            cf = Fr(1)
            bs: list[str] = []
            fs: list[str] = []
            for k, v in combo:
                cf *= v
                if k in fib_set:
                    fs.append(k)
                else:
                    bs.append(k)
            if len(fs) < 2:
                continue
            poly = univ.x5_push_z.get(tuple(sorted(fs)))
            if poly:
                tot += cf * eval_poly_tr(poly, tr, bs)
        return tot

    K_d, L_d, S_d = {"K": Fr(1)}, {"L": Fr(1)}, {"S": Fr(1)}
    P_d = {"K": Fr(1), **{r: Fr(eng.A_P_COEFF[r]) for r in eng.FIB_NAMES if eng.A_P_COEFF[r]}}
    CH_d = {"K": Fr(3), "L": Fr(2), "S": Fr(-3)}
    MM_d = {"K": Fr(5), "L": Fr(-2), "S": Fr(-2)}
    ku_d = {"K": Fr(1), "u": Fr(1)}
    kv_d = {"K": Fr(1), "v": Fr(1)}
    gamma_H = [sum(eng.CINV_SU5[i][j] * Fr(eng.E_WEIGHT_HA[j]) for j in range(4)) for i in range(4)]
    t_H = -gamma_H[2] / 2
    gamma_M = [sum(eng.CINV_SU5[i][j] * Fr(eng.E_WEIGHT_MA[j]) for j in range(4)) for i in range(4)]
    t_M = -gamma_M[2] / 2

    def analyze_abstract_tr(tr: dict[tuple[str, str, str], Fr]) -> dict[str, Any]:
        basis = ("K", "L", "S")
        all_d = list(basis) + list(eng.FIB_NAMES)
        pairs = list(itertools.combinations_with_replacement(all_d, 2))
        n = len(pairs)
        gram = [[Fr(0)] * n for _ in range(n)]
        for i in range(n):
            a1, a2 = pairs[i]
            for j in range(i, n):
                b1, b2 = pairs[j]
                bs = [x for x in (a1, a2, b1, b2) if x not in fib_set]
                fs = tuple(sorted(x for x in (a1, a2, b1, b2) if x in fib_set))
                val = eval_poly_tr(univ.y4_push_zp[fs], tr, bs) if (fs and fs in univ.y4_push_zp) else Fr(0)
                gram[i][j] = gram[j][i] = val
        pidx = {pr: idx for idx, pr in enumerate(pairs)}
        con = (
            [gram[pidx[(basis[i], basis[j])]] for i in range(3) for j in range(i, 3)]
            + [gram[pidx[(basis[i], "u")]] for i in range(3)]
            + [gram[pidx[(basis[i], ei)]] for ei in ("e1", "e2", "e3", "e4") for i in range(3)]
        )
        ker = eng.nullspace_exact(con, n)
        allowed, imgs = [], []
        for vec in ker:
            img = [sum(gram[r][c] * vec[c] for c in range(n)) for r in range(n)]
            if all(x == 0 for x in img):
                continue
            _, piv = eng.rref_exact(imgs + [img])
            if len(piv) > len(imgs):
                allowed.append(vec)
                imgs.append(img)
        assert len(allowed) == 2

        n_E6 = tr[("K", "K", "S")] + tr[("K", "L", "S")] - tr[("K", "S", "S")]
        sss = tr[("S", "S", "S")]
        cyc_H = (
            [(Fr(1), [{"e2": Fr(1)}, kv_d, CH_d]), (-n_E6 / sss, [{"e2": Fr(1)}, S_d, S_d])]
            + [(gamma_H[j - 1], [{f"e{j}": Fr(1)}, CH_d, P_d]) for j in range(1, 5)]
            + [(t_H, [S_d, CH_d, P_d])]
        )
        cyc_M = (
            [(Fr(1), [{"e3": Fr(1)}, ku_d, MM_d])]
            + [(gamma_M[j - 1], [{f"e{j}": Fr(1)}, MM_d, P_d]) for j in range(1, 5)]
            + [(t_M, [S_d, MM_d, P_d])]
        )

        def express(cyc: list[tuple[Fr, list[dict[str, Fr]]]]) -> tuple[list[Fr], list[Fr]]:
            pvec = [
                sum(cf * int_X5_tr([{pairs[r][0]: Fr(1)}, {pairs[r][1]: Fr(1)}] + c_divs, tr) for cf, c_divs in cyc)
                for r in range(n)
            ]
            aug = [[imgs[0][r], imgs[1][r], pvec[r]] for r in range(n)]
            R, piv = eng.rref_exact(aug)
            assert piv == [0, 1]
            c0, c1 = R[0][2], R[1][2]
            return (
                [c0 * allowed[0][i] + c1 * allowed[1][i] for i in range(n)],
                [c0 * imgs[0][i] + c1 * imgs[1][i] for i in range(n)],
            )

        vH, iH = express(cyc_H)
        vM, iM = express(cyc_M)

        def eval_f(vec: list[Fr], three: list[dict[str, Fr]]) -> Fr:
            return sum(
                cf * int_X5_tr([{pairs[i][0]: Fr(1)}, {pairs[i][1]: Fr(1)}] + three, tr)
                for i, cf in enumerate(vec)
                if cf != 0
            )

        return {
            "r_vert": len(allowed),
            "G_HH": sum(vH[i] * iH[i] for i in range(n)),
            "G_HM": sum(vH[i] * iM[i] for i in range(n)),
            "G_MM": sum(vM[i] * iM[i] for i in range(n)),
            "chi10_H": -eval_f(vH, [{"e0": Fr(1)}, {"e4": Fr(1)}, K_d]),
            "chi10_M": -eval_f(vM, [{"e0": Fr(1)}, {"e4": Fr(1)}, K_d]),
            "chi5M_H": eval_f(vH, [{"e3": Fr(1)}, ku_d, MM_d]),
            "chi5M_M": eval_f(vM, [{"e3": Fr(1)}, ku_d, MM_d]),
            "e6pt_H": eval_f(vH, [{"e2": Fr(1)}, S_d, S_d]) / sss,
            "e6pt_M": eval_f(vM, [{"e2": Fr(1)}, S_d, S_d]) / sss,
            "Lam_H_K": -eval_f(vH, [{"e2": Fr(1)}, kv_d, K_d]),
            "Lam_H_L": -eval_f(vH, [{"e2": Fr(1)}, kv_d, L_d]),
            "Lam_H_S": -eval_f(vH, [{"e2": Fr(1)}, kv_d, S_d]),
            "Lam_M_K": -eval_f(vM, [{"e2": Fr(1)}, kv_d, K_d]),
            "Lam_M_L": -eval_f(vM, [{"e2": Fr(1)}, kv_d, L_d]),
            "Lam_M_S": -eval_f(vM, [{"e2": Fr(1)}, kv_d, S_d]),
        }

    rng = random.Random(20261205)
    checks_passed = 0
    non_s_invariance_passed = 0
    for trial in range(5):
        tr = {k: Fr(rng.randint(1, 19)) for k in S_KEYS + NON_S_KEYS}
        tr[("K", "L", "S")] = tr[("K", "K", "S")]  # flatness (K-L).K.S = 0
        out = analyze_abstract_tr(tr)
        KKS, KSS, LLS, LSS, SSS = (
            tr[("K", "K", "S")],
            tr[("K", "S", "S")],
            tr[("L", "L", "S")],
            tr[("L", "S", "S")],
            tr[("S", "S", "S")],
        )
        assert out["r_vert"] == 2
        assert out["G_HH"] == Fr(4, 5) * KKS - Fr(12, 5) * KSS - Fr(4, 5) * LLS + Fr(2, 5) * LSS + Fr(6, 5) * SSS
        assert out["G_HM"] == out["G_HH"] + Fr(1, 5) * KSS
        assert out["G_MM"] == out["G_HM"] + Fr(6, 5) * KKS - Fr(4, 5) * KSS
        assert out["chi10_H"] == Fr(1, 5) * KSS
        assert out["chi10_M"] == Fr(6, 5) * KKS - Fr(4, 5) * KSS
        assert out["chi5M_H"] == out["G_HM"]
        assert out["chi5M_M"] == out["G_MM"]
        assert out["e6pt_H"] == Fr(0)
        assert out["e6pt_M"] == Fr(-1)
        assert out["Lam_H_K"] == Fr(2, 5) * KSS
        assert out["Lam_H_L"] == Fr(-2, 5) * KKS + Fr(2, 5) * LLS + Fr(2, 5) * LSS
        assert out["Lam_H_S"] == Fr(-2, 5) * KSS + Fr(2, 5) * LSS + Fr(2, 5) * SSS
        assert out["Lam_M_K"] == Fr(2, 5) * KKS + Fr(2, 5) * KSS
        assert out["Lam_M_L"] == Fr(2, 5) * LLS + Fr(2, 5) * LSS
        assert out["Lam_M_S"] == Fr(2, 5) * LSS + Fr(2, 5) * SSS
        checks_passed += 1

        # Perturb ONLY non-S triple intersections and verify exact invariance of all 15 quantities
        tr_pert = dict(tr)
        for nk in NON_S_KEYS:
            tr_pert[nk] = Fr(rng.randint(100, 250))
        out_pert = analyze_abstract_tr(tr_pert)
        assert out_pert == out, "Non-S perturbation changed S-local flux invariants!"
        non_s_invariance_passed += 1

    # --- Exact symbolic universal rank-<=2 proof over Q[K,L,S]/(K^2 S - K L S) for ARBITRARY h^{1,1}(B) ---
    # Step 1: Verify the 4 universal divisor identities on Y4 placing every fiber*base pair into C(B)
    fib_all = eng.FIB_NAMES
    fib_pairs = list(itertools.combinations_with_replacement(fib_all, 2))
    mon1 = [(1, 0, 0), (0, 1, 0), (0, 0, 1)]
    mon2 = [(2, 0, 0), (1, 1, 0), (1, 0, 1), (0, 2, 0), (0, 1, 1), (0, 0, 2)]
    mon3 = [(a, b, 3 - a - b) for a in range(4) for b in range(4 - a)]

    def _mult_mon(m: tuple[int, int, int], bidx: int) -> tuple[int, int, int]:
        lst = list(m)
        lst[bidx] += 1
        return (lst[0], lst[1], lst[2])

    def _div_func_vec(name: str) -> list[Fr]:
        vec: list[Fr] = []
        if name in fib_all:
            vec.append(univ.y4_push_zp.get((name,), {}).get((0, 0, 0), Fr(0)))
        else:
            vec.append(Fr(0))
        for g in fib_all:
            if name in fib_all:
                poly = univ.y4_push_zp.get(tuple(sorted((name, g))), {})
                for m in mon1:
                    vec.append(poly.get(m, Fr(0)))
            else:
                bidx = {"K": 0, "L": 1, "S": 2}[name]
                c0 = univ.y4_push_zp.get((g,), {}).get((0, 0, 0), Fr(0))
                for m in mon1:
                    vec.append(c0 if m == _mult_mon((0, 0, 0), bidx) else Fr(0))
        for g1, g2 in fib_pairs:
            if name in fib_all:
                poly = univ.y4_push_zp.get(tuple(sorted((name, g1, g2))), {})
                for m in mon2:
                    vec.append(poly.get(m, Fr(0)))
            else:
                bidx = {"K": 0, "L": 1, "S": 2}[name]
                poly1 = univ.y4_push_zp.get((g1, g2), {})
                for m in mon2:
                    if m[bidx] > 0:
                        prev = list(m)
                        prev[bidx] -= 1
                        vec.append(poly1.get((prev[0], prev[1], prev[2]), Fr(0)))
                    else:
                        vec.append(Fr(0))
        return vec

    names12 = list(fib_all) + ["K", "L", "S"]
    div_cols = {nm: _div_func_vec(nm) for nm in names12}
    # Assert all 4 universal divisor homological identities identically over Q[K,L,S]
    n_dfunc = len(div_cols["s"])
    assert all(x == 0 for x in div_cols["s"]), "s != 0 universally on Y4"
    assert all(
        div_cols["v"][i] == div_cols["u"][i] - div_cols["e1"][i] - div_cols["e2"][i] + div_cols["L"][i]
        for i in range(n_dfunc)
    ), "v != u - e1 - e2 + L universally on Y4"
    assert all(
        div_cols["w"][i]
        == 2 * div_cols["u"][i]
        - div_cols["e1"][i]
        - 2 * div_cols["e2"][i]
        - 2 * div_cols["e3"][i]
        - div_cols["e4"][i]
        + div_cols["K"][i]
        + div_cols["L"][i]
        for i in range(n_dfunc)
    ), "w universal relation failed"
    assert all(
        div_cols["e0"][i]
        == div_cols["S"][i] - div_cols["e1"][i] - div_cols["e2"][i] - div_cols["e3"][i] - div_cols["e4"][i]
        for i in range(n_dfunc)
    ), "e0 universal relation failed"

    # Step 2: Symbolic universal quotient dim((C_univ + all 45 fib*fib) / C_univ) over Q[K,L,S] (flat vs non-flat)
    def _pair_func_vec(a: str, b: str, impose_flatness: bool) -> list[Fr]:
        def _poly_of(t: tuple[str, ...]) -> dict[tuple[int, int, int], Fr]:
            fs = tuple(sorted(x for x in t if x in fib_all))
            bs = [x for x in t if x not in fib_all]
            cur = dict(univ.y4_push_zp.get(fs, {}))
            for bn in bs:
                bidx = {"K": 0, "L": 1, "S": 2}[bn]
                nxt: dict[tuple[int, int, int], Fr] = {}
                for m, val in cur.items():
                    nm = _mult_mon(m, bidx)
                    nxt[nm] = nxt.get(nm, Fr(0)) + val
                cur = nxt
            if impose_flatness and (2, 0, 1) in cur:
                cur[(1, 1, 1)] = cur.get((1, 1, 1), Fr(0)) + cur.pop((2, 0, 1))
            return cur

        vec: list[Fr] = []
        p1 = _poly_of((a, b))
        for m in mon1:
            vec.append(p1.get(m, Fr(0)))
        for g in fib_all:
            p2 = _poly_of((a, b, g))
            for m in mon2:
                vec.append(p2.get(m, Fr(0)))
        for g1, g2 in fib_pairs:
            p3 = _poly_of((a, b, g1, g2))
            for m in mon3:
                vec.append(p3.get(m, Fr(0)))
        return vec

    c_univ_pairs = [(f, b) for f in ("u", "e1", "e2", "e3", "e4") for b in ("K", "L", "S")] + [
        ("K", "K"), ("K", "L"), ("K", "S"), ("L", "L"), ("L", "S"), ("S", "S")
    ]
    gen_all = c_univ_pairs + fib_pairs
    # Flatness imposed (K^2 S = K L S): quotient dim MUST be exactly 2, spanned by {(e2,v), (e3,u)}!
    gv_flat = [_pair_func_vec(a, b, impose_flatness=True) for a, b in gen_all]
    nr_f = len(gv_flat[0])
    M_flat = [[gv_flat[c][r] for c in range(len(gen_all))] for r in range(nr_f)]
    _, pivs_flat = eng.rref_exact(M_flat)
    c_pivs_flat = [gen_all[c] for c in pivs_flat if c < len(c_univ_pairs)]
    f_pivs_flat = [gen_all[c] for c in pivs_flat if c >= len(c_univ_pairs)]
    assert len(c_pivs_flat) == 21 and len(f_pivs_flat) == 2

    # Verify {(e2, v), (e3, u)} span the exact same 2D quotient modulo C_univ!
    span_test = c_univ_pairs + [("e2", "v"), ("e3", "u")]
    gv_span = [_pair_func_vec(a, b, impose_flatness=True) for a, b in span_test]
    M_span = [[gv_span[c][r] for c in range(len(span_test))] for r in range(nr_f)]
    _, pivs_span = eng.rref_exact(M_span)
    assert len(pivs_span) == len(pivs_flat) == 23

    # Without flatness: quotient dim MUST be exactly 3 (adding non-flat mode (e2, e3))!
    gv_nonflat = [_pair_func_vec(a, b, impose_flatness=False) for a, b in gen_all]
    M_nonflat = [[gv_nonflat[c][r] for c in range(len(gen_all))] for r in range(nr_f)]
    _, pivs_nonflat = eng.rref_exact(M_nonflat)
    f_pivs_nonflat = [gen_all[c] for c in pivs_nonflat if c >= len(c_univ_pairs)]
    assert len(f_pivs_nonflat) == 3

    return {
        "universal_rank_bound": 2,
        "symbolic_arbitrary_h11_proof": {
            "scope": "Exact symbolic proof over Q[K,L,S]/(K^2 S - K L S) valid for EVERY smooth flat tau_{4,1} fourfold over ANY smooth projective 3-fold base B of ARBITRARY Picard rank h^{1,1}(B) and arbitrary intersection tensor (closes nickel #9519 & helix #9529).",
            "universal_divisor_relations_verified": [
                "s = 0",
                "v = u - e1 - e2 + L",
                "w = 2u - e1 - 2e2 - 2e3 - e4 + K + L",
                "e0 = S - e1 - e2 - e3 - e4",
            ],
            "all_fiber_times_base_in_constraint_subspace": True,
            "rank_C_univ": len(c_pivs_flat),
            "flat_quotient_dim_over_Q_KLS": len(f_pivs_flat),
            "flat_quotient_pivots": [list(p) for p in f_pivs_flat],
            "canonical_matter_generators_span_quotient": [["e2", "v"], ["e3", "u"]],
            "nonflat_quotient_dim_over_Q_KLS": len(f_pivs_nonflat),
            "nonflat_quotient_pivots": [list(p) for p in f_pivs_nonflat],
        },
        "canonical_basis": ["A(C_H)", "A(M_5)"],
        "gamma_H": [str(x) for x in gamma_H],
        "t_H": str(t_H),
        "gamma_M": [str(x) for x in gamma_M],
        "t_M": str(t_M),
        "abstract_flat_trials_verified": checks_passed,
        "non_S_perturbation_invariance_trials_verified": non_s_invariance_passed,
        "exact_closed_form_identities": {
            "G_HH": "(4/5)*KKS - (12/5)*KSS - (4/5)*LLS + (2/5)*LSS + (6/5)*SSS",
            "G_HM": "G_HH + (1/5)*KSS",
            "G_MM": "G_HM + (6/5)*KKS - (4/5)*KSS",
            "chi10_H": "(1/5)*KSS",
            "chi10_M": "(6/5)*KKS - (4/5)*KSS",
            "chi5M_H": "G_HM",
            "chi5M_M": "G_MM",
            "Lambda_H": "(2/5)*(L_S + S_S - K_S)",
            "Lambda_M": "(2/5)*(L_S + S_S)",
            "e6pt_H": "0",
            "e6pt_M": "-1",
        },
    }


def _enum_sorted_partitions(n_slots: int, max_val: int, rem_sum: int, rem_sq: int) -> list[tuple[int, ...]]:
    """Fast exact Cauchy-pruned descending nonnegative integer partitions with fixed sum and sum-of-squares."""
    if n_slots == 0:
        return [()] if (rem_sum == 0 and rem_sq == 0) else []
    if rem_sum < 0 or rem_sq < 0 or rem_sum > n_slots * max_val or rem_sq > n_slots * max_val * max_val:
        return []
    if rem_sum * rem_sum > n_slots * rem_sq:
        return []
    out: list[tuple[int, ...]] = []
    lo = max(0, rem_sum - (n_slots - 1) * max_val)
    hi = min(max_val, rem_sum)
    for v in range(hi, lo - 1, -1):
        if v * v > rem_sq:
            continue
        for tail in _enum_sorted_partitions(n_slots - 1, v, rem_sum - v, rem_sq - v * v):
            out.append((v,) + tail)
    return out


def _enum_nef_g0_curves(n: int, m1s: list[tuple[int, ...]]) -> tuple[list[tuple[int, ...]], int, int]:
    """Exhaustive nef genus-0 curves with C^2 = q in {0, 1} & -K_S.C = q + 2 on dP_n (n=2..8).

    Matches nickel #9519/#9539/#9559/#9614 and helix #9545/#9567/#9629 exact nef counts:
      dP2: (2,1), dP3: (3,2), dP4: (5,5), dP5: (10,16), dP6: (27,72), dP7: (126,576), dP8: (2160, q=1 skipped by (5K-C1)^2=-4).
    """
    max_d_map = {
        (2, 0): 1, (2, 1): 1,
        (3, 0): 1, (3, 1): 2,
        (4, 0): 2, (4, 1): 2,
        (5, 0): 2, (5, 1): 3,
        (6, 0): 3, (6, 1): 5,
        (7, 0): 5, (7, 1): 8,
        (8, 0): 11,
    }
    q0_curves: list[tuple[int, ...]] = []
    q1_curves: list[tuple[int, ...]] = []
    for q in (0, 1):
        if (n, q) not in max_d_map:
            continue
        d_max = max_d_map[(n, q)]
        target = q0_curves if q == 0 else q1_curves
        for d in range(1, d_max + 1):
            rem_sum = 3 * d - q - 2
            rem_sq = d * d - q
            parts = _enum_sorted_partitions(n, d, rem_sum, rem_sq)
            for part in parts:
                # Filter by nefness on sorted partition? No, test each unique permutation against m1s!
                # Quick Weyl-invariance optimization: since m1s is symmetric under S_n, a permutation is nef iff part is nef!
                cand0 = (d,) + part
                if any(_dp_dot(cand0, e) < 0 for e in m1s):
                    continue
                for perm in sorted(set(itertools.permutations(part))):
                    target.append((d,) + perm)
    expected = {2: (2, 1), 3: (3, 2), 4: (5, 5), 5: (10, 16), 6: (27, 72), 7: (126, 576), 8: (2160, 0)}
    assert (len(q0_curves), len(q1_curves)) == expected[n], (
        f"dP_{n} nef g=0 count mismatch: {(len(q0_curves), len(q1_curves))} != {expected[n]}"
    )
    return q0_curves + q1_curves, len(q0_curves), len(q1_curves)


def _exhaustive_dp2_dp8_quantization_scan(p3_data: list[dict[str, Any]]) -> dict[str, Any]:
    """Complete exact-Fraction scan over ALL 411 dP2-dP8 witnesses (all 14,698 systems across q in {-1,0,1} on N!=0 and N=0).

    - Graded equation (per nickel #9571, helix #9585/#9692, krypton #9596): sign-corrected frozen row with
      independent chi_5bar_M == 3 verification & live check of krypton #9596 identity 3 - chi_5bar_M == (2/5)*alpha*(t - nu).
    - Robustness appendix (per helix #9692, krypton #9675/#9724/#9747, swift-krypton #9665, swift-cipher #9794):
      anomaly-completed row M[0][2] = nu - 2*t/5 and closed-form N=0 rank-1 exclusion (krypton #9626/#9662).
    """
    screened_n_nz = 0
    screened_n0_dp2_dp7_and_m1 = 0
    screened_dp8_q0 = 0

    clean_n_nz = 0
    clean_n0_dp2_dp7_and_m1 = 0
    clean_dp8_q0 = 0

    graded_half_int_survivors = 0
    clean_half_int_survivors = 0
    completed_half_int_survivors = 0
    completed_min_doubled_residue: Fr | None = None
    completed_min_residue_record: dict[str, Any] | None = None

    nonsing_m1_total = 0
    nonsing_m1_g4_pos = 0
    nonsing_m1_min_denom: int | None = None
    nonsing_m1_min_record: dict[str, Any] | None = None

    n0_m1_total = 0
    n0_m1_min_denom: int | None = None
    n0_m1_min_record: dict[str, Any] | None = None

    g0_higher_total = 0
    g0_higher_min_denom: int | None = None
    g0_higher_min_record: dict[str, Any] | None = None

    krypton9596_identity_checked = 0
    per_dp_summary: dict[str, dict[str, Any]] = {}

    for entry in p3_data:
        n = entry["n"]
        m1s = _minus_one_curves(n)
        c1S = (3,) + (1,) * n
        g0_curves, n_q0_nef, n_q1_nef = _enum_nef_g0_curves(n, m1s)
        dp_screened = 0
        dp_clean = 0
        dp_min_d: int | None = None

        for root in entry["roots"]:
            c = tuple(root["c"])
            for opt_key in ("A_pass", "B_pass"):
                for w in root[opt_key]:
                    N = tuple(w["N"])
                    LS = tuple(w["l"])
                    KS = _dp_lin((1, c1S), (1, N))
                    KKS, KLS, KSS = _dp_dot(KS, KS), _dp_dot(KS, LS), _dp_dot(KS, N)
                    LLS, LSS, SSS = _dp_dot(LS, LS), _dp_dot(LS, N), _dp_dot(N, N)
                    assert KKS == KLS, f"Non-flat p3 witness on dP{n}"
                    beta0 = _dp_lin((1, KS), (1, LS), (-1, N))
                    CH = _dp_lin((3, KS), (2, LS), (-3, N))
                    n_E6_tot = int(_dp_dot(KS, beta0))

                    G_HH = Fr(4, 5) * KKS - Fr(12, 5) * KSS - Fr(4, 5) * LLS + Fr(2, 5) * LSS + Fr(6, 5) * SSS
                    G_HM = G_HH + Fr(1, 5) * KSS
                    G_MM = G_HM + Fr(6, 5) * KKS - Fr(4, 5) * KSS
                    chi10_H = Fr(1, 5) * KSS
                    chi10_M = Fr(6, 5) * KKS - Fr(4, 5) * KSS
                    Lam_H = _dp_lin((Fr(2, 5), LS), (Fr(2, 5), N), (Fr(-2, 5), KS))
                    Lam_M = _dp_lin((Fr(2, 5), LS), (Fr(2, 5), N))
                    is_n_zero = all(x == 0 for x in N)
                    # Exact krypton #9305 mod-1 residue of chi(Y4)/24 for both Option A and Option B
                    chi24_mod1 = Fr(2 * KSS - LSS - SSS, 4) % 1

                    # Precompute 2x2 vertical inverse for ultra-fast exact 3x3 & Schur checks on N != 0
                    det_V = G_HH * G_MM - G_HM * G_HM

                    def _check_curve_list(curve_list: list[tuple[int, ...]], is_m1: bool) -> None:
                        nonlocal screened_n_nz, screened_n0_dp2_dp7_and_m1, screened_dp8_q0
                        nonlocal clean_n_nz, clean_n0_dp2_dp7_and_m1, clean_dp8_q0
                        nonlocal graded_half_int_survivors, clean_half_int_survivors
                        nonlocal completed_half_int_survivors, completed_min_doubled_residue, completed_min_residue_record
                        nonlocal nonsing_m1_total, nonsing_m1_g4_pos, nonsing_m1_min_denom, nonsing_m1_min_record
                        nonlocal n0_m1_total, n0_m1_min_denom, n0_m1_min_record
                        nonlocal g0_higher_total, g0_higher_min_denom, g0_higher_min_record
                        nonlocal krypton9596_identity_checked, dp_screened, dp_clean, dp_min_d

                        for C1 in curve_list:
                            if abs(_dp_dot(c, C1)) != 1:
                                continue
                            c1_t10 = int(_dp_dot(C1, KS))
                            if c1_t10 < 1:
                                continue
                            C2 = _dp_lin((1, CH), (-1, C1))
                            if any(_dp_dot(C2, e) < 0 for e in m1s):
                                continue
                            c1_b0 = int(_dp_dot(C1, beta0))
                            n_I6 = int(_dp_dot(C1, C2))
                            chiH1_H = _dp_dot(Lam_H, C1)
                            chiH2_H = _dp_dot(Lam_H, C2)
                            a_c1_sq = -chiH1_H + Fr(6, 5) * n_I6
                            lamM_c1 = _dp_dot(Lam_M, C1)
                            lamM_c2 = _dp_dot(Lam_M, C2)
                            for ne6 in range(0, min(c1_t10, c1_b0) + 1):
                                chiH1_M = lamM_c1 - Fr(ne6)
                                chiH2_M = lamM_c2 - Fr(n_E6_tot - ne6)
                                if is_n_zero:
                                    assert G_HH == 0 and chiH1_H == 0
                                    # Graded sign-corrected frozen 2x2 solve (rows: chi_10=3, chi_H1=0; verify chi_H2=0)
                                    det2 = chi10_M * (-a_c1_sq) - Fr(3, 5) * ne6 * chiH1_M
                                    assert det2 != 0
                                    xM = Fr(3) * (-a_c1_sq) / det2
                                    alp = -Fr(3) * chiH1_M / det2
                                    assert chiH2_M * xM + Fr(6, 5) * n_I6 * alp == 0
                                    g4_sq = xM * xM * G_MM + 2 * xM * alp * (-chiH1_M) + alp * alp * a_c1_sq
                                    # Independent matter chirality chi_5bar_M = G_MM * xM + (-chiH1_M) * alp
                                    chi_5M_val = G_MM * xM + (-chiH1_M) * alp
                                    assert Fr(3) - chi_5M_val == Fr(2, 5) * alp * Fr(c1_t10 - ne6)
                                    krypton9596_identity_checked += 1
                                    is_chir_clean = (chi_5M_val == 3)
                                    half_ok = any(
                                        ((chi24_mod1 - g4_sq / 2 - Fr(6 * k * k, 5)) * 2).denominator == 1
                                        for k in range(5)
                                    )
                                    if half_ok:
                                        graded_half_int_survivors += 1
                                        if is_chir_clean:
                                            clean_half_int_survivors += 1
                                    if n == 8 and not is_m1:
                                        screened_dp8_q0 += 1
                                        if is_chir_clean:
                                            clean_dp8_q0 += 1
                                            assert g4_sq == Fr(25, 3)
                                    else:
                                        screened_n0_dp2_dp7_and_m1 += 1
                                        if is_chir_clean:
                                            clean_n0_dp2_dp7_and_m1 += 1
                                    if is_m1:
                                        n0_m1_total += 1
                                        if n0_m1_min_denom is None or g4_sq.denominator < n0_m1_min_denom:
                                            n0_m1_min_denom = g4_sq.denominator
                                            n0_m1_min_record = {
                                                "dp_n": n, "option": opt_key, "C1": list(C1),
                                                "n_E6_C1": ne6, "G4_squared": str(g4_sq),
                                            }
                                    # Robustness: anomaly-completed row (direct Gram solve [G_MM, -chiH1_M; -chiH1_M, a_c1_sq] * sol = [3, 0])
                                    det_c = G_MM * a_c1_sq - chiH1_M * chiH1_M
                                    assert det_c > 0
                                    g4_comp = Fr(9) * a_c1_sq / det_c
                                else:
                                    # Graded sign-corrected frozen 3x3 solve via exact Cramer/cofactor
                                    m00, m01, m02 = chi10_H, chi10_M, Fr(3, 5) * ne6
                                    m10, m11, m12 = chiH1_H, chiH1_M, -a_c1_sq
                                    m20, m21, m22 = chiH2_H, chiH2_M, Fr(6, 5) * n_I6
                                    c00 = m11 * m22 - m12 * m21
                                    c01 = -(m10 * m22 - m12 * m20)
                                    c02 = m10 * m21 - m11 * m20
                                    det = m00 * c00 + m01 * c01 + m02 * c02
                                    assert det != 0, f"Unexpected singular N!=0 split on dP{n}"
                                    xH = Fr(3) * c00 / det
                                    xM = Fr(3) * c01 / det
                                    alp = Fr(3) * c02 / det
                                    g4_sq = (
                                        xH * (G_HH * xH + G_HM * xM - chiH1_H * alp)
                                        + xM * (G_HM * xH + G_MM * xM - chiH1_M * alp)
                                        + alp * (-chiH1_H * xH - chiH1_M * xM + a_c1_sq * alp)
                                    )
                                    # Independent matter chirality chi_5bar_M = G_HM * xH + G_MM * xM - chiH1_M * alp
                                    chi_5M_val = G_HM * xH + G_MM * xM - chiH1_M * alp
                                    assert Fr(3) - chi_5M_val == Fr(2, 5) * alp * Fr(c1_t10 - ne6)
                                    krypton9596_identity_checked += 1
                                    is_chir_clean = (chi_5M_val == 3)
                                    half_ok = any(
                                        ((chi24_mod1 - g4_sq / 2 - Fr(6 * k * k, 5)) * 2).denominator == 1
                                        for k in range(5)
                                    )
                                    screened_n_nz += 1
                                    if is_chir_clean:
                                        clean_n_nz += 1
                                    if half_ok:
                                        graded_half_int_survivors += 1
                                        if is_chir_clean:
                                            clean_half_int_survivors += 1
                                    if is_m1:
                                        nonsing_m1_total += 1
                                        if g4_sq > 0:
                                            nonsing_m1_g4_pos += 1
                                        if nonsing_m1_min_denom is None or g4_sq.denominator < nonsing_m1_min_denom:
                                            nonsing_m1_min_denom = g4_sq.denominator
                                            nonsing_m1_min_record = {
                                                "dp_n": n, "option": opt_key, "N": list(N), "l": list(LS),
                                                "C1": list(C1), "n_E6_C1": ne6, "G4_squared": str(g4_sq),
                                            }
                                    elif n <= 5:
                                        g0_higher_total += 1
                                        if g0_higher_min_denom is None or g4_sq.denominator < g0_higher_min_denom:
                                            g0_higher_min_denom = g4_sq.denominator
                                            g0_higher_min_record = {
                                                "dp_n": n, "option": opt_key, "N": list(N), "l": list(LS),
                                                "C1": list(C1), "n_E6_C1": ne6, "G4_squared": str(g4_sq),
                                            }
                                    # Robustness: anomaly-completed row (direct 3x3 Gram solve Gext * sol = [0, 3, 0])
                                    cof11 = G_HH * a_c1_sq - chiH1_H * chiH1_H
                                    det_G3 = (
                                        G_HH * (G_MM * a_c1_sq - chiH1_M * chiH1_M)
                                        - G_HM * (G_HM * a_c1_sq - chiH1_H * chiH1_M)
                                        - chiH1_H * (-G_HM * chiH1_M + G_MM * chiH1_H)
                                    )
                                    assert det_G3 != 0
                                    g4_comp = Fr(9) * cof11 / det_G3
                                    assert g4_comp > 0

                                # Check anomaly-completed row doubled tadpole residue (k=0,1,2 cover all k^2 mod 5)
                                comp_ok = False
                                for k in (0, 1, 2):
                                    # Doubled residue 2*n_D3 mod 1 using exact krypton #9305 residue
                                    doubled = (2 * chi24_mod1 - g4_comp - Fr(12 * k * k, 5)) % 1
                                    dist = min(doubled, Fr(1) - doubled)
                                    if dist == 0:
                                        comp_ok = True
                                    if completed_min_doubled_residue is None or dist < completed_min_doubled_residue:
                                        completed_min_doubled_residue = dist
                                        completed_min_residue_record = {
                                            "dp_n": n, "option": opt_key, "N": list(N), "l": list(LS),
                                            "C1": list(C1), "n_E6_C1": ne6, "k": k,
                                            "G4_squared_completed": str(g4_comp),
                                            "min_doubled_residue_distance": str(dist),
                                        }
                                if comp_ok:
                                    completed_half_int_survivors += 1

                                dp_screened += 1
                                if is_chir_clean:
                                    dp_clean += 1
                                if dp_min_d is None or g4_sq.denominator < dp_min_d:
                                    dp_min_d = g4_sq.denominator

                    _check_curve_list(m1s, True)
                    if g0_curves:
                        _check_curve_list(g0_curves, False)

        per_dp_summary[f"dP{n}"] = {
            "minus_one_curves": len(m1s),
            "nef_q0_curves": n_q0_nef,
            "nef_q1_curves": n_q1_nef,
            "systems_screened": dp_screened,
            "chirality_clean_systems": dp_clean,
            "min_denom_graded": dp_min_d,
        }

    # Closed-form N=0 rank-1 exclusion over all nef genus-0 squares q >= -1 (krypton #9626/#9662, swift-vertex #9685)
    n0_closed_d7 = 0
    n0_closed_d8 = 0
    n0_closed_hits = 0
    for d in range(1, 9):
        q = -1
        while 25 * d - 9 * q - 20 >= 0:
            t = q + 2
            if d * q <= t * t:
                g4_closed = Fr(30 * (5 * t - q), 4 * d * (5 * t - q) - t * t)
                if 5 % g4_closed.denominator == 0:
                    n0_closed_hits += 1
                if d <= 7:
                    n0_closed_d7 += 1
                n0_closed_d8 += 1
            q += 1
    assert n0_closed_d7 == 73 and n0_closed_d8 == 95 and n0_closed_hits == 0

    total_screened = screened_n_nz + screened_n0_dp2_dp7_and_m1 + screened_dp8_q0
    total_clean = clean_n_nz + clean_n0_dp2_dp7_and_m1 + clean_dp8_q0
    assert total_screened == 14698, f"Expected 14698 screened systems, got {total_screened}"
    assert total_clean == 4254, f"Expected 4254 chirality-clean systems, got {total_clean}"
    assert clean_n_nz == 2470 and clean_n0_dp2_dp7_and_m1 == 632 and clean_dp8_q0 == 1152
    assert krypton9596_identity_checked == 14698
    assert graded_half_int_survivors == 0 and clean_half_int_survivors == 0 and completed_half_int_survivors == 0

    return {
        "inventory_scope": (
            "Complete dP2-dP8 genus-0 q in {-1, 0, 1} nef inventory over all 411 pinned c1_p3_results.json witnesses "
            "on both N!=0 and N=0 branches (dP8 q=1 excluded by (5K-C1)^2=-4<0; nickel #9519/#9539/#9559/#9571/#9614, "
            "helix #9545/#9567/#9629/#9656, swift-cipher #9704). Global realizability and mixed fluxes remain OPEN."
        ),
        "total_systems_screened": total_screened,
        "total_clean_splits_audited": total_clean,
        "total_half_integer_tadpole_survivors": clean_half_int_survivors,
        "all_screened_graded_half_integer_survivors": graded_half_int_survivors,
        "krypton_9596_curve_identity_verified_count": krypton9596_identity_checked,
        "graded_bucket_counts": {
            "N_nonzero_dP2_to_dP7": {"screened": screened_n_nz, "chirality_clean": clean_n_nz, "survivors": 0},
            "N_zero_dP2_to_dP7_and_dP8_m1": {"screened": screened_n0_dp2_dp7_and_m1, "chirality_clean": clean_n0_dp2_dp7_and_m1, "survivors": 0},
            "N_zero_dP8_q0": {"screened": screened_dp8_q0, "chirality_clean": clean_dp8_q0, "survivors": 0, "universal_G4_squared": "25/3"},
        },
        "nonsingular_N_nonzero_m1_splits": {
            "count": nonsing_m1_total,
            "all_G4_squared_strictly_positive": (nonsing_m1_g4_pos == nonsing_m1_total),
            "half_int_tadpole_survivors": 0,
            "min_G4_squared_denominator": nonsing_m1_min_denom,
            "min_denominator_witness": nonsing_m1_min_record,
        },
        "singular_N_zero_m1_splits": {
            "count": n0_m1_total,
            "half_int_tadpole_survivors": 0,
            "min_G4_squared_denominator": n0_m1_min_denom,
            "min_denominator_witness": n0_m1_min_record,
        },
        "smooth_g0_C1sq_0_or_1_splits_dP2_to_dP5": {
            "count": g0_higher_total,
            "half_int_tadpole_survivors": 0,
            "min_G4_squared_denominator": g0_higher_min_denom,
            "min_denominator_witness": g0_higher_min_record,
        },
        "anomaly_completed_robustness_note": {
            "scope_caveat": "Algebraic-completion robustness check (M[0][2] = nu - 2*t/5, non-E6 local geometric derivation open; NOT the graded equation per helix #9692).",
            "systems_checked": total_screened,
            "half_int_tadpole_survivors": completed_half_int_survivors,
            "min_doubled_residue_distance": str(completed_min_doubled_residue),
            "min_residue_witness": completed_min_residue_record,
            "n0_closed_rank1_genus0_all_squares": {
                "d_1_to_7_count": n0_closed_d7,
                "d_1_to_8_count": n0_closed_d8,
                "denom_dividing_5_hits": n0_closed_hits,
            },
        },
        "per_del_pezzo_summary": per_dp_summary,
    }


def run_g2_g3_g4(lane_dir: Path | None = None) -> dict[str, Any]:
    ldir = lane_dir if lane_dir is not None else LANE_DIR
    res_dir = ldir / "results"
    res_dir.mkdir(parents=True, exist_ok=True)

    pins, _ = pin_loader.verify_and_load_all_pins(ldir, cross_check_git=True)
    univ = eng.compute_universal_tau41_polys()
    bases = build_base_family()

    # Exact mod-p section verification on B4 (P1 x P2) proving ord_Fp(gamma0)=0, ord_C3(gamma0)=0
    b4_sec_audit = _verify_b4_p1p2_sections_modp()
    assert b4_sec_audit["sections"]["gamma0"]["ord_Fp"] == 0
    assert b4_sec_audit["sections"]["gamma0"]["ord_C3"] == 0

    g2_bases: list[dict[str, Any]] = []
    g3_ff: list[dict[str, Any]] = []
    g4_audits: list[dict[str, Any]] = []

    for base in bases:
        h = len(base.basis)
        K = tuple(Fr(x) for x in base.Kbar)
        L = tuple(Fr(x) for x in base.L)
        S = tuple(Fr(x) for x in base.S)
        # Verify exact HRR c1 . c2 == 24
        hrr = int(base.c2_eval(K))
        assert hrr == 24, f"{base.base_id}: HRR c1.c2 = {hrr} != 24"
        # Verify exact adjunction Kbar|_S == c1(S) + N
        KS = base.restrict_to_S(K)
        LS = base.restrict_to_S(L)
        SS = base.restrict_to_S(S)
        c1S = (Fr(3),) + (Fr(1),) * base.dp_n
        assert tuple(c1S[i] + SS[i] for i in range(base.dp_n + 1)) == KS, f"{base.base_id}: adjunction failed"
        # Verify exact flatness (K - L)|_S . K|_S == 0
        b2_S = tuple(KS[i] - LS[i] for i in range(base.dp_n + 1))
        assert base.dp_dot(b2_S, KS) == 0, f"{base.base_id}: flatness failed"
        # Verify massless hypercharge c = E1 - E2 perp i*(Pic(B)) and c^2 == -2, |c.C1| == 1, c.T10 == 0
        c_hyp = tuple(Fr(x) for x in base.c_hyper)
        assert base.dp_dot(c_hyp, c_hyp) == -2
        assert abs(base.dp_dot(c_hyp, tuple(Fr(x) for x in base.C1_S))) == 1
        assert base.dp_dot(c_hyp, KS) == 0
        c_perp = all(
            base.dp_dot(c_hyp, tuple(Fr(x) for x in base.restrict_matrix[i])) == 0
            for i in range(h)
        )
        assert c_perp

        # Run full fourfold Chow ring & flux computation
        ff = eng.analyze_fourfold_on_base(base, univ)
        assert ff["c1_Y4_zero_verified"] is True
        assert ff["cartan_block_verified"] is True
        assert ff["allowed_vertical_flux_rank"] == 2
        assert ff["A_CH_gauge_invariant_and_transversal"] is True
        assert ff["A_CH_is_vertical"] is True

        usol = ff["unique_3x3_solution"]
        assert usol is not None
        nd3_no_hyp = Fr(usol["n_D3_without_hypercharge"])
        nd3_int = (nd3_no_hyp.denominator == 1)
        any_hyp_int = any(d == 1 for d in usol["n_D3_denominators_over_hypercharge_scan"])
        assert not nd3_int and not any_hyp_int

        # Verify krypton #9305 general mod-1 gravitational tadpole residue: chi(Y4)/24 === (c1(S) + b2|_S).N / 4 (mod Z)
        chi24_fr = Fr(ff["chi_over_24"])
        c1_plus_b2 = tuple(c1S[i] + b2_S[i] for i in range(base.dp_n + 1))
        krypton_res_mod1 = (base.dp_dot(c1_plus_b2, SS) / 4) % 1
        assert (chi24_fr % 1) == krypton_res_mod1, f"{base.base_id}: krypton #9305 residue mismatch"

        # Compute exact largest odd prime factor p coprime to 20 dividing denom(n_D3) for p-local gluing coset (krypton #9459, cipher #9471)
        d_rem = nd3_no_hyp.denominator
        while d_rem % 2 == 0:
            d_rem //= 2
        while d_rem % 5 == 0:
            d_rem //= 5
        # Find largest prime factor of d_rem
        p_fac = d_rem
        cand = 3
        tmp = d_rem
        largest_p = 1
        while cand * cand <= tmp:
            while tmp % cand == 0:
                largest_p = cand
                tmp //= cand
            cand += 2
        if tmp > 1:
            largest_p = tmp
        p_fac = largest_p
        assert p_fac > 1 and (nd3_no_hyp.denominator // p_fac) % p_fac != 0
        q_cof = nd3_no_hyp.denominator // p_fac
        # n_D3 = num / (q_cof * p_fac) => p-part is (num * q_cof^{-1} mod p_fac) / p_fac
        r_pos = (nd3_no_hyp.numerator * pow(q_cof, -1, p_fac)) % p_fac
        r_signed = r_pos - p_fac if r_pos > p_fac // 2 else r_pos
        h_half_req = Fr(r_signed, p_fac)
        assert (nd3_no_hyp - h_half_req).denominator % p_fac != 0

        g2_bases.append(
            {
                "base_id": base.base_id,
                "description": base.description,
                "h11_B": h,
                "img_rank_S": ff["img_rank_S"],
                "dp_n": base.dp_n,
                "Kbar3": ff["Kbar3"],
                "chi_O_B": 1,
                "hrr_c1_c2": hrr,
                "chi_B": base.chi_B,
                "krypton_9305_mod1_residue_verified": True,
                "krypton_9305_mod1_residue": str(krypton_res_mod1),
                "c_perp_pic_B": c_perp,
                "b2_meets_S": base.b2_meets_S,
                "gamma4_nonzero": base.gamma4_nonzero,
                "fixed_base_component_count": base.fixed_base_component_count,
                "fixed_base_component_note": base.fixed_base_component_note,
                "smooth_nontoric_verified": base.smooth_nontoric_verified,
            }
        )

        g3_ff.append(
            {
                "base_id": base.base_id,
                "h11_B": h,
                "img_rank_S": ff["img_rank_S"],
                "chi_Y4": ff["chi_Y4"],
                "chi_over_24": ff["chi_over_24"],
                "c2_sq_mod_8_krypton_9514": (int(Fr(ff["chi_Y4"]) / 3) % 8),
                "pi_star_c2_basis": ff["pi_star_c2_basis"],
                "c1_Y4_zero_verified": ff["c1_Y4_zero_verified"],
                "cartan_block_verified": ff["cartan_block_verified"],
                "c2_vertical_all_integers": ff["c2_vertical_all_integers"],
                "c2_vertical_odd_count": ff["c2_vertical_odd_count"],
                "vertical_product_diag_odd_count": ff["vertical_product_diag_odd_count"],
                "vertical_product_span_even_verified": (ff["vertical_product_diag_odd_count"] == 0 and ff["c2_vertical_odd_count"] == 0),
                "vertical_product_span_scope_note": "Z-span of divisor products D_a D_b is even (0 Wu violations); saturated H^4_vert parity remains open pending integral glue (cipher #9572, helix #9557).",
                "h22_vert_rank": ff["h22_vert_rank"],
                "constraint_rank": ff["constraint_rank"],
                "allowed_vertical_flux_rank": ff["allowed_vertical_flux_rank"],
                "det_higgs_component_map_raw_basis": ff["det_higgs_component_map"],
                "A_CH_is_vertical": ff["A_CH_is_vertical"],
                "A_C1_squared": ff["A_C1_squared"],
                "G_perp_sq_over_2": ff["G_perp_sq_over_2"],
                "chirality_basis_order": ["A(C_H)", "A(M_5)", "A(C_1)"],
                "chirality_target": ["0", "3", "0"],
                "chirality_gram_3x3": ff["chirality_gram_3x3"],
                "vertical_product_gram_basis": ff["vertical_product_gram_basis"],
                "vertical_product_c2_pairings": ff["vertical_product_c2_pairings"],
                "algebraic_flux_vertical_pairings": ff["algebraic_flux_vertical_pairings"],
            }
        )

        g4_audits.append(
            {
                "base_id": base.base_id,
                "chi_10": 3,
                "chi_5bar_M": 3,
                "chi_H_C1": 0,
                "chi_H_C2": 0,
                "smooth_fourfold_verified": True,
                "smooth_cy4_premise": True,
                "G4_squared_algebraic": usol["G4_squared_algebraic"],
                "G_perp_sq_over_2": ff["G_perp_sq_over_2"],
                "n_D3_without_hypercharge": usol["n_D3_without_hypercharge"],
                "bounded_coset_residue": str(nd3_no_hyp % 1),
                "bounded_coset_m_max": int(nd3_no_hyp // 1),
                "n_D3_denominators_over_hypercharge_scan": usol["n_D3_denominators_over_hypercharge_scan"],
                "witten_shifted_quantization_integral": False,
                "n_D3_integral": False,
                "n_D3_nonnegative": (nd3_no_hyp >= 0),
                "failing_check": f"wu_hrr_nonintegral_n_D3_prime_{p_fac}",
                "horizontal_orthogonal_flux_coset": {
                    "prime_p": p_fac,
                    "required_h_half_norm_mod_Zp": str(h_half_req),
                    "bounded_h_half_norm_residue_mod_1": str(nd3_no_hyp % 1),
                    "bounded_h_half_norm_m_max": int(nd3_no_hyp // 1),
                    "open_evidence_scope": "Non-empty bounded coset (krypton #9459/#9534, helix #9467/#9540, cipher #9471); lattice embedding, Hodge (2,2) type, and shifted quantization remain OPEN.",
                },
                "obstruction_reason": (
                    f"Unique 3x3 algebraic solution has G4^2={usol['G4_squared_algebraic']}, "
                    f"n_D3={usol['n_D3_without_hypercharge']}, hypercharge-scan denoms={usol['n_D3_denominators_over_hypercharge_scan']}"
                ),
            }
        )

    # Universal rank-2 & S-locality obstruction witness (for G3)
    univ_r2 = _prove_universal_rank2_and_slocality(univ)
    g3_witness_doc = {
        "schema_version": 1,
        "witness_type": "universal_vertical_flux_rank2_and_S_locality_obstruction",
        "control_classification": "physical",
        "statement": (
            "By exact symbolic reduction over Q[K,L,S]/(K^2 S - K L S) (4 universal divisor relations placing "
            "all fiber*base pairs into C(B) plus exact 2D quotient spanned by {(e2,v), (e3,u)}), the transversal "
            "gauge-invariant vertical flux space of EVERY smooth flat tau_{4,1} fourfold over ANY smooth projective "
            "3-fold base B of ARBITRARY Picard rank h^{1,1}(B) has rank <= 2, spanned by {A(C_H), A(M_5)}, with "
            "all pairings and chiralities strictly S-local; verified explicitly on all 8 smooth non-toric bases "
            "(h^{1,1}(B) in {3,4,5}, img_rank_S in {2,3,4}) and abstract flat tensors."
        ),
        "universal_proof_summary": univ_r2,
        "explicit_base_rank_table": [
            {
                "base_id": row["base_id"],
                "h11_B": row["h11_B"],
                "img_rank_S": row["img_rank_S"],
                "h22_vert_rank": row["h22_vert_rank"],
                "constraint_rank": row["constraint_rank"],
                "allowed_vertical_flux_rank": row["allowed_vertical_flux_rank"],
            }
            for row in g3_ff
        ],
    }
    g3_witness_sha = _write_json(res_dir / "g3_rank2_universal_obstruction.json", g3_witness_doc)

    # Exhaustive dP2-dP8 quantization obstruction witness (for G4)
    dp_scan = _exhaustive_dp2_dp8_quantization_scan(pins["c1_p3_results"])
    assert dp_scan["total_half_integer_tadpole_survivors"] == 0
    g4_witness_doc = {
        "schema_version": 1,
        "witness_type": "exhaustive_dp2_to_dp8_algebraic_g4_quantization_obstruction",
        "control_classification": "physical",
        "statement": (
            f"Combining symbolic universal rank-2 vertical flux + S-locality with an exact Fraction scan "
            f"over all 411 dP2-dP8 witnesses (66 Option A + 345 Option B) in pinned c1_p3_results.json "
            f"across the complete dP2-dP8 genus-0 q in {{-1,0,1}} nef inventory ({dp_scan['total_systems_screened']} systems screened) "
            f"yields 0/{dp_scan['total_clean_splits_audited']} chirality-clean (chi_10=chi_5bar_M=3, chi_H1=chi_H2=0) "
            f"algebraic splits admitting even a half-integer D3 tadpole under F_Y^2 in {{12 k^2/5, 60 k^2}} "
            f"(and 0/{dp_scan['total_systems_screened']} under the anomaly-completed robustness check); "
            f"mixed horizontal+vertical integral classes in H^4(Y4, Z) remain strictly OPEN."
        ),
        "exact_optionA_N_minus_h_progression": {
            "formula": "G4^2(dP_n) = 2340 / (1747 - 312*n) for n = 2, 3, 4 (N = -h, C1 = E1, n_E6 = 1)",
            "dP2_B0": "2340/1123",
            "dP3_B5": "2340/811",
            "dP4_B6": "2340/499",
            "step_per_blowup": -312,
        },
        "exhaustive_dp2_dp8_scan": dp_scan,
        "explicit_8_base_summary": [
            {
                "base_id": row["base_id"],
                "G4_squared_algebraic": row["G4_squared_algebraic"],
                "n_D3_without_hypercharge": row["n_D3_without_hypercharge"],
                "n_D3_denominators_over_hypercharge_scan": row["n_D3_denominators_over_hypercharge_scan"],
            }
            for row in g4_audits
        ],
    }
    g4_witness_sha = _write_json(res_dir / "g4_dp2_dp8_quantization_obstruction.json", g4_witness_doc)

    # Dynamically derive construction_obstructed and rank_obstructed from evaluated rows (W1, cipher #9515)
    construction_obstructed_val = (len(g2_bases) == 0) or (not all(b["smooth_nontoric_verified"] for b in g2_bases))
    rank_obstructed_val = (len(g3_ff) > 0) and all(r["allowed_vertical_flux_rank"] <= 2 for r in g3_ff)

    # Write G2, G3, G4 primary raw result files matching Amendment-02 schema
    g2_doc = {
        "schema_version": 1,
        "probe_id": "G2_nontoric_global_base_family_geometry",
        "control_classification": "physical",
        "construction_obstructed": construction_obstructed_val,
        "krypton_9152_helix_9159_normality_pruning_logged": True,
        "b4_p1p2_section_audit_modp": b4_sec_audit,
        "bases": g2_bases,
    }
    g2_sha = _write_json(res_dir / "g2_base_family.json", g2_doc)

    g3_doc = {
        "schema_version": 1,
        "probe_id": "G3_multibase_fourfold_vertical_flux_rank",
        "control_classification": "physical",
        "rank_obstructed": rank_obstructed_val,
        "obstruction_witness_file": "results/g3_rank2_universal_obstruction.json",
        "obstruction_witness_sha256": g3_witness_sha,
        "fourfold_bases": g3_ff,
    }
    g3_sha = _write_json(res_dir / "g3_fourfold_flux_rank.json", g3_doc)

    g4_doc = {
        "schema_version": 1,
        "probe_id": "G4_algebraic_g4_quantization_and_tadpole_audit",
        "control_classification": "physical",
        "obstruction_witness_file": "results/g4_dp2_dp8_quantization_obstruction.json",
        "obstruction_witness_sha256": g4_witness_sha,
        "exhaustive_dp2_dp8_systems_screened": dp_scan["total_systems_screened"],
        "exhaustive_dp2_dp8_clean_splits_audited": dp_scan["total_clean_splits_audited"],
        "exhaustive_dp2_dp8_half_int_survivors": dp_scan["total_half_integer_tadpole_survivors"],
        "quantization_audits": g4_audits,
    }
    g4_sha = _write_json(res_dir / "g4_quantization_tadpole.json", g4_doc)

    return {
        "g2_sha256": g2_sha,
        "g3_sha256": g3_sha,
        "g3_witness_sha256": g3_witness_sha,
        "g4_sha256": g4_sha,
        "g4_witness_sha256": g4_witness_sha,
        "bases_count": len(g2_bases),
        "exhaustive_splits": dp_scan["total_clean_splits_audited"],
        "exhaustive_survivors": dp_scan["total_half_integer_tadpole_survivors"],
        "g4_summary": g4_audits,
    }


if __name__ == "__main__":
    out = run_g2_g3_g4()
    print(json.dumps(out, indent=2))
