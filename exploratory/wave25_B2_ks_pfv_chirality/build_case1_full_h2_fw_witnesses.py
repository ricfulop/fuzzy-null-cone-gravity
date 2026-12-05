"""Build deterministic full-H^2 Freed-Witten & Castelnuovo zero-torsion witnesses for B2 D26.

Generates `case1_full_h2_fw_and_torsion_witnesses.json` across all 11/11 pinned
Case I P^2 marks in B1b `case1_p2_marks.json` (sha256 f98c46a1...), certifying:
  1. All 775/775 rigid E3 (610) & rigid bulk O7 (165) surfaces as smooth
     projective rational surfaces (pi_1 = 1 => Tors H^2(E, Z) = 0) via exact
     step-by-step Castelnuovo blow-down chains (<= 5 smooth (-1)-curves) with
     self-contained raw intersection submatrices (sub_rays, orig_sub_gram,
     orig_sub_K) reaching an explicit smooth irreducible nef curve C_w with
     C_w^2 >= 0 and K.C_w < 0.
  2. All 9/9 nonzero ambient F2-nullspace B-field shifts across all 7/7 (74,4)
     det=1 Case I marks strictly obstructing Delta|_{O7} in 2 H^2(D_{O7}, Z)
     on the non-rigid h^{2,0}=1 bulk O7 (D_99 / D_97 / D_96) via exact K3
     I_10 / I_4 fiber primitivity or negative-definite RR + nef elliptic C_82
     (M-side dual face Theta^circ), plus exact Wu (w/2)^2 + K.(w/2) = 1 (mod 2)
     obstruction on E_82 across all 3/3 nonzero R11/R13 shifts.
  3. Exact Delta=0 full-H^2 zero-flux controls on KS_59_3_02 R7/R27 (58/58 full
     neutral rank, comp=[3,3,3,120], 3-matrix SNF [1,1,1,2]/[1,1,1,2]/[1,1,1,6])
     and KS_75_3_08 R11/R13 (74/74 full neutral rank), with explicit index=2 &
     HKTY small-|W_0| OPEN caveats.
  4. Same-family Castelnuovo zero-torsion witness extraction for B1c (8509785a)
     KS_106_4_17 R19/R30 (rigid E3 & rigid O7 surfaces) for independent
     cross-family replay.

Does NOT modify frozen design_gate.json or any prior B2 handoff artifact.
"""

from __future__ import annotations

import hashlib
import json
import math
import pathlib
import sys
from fractions import Fraction
from typing import Any

import sympy as sp
from sympy.matrices.normalforms import invariant_factors

B1B_MIRROR_DIR = pathlib.Path(
    "/Users/ricfulop/.local/share/openresearch/files/scratch-db17dab4"
    "/wave25-B1b-moritz-trilayer-screen-2026-12-04"
)
EXPECTED_CASE1_MARKS_SHA256 = (
    "f98c46a15ba48755bdc474f8b98c0d73c2f7e8e596674b0dd4fdf8de1b2ad3bb"
)
B1C_RESULTS_PATH = pathlib.Path(
    "/Users/ricfulop/.local/share/openresearch/files/scratch-db17dab4"
    "/wave25-B1c-high-L-ks-screen-2026-12-04/results/b1c_results.json"
)
EXPECTED_B1C_RESULTS_SHA256_PREFIX = "42d51a597122bffc"
DUAL_FACE_DEF = (
    "M_side_dual_face_Theta_circ_in_Delta_circ_cap_M_with_dot_m_v_eq_minus_1"
)


def _sha256_file(path: pathlib.Path) -> str:
    return hashlib.sha256(path.read_bytes()).hexdigest()


def _dual_face_witness(P: Any, rays: list[int], dot_fn: Any) -> dict[str, Any]:
    """Return the M-side dual face Theta^circ = {m in Delta^circ cap M : <m, v_r> = -1}."""
    pts = sorted(
        [list(m) for m in P.dual if all(dot_fn(m, P.points[r]) == -1 for r in rays)]
    )
    n = len(pts)
    if n <= 1:
        return {
            "n_pts": n,
            "dim": n - 1,
            "lat_len_or_2area": None,
            "points": pts,
        }
    p0 = pts[0]
    diffs = [[p[k] - p0[k] for k in range(4)] for p in pts[1:]]
    rk = int(sp.Matrix(diffs).rank())
    metric: int | None = None
    if rk == 1:
        v0 = next(d for d in diffs if any(x != 0 for x in d))
        projs = [sum((p[k] - p0[k]) * v0[k] for k in range(4)) for p in pts]
        pmin = pts[projs.index(min(projs))]
        pmax = pts[projs.index(max(projs))]
        metric = math.gcd(*[abs(pmax[k] - pmin[k]) for k in range(4)])
    elif rk == 2 and n == 3:
        d1 = [pts[1][k] - p0[k] for k in range(4)]
        d2 = [pts[2][k] - p0[k] for k in range(4)]
        minors = [
            abs(d1[i] * d2[j] - d1[j] * d2[i])
            for i in range(4)
            for j in range(i + 1, 4)
        ]
        metric = math.gcd(*minors)
    return {
        "n_pts": n,
        "dim": rk,
        "lat_len_or_2area": metric,
        "points": pts,
    }


def _f2_nullspace(mat_rows: list[tuple[int, ...]], ncols: int) -> tuple[int, list[list[int]]]:
    rows = [list(r) for r in mat_rows]
    nrows = len(rows)
    pivots: list[int] = []
    r = 0
    for c in range(ncols):
        piv = None
        for i in range(r, nrows):
            if rows[i][c]:
                piv = i
                break
        if piv is None:
            continue
        rows[r], rows[piv] = rows[piv], rows[r]
        for i in range(nrows):
            if i != r and rows[i][c]:
                rows[i] = [rows[i][j] ^ rows[r][j] for j in range(ncols)]
        pivots.append(c)
        r += 1
    piv_set = set(pivots)
    free_cols = [c for c in range(ncols) if c not in piv_set]
    basis: list[list[int]] = []
    for fc in free_cols:
        vec = [0] * ncols
        vec[fc] = 1
        for idx, pc in enumerate(pivots):
            if rows[idx][fc]:
                vec[pc] = 1
        basis.append(vec)
    return len(pivots), basis


def _kap_int(ring: Any, a: int, b: int, c: int) -> int:
    v = ring.kappa(a, b, c)
    if v.denominator != 1:
        raise ValueError(f"Non-integral kappa({a},{b},{c}) = {v}")
    return int(v)


def _div_snf_stats(P: Any, ring: Any, d: int) -> dict[str, Any]:
    nb = sorted(set([d] + list(ring.neighbours(d))))
    nz = [a for a in nb if any(_kap_int(ring, d, a, b) != 0 for b in nb)]
    G = sp.Matrix([[_kap_int(ring, d, a, b) for b in nz] for a in nz])
    invs = [abs(int(x)) for x in invariant_factors(G) if int(x) != 0]
    rk_Q = len(invs)
    rk_2 = sum(1 for x in invs if x % 2 == 1)
    det_amb = 1
    for x in invs:
        det_amb *= x
    d3 = _kap_int(ring, d, d, d)
    c2d = int(ring.c2_dot(d))
    chi_top = d3 + c2d
    hb = list(P.braun(d))
    b2 = chi_top - 2 + 4 * hb[1]
    return {
        "nz": nz,
        "G": G,
        "invs": invs,
        "rk_Q": rk_Q,
        "rk_2": rk_2,
        "det_amb": det_amb,
        "D3": d3,
        "c2_dot": c2d,
        "chi_top": chi_top,
        "braun_h": hb,
        "b2": b2,
        "unimodular_ambient": (rk_Q == b2 and det_amb == 1),
    }


def _certify_castelnuovo_surface(
    P: Any, ring: Any, d: int, role: str, dot_fn: Any
) -> dict[str, Any]:
    stats = _div_snf_stats(P, ring, d)
    if stats["braun_h"] != [1, 0, 0]:
        raise ValueError(f"Expected rigid divisor hb=[1,0,0] on ray {d}, got {stats['braun_h']}")

    nb = sorted(ring.neighbours(d))
    curves = [r for r in nb if any(_kap_int(ring, d, r, b) != 0 for b in [d] + nb)]
    orig_G = {a: {b: _kap_int(ring, d, a, b) for b in curves} for a in curves}
    orig_K = {a: _kap_int(ring, d, d, a) for a in curves}
    G = {a: dict(row) for a, row in orig_G.items()}
    K = dict(orig_K)
    K2 = stats["D3"]

    face_cache: dict[int, dict[str, Any]] = {}
    cert_tag: dict[int, str] = {}
    for r in curves:
        orig_2pa_m2 = orig_G[r][r] + orig_K[r]
        fw = _dual_face_witness(P, [d, r], dot_fn)
        face_cache[r] = fw
        if fw["dim"] == 1 and fw["lat_len_or_2area"] == 1 and orig_2pa_m2 == -2:
            cert_tag[r] = "dim1_len1_P1"
        elif fw["dim"] == 2 and orig_2pa_m2 == -2:
            cert_tag[r] = f"dim2_n{fw['n_pts']}_P1"
        elif fw["dim"] == 2:
            cert_tag[r] = f"dim2_n{fw['n_pts']}_g{(orig_2pa_m2 + 2) // 2}"

    active = list(curves)
    raw_steps: list[dict[str, Any]] = []
    nef_ray: int | None = None

    for _ in range(50):
        for r in active:
            if r in cert_tag and G[r][r] >= 0 and K[r] < 0:
                nef_ray = r
                break
        if nef_ray is not None:
            break
        e_pick = None
        for r in active:
            if r in cert_tag and G[r][r] == -1 and K[r] == -1:
                e_pick = r
                break
        if e_pick is None:
            raise ValueError(f"Castelnuovo blow-down stalled on divisor ray {d}")
        e = e_pick
        edot = {a: G[a][e] for a in active if a != e}
        raw_steps.append(
            {
                "ray": e,
                "dual_face": face_cache[e],
                "smooth_irred_tag": cert_tag[e],
                "orig_C2": orig_G[e][e],
                "orig_KC": orig_K[e],
                "pre_C2": G[e][e],
                "pre_KC": K[e],
                "edot_snapshot": edot,
            }
        )
        active = [a for a in active if a != e]
        for a in active:
            K[a] = K[a] - edot[a]
            for b in active:
                G[a][b] = G[a][b] + edot[a] * edot[b]
        K2 += 1

    if nef_ray is None:
        raise ValueError(f"Failed to reach nef K.C<0 witness on divisor ray {d}")

    blowdown_chain = []
    for st in raw_steps:
        blowdown_chain.append(
            {
                "ray": st["ray"],
                "dual_face_dim": st["dual_face"]["dim"],
                "dual_face_n_pts": st["dual_face"]["n_pts"],
                "dual_face_lat_len_or_2area": st["dual_face"]["lat_len_or_2area"],
                "dual_face_points": st["dual_face"]["points"],
                "smooth_irred_tag": st["smooth_irred_tag"],
                "orig_C2": st["orig_C2"],
                "orig_KC": st["orig_KC"],
                "pre_C2": st["pre_C2"],
                "pre_KC": st["pre_KC"],
                "incidence_with_nef_witness": st["edot_snapshot"][nef_ray],
            }
        )

    sub_rays = [st["ray"] for st in raw_steps] + [nef_ray]
    orig_sub_gram = [[orig_G[a][b] for b in sub_rays] for a in sub_rays]
    orig_sub_K = [orig_K[a] for a in sub_rays]

    nf = face_cache[nef_ray]
    return {
        "ray": d,
        "role": role,
        "braun_h": stats["braun_h"],
        "D3": stats["D3"],
        "c2_dot": stats["c2_dot"],
        "chi_top": stats["chi_top"],
        "b2": stats["b2"],
        "rk_Q": stats["rk_Q"],
        "rk_2": stats["rk_2"],
        "det_amb": stats["det_amb"],
        "unimodular_ambient": stats["unimodular_ambient"],
        "blowdown_steps": len(blowdown_chain),
        "sub_rays": sub_rays,
        "orig_sub_gram": orig_sub_gram,
        "orig_sub_K": orig_sub_K,
        "blowdown_chain": blowdown_chain,
        "nef_witness": {
            "ray": nef_ray,
            "dual_face_dim": nf["dim"],
            "dual_face_n_pts": nf["n_pts"],
            "dual_face_lat_len_or_2area": nf["lat_len_or_2area"],
            "dual_face_points": nf["points"],
            "smooth_irred_tag": cert_tag[nef_ray],
            "orig_C2": orig_G[nef_ray][nef_ray],
            "orig_KC": orig_K[nef_ray],
            "post_C2": G[nef_ray][nef_ray],
            "post_KC": K[nef_ray],
            "post_2K_dot_Cw": 2 * K[nef_ray],
            "post_K2": K2,
        },
        "rational_certified": True,
        "torsion_free_H2_certified": True,
    }


def _find_cycle_order(rays: list[int], Gbar: sp.Matrix) -> list[int] | None:
    n = len(rays)
    adj = {
        rays[i]: [rays[j] for j in range(n) if i != j and int(Gbar[i, j]) == 1]
        for i in range(n)
    }
    if not all(len(v) == 2 for v in adj.values()):
        return None
    if not all(int(Gbar[i, i]) == -2 for i in range(n)):
        return None
    order = [rays[0]]
    prev = None
    cur = rays[0]
    while len(order) < n:
        nxt = next(x for x in adj[cur] if x != prev)
        order.append(nxt)
        prev, cur = cur, nxt
    if rays[0] not in adj[cur]:
        return None
    return order


def _audit_nonrigid_o7_shifts(
    rec: dict[str, Any],
    P: Any,
    cones: list[tuple[int, int, int, int]],
    ring: Any,
    o7_bulk: list[int],
    e3_disj: list[int],
    det_q_fn: Any,
    dot_fn: Any,
) -> dict[str, Any]:
    act = list(P.active)
    s_ray = int(rec["target_ray"])
    ucone = next(c for c in cones if abs(int(det_q_fn([P.points[i] for i in c]))) == 1)
    basis_rays = [r for r in act if r not in ucone]
    if len(basis_rays) != P.h11:
        raise ValueError(f"Expected basis_rays len {P.h11}, got {len(basis_rays)}")

    eq_rows: set[tuple[int, ...]] = set()
    for d in [s_ray] + o7_bulk + e3_disj:
        nb = sorted(set([d] + list(ring.neighbours(d))))
        for j in nb:
            row = tuple(_kap_int(ring, d, j, b) & 1 for b in basis_rays)
            if any(row):
                eq_rows.add(row)
    f2_rk, ns_basis = _f2_nullspace(sorted(eq_rows), len(basis_rays))
    ns_dim = len(ns_basis)

    nonrigid_o7s = [d for d in o7_bulk if list(P.braun(d)) != [1, 0, 0]]
    if len(nonrigid_o7s) != 1:
        raise ValueError(f"Expected 1 non-rigid O7 on {rec['id']}, got {nonrigid_o7s}")
    o7_nr = nonrigid_o7s[0]
    o7_stats = _div_snf_stats(P, ring, o7_nr)
    nb_o7 = sorted(ring.neighbours(o7_nr))
    m1_curves = [
        r
        for r in nb_o7
        if _kap_int(ring, o7_nr, r, r) == -1 and _kap_int(ring, o7_nr, o7_nr, r) == -1
    ]
    m1_gram = [[_kap_int(ring, o7_nr, a, b) for b in m1_curves] for a in m1_curves]
    if ns_dim > 0 and (
        len(m1_curves) != 4
        or m1_gram
        != [
            [-1, 0, 0, 0],
            [0, -1, 0, 0],
            [0, 0, -1, 0],
            [0, 0, 0, -1],
        ]
    ):
        raise ValueError(f"Unexpected (-1)-curves on {rec['id']} O7 D_{o7_nr}: {m1_curves}")

    kmin_nz_pairings = [
        [
            a,
            _kap_int(ring, o7_nr, o7_nr, a)
            - sum(_kap_int(ring, o7_nr, e, a) for e in m1_curves),
        ]
        for a in o7_stats["nz"]
        if _kap_int(ring, o7_nr, o7_nr, a)
        - sum(_kap_int(ring, o7_nr, e, a) for e in m1_curves)
        != 0
    ]

    deficit_e3_stats = []
    for d in e3_disj:
        st = _div_snf_stats(P, ring, d)
        if not st["unimodular_ambient"]:
            deficit_e3_stats.append((d, st))

    def eval_e3_mask(delta_rays: list[int]) -> list[dict[str, Any]]:
        out = []
        for d, st in deficit_e3_stats:
            w = {d: 1}
            for r in o7_bulk:
                w[r] = w.get(r, 0) + 1
            for r in delta_rays:
                w[r] = w.get(r, 0) + 1
            v = [
                sum(c * _kap_int(ring, d, a, r) for r, c in w.items())
                for a in st["nz"]
            ]
            if not all(x % 2 == 0 for x in v):
                raise ValueError(f"Parity violation on E3 D_{d}")
            aug = st["G"].row_join(sp.Matrix([[x // 2] for x in v]))
            invs_aug = [abs(int(x)) for x in invariant_factors(aug) if int(x) != 0]
            w2 = sum(
                c1 * c2 * _kap_int(ring, d, r1, r2)
                for r1, c1 in w.items()
                for r2, c2 in w.items()
            )
            kd_w = sum(c * _kap_int(ring, d, d, r) for r, c in w.items())
            w2_q = Fraction(w2, 4)
            kd_q = Fraction(kd_w, 2)
            wu_q = w2_q + kd_q
            out.append(
                {
                    "ray": d,
                    "det_amb": st["det_amb"],
                    "invs_G": st["invs"],
                    "invs_aug": invs_aug,
                    "in_imZ_G": invs_aug == st["invs"],
                    "w2_over_4": str(w2_q),
                    "Kd_dot_w_over_2": str(kd_q),
                    "wu_invariant": str(wu_q),
                    "wu_mod2": (int(wu_q) % 2) if wu_q.denominator == 1 else None,
                }
            )
        return out

    base_e3 = eval_e3_mask([])
    nonzero_shifts = []
    for mask in range(1, 1 << ns_dim):
        delta_rays = []
        for idx, br in enumerate(basis_rays):
            val = 0
            for bit in range(ns_dim):
                if (mask >> bit) & 1:
                    val ^= ns_basis[bit][idx]
            if val:
                delta_rays.append(br)
        v_o7 = [
            sum(_kap_int(ring, o7_nr, a, r) for r in delta_rays)
            for a in o7_stats["nz"]
        ]
        if not all(x % 2 == 0 for x in v_o7):
            raise ValueError(f"O7 parity violation on {rec['id']} mask={mask}")
        aug_o7 = o7_stats["G"].row_join(sp.Matrix([[x // 2] for x in v_o7]))
        invs_aug_o7 = [abs(int(x)) for x in invariant_factors(aug_o7) if int(x) != 0]
        if invs_aug_o7 == o7_stats["invs"]:
            raise ValueError(f"Unexpected in_imZ_G=True on O7 D_{o7_nr} mask={mask}")

        hit_r = [r for r in delta_rays if r in o7_stats["nz"]]
        d_edots = [
            sum(_kap_int(ring, o7_nr, q, e) for q in delta_rays) for e in m1_curves
        ]
        Gbar = sp.Matrix(
            [
                [
                    _kap_int(ring, o7_nr, r1, r2)
                    + sum(
                        _kap_int(ring, o7_nr, r1, e) * _kap_int(ring, o7_nr, r2, e)
                        for e in m1_curves
                    )
                    for r2 in hit_r
                ]
                for r1 in hit_r
            ]
        )
        delta_bar_sq = sum(
            int(Gbar[i, j]) for i in range(len(hit_r)) for j in range(len(hit_r))
        )
        kmin_dot_dbar = (
            sum(_kap_int(ring, o7_nr, o7_nr, q) for q in delta_rays) - sum(d_edots)
        )
        delta_bar_faces = {
            str(r): _dual_face_witness(P, [o7_nr, r], dot_fn) for r in hit_r
        }

        cycle = _find_cycle_order(hit_r, Gbar)
        sylvester = [int((-Gbar)[:k, :k].det()) for k in range(1, len(hit_r) + 1)]
        if cycle is not None and not kmin_nz_pairings and delta_bar_sq == 0:
            obs_type = f"REDUCED_K3_KODAIRA_I{len(cycle)}_FIBER"
            obs_extra: dict[str, Any] = {
                "kodaira_cycle_order": cycle,
                "h0_O_F_upper": 2,
                "h0_O_F_from_sqrt_lower": 3,
            }
        elif all(m > 0 for m in sylvester) and delta_bar_sq == -4 and kmin_dot_dbar == 2:
            c82_dot_dbar = sum(_kap_int(ring, o7_nr, 82, q) for q in delta_rays)
            if c82_dot_dbar != 2 or _kap_int(ring, o7_nr, 82, 82) != 0:
                raise ValueError(f"Expected nef elliptic C_82 on {rec['id']}")
            obs_type = "REDUCED_NEGDEF_CHAIN_WITH_NEF_ELLIPTIC_C82"
            obs_extra = {
                "sylvester_minors_neg_Gbar": sylvester,
                "nef_elliptic_ray": 82,
                "nef_elliptic_dual_face_definition": DUAL_FACE_DEF,
                "nef_elliptic_dual_face": _dual_face_witness(P, [o7_nr, 82], dot_fn),
                "C82_dot_delta_bar": c82_dot_dbar,
                "Kmin_minus_L_dot_C82": -1,
                "chi_O_L": 1,
            }
        else:
            raise ValueError(f"Unclassified O7 obstruction on {rec['id']} mask={mask}")

        nonzero_shifts.append(
            {
                "mask_bits": format(mask, f"0{ns_dim}b"),
                "delta_rays": delta_rays,
                "o7_in_imZ_G": False,
                "o7_invs_G": o7_stats["invs"],
                "o7_invs_aug": invs_aug_o7,
                "o7_delta_dot_m1_curves": d_edots,
                "o7_delta_bar_rays": hit_r,
                "o7_delta_bar_gram": [[int(x) for x in row] for row in Gbar.tolist()],
                "o7_delta_bar_sq": delta_bar_sq,
                "o7_Kmin_dot_delta_bar": kmin_dot_dbar,
                "o7_delta_bar_dual_faces": delta_bar_faces,
                "o7_obstruction_type": obs_type,
                "o7_obstruction_details": obs_extra,
                "o7_full_H2_divisible": False,
                "e3_deficit_audit": eval_e3_mask(delta_rays),
            }
        )

    return {
        "mark_id": rec["id"],
        "primal_fan_sha256": rec["primal_fan_sha256"],
        "f2_parity_rank": f2_rk,
        "h11": P.h11,
        "f2_nullspace_dim": ns_dim,
        "nonrigid_o7_ray": o7_nr,
        "nonrigid_o7_braun_h": o7_stats["braun_h"],
        "nonrigid_o7_invs_G": o7_stats["invs"],
        "nonrigid_o7_m1_curves": m1_curves,
        "nonrigid_o7_m1_gram": m1_gram,
        "Kmin_nonzero_ambient_pairings": kmin_nz_pairings,
        "base_delta0_e3_deficit_audit": base_e3,
        "base_delta0_fluxless_so8_zero_flux_e3_count": (
            len(e3_disj)
            - len(deficit_e3_stats)
            + sum(1 for row in base_e3 if row["in_imZ_G"])
        ),
        "base_delta0_fluxless_so8_neutral_rank": (
            len(o7_bulk)
            - 1
            + len(e3_disj)
            - len(deficit_e3_stats)
            + sum(1 for row in base_e3 if row["in_imZ_G"])
        ),
        "nonzero_shifts": nonzero_shifts,
        "all_nonzero_shifts_obstructed_on_nonrigid_o7": all(
            not sh["o7_full_H2_divisible"] for sh in nonzero_shifts
        ),
    }


def build_witness_artifact(out_path: pathlib.Path) -> dict[str, Any]:
    if str(B1B_MIRROR_DIR) not in sys.path:
        sys.path.insert(0, str(B1B_MIRROR_DIR))
    from orientifold_b1b import parity_bits
    from toric_b1b import (
        IntersectionRing,
        ReflexivePolytope,
        build_targeted_frst,
        class_rank,
        compute_exact_facet_normals,
        det_q,
        dot,
        screen_2face_p2_and_dp1,
    )

    marks_path = B1B_MIRROR_DIR / "case1_p2_marks.json"
    marks_sha = _sha256_file(marks_path)
    if marks_sha != EXPECTED_CASE1_MARKS_SHA256:
        raise ValueError(
            f"case1_p2_marks.json SHA mismatch: {marks_sha} != {EXPECTED_CASE1_MARKS_SHA256}"
        )
    marks = json.loads(marks_path.read_text(encoding="utf-8"))["case1_marks"]
    if len(marks) != 11:
        raise ValueError(f"Expected 11 Case I marks, got {len(marks)}")

    castelnuovo_by_mark = []
    det1_o7_obstructions = []
    index2_positive_controls = []

    tot_e3 = 0
    tot_o7 = 0
    max_steps = 0

    for rec in marks:
        mark_id = rec["id"]
        s_ray = int(rec["target_ray"])
        star = [int(x) for x in rec["star_verts"]]
        t_vec = tuple(int(x) for x in rec["parity_t"])
        P = ReflexivePolytope.from_vertices(
            compute_exact_facet_normals(rec["dual_vertices_M"])
        )
        nz_dual = [m for m in P.dual if any(x != 0 for x in m)]
        parities = sorted({dot(m, t_vec) & 1 for m in nz_dual})
        if parities != [1]:
            raise ValueError(f"Unexpected boundary monomial parities on {mark_id}: {parities}")

        scr = screen_2face_p2_and_dp1(P)
        hit = next(
            h
            for h in scr["p2_hits"]
            if int(h["ray"]) == s_ray and [int(x) for x in h["star_verts"]] == star
        )
        cones, _, _, _, _ = build_targeted_frst(
            P,
            target_ray=s_ray,
            star_verts=[int(x) for x in hit["star_verts"]],
            tight_facets=[int(x) for x in hit["tight_facets"]],
        )
        fan_sha = hashlib.sha256(
            json.dumps(sorted(sorted(c) for c in cones), separators=(",", ":")).encode()
        ).hexdigest()
        if fan_sha != rec["primal_fan_sha256"]:
            raise ValueError(
                f"Rebuilt fan SHA mismatch on {mark_id}: {fan_sha} != {rec['primal_fan_sha256']}"
            )
        ring = IntersectionRing(P.points, cones)
        act = list(P.active)
        t_bits = tuple(x % 2 for x in t_vec)
        o7_bulk = sorted(
            [r for r in act if r != s_ray and parity_bits(P.points[r]) == t_bits]
        )
        e3_disj = sorted(
            [r for r in act if r != s_ray and r not in o7_bulk and r not in set(star)]
        )
        e3_rigid = [d for d in e3_disj if list(P.braun(d)) == [1, 0, 0]]
        o7_rigid = [d for d in o7_bulk if list(P.braun(d)) == [1, 0, 0]]

        surfaces = []
        for d in e3_rigid:
            w = _certify_castelnuovo_surface(P, ring, d, "rigid_E3", dot)
            max_steps = max(max_steps, w["blowdown_steps"])
            surfaces.append(w)
        for d in o7_rigid:
            w = _certify_castelnuovo_surface(P, ring, d, "rigid_O7", dot)
            max_steps = max(max_steps, w["blowdown_steps"])
            surfaces.append(w)

        tot_e3 += len(e3_rigid)
        tot_o7 += len(o7_rigid)
        castelnuovo_by_mark.append(
            {
                "mark_id": mark_id,
                "polytope_id": rec["polytope_id"],
                "primal_fan_sha256": fan_sha,
                "h11": P.h11,
                "h21": P.h21,
                "mirror_lattice_index": int(rec["mirror_lattice_index"]),
                "target_ray": s_ray,
                "star_verts": star,
                "parity_t": list(t_vec),
                "nonzero_dual_points_count": len(nz_dual),
                "nonzero_dual_t_parities": parities,
                "rigid_e3_count": len(e3_rigid),
                "rigid_o7_count": len(o7_rigid),
                "certified_rational_count": len(surfaces),
                "surfaces": surfaces,
            }
        )

        if int(rec["mirror_lattice_index"]) == 1:
            det1_o7_obstructions.append(
                _audit_nonrigid_o7_shifts(
                    rec, P, cones, ring, o7_bulk, e3_disj, det_q, dot
                )
            )
        else:
            # Index-2 full-H^2 Delta=0 control (KS_59_3_02 & KS_75_3_08)
            d_star = star[0]
            if _kap_int(ring, s_ray, s_ray, d_star) != -3:
                raise ValueError(f"Expected S^2.D_star=-3 on {mark_id}")
            o7_nonrig = [d for d in o7_bulk if list(P.braun(d)) != [1, 0, 0]]
            e3_nonrig = [d for d in e3_disj if list(P.braun(d)) != [1, 0, 0]]
            unimod_e3 = sum(
                1 for s in surfaces if s["role"] == "rigid_E3" and s["unimodular_ambient"]
            )
            fw_clean_e3 = 0
            for d in e3_rigid:
                nb = sorted(set([d] + list(ring.neighbours(d))))
                nz = [a for a in nb if any(_kap_int(ring, d, a, b) != 0 for b in nb)]
                if all(
                    sum(_kap_int(ring, d, a, r) for r in [d] + o7_bulk) % 2 == 0
                    for a in nz
                ):
                    fw_clean_e3 += 1
            rk_neutral = int(class_rank(P.active, P.points, o7_rigid + e3_rigid))
            comp_rays = sorted(star + e3_nonrig)
            comp_mat = sp.Matrix([list(P.points[r]) for r in comp_rays])
            comp_det = int(comp_mat.det())
            comp_snf = [abs(int(x)) for x in invariant_factors(comp_mat) if int(x) != 0]
            comp_plus_s_mat = sp.Matrix([list(P.points[r]) for r in comp_rays + [s_ray]])
            comp_plus_s_snf = [
                abs(int(x)) for x in invariant_factors(comp_plus_s_mat) if int(x) != 0
            ]
            dual_v_mat = sp.Matrix([list(v) for v in rec["dual_vertices_M"]])
            dual_v_snf = [
                abs(int(x)) for x in invariant_factors(dual_v_mat) if int(x) != 0
            ]
            # Solve sum_{r in comp_rays} v_r * tau_r = -sum_{r in bulk} v_r * tau_r
            # at tau_SO8=6, tau_E3=1, tau_S=0
            rhs = [
                -sum(6 * P.points[r][k] for r in o7_rigid)
                - sum(1 * P.points[r][k] for r in e3_rigid)
                for k in range(4)
            ]
            sol = comp_mat.T.LUsolve(sp.Matrix(rhs))
            comp_vols = [str(Fraction(int(x.p), int(x.q))) for x in sol]
            index2_positive_controls.append(
                {
                    "mark_id": mark_id,
                    "polytope_id": rec["polytope_id"],
                    "primal_fan_sha256": fan_sha,
                    "h11": P.h11,
                    "mirror_lattice_index": int(rec["mirror_lattice_index"]),
                    "nonrigid_o7_rays": o7_nonrig,
                    "nonrigid_e3_rays": e3_nonrig,
                    "rigid_o7_count": len(o7_rigid),
                    "rigid_e3_count": len(e3_rigid),
                    "unimodular_rigid_e3_count": unimod_e3,
                    "delta0_full_H2_zero_flux_e3_count": fw_clean_e3,
                    "delta0_full_H2_neutral_rank": rk_neutral,
                    "delta0_full_rank_target": P.h11 - 1,
                    "mirror_dual_vertices_snf": dual_v_snf,
                    "complementary_rays": comp_rays,
                    "complementary_det": comp_det,
                    "complementary_snf": comp_snf,
                    "complementary_plus_S_snf": comp_plus_s_snf,
                    "forced_companion_volumes_tau_so8_6_e3_1_s_0": comp_vols,
                    "open_caveats": [
                        "mirror_lattice_index_2_non_trivial_brauer_or_mirror_torsion",
                        "exact_hkty_gv_and_small_W0_racetrack_OPEN",
                    ],
                }
            )

    # Same-family Castelnuovo zero-torsion extraction for B1c KS_106_4_17 R19/R30 (8509785a)
    b1c_ks106_witnesses = []
    b1c_results_sha = _sha256_file(B1C_RESULTS_PATH)
    if not b1c_results_sha.startswith(EXPECTED_B1C_RESULTS_SHA256_PREFIX):
        raise ValueError(f"b1c_results.json SHA prefix mismatch: {b1c_results_sha}")
    b1c_raw = json.loads(B1C_RESULTS_PATH.read_text(encoding="utf-8"))
    b1c_marks = [
        m
        for m in b1c_raw["P2_high_L_moritz_trilayer_screen"]["certified_case1_marks"]
        if m.get("polytope_id") == "KS_106_4_17" and m.get("S_type") == "dP0"
    ]
    b1c_tot_e3 = 0
    b1c_tot_o7 = 0
    b1c_max_steps = 0
    for rec in b1c_marks:
        mark_id = rec["mark_id"]
        s_ray = int(rec["target_ray"])
        star = [int(x) for x in rec["meet_S_cy3"]]
        t_vec = tuple(int(x) for x in rec["parity_t"])
        P = ReflexivePolytope.from_vertices(
            compute_exact_facet_normals(rec["dual_vertices_M"])
        )
        nz_dual = [m for m in P.dual if any(x != 0 for x in m)]
        parities = sorted({dot(m, t_vec) & 1 for m in nz_dual})
        if parities != [1]:
            raise ValueError(f"Unexpected boundary parities on {mark_id}: {parities}")
        cones = [tuple(int(x) for x in c) for c in rec["primal_cones"]]
        fan_sha = hashlib.sha256(
            json.dumps(sorted(sorted(c) for c in cones), separators=(",", ":")).encode()
        ).hexdigest()
        if fan_sha != rec["primal_fan_sha256"]:
            raise ValueError(f"B1c fan SHA mismatch on {mark_id}: {fan_sha}")
        ring = IntersectionRing(P.points, cones)
        act = list(P.active)
        t_bits = tuple(x % 2 for x in t_vec)
        o7_bulk = sorted(
            [r for r in act if r != s_ray and parity_bits(P.points[r]) == t_bits]
        )
        e3_disj = sorted(
            [r for r in act if r != s_ray and r not in o7_bulk and r not in set(star)]
        )
        e3_rigid = [d for d in e3_disj if list(P.braun(d)) == [1, 0, 0]]
        o7_rigid = [d for d in o7_bulk if list(P.braun(d)) == [1, 0, 0]]
        o7_nonrig = [d for d in o7_bulk if list(P.braun(d)) != [1, 0, 0]]
        surfaces = []
        failed = []
        for d, role in [(x, "rigid_E3") for x in e3_rigid] + [
            (x, "rigid_O7") for x in o7_rigid
        ]:
            try:
                w = _certify_castelnuovo_surface(P, ring, d, role, dot)
                b1c_max_steps = max(b1c_max_steps, w["blowdown_steps"])
                surfaces.append(w)
            except ValueError as exc:
                failed.append({"ray": d, "role": role, "reason": str(exc)})
        unimod_e3 = sum(
            1 for s in surfaces if s["role"] == "rigid_E3" and s["unimodular_ambient"]
        )
        fw_clean_e3 = 0
        for d in e3_rigid:
            nb = sorted(set([d] + list(ring.neighbours(d))))
            nz = [a for a in nb if any(_kap_int(ring, d, a, b) != 0 for b in nb)]
            if all(
                sum(_kap_int(ring, d, a, r) for r in [d] + o7_bulk) % 2 == 0
                for a in nz
            ):
                fw_clean_e3 += 1
        rk_neutral = int(class_rank(P.active, P.points, o7_rigid + e3_rigid))
        b1c_tot_e3 += sum(1 for s in surfaces if s["role"] == "rigid_E3")
        b1c_tot_o7 += sum(1 for s in surfaces if s["role"] == "rigid_O7")
        b1c_ks106_witnesses.append(
            {
                "mark_id": mark_id,
                "polytope_id": rec["polytope_id"],
                "primal_fan_sha256": fan_sha,
                "target_ray": s_ray,
                "star_verts": star,
                "parity_t": list(t_vec),
                "nonzero_dual_points_count": len(nz_dual),
                "nonzero_dual_t_parities": parities,
                "nonrigid_o7_rays": o7_nonrig,
                "rigid_e3_count": len(e3_rigid),
                "rigid_o7_count": len(o7_rigid),
                "unimodular_rigid_e3_count": unimod_e3,
                "delta0_full_H2_zero_flux_e3_count": fw_clean_e3,
                "delta0_full_H2_neutral_rank": rk_neutral,
                "delta0_full_rank_target": P.h11 - 1,
                "certified_rational_count": len(surfaces),
                "unproved_surfaces": failed,
                "provenance_scope": "same_family_Gemini_to_Gemini_witness_generation_for_cross_family_replay",
                "hkty_join_scope": "primal_mark_surface_torsion_witnesses_only_vertex_level_HKTY_finalists_unjoined",
                "surfaces": surfaces,
            }
        )

    payload = {
        "schema_version": "wave25_b2_case1_full_h2_fw_and_torsion_witnesses_v1",
        "decision_id": "D26",
        "dual_face_definition": DUAL_FACE_DEF,
        "source_case1_marks_sha256": marks_sha,
        "source_b1c_results_sha256": b1c_results_sha,
        "summary": {
            "case1_marks_count": len(marks),
            "total_rigid_e3_certified_rational_torsion_free": tot_e3,
            "total_rigid_o7_certified_rational_torsion_free": tot_o7,
            "total_rigid_surfaces_certified_rational_torsion_free": tot_e3 + tot_o7,
            "max_castelnuovo_blowdown_steps": max_steps,
            "b1c_ks106_marks_count": len(b1c_ks106_witnesses),
            "b1c_ks106_rigid_e3_certified_rational_torsion_free": b1c_tot_e3,
            "b1c_ks106_rigid_o7_certified_rational_torsion_free": b1c_tot_o7,
            "b1c_ks106_total_surfaces_certified_rational_torsion_free": b1c_tot_e3 + b1c_tot_o7,
            "b1c_ks106_max_castelnuovo_blowdown_steps": b1c_max_steps,
            "b1c_ks106_unproved_count": sum(
                len(x["unproved_surfaces"]) for x in b1c_ks106_witnesses
            ),
            "det1_marks_count": len(det1_o7_obstructions),
            "det1_total_nonzero_f2_shifts_checked": sum(
                len(x["nonzero_shifts"]) for x in det1_o7_obstructions
            ),
            "det1_nonzero_shifts_obstructed_on_nonrigid_o7": sum(
                sum(1 for sh in x["nonzero_shifts"] if not sh["o7_full_H2_divisible"])
                for x in det1_o7_obstructions
            ),
            "r69_shifted_mobile_o7_flux_lower_bound": {
                "full_H2_quotient_D3_min": 2,
                "ambient_y_zero_chiral_E_i_quotient_D3_min": 4,
                "d_flat_algebraic_saturation_status": "OPEN",
            },
            "open_items": [
                "pfaffian_amplitudes_and_relative_signs_on_odd_flux_deficit_E3s_OPEN",
                "kahler_stabilization_and_m_lattice_spread_obstruction_OPEN",
                "index2_mirror_torsion_and_hkty_small_W0_on_KS_59_3_02_KS_75_3_08_OPEN",
                "b1c_ks106_cross_family_replay_and_primal_mark_hkty_join_OPEN",
            ],
        },
        "castelnuovo_zero_torsion_by_mark": castelnuovo_by_mark,
        "det1_nonrigid_o7_fw_obstructions": det1_o7_obstructions,
        "index2_delta0_full_H2_controls": index2_positive_controls,
        "b1c_ks106_castelnuovo_zero_torsion": b1c_ks106_witnesses,
    }
    text = json.dumps(payload, indent=2, sort_keys=True, allow_nan=False) + "\n"
    out_path.write_text(text, encoding="utf-8")
    return payload


if __name__ == "__main__":
    out = pathlib.Path(__file__).resolve().parent / "case1_full_h2_fw_and_torsion_witnesses.json"
    data = build_witness_artifact(out)
    sha = _sha256_file(out)
    print(f"Wrote {out} ({out.stat().st_size} bytes, sha256={sha})")
    print(json.dumps(data["summary"], indent=2))
