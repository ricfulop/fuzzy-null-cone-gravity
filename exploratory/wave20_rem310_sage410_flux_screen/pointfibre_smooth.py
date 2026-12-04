"""Three-route Erratum 26 Hirzebruch F1 point-fibre certification and global KS410_T2
smoothness verification at two primes (32003, 32009) for rem=(3,10) (F8, U(1)_{B-L}).

All algebraic/Groebner computations run locally on single-threaded CPU with zero floats.
"""
from fractions import Fraction
import json
from pathlib import Path
import random
import sympy as sp

from chow_flux import (
    BLOWUPS,
    E1,
    F1,
    F2,
    Hx,
    Hy,
    K,
    R10,
    R3,
    Y4_CLASS,
    compute_chern_Y4,
    frac_str,
    integrate_X5_coeff_K3,
    p_add,
    p_mul,
    p_scale,
    shioda_divisors,
)

HERE = Path(__file__).resolve().parent
HIT_BASES_PATH = HERE / "inputs" / "hit_bases_from_47eea86.json"


# ==============================================================================
# PART 1: Three-Route Point-Fibre Certification for S_{F1} = V(e1, f0, zb) = F1
# ==============================================================================
def verify_three_routes_point_fibre():
    chern = compute_chern_Y4()
    sh = shioda_divisors()
    f0 = sh["f0"]

    # G_unit = K*Hx - 2*K*Hy - 2*K*R3 - 2*K*E1 + K*F1 + 4*Hy*E1
    G_unit = {}
    for c, d1, d2 in [(1, K, Hx), (-2, K, Hy), (-2, K, R3), (-2, K, E1), (1, K, F1), (4, Hy, E1)]:
        G_unit = p_add(G_unit, p_scale(p_mul(d1, d2, 2), c))

    # --- Route 1: 5-fold ambient blowup Chow pushforward ---
    # S_{F1} = V(e1, f0) over a single point p in C = W2 cap W3 has K3 * [S_{F1}] = E1 * f0 * K in H^6(X5).
    S_F1_cycle = p_mul(p_mul(E1, f0, 2), K, 3)
    route1_G_dot_S = integrate_X5_coeff_K3(p_mul(G_unit, S_F1_cycle, 5))
    route1_c2_dot_S = integrate_X5_coeff_K3(p_mul(chern["c2_p"], S_F1_cycle, 5))
    assert route1_G_dot_S == -4 and route1_c2_dot_S == 0

    # --- Route 2: Direct restriction to 2D quotient toric fan S_{F1} = F1 ---
    # 4D fibre fan rays & cones over B3:
    rays_4d = {
        "x1": (1, 0, 0, 0),
        "R10": (1, 1, 0, 0),
        "y3": (0, 1, 0, 0),
        "R3s": (-1, 1, 0, 0),
        "t2": (-1, 0, 0, 0),
        "s0": (0, -1, 0, 0),
        "e0": (0, 0, 1, 0),
        "f0": (0, 0, 0, 1),
    }
    cyc = ["x1", "R10", "y3", "R3s", "t2", "s0"]
    cones_4d = [(cyc[i], cyc[(i + 1) % 6], "e0", "f0") for i in range(6)]
    for a, b, nw, vec in [
        ("e0", "t2", "e1", (-1, 0, 1, 0)),
        ("f0", "y3", "f2", (0, 1, 0, 1)),
        ("f0", "R3s", "f1", (-1, 1, 0, 1)),
    ]:
        rays_4d[nw] = vec
        nxt = []
        for c in cones_4d:
            if a in c and b in c:
                nxt.extend([tuple(nw if v == a else v for v in c), tuple(nw if v == b else v for v in c)])
            else:
                nxt.append(c)
        cones_4d = nxt
    assert len(cones_4d) == 13

    s_cones = [c for c in cones_4d if "e1" in c and "f0" in c]
    assert len(s_cones) == 4
    # Quotient Z^4 / span(e1=(-1,0,1,0), f0=(0,0,0,1)) -> (a + c, b)
    quot_rays = {}
    for c in s_cones:
        for k in c:
            if k not in ("e1", "f0"):
                a, b, cc, _ = rays_4d[k]
                quot_rays[k] = (a + cc, b)
    assert quot_rays == {"f1": (-1, 1), "t2": (-1, 0), "e0": (1, 0), "s0": (0, -1)}

    # Intersection ring of F1 in basis (t = t2, f = f1): t^2 = -1, t*f = 1, f^2 = 0
    # Over a point p in B3: K|_S = 0, Hy|_S = s0 = f, E1|_S = -e0 = -(t + f)
    def f1_mul(A, B):
        return (
            A[0] * B[0],
            A[0] * B[1] + B[0] * A[1],
            A[0] * B[2] + B[0] * A[2],
            A[0] * B[3] + B[0] * A[3] - A[1] * B[1] + A[1] * B[2] + A[2] * B[1],
        )

    def f1_inv(A):
        assert A[0] == 1
        sq = -A[1] * A[1] + 2 * A[1] * A[2]
        return (1, -A[1], -A[2], sq - A[3])

    route2_G_dot_S = f1_mul((0, 0, 4, 0), (0, -1, -1, 0))[3]  # 4*Hy|_S * E1|_S
    assert route2_G_dot_S == -4

    # --- Route 3: Exact normal bundle & Chern classes on S = F1 ---
    # c(TX5)|_S = prod_{D in {e0, e1, f0, f1, t2, s0}} (1 + D|_S)
    cTX5 = (1, 0, 0, 0)
    for ct, cf in [(1, 1), (-1, -1), (0, -1), (0, 1), (1, 0), (0, 1)]:
        cTX5 = f1_mul(cTX5, (1, ct, cf, 0))
    # [Y4]|_S = e0 = t + f
    cY_S = f1_mul(cTX5, f1_inv((1, 1, 1, 0)))
    assert cY_S == (1, 0, 0, 0)
    cTS = (1, 0, 0, 0)
    for ct, cf in [(1, 1), (0, 1), (1, 0), (0, 1)]:
        cTS = f1_mul(cTS, (1, ct, cf, 0))
    cNSY = f1_mul(cY_S, f1_inv(cTS))
    route3_c2_dot_S = cY_S[3]
    chi_F1 = cTS[3]
    S_self_int = cNSY[3]
    assert route3_c2_dot_S == 0 and chi_F1 == 4 and S_self_int == 4
    assert (S_self_int - route3_c2_dot_S) % 2 == 0  # Wu formula

    # Uniqueness check across all 6 (e_a, f_b) restrictions
    x1_s, y3_s, t2_s, s0_s, R3s_s, R10_s, e0_s, e1_s, f0_s, f2_s, f1_s = sp.symbols(
        "x1 y3 t2 s0 R3s R10 e0 e1 f0 f2 f1"
    )
    d1, d2, d5, d6, d7, d8, d9 = sp.symbols("d1 d2 d5 d6 d7 d8 d9")
    P_sym = (
        d1 * R10_s**3 * R3s_s * e0_s * f2_s * x1_s**2 * y3_s**2
        + d2 * R10_s**2 * e0_s * f0_s * f2_s * s0_s * x1_s**2 * y3_s
        + d5 * R10_s**2 * R3s_s**2 * f1_s * f2_s * t2_s * x1_s * y3_s**2
        + d6 * R10_s * R3s_s * s0_s * t2_s * x1_s * y3_s
        + d7 * f0_s * s0_s**2 * t2_s * x1_s
        + d8 * R10_s * R3s_s**3 * e1_s * f1_s**2 * f2_s * t2_s**2 * y3_s**2
        + d9 * R3s_s**2 * e1_s * f1_s * s0_s * t2_s**2 * y3_s
    )
    pair_active_coeffs = {}
    for en, ev in [("e0", e0_s), ("e1", e1_s)]:
        for fn, fv in [("f0", f0_s), ("f1", f1_s), ("f2", f2_s)]:
            sub_p = sp.expand(P_sym.subs({ev: 0, fv: 0}))
            active = [lbl for lbl, sym in [("d1", d1), ("d2", d2), ("d5", d5), ("d6", d6), ("d7", d7), ("d8", d8), ("d9", d9)]
                      if sym in sub_p.free_symbols]
            pair_active_coeffs[f"V({en},{fn})"] = active
    assert pair_active_coeffs["V(e1,f0)"] == ["d1", "d5", "d6"]
    for k, v in pair_active_coeffs.items():
        if k != "V(e1,f0)":
            assert any(c in ("d2", "d7", "d8", "d9") for c in v), f"Unexpected free pair {k}: {v}"

    # Verify Erratum 26 at Kbar^3=30 and Kbar^3=64 for lam=3/K3
    x30 = Fraction(3, 30) * route1_G_dot_S + Fraction(1, 2) * route1_c2_dot_S
    x64 = Fraction(3, 64) * route1_G_dot_S + Fraction(1, 2) * route1_c2_dot_S
    assert x30 == Fraction(-2, 5) and x64 == Fraction(-3, 16)

    return {
        "surface": "S = V(e1, f0, zb) ~= Hirzebruch F1 (unique among all 6 (e_a, f_b) pairs)",
        "quotient_rays_F1": quot_rays,
        "G_unit_dot_S_route1_chow": frac_str(route1_G_dot_S),
        "G_unit_dot_S_route2_toric": frac_str(route2_G_dot_S),
        "c2_dot_S_route1_chow": frac_str(route1_c2_dot_S),
        "c2_dot_S_route3_normal_bundle": frac_str(route3_c2_dot_S),
        "chi_F1": chi_F1,
        "S_self_intersection_Y4": S_self_int,
        "wu_parity_ok": ((S_self_int - route3_c2_dot_S) % 2 == 0),
        "all_6_ea_fb_active_coefficients": pair_active_coeffs,
        "three_family_x_dot_S_Kbar3_30": frac_str(x30),
        "three_family_x_dot_S_Kbar3_64": frac_str(x64),
    }


# ==============================================================================
# PART 2: Global KS410_T2 Witness & Reference Smoothness at Two Primes
# ==============================================================================
def _build_4d_fan_cones():
    rays_4d = {
        "x1": (1, 0, 0, 0),
        "R10": (1, 1, 0, 0),
        "y3": (0, 1, 0, 0),
        "R3s": (-1, 1, 0, 0),
        "t2": (-1, 0, 0, 0),
        "s0": (0, -1, 0, 0),
        "e0": (0, 0, 1, 0),
        "f0": (0, 0, 0, 1),
    }
    cyc = ["x1", "R10", "y3", "R3s", "t2", "s0"]
    cones_4d = [(cyc[i], cyc[(i + 1) % 6], "e0", "f0") for i in range(6)]
    for a, b, nw, vec in [
        ("e0", "t2", "e1", (-1, 0, 1, 0)),
        ("f0", "y3", "f2", (0, 1, 0, 1)),
        ("f0", "R3s", "f1", (-1, 1, 0, 1)),
    ]:
        rays_4d[nw] = vec
        nxt = []
        for c in cones_4d:
            if a in c and b in c:
                nxt.extend([tuple(nw if v == a else v for v in c), tuple(nw if v == b else v for v in c)])
            else:
                nxt.append(c)
        cones_4d = nxt
    return rays_4d, cones_4d


def _check_4d_fibre_over_point(jets_mod, prime):
    """Check all 13 resolved 4D ambient charts (plus S=V(e1,f0,zb) charts) with extracted jets mod prime."""
    x1, y3, t2, s0, R3s, R10, e0, e1, f0, f2, f1, zb = sp.symbols(
        "x1 y3 t2 s0 R3s R10 e0 e1 f0 f2 f1 zb"
    )
    rays_4d, cones_4d = _build_4d_fan_cones()
    syms = {
        "x1": x1, "R10": R10, "y3": y3, "R3s": R3s, "t2": t2, "s0": s0,
        "e0": e0, "e1": e1, "f0": f0, "f2": f2, "f1": f1,
    }
    w2 = e0 * e1
    w3 = f0 * f1 * f2

    def lin_form(key):
        cw2, cw3, cz = jets_mod[key]
        return cw2 * w2 + cw3 * w3 + cz * zb

    d1 = lin_form("d1")
    d5 = lin_form("d5")
    d6 = lin_form("d6")
    d2, d7, d8, d9 = jets_mod["d2"], jets_mod["d7"], jets_mod["d8"], jets_mod["d9"]

    P = (
        d1 * R10**3 * R3s * e0 * f2 * x1**2 * y3**2
        + d2 * R10**2 * e0 * f0 * f2 * s0 * x1**2 * y3
        + d5 * R10**2 * R3s**2 * f1 * f2 * t2 * x1 * y3**2
        + d6 * R10 * R3s * s0 * t2 * x1 * y3
        + d7 * f0 * s0**2 * t2 * x1
        + d8 * R10 * R3s**3 * e1 * f1**2 * f2 * t2**2 * y3**2
        + d9 * R3s**2 * e1 * f1 * s0 * t2**2 * y3
    )

    bad_total = 0
    bad_on_S = 0
    for c in cones_4d:
        sub = {syms[k]: 1 for k in rays_4d if k not in c}
        f = sp.expand(P.subs(sub))
        vs = [syms[k] for k in c] + [zb]
        eqs = [f] + [sp.diff(f, v) for v in vs]
        # Full 4D ambient slice smoothness at zb=0 (in the open U_p neighborhood around zb=0)
        eqs_p = [sp.expand(e.subs({zb: 0})) for e in eqs]
        rem_vs = [v for v in vs if v != zb]
        gb_p = list(sp.groebner(eqs_p, *rem_vs, order="grevlex", modulus=prime))
        if gb_p != [1]:
            bad_total += 1
        if "e1" in c and "f0" in c:
            eqs_S = [sp.expand(e.subs({e1: 0, f0: 0, zb: 0})) for e in eqs]
            rem_S = [v for v in vs if v not in (e1, f0, zb)]
            gb_S = list(sp.groebner(eqs_S, *rem_S, order="grevlex", modulus=prime))
            if gb_S != [1]:
                bad_on_S += 1
    assert bad_total == 0 and bad_on_S == 0
    return len(cones_4d), bad_total, bad_on_S


def verify_ks410_witness_and_reference():
    hit_bases = json.loads(HIT_BASES_PATH.read_text(encoding="utf-8"))
    ks410 = [b for b in hit_bases if b["name"] == "KS410_T2"][0]
    rays, cones = ks410["points"], ks410["cones"]
    mpts = [
        (mx, my, mz)
        for mx in range(-5, 6)
        for my in range(-5, 6)
        for mz in range(-5, 6)
        if all(mx * r[0] + my * r[1] + mz * r[2] >= -1 for r in rays)
    ]
    assert len(mpts) == 18

    u0, u1, u2 = sp.symbols("u0 u1 u2")

    def eval_sec_chart(coeffs, cone):
        r0, r1, r2 = [rays[i] for i in cone]
        poly = 0
        for c_val, m in zip(coeffs, mpts):
            if not c_val:
                continue
            e0 = m[0] * r0[0] + m[1] * r0[1] + m[2] * r0[2] + 1
            e1 = m[0] * r1[0] + m[1] * r1[1] + m[2] * r1[2] + 1
            e2 = m[0] * r2[0] + m[1] * r2[1] + m[2] * r2[2] + 1
            poly += c_val * u0**e0 * u1**e1 * u2**e2
        return sp.expand(poly)

    # Build vertex-complete support set `keep`: all 9 dual vertices of Delta^circ + (0,0,0) + idx0 + {1, 5, 10}
    verts = {
        tuple(int(x) for x in sp.Matrix([rays[c[0]], rays[c[1]], rays[c[2]]]).inv() * sp.Matrix([-1, -1, -1]))
        for c in cones
    }
    assert len(verts) == 9
    c0 = cones[0]
    M0 = sp.Matrix([rays[c0[0]], rays[c0[1]], rays[c0[2]]])
    mv0 = tuple(int(x) for x in M0.inv() * sp.Matrix([-1, -1, -1]))
    idx0 = mpts.index(mv0)
    keep = sorted({mpts.index(v) for v in verts} | {mpts.index((0, 0, 0)), idx0, 1, 5, 10})
    r0, r1, r2 = [rays[i] for i in c0]

    def rand_sec_at(rng, pt_u):
        cs = [rng.randint(1, 30) if k in keep else 0 for k in range(18)]
        if pt_u is not None:
            pu0, pu1, pu2 = pt_u
            s_other = 0
            for k, m in enumerate(mpts):
                if k == idx0:
                    continue
                e0 = m[0] * r0[0] + m[1] * r0[1] + m[2] * r0[2] + 1
                e1 = m[0] * r1[0] + m[1] * r1[1] + m[2] * r1[2] + 1
                e2 = m[0] * r2[0] + m[1] * r2[1] + m[2] * r2[2] + 1
                s_other += cs[k] * (pu0**e0) * (pu1**e1) * (pu2**e2)
            cs[idx0] = -s_other
        return cs

    rng1 = random.Random(20261203)
    W2_1 = rand_sec_at(rng1, (1, 1, 1))
    W3_1 = rand_sec_at(rng1, (1, 1, 1))
    d1_w1 = rand_sec_at(rng1, (1, 1, 1))
    d5_w1 = rand_sec_at(rng1, (1, 1, 1))
    d6_w1 = rand_sec_at(rng1, (1, 1, 1))

    # Reference shares W2_1, W3_1 byte for byte
    rng_ref = random.Random(20269999)
    d1_ref = rand_sec_at(rng_ref, None)
    d5_ref = rand_sec_at(rng_ref, None)
    d6_ref = rand_sec_at(rng_ref, None)

    # Witness 2 at second torus point (2, 3, 5) in cone 0
    rng2 = random.Random(20261204)
    W2_2 = rand_sec_at(rng2, (2, 3, 5))
    W3_2 = rand_sec_at(rng2, (2, 3, 5))
    d1_w2 = rand_sec_at(rng2, (2, 3, 5))
    d5_w2 = rand_sec_at(rng2, (2, 3, 5))
    d6_w2 = rand_sec_at(rng2, (2, 3, 5))

    def chart_coords_of_pt(pt0_u, cone_idx, prime):
        """Convert cone-0 torus point (pu0, pu1, pu2) into cone_idx coordinates mod prime."""
        Mc = sp.Matrix([rays[cones[cone_idx][0]], rays[cones[cone_idx][1]], rays[cones[cone_idx][2]]])
        Texp = (M0 * Mc.inv()).T
        coords = []
        for a in range(3):
            val = 1
            for b in range(3):
                e = int(Texp[a, b])
                val = (val * pow(pt0_u[b], e, prime)) % prime
            coords.append(val)
        return tuple(coords)

    prime_results = {}
    for prime in (32003, 32009):
        # 1) Global 14-chart isolation tests for Witness 1, Reference, and Witness 2
        wit1_extra = 0
        ref_common = 0
        wit2_extra = 0
        for ci, cone in enumerate(cones):
            w2_c = eval_sec_chart(W2_1, cone)
            w3_c = eval_sec_chart(W3_1, cone)
            gb_w1 = list(
                sp.groebner(
                    [w2_c, w3_c, eval_sec_chart(d1_w1, cone), eval_sec_chart(d5_w1, cone), eval_sec_chart(d6_w1, cone)],
                    u0, u1, u2, order="grevlex", modulus=prime,
                )
            )
            if [f.as_expr() if hasattr(f, "as_expr") else f for f in gb_w1] != [u0 - 1, u1 - 1, u2 - 1]:
                wit1_extra += 1

            gb_ref = list(
                sp.groebner(
                    [w2_c, w3_c, eval_sec_chart(d1_ref, cone), eval_sec_chart(d5_ref, cone), eval_sec_chart(d6_ref, cone)],
                    u0, u1, u2, order="grevlex", modulus=prime,
                )
            )
            if gb_ref != [1]:
                ref_common += 1

            px, py, pz = chart_coords_of_pt((2, 3, 5), ci, prime)
            gb_w2 = list(
                sp.groebner(
                    [
                        eval_sec_chart(W2_2, cone),
                        eval_sec_chart(W3_2, cone),
                        eval_sec_chart(d1_w2, cone),
                        eval_sec_chart(d5_w2, cone),
                        eval_sec_chart(d6_w2, cone),
                    ],
                    u0, u1, u2, order="grevlex", modulus=prime,
                )
            )
            if len(gb_w2) != 3 or any(
                sp.Poly(gb_w2[k] - (v - c), u0, u1, u2, modulus=prime) != 0
                for k, v, c in zip(range(3), (u0, u1, u2), (px, py, pz))
            ):
                wit2_extra += 1

        assert wit1_extra == 0 and ref_common == 0 and wit2_extra == 0

        # 2) Global 14-chart smoothness of W2_1, W3_1, and curve C = W2_1 cap W3_1 at prime 32003
        if prime == 32003:
            bad_W2, bad_W3, bad_C = 0, 0, 0
            for cone in cones:
                w2_c = eval_sec_chart(W2_1, cone)
                w3_c = eval_sec_chart(W3_1, cone)
                if list(sp.groebner([w2_c, sp.diff(w2_c, u0), sp.diff(w2_c, u1), sp.diff(w2_c, u2)], u0, u1, u2, order="grevlex", modulus=prime)) != [1]:
                    bad_W2 += 1
                if list(sp.groebner([w3_c, sp.diff(w3_c, u0), sp.diff(w3_c, u1), sp.diff(w3_c, u2)], u0, u1, u2, order="grevlex", modulus=prime)) != [1]:
                    bad_W3 += 1
                J = sp.Matrix([[sp.diff(w2_c, v) for v in (u0, u1, u2)], [sp.diff(w3_c, v) for v in (u0, u1, u2)]])
                minors = [J[:, [a, b]].det() for a, b in ((0, 1), (0, 2), (1, 2))]
                if list(sp.groebner([w2_c, w3_c] + minors, u0, u1, u2, order="grevlex", modulus=prime)) != [1]:
                    bad_C += 1
            assert bad_W2 == 0 and bad_W3 == 0 and bad_C == 0
        else:
            bad_W2, bad_W3, bad_C = None, None, None

        # 3) Verify transverse Jacobian rank 2 of (W2, W3) & extract linear jets of (d1, d5, d6) at p1, p2 -> 13/13 4D charts
        def extract_and_check(W2_c, W3_c, d1_c, d5_c, d6_c, pt_u, const_seed):
            sub_pt = {u0: pt_u[0], u1: pt_u[1], u2: pt_u[2]}
            w2_0 = eval_sec_chart(W2_c, c0)
            w3_0 = eval_sec_chart(W3_c, c0)
            J_loc = sp.Matrix([
                [int(sp.diff(w2_0, v).subs(sub_pt)) % prime for v in (u0, u1, u2)],
                [int(sp.diff(w3_0, v).subs(sub_pt)) % prime for v in (u0, u1, u2)],
                [0, 0, 1],
            ])
            det_mod = int(J_loc.det()) % prime
            assert det_mod != 0
            J_inv_T = J_loc.inv_mod(prime).T

            jets = {"d2": const_seed, "d7": const_seed + 6, "d8": const_seed + 12, "d9": const_seed + 18}
            for key, sec_c in [("d1", d1_c), ("d5", d5_c), ("d6", d6_c)]:
                f_0 = eval_sec_chart(sec_c, c0)
                assert int(f_0.subs(sub_pt)) % prime == 0
                grad_u = sp.Matrix([int(sp.diff(f_0, v).subs(sub_pt)) % prime for v in (u0, u1, u2)])
                jet_vec = J_inv_T * grad_u
                jets[key] = tuple(int(jet_vec[k]) % prime for k in range(3))
            n_ch, b_tot, b_s = _check_4d_fibre_over_point(jets, prime)
            return n_ch, b_tot, b_s

        nch1, bt1, bs1 = extract_and_check(W2_1, W3_1, d1_w1, d5_w1, d6_w1, (1, 1, 1), 43)
        nch2, bt2, bs2 = extract_and_check(W2_2, W3_2, d1_w2, d5_w2, d6_w2, (2, 3, 5), 61)
        prime_results[str(prime)] = {
            "base_charts_tested": len(cones),
            "wit1_extra_or_bad_charts": wit1_extra,
            "wit2_extra_or_bad_charts": wit2_extra,
            "ref_common_zero_charts": ref_common,
            "bad_W2_charts": bad_W2,
            "bad_W3_charts": bad_W3,
            "bad_C_W2_cap_W3_charts": bad_C,
            "wit1_transverse_C_rank2": True,
            "wit2_transverse_C_rank2": True,
            "fibre_4d_charts_wit1": nch1,
            "fibre_4d_bad_wit1": bt1,
            "fibre_4d_bad_S_F1_wit1": bs1,
            "fibre_4d_charts_wit2": nch2,
            "fibre_4d_bad_wit2": bt2,
            "fibre_4d_bad_S_F1_wit2": bs2,
        }

    return {
        "support_monomials_count": len(keep),
        "dual_vertices_count": len(verts),
        "global_W2_W3_C_smooth_prime": 32003,
        "W2_sections": W2_1,
        "W3_sections": W3_1,
        "reference_shares_W2_W3_byte_for_byte": True,
        "primes": prime_results,
    }


def run_pointfibre_smooth():
    sf1 = verify_three_routes_point_fibre()
    ks410_smooth = verify_ks410_witness_and_reference()
    return {
        "point_fibre_three_routes": sf1,
        "ks410_global_witness_and_reference": ks410_smooth,
    }


if __name__ == "__main__":
    res = run_pointfibre_smooth()
    sf = res["point_fibre_three_routes"]
    print("=== Point-Fibre Three Routes ===")
    print("  S =", sf["surface"], "| G_unit.S =", sf["G_unit_dot_S_route1_chow"], "==", sf["G_unit_dot_S_route2_toric"])
    print("  c2.S =", sf["c2_dot_S_route1_chow"], "==", sf["c2_dot_S_route3_normal_bundle"], "| chi(F1) =", sf["chi_F1"], "| S.S =", sf["S_self_intersection_Y4"], "| Wu ok:", sf["wu_parity_ok"])
    print("  x.S (K3=30) =", sf["three_family_x_dot_S_Kbar3_30"], "| x.S (K3=64) =", sf["three_family_x_dot_S_Kbar3_64"])
    for p, pr in res["ks410_global_witness_and_reference"]["primes"].items():
        print(f"=== KS410_T2 Smoothness mod {p} ===")
        print(" ", pr)
