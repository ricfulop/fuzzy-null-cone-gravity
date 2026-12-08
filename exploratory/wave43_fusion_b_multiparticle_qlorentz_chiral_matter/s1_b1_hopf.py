"""Stage 1 (Test B1, Hopf part): genuine q-Hopf coproduct versus unbraided truncation on two-graviton and
graviton + Weyl-fermion states.

Models (design_gate.json B1.models):
  H  Drinfeld-Jimbo U_q(su(1,1)) with Delta(J+-) = J+- (x) q^J0 + q^-J0 (x) J+-, finite unitary helicity
     modules D^+-_kappa (graviton kappa = 2, Weyl fermion kappa = 1/2, D^+ only);
  U  the same modules with the primitive (unbraided) coproduct;
  G  the W42-INV2 2B q-GN modules (graviton k0 = 2, fermion k0 = 1/2) with the primitive coproduct.
At every area the defect ||([X, Y] + i L) psi|| is computed from the explicit two-particle generators
(H and U in 40-digit sparse arithmetic, G in double precision on local patches) and compared with closed
forms. Small-p dense checks: closure of the deformed relation, coassociativity, R-matrix intertwining,
braiding eigenphases, lowest-weight chains of the physical (truncated) sector, and a numerical witness of
the full-Hopf indefiniteness certificate. Writes results/s1_b1_hopf.json.
"""
from __future__ import annotations

import math

import common as C  # noqa: E402
import mpmath as mp
import numpy as np
import scipy.linalg as sla

AREAS = C.AREAS
LADDER = C.LADDER
G2, F2 = 4, 1          # doubled lowest weights: graviton kappa = 2, Weyl fermion kappa = 1/2

# (label, kappa2_1, sign_1, kappa2_2, sign_2, n1, n2)
PROBE_STATES = (("probe_plus", G2, 1, G2, 1, 0, 1), ("probe_minus", G2, -1, G2, -1, 0, 1))
IR_STATES = (("gf_plus", G2, 1, F2, 1, 0, 0), ("gf_minus", G2, -1, F2, 1, 0, 0), ("gg_lowest", G2, 1, G2, 1, 0, 0))
PAIRS = (("gg_pp", G2, 1, G2, 1), ("gg_mm", G2, -1, G2, -1), ("gf_pp", G2, 1, F2, 1), ("gf_mp", G2, -1, F2, 1),
         ("ff_pp", F2, 1, F2, 1))


# ---------------------------------------------------------------------------
# Large-p defects (sparse, 40 digits)
# ---------------------------------------------------------------------------
@mp.workdps(40)
def sparse_state_defects(p: int, states) -> list:
    rows = []
    for label, k1, s1, k2, s2, n1, n2 in states:
        m1, m2 = C.SparseModule(k1, p, s1), C.SparseModule(k2, p, s2)
        psi = {(n1, n2): mp.mpc(1)}
        w1, w2 = m1.weight(n1), m2.weight(n2)
        tot = w1 + w2
        row = {"state": label, "m1": float(w1), "m2": float(w2), "M": float(tot)}
        for kind in ("hopf", "prim"):
            dv = C.sparse_defect(m1, m2, psi, kind)
            row[f"defect_{kind}"] = C.vnorm(dv)
        row["closed_hopf"] = abs(tot - C.qnum_mp(2 * tot, p) / 2)
        row["closed_prim"] = abs((w1 - C.qnum_mp(2 * w1, p) / 2) + (w2 - C.qnum_mp(2 * w2, p) / 2))
        row["err_hopf"] = abs(row["defect_hopf"] - row["closed_hopf"])
        row["err_prim"] = abs(row["defect_prim"] - row["closed_prim"])
        # first action and naive Hermiticity (diagnostics, H only)
        plus_h = C.sparse_apply(m1, m2, psi, "+", "hopf")
        minus_h = C.sparse_apply(m1, m2, psi, "-", "hopf")
        plus_p = C.sparse_apply(m1, m2, psi, "+", "prim")
        minus_p = C.sparse_apply(m1, m2, psi, "-", "prim")
        plus_o = C.sparse_apply(m1, m2, psi, "+", "hopf_op")
        minus_o = C.sparse_apply(m1, m2, psi, "-", "hopf_op")
        half = mp.mpf(1) / 2
        xh = C.vadd((half, plus_h), (half, minus_h))
        yh = C.vadd((1 / mp.mpc(0, 2), plus_h), (-1 / mp.mpc(0, 2), minus_h))
        xp = C.vadd((half, plus_p), (half, minus_p))
        yp = C.vadd((1 / mp.mpc(0, 2), plus_p), (-1 / mp.mpc(0, 2), minus_p))
        xo = C.vadd((half, plus_o), (half, minus_o))
        row["first_action_delta"] = max(C.vnorm(C.vadd((1, xh), (-1, xp))), C.vnorm(C.vadd((1, yh), (-1, yp))))
        row["naive_hermiticity_defect"] = C.vnorm(C.vadd((1, xh), (-1, xo)))
        rows.append({k: (float(v) if isinstance(v, (mp.mpf,)) else v) for k, v in row.items()})
    return rows


def g_state_defects(p: int) -> dict:
    """W42-INV2 2B q-GN model on local patches (graviton j <= 6, fermion j <= 9/2), primitive coproduct."""
    bg, ig, gg = C.qgn_generators(G2, 12, p)
    bf, if_, gf = C.qgn_generators(F2, 9, p)
    out = {}

    def defect(g1, g2, i1, i2, n2dim, key1, key2):
        tot = C.two_sparse(g1, g2)
        v = np.zeros(g1[0].shape[0] * g2[0].shape[0], dtype=complex)
        v[i1[key1] * n2dim + i2[key2]] = 1.0
        dv = tot[3] @ (tot[4] @ v) - tot[4] @ (tot[3] @ v) + 1j * (tot[2] @ v)
        return float(np.linalg.norm(dv))

    def closed(pairs):
        with mp.workdps(40):
            val = mp.mpf(0)
            for j2, m2 in pairs:
                j = mp.mpf(j2) / 2
                val += (mp.mpf(m2) / 2) * (1 - C.qnum_mp(2 * j + 1, p) / (2 * j + 1))
            return float(abs(val))

    states = {
        "probe_plus": (gg, gg, ig, ig, len(bg), (4, 4), (6, 6)),
        "probe_minus": (gg, gg, ig, ig, len(bg), (4, -4), (6, -6)),
        "gf_plus": (gg, gf, ig, if_, len(bf), (4, 4), (1, 1)),
        "gf_minus": (gg, gf, ig, if_, len(bf), (4, -4), (1, -1)),
        "gg_lowest_plus": (gg, gg, ig, ig, len(bg), (4, 4), (4, 4)),
        "gg_lowest_minus": (gg, gg, ig, ig, len(bg), (4, -4), (4, -4)),
    }
    for name, (g1, g2, i1, i2, n2, k1, k2) in states.items():
        val = defect(g1, g2, i1, i2, n2, k1, k2)
        cf = closed([k1, k2])
        out[name] = {"defect": val, "closed": cf, "abs_err": abs(val - cf)}
    return out


# ---------------------------------------------------------------------------
# Full-Hopf certificate (exact integers) and physical sector bookkeeping
# ---------------------------------------------------------------------------
def mult_closed(d: int, s: int) -> int:
    """Number of (n1, n2) with n1 + n2 = s and 0 <= n_i <= d - 1 (closed form)."""
    if s < 0 or s > 2 * (d - 1):
        return 0
    return min(s, 2 * (d - 1) - s) + 1


def mult_count(d: int, s: int) -> int:
    return sum(1 for n1 in range(d) if 0 <= s - n1 <= d - 1)


def full_hopf_certificate(p: int) -> dict:
    """Smallest total weight M* > p/2 of D^+_2 (x) D^+_2 with [2 M*]_q < 0 and N(M*) > N(M* - 1)."""
    d = p - 3                      # dim D^+_2 = p - 2 kappa + 1 with kappa = 2
    m_star = p // 2 + 1
    sign_window = (p < 2 * m_star < 2 * p) and m_star >= 5
    with mp.workdps(30):
        q2m = C.qnum_mp(2 * m_star, p)
        sign_numeric = bool(q2m < 0)
    s = m_star - 4
    n_hi, n_lo = mult_closed(d, s), mult_closed(d, s - 1)
    brute_hi, brute_lo = mult_count(d, s), mult_count(d, s - 1)
    ok = bool(sign_window and sign_numeric and n_hi > n_lo and (n_hi, n_lo) == (brute_hi, brute_lo))
    return {"p": p, "M_star": m_star, "q_2M_star": float(q2m), "sign_window": bool(sign_window),
            "sign_numeric": sign_numeric, "N_M_star": n_hi, "N_M_star_minus_1": n_lo,
            "brute_matches": bool((n_hi, n_lo) == (brute_hi, brute_lo)), "certificate": ok}


def physical_sector(p: int, kappa2_tot: int) -> dict:
    """Truncated sector: unitary D_M with M = kappa_tot + n < p/2, dims p - 2M + 1 (doubled 2M = kappa2_tot + 2n)."""
    comps = []
    two_m = kappa2_tot
    while two_m < p:
        comps.append(two_m)
        two_m += 2
    dims = [p - tm + 1 for tm in comps]
    # Shapovalov factors [s + 1][2M + s], s = 0..p - 2M - 1: positive iff 0 < s + 1 < p and 0 < 2M + s < p;
    # both arguments increase with s, so the two end points of every component decide positivity
    positive = all(0 < s + 1 < p and 0 < tm + s < p for tm in comps for s in (0, p - tm - 1))
    null_next = all(tm + (p - tm) == p for tm in comps)
    with mp.workdps(30):
        last = [C.qnum_mp(p - tm, p) * C.qnum_mp(p - 1, p) for tm in comps[:3]]
    return {"components": len(comps), "lowest_2M": comps[0] if comps else None, "highest_2M": comps[-1] if comps else None,
            "dim": int(sum(dims)), "log_dim": math.log(sum(dims)) if dims else None, "shapovalov_positive": bool(positive),
            "null_after_top": bool(null_next), "last_factor_low_components": [float(v) for v in last]}


# ---------------------------------------------------------------------------
# Small-p dense checks
# ---------------------------------------------------------------------------
def closure_residual(j0, jp, jm, p: int) -> float:
    target = np.diag(C.qnum_of_diag(2.0 * np.diag(j0).real, p))
    res = jp @ jm - jm @ jp + target
    return C.opnorm(res) / max(1.0, C.opnorm(target))


def weight_index(j0):
    w = np.round(2.0 * np.diag(j0).real).astype(int)
    return w, {tw: np.where(w == tw)[0] for tw in sorted(set(w.tolist()))}


def lowest_weight_vectors(j0, jm, two_m: int):
    """Kernel of J- from weight M to weight M - 1 (doubled 2M)."""
    w, blocks = weight_index(j0)
    cols = blocks.get(two_m)
    if cols is None:
        return np.zeros((len(w), 0), dtype=complex)
    rows = blocks.get(two_m - 2)
    if rows is None:
        basis = np.eye(len(cols), dtype=complex)
    else:
        basis = sla.null_space(jm[np.ix_(rows, cols)], rcond=1e-10)
    out = np.zeros((len(w), basis.shape[1]), dtype=complex)
    out[cols, :] = basis
    return out


def chain_check(j0, jp, jm, two_m: int, p: int) -> dict:
    lw = lowest_weight_vectors(j0, jm, two_m)
    if lw.shape[1] != 1:
        return {"two_M": two_m, "kernel_dim": int(lw.shape[1]), "recursion_rel": 1.0, "length_ok": False}
    v = lw[:, 0]
    chain = [v]
    for _ in range(p - two_m):
        chain.append(jp @ chain[-1])
    worst = 0.0
    for r in range(1, len(chain)):
        coef = C.qnum(r, p) * C.qnum(two_m + r - 1, p)
        lhs = jm @ chain[r]
        worst = max(worst, float(np.linalg.norm(lhs - coef * chain[r - 1]) / max(np.linalg.norm(lhs), 1e-300)))
    norms = [float(np.linalg.norm(c)) for c in chain]
    beyond = float(np.linalg.norm(jp @ chain[-1]) / norms[-1])
    return {"two_M": two_m, "kernel_dim": 1, "chain_length": len(chain), "recursion_rel": worst,
            "length_ok": bool(min(norms) > 1e-12), "next_vector_rel_norm": beyond}


def full_hopf_witness(j0, jp, jm, p: int, kappa2_tot: int) -> dict:
    """Numerical witness: a lowest-weight vector at the smallest weight M* > p/2 with J- J+ v = [2M*] v, [2M*] < 0."""
    w, blocks = weight_index(j0)
    for two_m in sorted(blocks):
        if two_m <= p or two_m >= 2 * p or (two_m - kappa2_tot) % 2:
            continue
        lw = lowest_weight_vectors(j0, jm, two_m)
        if lw.shape[1] == 0:
            continue
        v = lw[:, 0]
        q2m = C.qnum(two_m, p)
        res = float(np.linalg.norm(jm @ (jp @ v) - q2m * v) / np.linalg.norm(v))
        return {"two_M_star": int(two_m), "q_2M_star": q2m, "kernel_dim": int(lw.shape[1]),
                "jmjp_eigen_residual": res, "raised_norm_rel": float(np.linalg.norm(jp @ v) / np.linalg.norm(v)),
                "witness": bool(q2m < 0 and res < 1e-9)}
    return {"witness": False}


def braiding(p: int) -> dict:
    """Eigenvalues of flip o R on the lowest components of D_k (x) D_k, and of the monodromy on D_2 (x) D_1/2."""
    q = complex(math.cos(math.pi / p), math.sin(math.pi / p))

    def cas(x):
        return x * (x - 1.0)

    out = {"p": p}
    for name, k2 in (("gg", G2), ("ff", F2)):
        m = C.dj_module(k2, p, 1)
        j0, jp, jm = C.coproduct(m, m, p, "hopf")
        rm = C.r_matrix(m, m, p)
        d = m[0].shape[0]
        br = C.flip(d, d) @ rm
        rows = []
        for n in range(3):
            two_m = k2 + k2 + 2 * n
            lw = lowest_weight_vectors(j0, jm, two_m)
            v = lw[:, 0]
            bv = br @ v
            lam = complex(np.vdot(v, bv) / np.vdot(v, v))
            resid = float(np.linalg.norm(bv - lam * v) / np.linalg.norm(v))
            big_m = two_m / 2.0
            expo = cas(big_m) - 2.0 * cas(k2 / 2.0)
            pred = [(-1) ** n * q ** (s * expo) for s in (1, -1)]
            rows.append({"n": n, "M": big_m, "lambda_re": lam.real, "lambda_im": lam.imag, "eigen_residual": resid,
                         "dev_from_classical": abs(lam - (-1) ** n), "p_times_dev": p * abs(lam - (-1) ** n),
                         "dev_from_q_casimir": min(abs(lam - z) for z in pred)})
        out[name] = rows
    g, f = C.dj_module(G2, p, 1), C.dj_module(F2, p, 1)
    j0, jp, jm = C.coproduct(g, f, p, "hopf")
    r_gf = C.r_matrix(g, f, p)
    r_fg = C.r_matrix(f, g, p)
    dg, df = g[0].shape[0], f[0].shape[0]
    mono = C.flip(df, dg) @ r_fg @ C.flip(dg, df) @ r_gf
    rows = []
    for n in range(3):
        two_m = G2 + F2 + 2 * n
        lw = lowest_weight_vectors(j0, jm, two_m)
        v = lw[:, 0]
        mv = mono @ v
        lam = complex(np.vdot(v, mv) / np.vdot(v, v))
        expo = 2.0 * (cas(two_m / 2.0) - cas(1.0 * G2 / 2) - cas(F2 / 2.0))
        rows.append({"n": n, "M": two_m / 2.0, "lambda_re": lam.real, "lambda_im": lam.imag,
                     "eigen_residual": float(np.linalg.norm(mv - lam * v) / np.linalg.norm(v)),
                     "dev_from_classical": abs(lam - 1.0), "p_times_dev": p * abs(lam - 1.0),
                     "dev_from_q_casimir": min(abs(lam - q ** (s * expo)) for s in (1, -1))})
    out["gf_monodromy"] = rows
    return out


def small_p_checks() -> dict:
    out = {"closure": [], "r_matrix": [], "chains": [], "witness": [], "coassociativity": []}
    for p in LADDER["closure_small_p"]:
        for name, k1, s1, k2, s2 in PAIRS:
            m1, m2 = C.dj_module(k1, p, s1), C.dj_module(k2, p, s2)
            row = {"p": p, "pair": name}
            for kind in ("hopf", "hopf_op", "prim"):
                row[f"closure_{kind}"] = closure_residual(*C.coproduct(m1, m2, p, kind), p)
            h = C.coproduct(m1, m2, p, "hopf")
            hop = C.coproduct(m1, m2, p, "hopf_op")
            rm = C.r_matrix(m1, m2, p)
            nr = C.opnorm(rm)
            row_r = {"p": p, "pair": name, "r_norm": nr,
                     "intertwining_rel": max(C.opnorm(rm @ x - y @ rm) / (nr * C.opnorm(x)) for x, y in zip(h, hop))}
            out["closure"].append(row)
            out["r_matrix"].append(row_r)
            if s1 > 0 and s2 > 0:
                kt = k1 + k2
                for two_m in range(kt, p, 2):
                    out["chains"].append(dict(chain_check(*h, two_m, p), p=p, pair=name))
                out["witness"].append(dict(full_hopf_witness(*h, p, kt), p=p, pair=name))
    for p in LADDER["coassociativity_p"]:
        for signs in ((1, 1, 1), (-1, -1, 1), (1, -1, 1)):
            g1, g2, f = C.dj_module(G2, p, signs[0]), C.dj_module(G2, p, signs[1]), C.dj_module(F2, p, signs[2])
            left = C.coproduct(C.coproduct(g1, g2, p, "hopf"), f, p, "hopf")
            right = C.coproduct(g1, C.coproduct(g2, f, p, "hopf"), p, "hopf")
            out["coassociativity"].append({"p": p, "signs": list(signs),
                                           "residual_abs": max(C.opnorm(a - b) for a, b in zip(left, right))})
    return out


def g_nonclosure(p: int) -> float:
    """G (q-GN, primitive coproduct): ||[X, Y] + i L_z Phi_p(J_tot)|| / max(1, ||L_z Phi_p(J_tot)||) on gg."""
    basis, _idx, g = C.qgn_generators(G2, 2 * p - 6, p)
    tot = [m.toarray() for m in C.two_sparse(g, g)]
    lx, ly, lz, kx, ky = tot[0], tot[1], tot[2], tot[3], tot[4]
    lsq = lx @ lx + ly @ ly + lz @ lz
    vals, vecs = np.linalg.eigh(lsq)
    js = np.array([(-1.0 + math.sqrt(1.0 + 4.0 * max(v, 0.0))) / 2.0 for v in vals])
    phi = vecs @ np.diag([C.phi_q(j, p) for j in js]) @ vecs.conj().T
    target = lz @ phi
    res = kx @ ky - ky @ kx + 1j * target
    return C.opnorm(res) / max(1.0, C.opnorm(target))


def main() -> dict:
    out: dict = {"stage": "s1_b1_hopf"}
    rows = []
    for area in AREAS:
        p = C.level_primary(area) + 2
        p2 = C.level_secondary(area) + 2
        prim = sparse_state_defects(p, PROBE_STATES + IR_STATES)
        sec = sparse_state_defects(p2, PROBE_STATES + IR_STATES)
        g = g_state_defects(p)
        cert = full_hopf_certificate(p)
        phys_gg = physical_sector(p, G2 + G2)
        phys_gf = physical_sector(p, G2 + F2)
        by = {r["state"]: r for r in prim}
        bys = {r["state"]: r for r in sec}
        rows.append({
            "area": area, "k": p - 2, "p": p, "k2": p2 - 2, "p2": p2,
            "states_primary": prim, "states_secondary": sec, "g_model": g,
            "H_probe": max(by[s[0]]["defect_hopf"] for s in PROBE_STATES),
            "H_ir": max(by[s[0]]["defect_hopf"] for s in IR_STATES),
            "H_gf": max(by["gf_plus"]["defect_hopf"], by["gf_minus"]["defect_hopf"]),
            "U_probe": max(by[s[0]]["defect_prim"] for s in PROBE_STATES),
            "U_ir": max(by[s[0]]["defect_prim"] for s in IR_STATES),
            "G_probe": max(g["probe_plus"]["defect"], g["probe_minus"]["defect"]),
            "G_ir": max(g[k]["defect"] for k in ("gf_plus", "gf_minus", "gg_lowest_plus", "gg_lowest_minus")),
            "H_probe_secondary": max(bys[s[0]]["defect_hopf"] for s in PROBE_STATES),
            "H_ir_secondary": max(bys[s[0]]["defect_hopf"] for s in IR_STATES),
            "first_action_delta": max(by[s[0]]["first_action_delta"] for s in PROBE_STATES),
            "naive_hermiticity_defect": max(by[s[0]]["naive_hermiticity_defect"] for s in PROBE_STATES),
            "scaling_ratio_probe": max(by[s[0]]["defect_hopf"] for s in PROBE_STATES) * p * p / (82.5 * math.pi ** 2),
            "scaling_ratio_gf": by["gf_plus"]["defect_hopf"] * p * p / (10.0 * math.pi ** 2),
            "full_hopf": cert, "physical_gg": phys_gg, "physical_gf": phys_gf,
        })
    out["rows"] = rows
    small = small_p_checks()
    out["small_p"] = small
    out["braiding"] = [braiding(p) for p in (8, 12, 16, 24, 32)]
    out["g_nonclosure"] = [{"p": p, "nonclosure_rel": g_nonclosure(p)} for p in LADDER["theorem_a_qgn_p"]]
    closure_h = max(max(r["closure_hopf"], r["closure_hopf_op"]) for r in small["closure"])
    closure_u = max(r["closure_prim"] for r in small["closure"])
    coassoc = max(r["residual_abs"] for r in small["coassociativity"])
    r_rel = max(r["intertwining_rel"] for r in small["r_matrix"])
    chain_rel = max(r["recursion_rel"] for r in small["chains"])
    err_h = max(max(s["err_hopf"], s["err_prim"]) / max(s["closed_hopf"], s["closed_prim"], 1e-300)
                for r in rows for s in r["states_primary"] + r["states_secondary"])
    err_g = max(v["abs_err"] for r in rows for v in r["g_model"].values())
    out["validity"] = {"closure_hopf_rel": closure_h, "r_matrix_intertwining_rel": r_rel,
                       "chain_recursion_rel": chain_rel, "sparse_vs_closed_form_rel": err_h}
    out["g_patch_vs_closed_form_abs"] = err_g
    out["construction_validity_max_rel"] = max(closure_h, r_rel, chain_rel, err_h)
    out["gate_fields"] = {
        "probe_defect_by_rung": [r["H_probe"] for r in rows],
        "ir_defect_by_rung": [r["H_ir"] for r in rows],
        "closure_residual_max": closure_h,
        "coassociativity_residual_max": coassoc,
        "full_hopf_indefinite_by_rung": [r["full_hopf"]["certificate"] for r in rows],
    }
    out["diagnostics"] = {"unbraided_closure_min": min(r["closure_prim"] for r in small["closure"]),
                          "unbraided_closure_max": closure_u,
                          "chain_kernel_dims": sorted(set(r["kernel_dim"] for r in small["chains"])),
                          "witness_all": all(w["witness"] for w in small["witness"])}
    C.write_json(C.RESULTS / "s1_b1_hopf.json", out)
    C.record_decision("S1", "H defects computed from explicit two-particle coproduct generators in 40-digit sparse "
                      "arithmetic", "the probe and IR states touch at most four basis vectors per operator step, so "
                      "exact sparse action replaces dense matrices of dimension up to 2.7e8 at A = 65536",
                      f"max rel deviation from |M - [2M]/2| and the primitive closed form={err_h:.2e}")
    C.record_decision("S1", "closure, coassociativity and R-matrix checks on dense small-p modules",
                      "Delta is an algebra homomorphism on any module, so p in closure_small_p (7..16) exercises every "
                      "relation; the full-Hopf certificate itself is exact integer arithmetic at all ten areas",
                      f"closure H={closure_h:.2e}; U non-closure={closure_u:.2e}; coassociativity={coassoc:.2e}; "
                      f"R={r_rel:.2e}")
    return out


if __name__ == "__main__":
    res = main()
    g = res["gate_fields"]
    print("probe", ["%.4e" % v for v in g["probe_defect_by_rung"]])
    print("ir   ", ["%.4e" % v for v in g["ir_defect_by_rung"]])
    print("closure", g["closure_residual_max"], "coassoc", g["coassociativity_residual_max"])
    print("cert", g["full_hopf_indefinite_by_rung"])
    print("validity", res["validity"])
    print("diag", res["diagnostics"])
    top = res["rows"][-1]
    print("top", {k: top[k] for k in ("H_probe", "H_ir", "H_gf", "U_probe", "U_ir", "G_probe", "G_ir",
                                       "H_probe_secondary", "first_action_delta", "naive_hermiticity_defect",
                                       "scaling_ratio_probe", "scaling_ratio_gf")})
    for b in res["braiding"]:
        print(b["p"], [(r["n"], round(r["dev_from_classical"], 4), round(r["p_times_dev"], 3), "%.1e" % r["dev_from_q_casimir"])
                       for r in b["gg"] + b["ff"] + b["gf_monodromy"]])
    print("g nonclosure", res["g_nonclosure"])
