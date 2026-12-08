"""Stage 3: 4D Weyl chirality, outgoing-sign Koszul sewing (including the charged gff sector) and the area law.

Chirality, per design and rung: the per-particle chirality Casimir C (C2 = L.K for B; -i(C_A - C_B) with
C_A = F_A E_A + [A_z]_q [A_z + 1]_q for A), its centrality against the coproduct generators on f (x) f and
g (x) f (gated on 16-shell factors, the construction-validity truncation; the two-particle computational
truncation N2(A) is reported as a leakage diagnostic), the f -> fbar intertwiner space at rho = 1 and the
rho = 0 control (first three K-types), the Casimir gap and mirror components; the 48 Weyl components and
their anomaly sums.
Sewing, per design and rung: link-state Grams at loop value -delta (Fermi corner), delta = [2]_q, for every
t-through-line sector of f^n (n <= 12), the graviton words g f^nf (nf <= 6, Jones-Wenzl P_4), doubled
corners (n_L, n_R <= 6, every sector pair), the charged two-through-line gff sector and chains on 10 points.
Area: S_tot = 2 log Catalan(N_cell/2) + (48 N_cell - 1) log 2 + log D_gg(A), alpha_local and exact
integer subdivision. Writes results/s3_chirality_sewing_area.json.
"""
from __future__ import annotations

import math
import sys
from pathlib import Path

sys.dont_write_bytecode = True
sys.path.insert(0, str(Path(__file__).resolve().parent))

import common as C  # noqa: E402  (pins BLAS threads before NumPy loads)
import mpmath as mp  # noqa: E402
import numpy as np  # noqa: E402
from scipy.linalg import expm  # noqa: E402

N_CENTRAL = C.N_VALID
SEW = C.SEW
# signed SU(3) dimension (3 triplet, -3 antitriplet, 1 singlet) and SU(2) dimension per left-handed field
SM_REPS = {"Q": (3, 2), "u^c": (-3, 1), "d^c": (-3, 1), "L": (1, 2), "e^c": (1, 1), "nu^c": (1, 1)}
DECLARED_PRODUCTS = {"ff": ("f", "f"), "gf": ("g", "f"), "fff": ("f", "f", "f")}


# ---------------------------------------------------------------------------
# Chirality
# ---------------------------------------------------------------------------
def casimir_matrix(part: dict, design: str) -> np.ndarray:
    if design == "B":
        cl = part["cl"]
        return sum(l @ k for l, k in zip(cl["L"], cl["K"]))
    h, p = part["hop"], part["p"]
    u, a = h["U"], h["a"]
    b = np.conj(a)
    za = (u * (C.qbr(a, p, "A") * C.qbr(a + 1.0, p, "A"))[None, :]) @ u.conj().T
    zb = (u * (C.qbr(b, p, "A") * C.qbr(b + 1.0, p, "A"))[None, :]) @ u.conj().T
    return -1j * ((h["FA"] @ h["EA"] + za) - (h["FB"] @ h["EB"] + zb))


def casimir_formula(name: str, p: int, design: str) -> float:
    k02, rho = C.PARTICLES[name]
    k0 = k02 / 2.0
    if design == "B":
        return k0 * rho
    ja = mp.mpc(k0 - 1, rho) / 2
    val = C.qbr_mp(ja, p, "A") * C.qbr_mp(ja + 1, p, "A")
    return float(2 * mp.im(val))


def centrality(design: str, area: int, nsh: int) -> dict:
    p = C.p_of(area)
    parts = {n: C.particle(n, nsh, p, design) for n in ("f", "g")}
    cas = {n: casimir_matrix(parts[n], design) for n in parts}
    rows = {}
    for n1, n2 in (("f", "f"), ("g", "f")):
        h1, h2 = parts[n1]["hop"], parts[n2]["hop"]
        d1, d2 = h1["dim"], h2["dim"]
        d = C.coproduct(h1, h2)
        i1 = C.ir_mask(parts[n1]["cl"], C.IR_TWO)
        i2 = C.ir_mask(parts[n2]["cl"], C.IR_TWO)
        e1, e2 = np.eye(d1, dtype=complex), np.eye(d2, dtype=complex)
        cops = {"C1": C.KOp([(1, cas[n1], e2)]), "C2": C.KOp([(1, e1, cas[n2])])}
        res = {}
        for cname, c in cops.items():
            for x in C.KEYS:
                terms = C.product_terms(c, d[x], i1, i2) + C.product_terms(d[x], c, i1, i2, -1.0)
                res[cname + ":" + x] = C.opnorm(C.cols_from_terms(terms, d1, d2))
        rows[n1 + n2] = {"residuals": res, "max": max(res.values())}
    return {"area": area, "p": p, "shells": nsh, "products": rows, "max": max(r["max"] for r in rows.values())}


def intertwiner_dim(design: str, area: int, a_name: str, b_name: str) -> dict:
    p = C.p_of(area)
    pa = C.particle(a_name, C.N_INTERTWINER, p, design)
    pb = C.particle(b_name, C.N_INTERTWINER, p, design)
    da, db = pa["cl"]["dim"], pb["cl"]["dim"]
    eqs = [np.kron(x.T, np.eye(db)) - np.kron(np.eye(da), y) for x, y in zip(pa["L"] + pa["K"], pb["L"] + pb["K"])]
    sv = np.linalg.svd(np.vstack(eqs), compute_uv=False)
    tol = 1e-9 * float(sv[0])
    dim = da * db - int(np.sum(sv > tol))
    nonzero = sv[sv > tol]
    return {"dim": dim, "unknowns": da * db, "smallest_nonzero_sv": float(nonzero[-1]) if len(nonzero) else 0.0,
            "largest_null_sv": float(sv[sv <= tol][0]) if dim else 0.0, "largest_sv": float(sv[0])}


def casimir_values(design: str, area: int) -> dict:
    p = C.p_of(area)
    out = {}
    for name in ("f", "fbar", "g"):
        part = C.particle(name, N_CENTRAL, p, design)
        cm = casimir_matrix(part, design)
        low = C.ir_mask(part["cl"], 1)
        diag = np.diag(cm)[low]
        formula = casimir_formula(name, p, design)
        ir = C.ir_mask(part["cl"], C.IR_SINGLE)
        scalar_dev = C.opnorm((cm - formula * np.eye(part["cl"]["dim"]))[:, ir])
        out[name] = {"formula": formula, "ir_mean": float(np.mean(diag.real)), "ir_scalar_dev": scalar_dev}
    return out


def anomaly_block() -> dict:
    sums = C.anomaly_sums()
    fam = C.FAMILIES
    su3_y = sum(su2 * y for (n, _m, y, _b) in C.SM16 for (s3, su2) in [SM_REPS[n]] if abs(s3) == 3) * fam
    su3_bl = sum(su2 * bl for (n, _m, _y, bl) in C.SM16 for (s3, su2) in [SM_REPS[n]] if abs(s3) == 3) * fam
    su2_y = sum(abs(s3) * y for (n, _m, y, _b) in C.SM16 for (s3, su2) in [SM_REPS[n]] if su2 == 2) * fam
    su2_bl = sum(abs(s3) * bl for (n, _m, _y, bl) in C.SM16 for (s3, su2) in [SM_REPS[n]] if su2 == 2) * fam
    su3_cubed = sum((1 if s3 > 0 else -1) * su2 for (n, _m, _y, _b) in C.SM16 for (s3, su2) in [SM_REPS[n]]
                    if abs(s3) == 3) * fam
    doublets = sum(abs(s3) for (n, _m, _y, _b) in C.SM16 for (s3, su2) in [SM_REPS[n]] if su2 == 2)
    mult_ok = all(mult == abs(SM_REPS[n][0]) * SM_REPS[n][1] for (n, mult, _y, _b) in C.SM16)
    nonab = {"su3_su3_6Y": su3_y, "su3_su3_3BL": su3_bl, "su2_su2_6Y": su2_y, "su2_su2_3BL": su2_bl,
             "su3_cubed": su3_cubed, "su2_doublets_per_family": doublets}
    zero = (sums["components"] == C.SPECIES and mult_ok
            and all(sums[k] == 0 for k in sums if k != "components")
            and all(v == 0 for k, v in nonab.items() if k != "su2_doublets_per_family") and doublets % 2 == 0)
    return {"abelian": sums, "nonabelian": nonab, "multiplicities_match_reps": mult_ok, "anomaly_sums_zero": bool(zero)}


def chirality_block(design: str) -> dict:
    cent, cent_diag, weyl, ctrl, gaps, vals = [], [], [], [], [], []
    mirror = 0
    for area in C.AREAS:
        cent.append(centrality(design, area, N_CENTRAL))
        cent_diag.append(centrality(design, area, C.n_two(area)))
        weyl.append(intertwiner_dim(design, area, "f", "fbar"))
        ctrl.append(intertwiner_dim(design, area, "f_rho0", "fbar_rho0"))
        cv = casimir_values(design, area)
        vals.append(cv)
        gaps.append(abs(cv["f"]["formula"] - cv["fbar"]["formula"]))
        for factors in DECLARED_PRODUCTS.values():
            mirror += sum(1 for n in factors if cv[n]["ir_mean"] < 0)
        mirror += sum(1 for _ in range(C.SPECIES) if cv["f"]["ir_mean"] < 0)
        print(f"  {design} A={area}: centrality {cent[-1]['max']:.3e} (N2: {cent_diag[-1]['max']:.3e}), "
              f"weyl {weyl[-1]['dim']}, control {ctrl[-1]['dim']}, gap {gaps[-1]:.12f}", flush=True)
    anomalies = anomaly_block()
    ctrl_dims = sorted({c["dim"] for c in ctrl})
    gated = {
        "mirror_components_total": int(mirror),
        "centrality_residual_max": max(c["max"] for c in cent),
        "weyl_intertwiner_dim": max(w["dim"] for w in weyl),
        "control_intertwiner_dim": ctrl_dims[0] if len(ctrl_dims) == 1 else -1,
        "casimir_gap_min": min(gaps),
        "anomaly_sums_zero": anomalies["anomaly_sums_zero"],
    }
    formula_dev = max(max(abs(v[n]["ir_mean"] - v[n]["formula"]) for n in v) for v in vals)
    scalar_dev = max(max(v[n]["ir_scalar_dev"] for n in v) for v in vals)
    return {"gated": gated, "centrality_rungs": cent, "centrality_n2_by_rung": [c["max"] for c in cent_diag],
            "centrality_by_rung": [c["max"] for c in cent], "weyl_rungs": weyl, "control_rungs": ctrl,
            "casimir_values": vals, "casimir_gap_by_rung": gaps, "casimir_formula_vs_matrix_max": formula_dev,
            "casimir_scalar_dev_ir_max": scalar_dev, "anomalies": anomalies,
            "declared_products": {k: list(v) for k, v in DECLARED_PRODUCTS.items()}}


# ---------------------------------------------------------------------------
# Sewing
# ---------------------------------------------------------------------------
def neg_def_predicted(t: int) -> bool:
    return t % 4 in (2, 3)


def sewing_at(delta: float) -> dict:
    kos = 0.0
    out_ghosts = 0
    mism = 0
    f_rows, m_rows, d_rows = [], [], []
    inherited_negdef = []
    for n in range(1, SEW["fermion_points_max"] + 1):
        for t in range(n % 2, n + 1, 2):
            gn = C.loop_gram(n, -delta, t)
            gb = C.loop_gram(n, delta, t)
            s = C.loop_parity_signs(n, t)
            eps = C.outgoing_sign(n, t)
            kos = max(kos, float(np.max(np.abs(eps * gn - s[:, None] * gb * s[None, :]))))
            g_out, min_out = C.inertia(eps * gn)
            g_inh, _ = C.inertia(C.rev(n) * gn)
            g_bos, _ = C.inertia(gb)
            dim = len(gn)
            pred = neg_def_predicted(t)
            ok = (g_inh == dim) if pred else (g_inh == 0)
            mism += 0 if ok else 1
            out_ghosts += g_out
            if g_inh == dim:
                inherited_negdef.append([n, t])
            f_rows.append({"n": n, "t": t, "dim": dim, "outgoing_ghosts": g_out, "outgoing_min_rel_eig": min_out,
                           "inherited_ghosts": g_inh, "bosonic_ghosts": g_bos})
    for nf in range(SEW["mixed_graviton_fermions_max"] + 1):
        n = 4 + nf
        word = "g" + "f" * nf
        for t in range(n % 2, n + 1, 2):
            gm = C.compressed(C.loop_gram(n, -delta, t), word, -delta, t)
            if gm.size == 0:
                m_rows.append({"nf": nf, "t": t, "dim": 0})
                continue
            gbm = C.compressed(C.loop_gram(n, delta, t), word, delta, t)
            g_out, min_out = C.inertia(C.outgoing_sign(nf, t) * gm)
            g_inh, _ = C.inertia(C.rev(nf) * gm)
            g_bos, _ = C.inertia(gbm)
            dim = len(gm)
            pred = neg_def_predicted(t)
            ok = (g_inh == dim) if pred else (g_inh == 0)
            mism += 0 if ok else 1
            out_ghosts += g_out
            m_rows.append({"nf": nf, "t": t, "dim": dim, "outgoing_ghosts": g_out, "outgoing_min_rel_eig": min_out,
                           "inherited_ghosts": g_inh, "bosonic_ghosts": g_bos})
    dmax = SEW["doubled_corner_points_max"]
    for nl in range(dmax + 1):
        for nr in range(dmax + 1):
            if nl + nr == 0:
                continue
            for tl in range(nl % 2, nl + 1, 2):
                for tr in range(nr % 2, nr + 1, 2):
                    gl, gr = C.loop_gram(nl, -delta, tl), C.loop_gram(nr, -delta, tr)
                    eps = C.outgoing_sign(nl, tl) * C.outgoing_sign(nr, tr)
                    g = np.kron(gl, gr)
                    sl, sr = C.loop_parity_signs(nl, tl), C.loop_parity_signs(nr, tr)
                    gbl, gbr = C.loop_gram(nl, delta, tl), C.loop_gram(nr, delta, tr)
                    ident = np.kron(sl[:, None] * gbl * sl[None, :], sr[:, None] * gbr * sr[None, :])
                    kos = max(kos, float(np.max(np.abs(eps * g - ident))))
                    g_out, _ = C.inertia(eps * g)
                    g_inh, _ = C.inertia(C.rev(nl) * C.rev(nr) * g)
                    dim = len(g)
                    pred = neg_def_predicted(tl) != neg_def_predicted(tr)
                    ok = (g_inh == dim) if pred else (g_inh == 0)
                    mism += 0 if ok else 1
                    out_ghosts += g_out
                    d_rows.append({"nL": nl, "nR": nr, "tL": tl, "tR": tr, "dim": dim, "outgoing_ghosts": g_out,
                                   "inherited_ghosts": g_inh})
    # charged two-through-line gff sector
    gc = C.compressed(C.loop_gram(6, -delta, 2), "gff", -delta, 2)
    c_out, _ = C.inertia(C.outgoing_sign(2, 2) * gc)
    c_inh, _ = C.inertia(C.rev(2) * gc)
    c_pos, _ = C.inertia(C.compressed(C.loop_gram(6, delta, 2), "gff", delta, 2))
    v = C.projector(6, 0, -delta, 2)[:, 0]
    norm = float(v @ C.loop_gram(6, -delta, 2) @ v)
    out_ghosts += c_out
    mism += 0 if (c_inh == len(gc) and neg_def_predicted(2)) else 1
    # chains on 10 points, t = 0, 2
    chain_min, chain_bos_min, selfadj = 1.0, 1.0, 0.0
    npts = SEW["chain_points"]
    for t in (0, 2):
        for loop, sign, tag in ((-delta, C.outgoing_sign(npts, t), "fermi"), (delta, 1, "bose")):
            g = sign * C.loop_gram(npts, loop, t)
            gens = [C.cap(npts, i, loop, t) for i in range(npts - 1)]
            for e in gens:
                selfadj = max(selfadj, float(np.max(np.abs(g @ e - e.T @ g))))
            h = sum((np.eye(len(g)) - e / loop for e in gens), np.zeros_like(g))
            step = expm(-h)
            for nsteps in SEW["chain_steps"]:
                mat = g @ np.linalg.matrix_power(step, nsteps)
                vals = np.linalg.eigvalsh(0.5 * (mat + mat.T))
                rel = float(vals[0] / np.max(np.abs(vals)))
                if tag == "fermi":
                    chain_min = min(chain_min, rel)
                else:
                    chain_bos_min = min(chain_bos_min, rel)
    return {"delta": delta, "koszul_identity_residual": kos, "outgoing_ghosts_total": int(out_ghosts),
            "inherited_prediction_mismatches": int(mism), "inherited_negative_definite_f_sectors": inherited_negdef,
            "charged_gff": {"rank": int(len(gc)), "outgoing_ghosts": int(c_out), "inherited_ghosts": int(c_inh),
                            "positive_loop_ghosts": int(c_pos), "norm": norm},
            "chain_min_rel_eig": chain_min, "chain_bosonic_min_rel_eig": chain_bos_min,
            "tl_selfadjoint_err": selfadj, "f_rows": f_rows, "mixed_rows": m_rows,
            "doubled_corner_sectors": len(d_rows), "doubled_rows": d_rows}


def charged_norm_exact(p: int, design: str) -> float:
    if design == "B":
        return 5.0 / 3.0
    return float(C.qbr_mp(5, p, "A") / C.qbr_mp(3, p, "A"))


def sewing_block(design: str) -> dict:
    rows = []
    for area in C.AREAS:
        p = C.p_of(area)
        row = sewing_at(C.delta_loop(p, design))
        exact = charged_norm_exact(p, design)
        row["charged_gff"]["norm_exact"] = exact
        row["charged_gff"]["norm_rel_err"] = abs(row["charged_gff"]["norm"] - exact) / exact
        row["area"], row["p"] = area, p
        if area != C.AREAS[-1]:
            row.pop("f_rows")
            row.pop("mixed_rows")
            row.pop("doubled_rows")
        rows.append(row)
    gated = {
        "outgoing_ghosts_total": int(sum(r["outgoing_ghosts_total"] for r in rows)),
        "charged_gff_outgoing_ghosts": int(sum(r["charged_gff"]["outgoing_ghosts"] for r in rows)),
        "charged_gff_norm_rel_err": max(r["charged_gff"]["norm_rel_err"] for r in rows),
        "chain_min_rel_eig": min(r["chain_min_rel_eig"] for r in rows),
        "koszul_identity_residual_max": max(r["koszul_identity_residual"] for r in rows),
        "inherited_prediction_mismatches": int(sum(r["inherited_prediction_mismatches"] for r in rows)),
    }
    return {"gated": gated, "rungs": rows}


# ---------------------------------------------------------------------------
# Area
# ---------------------------------------------------------------------------
def ballot_counts(n: int) -> list:
    """Exact numbers of up/down paths of n steps from height 0 to height x >= 0 (index x), x = n mod 2, ..."""
    out = [0] * (n + 1)
    binom = [1] * (n + 1)
    for k in range(1, n + 1):
        binom[k] = binom[k - 1] * (n - k + 1) // k
    for x in range(n % 2, n + 1, 2):
        k = (n - x) // 2
        out[x] = binom[k] - (binom[k - 1] if k >= 1 else 0)
    return out


def glue(n1: int, n2: int, cache: dict) -> int:
    for m in (n1, n2):
        if m not in cache:
            cache[m] = ballot_counts(m)
    a, b = cache[n1], cache[n2]
    return sum(x * y for x, y in zip(a, b))


def splits_of(n: int) -> list:
    return [("2:half", [n // 2, n - n // 2]), ("2:quarter", [n // 4, n - n // 4]),
            ("3:thirds", [n // 3, n // 3, n - 2 * (n // 3)]),
            ("3:half-quarter", [n // 2, n // 4, n - n // 2 - n // 4])]


def area_row(area: int) -> dict:
    n = C.n_cell_of_area(area)
    cache: dict = {}
    total = math.comb(n, n // 2) // (n // 2 + 1)
    log_total = math.log(total)
    devs = {}
    for name, parts in splits_of(n):
        if len(parts) == 2:
            glued = [glue(parts[0], parts[1], cache)]
        else:
            a, b, c = parts
            glued = [glue(a + b, c, cache), glue(a, b + c, cache)]
        devs[name] = max(abs(math.log(g) - log_total) for g in glued)
        devs[name + ":integer_diff"] = max(abs(g - total) for g in glued)
    fermion = {}
    for name, parts in splits_of(n):
        graded = (len(parts) - 1) + sum(C.SPECIES * x - 1 for x in parts)
        fermion[name] = abs(graded - (C.SPECIES * n - 1)) * math.log(2.0)
    nsh = C.shells(area)
    dim_g = (2 + nsh + 1) ** 2 - 4
    d_gg = dim_g * dim_g
    log_c = float(mp.loggamma(n + 1) - 2 * mp.loggamma(n // 2 + 1) - mp.log(n // 2 + 1))
    s_tot = 2.0 * log_c + (C.SPECIES * n - 1) * math.log(2.0) + math.log(d_gg)
    return {"area": area, "N_cell": n, "dim_g": dim_g, "D_gg": d_gg, "log_catalan": log_c,
            "log_catalan_exact_vs_float": abs(log_total - log_c), "S_tot": s_tot,
            "subdivision_dev_nats": {k: v for k, v in devs.items() if not k.endswith("integer_diff")},
            "subdivision_integer_diff": {k[:-len(":integer_diff")]: int(v) for k, v in devs.items()
                                         if k.endswith("integer_diff")},
            "fermion_glue_dev_nats": fermion}


def area_block() -> dict:
    rows = [area_row(a) for a in C.AREAS]
    s = [r["S_tot"] for r in rows]
    series = [math.log(s[i + 1] / s[i]) / math.log(C.AREAS[i + 1] / C.AREAS[i]) for i in range(len(s) - 1)]
    sub = max(max(max(r["subdivision_dev_nats"].values()), max(r["fermion_glue_dev_nats"].values())) for r in rows)
    return {"gated": {"alpha_local_top": series[-1], "subdivision_max_dev_nats": sub},
            "alpha_local_series": series, "rows": rows,
            "integer_glue_max_abs_diff": max(max(r["subdivision_integer_diff"].values()) for r in rows)}


def main() -> dict:
    out = {"stage": "s3_chirality_sewing_area", "designs": {}}
    area = area_block()
    for design in C.GATED:
        print(f"design {design}", flush=True)
        out["designs"][design] = {"chirality": chirality_block(design), "sewing": sewing_block(design),
                                  "area": area}
    a, b = out["designs"]["A"], out["designs"]["B"]
    ca, cb = a["chirality"], b["chirality"]
    C.record_decision("S3", "centrality of the per-particle chirality Casimir gated on 16-shell factors",
                      "the frozen metric fixes no truncation for this algebraic identity; it is evaluated like the "
                      "construction-validity checks (16 shells, independent of the physical cutoff, UV-edge leakage "
                      "below rounding); at the two-particle computational truncation N2(A) the residual is "
                      "leakage-dominated at the low rungs and is reported as a diagnostic",
                      f"A: gated max {C.fmt(ca['gated']['centrality_residual_max'])}, N2(A) diagnostic "
                      f"{C.fmt(ca['centrality_n2_by_rung'][0])} at A = {C.AREAS[0]} to "
                      f"{C.fmt(ca['centrality_n2_by_rung'][-1])} at A = {C.AREAS[-1]}; B: gated max "
                      f"{C.fmt(cb['gated']['centrality_residual_max'])}, N2(A) max {C.fmt(max(cb['centrality_n2_by_rung']))}")
    C.record_decision("S3", "Weyl chirality: no f -> fbar intertwiner at rho = 1, one at rho = 0, Casimir gap",
                      "the chirality Casimir separates m = +1/2 from m = -1/2 at rho = 1 (gap rho for B, "
                      "2 |Im [j_A]_q [j_A + 1]_q| differences for A); at rho = 0 the two labels are equivalent",
                      f"A: weyl {ca['gated']['weyl_intertwiner_dim']}, control {ca['gated']['control_intertwiner_dim']}, "
                      f"gap min {ca['gated']['casimir_gap_min']:.12f}; B: weyl {cb['gated']['weyl_intertwiner_dim']}, "
                      f"control {cb['gated']['control_intertwiner_dim']}, gap min {cb['gated']['casimir_gap_min']:.12f}; "
                      f"anomaly sums zero {ca['gated']['anomaly_sums_zero']}")
    sa, sb = a["sewing"]["gated"], b["sewing"]["gated"]
    C.record_decision("S3", "outgoing-sign Koszul sewing: 0 ghosts in every sector including the charged gff",
                      "eps(n_f, t) G(-delta) = S G(delta) S with S the loop-parity signs; G(delta) is positive "
                      "definite for delta >= 2; the inherited sign rev(n_f) gives negative-definite sectors exactly "
                      "when t mod 4 is 2 or 3",
                      f"A: outgoing ghosts {sa['outgoing_ghosts_total']}, charged gff ghosts "
                      f"{sa['charged_gff_outgoing_ghosts']}, norm rel err {C.fmt(sa['charged_gff_norm_rel_err'])}, "
                      f"Koszul identity {C.fmt(sa['koszul_identity_residual_max'])}, chain min "
                      f"{C.fmt(sa['chain_min_rel_eig'])}, inherited mismatches {sa['inherited_prediction_mismatches']}; "
                      f"B: outgoing ghosts {sb['outgoing_ghosts_total']}, charged norm rel err "
                      f"{C.fmt(sb['charged_gff_norm_rel_err'])}")
    C.record_decision("S3", "area law with two chiral corner sectors, 48 Weyl modes per cell and the truncated g (x) g",
                      "S_tot = 2 log Catalan(N_cell/2) + (48 N_cell - 1) log 2 + log D_gg(A); exact big-integer "
                      "path gluing over four splits",
                      f"alpha_local_top {area['gated']['alpha_local_top']:.6f}; subdivision max "
                      f"{C.fmt(area['gated']['subdivision_max_dev_nats'])} nats; integer glue max diff "
                      f"{area['integer_glue_max_abs_diff']}")
    C.write_json(C.RESULTS / "s3_chirality_sewing_area.json", out)
    return out


if __name__ == "__main__":
    main()
