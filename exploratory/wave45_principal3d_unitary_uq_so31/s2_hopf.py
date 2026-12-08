"""Stage 2: the multi-particle Hopf layer of both designs.

On coproduct images (Drinfeld-Jimbo for design A at real q, primitive for design B):
closure of the 15 defining relations of U_q(sl2)_A (x) U_q(sl2)_B on g (x) g, g (x) f, f (x) f (IR columns,
N2 shells); the Lorentz star on two particles (IR columns plus the full-space bound from single-particle
residuals); non-cocommutativity on g (x) g; coassociativity with group-likes from the matrix exponential on
f (x) f, f (x) f (x) f, g (x) f (x) f; the R-matrix factor tests T1-T4 on g (x) g, g (x) f (N_R shells);
QYBE for R_A and R_B on f (x) f (x) f (N_Q shells); and the dense R unitarity diagnostic on g (x) f (4
shells, never gating). Writes results/s2_hopf.json.
"""
from __future__ import annotations

import sys
from pathlib import Path

sys.dont_write_bytecode = True
sys.path.insert(0, str(Path(__file__).resolve().parent))

import common as C  # noqa: E402  (pins BLAS threads before NumPy loads)
import numpy as np  # noqa: E402
from scipy.linalg import expm  # noqa: E402

TWO_PRODUCTS = (("g", "g"), ("g", "f"), ("f", "f"))
R_PRODUCTS = (("g", "g"), ("g", "f"))


def ir_index(cl: dict, n_ir: int) -> np.ndarray:
    return np.where(C.ir_mask(cl, n_ir))[0]


def basis_block(n1: int, n2: int, i1, i2) -> np.ndarray:
    """Columns e_a (x) e_b for a in i1, b in i2 (column index a-position * len(i2) + b-position)."""
    block = np.zeros((n1 * n2, len(i1) * len(i2)), dtype=complex)
    for ca, a in enumerate(i1):
        for cb, b in enumerate(i2):
            block[a * n2 + b, ca * len(i2) + cb] = 1.0
    return block


# ---------------------------------------------------------------------------
# closure, star, non-cocommutativity (N2 shells)
# ---------------------------------------------------------------------------
def closure_rung(design: str, area: int) -> dict:
    nsh2, p = C.n_two(area), C.p_of(area)
    parts = {n: C.particle(n, nsh2, p, design) for n in ("f", "g")}
    out = {"area": area, "p": p, "shells": nsh2, "products": {}}
    for n1, n2 in TWO_PRODUCTS:
        h1, h2 = parts[n1]["hop"], parts[n2]["hop"]
        d1, d2 = h1["dim"], h2["dim"]
        d = C.coproduct(h1, h2)
        i1 = C.ir_mask(parts[n1]["cl"], C.IR_TWO)
        i2 = C.ir_mask(parts[n2]["cl"], C.IR_TWO)
        rels = {}
        for s in ("A", "B"):
            z, e, f = d[s + "z"], d["E" + s], d["F" + s]
            lhs = C.cols_from_terms(C.product_terms(z, e, i1, i2) + C.product_terms(e, z, i1, i2, -1.0)
                                    + C.restricted_terms(e, i1, i2, -1.0), d1, d2)
            rels["[" + s + "z,E" + s + "]"] = C.opnorm(lhs) / max(1.0, C.opnorm(e.cols(i1, i2)))
            lhs = C.cols_from_terms(C.product_terms(z, f, i1, i2) + C.product_terms(f, z, i1, i2, -1.0)
                                    + C.restricted_terms(f, i1, i2, 1.0), d1, d2)
            rels["[" + s + "z,F" + s + "]"] = C.opnorm(lhs) / max(1.0, C.opnorm(f.cols(i1, i2)))
            rhs = C.fc_two_cols(h1, h2, lambda x: C.qbr(2.0 * x, p, design), s, i1, i2)
            lhs = C.cols_from_terms(C.product_terms(e, f, i1, i2) + C.product_terms(f, e, i1, i2, -1.0), d1, d2)
            rels["[E" + s + ",F" + s + "]"] = C.opnorm(lhs - rhs) / max(1.0, C.opnorm(rhs))
        for x in ("EA", "FA", "Az"):
            for y in ("EB", "FB", "Bz"):
                lhs = C.cols_from_terms(C.product_terms(d[x], d[y], i1, i2)
                                        + C.product_terms(d[y], d[x], i1, i2, -1.0), d1, d2)
                rels["[" + x + "," + y + "]"] = C.opnorm(lhs)
        bounds = C.star_bounds_two(h1, h2)
        star_ir = {x: C.opnorm((d[x].dagger() - d[C.STAR[x]]).cols(i1, i2)) for x in C.KEYS}
        row = {"relations": rels, "closure": max(rels.values()), "star_ir": star_ir,
               "star_bound": {x: bounds[x] for x in C.KEYS},
               "star_compat": max(max(star_ir.values()), max(bounds[x] for x in C.KEYS))}
        if (n1, n2) == ("g", "g"):
            dop = C.coproduct_op(h1, h2)
            row["noncocommutative"] = C.opnorm((d["EA"] - dop["EA"]).cols(i1, i2))
        out["products"][n1 + n2] = row
    return out


# ---------------------------------------------------------------------------
# coassociativity with matrix-exponential group-likes (3 shells)
# ---------------------------------------------------------------------------
def coassoc_rung(design: str, area: int) -> dict:
    p = C.p_of(area)
    lq = C.log_q(p, design)
    hs = {n: C.particle(n, C.N_COASSOC, p, design)["hop"] for n in ("f", "g")}

    def dz(h1, h2, s):
        return np.kron(h1[s + "z"], np.eye(h2["dim"])) + np.kron(np.eye(h1["dim"]), h2[s + "z"])

    group = {}
    for n1, n2 in (("f", "f"), ("g", "f")):
        h1, h2 = hs[n1], hs[n2]
        for s in ("A", "B"):
            z = dz(h1, h2, s)
            group[n1 + n2 + ":q" + s] = C.opnorm(expm(lq * z) - np.kron(h1["q" + s], h2["q" + s]))
            group[n1 + n2 + ":q" + s + "i"] = C.opnorm(expm(-lq * z) - np.kron(h1["q" + s + "i"], h2["q" + s + "i"]))
    coas = {}
    for n1, n2, n3 in (("f", "f", "f"), ("g", "f", "f")):
        h1, h2, h3 = hs[n1], hs[n2], hs[n3]
        for x in ("EA", "FA", "EB", "FB"):
            s = x[1]
            g23 = np.kron(h2["q" + s], h3["q" + s]) - expm(lq * dz(h2, h3, s))
            g12 = expm(-lq * dz(h1, h2, s)) - np.kron(h1["q" + s + "i"], h2["q" + s + "i"])
            # (Delta (x) id) Delta(X) - (id (x) Delta) Delta(X) = X (x) g23 + g12 (x) X
            coas[n1 + n2 + n3 + ":" + x] = C.opnorm(h1[x]) * C.opnorm(g23) + C.opnorm(g12) * C.opnorm(h3[x])
        for z in ("Az", "Bz"):
            coas[n1 + n2 + n3 + ":" + z] = 0.0      # primitive: both sides are the same Kronecker sum
    return {"area": area, "p": p, "shells": C.N_COASSOC, "group_like": group, "coassociativity_bound": coas,
            "max": max(max(group.values()), max(coas.values()))}


# ---------------------------------------------------------------------------
# R-matrix factor tests (N_R shells) and QYBE (N_Q shells)
# ---------------------------------------------------------------------------
def r_rung(design: str, area: int) -> dict:
    nsh, p = C.n_r(area), C.p_of(area)
    parts = {n: C.particle(n, nsh, p, design) for n in ("f", "g")}
    out = {"area": area, "p": p, "shells": nsh, "products": {}}
    for n1, n2 in R_PRODUCTS:
        h1, h2 = parts[n1]["hop"], parts[n2]["hop"]
        d1, d2 = h1["dim"], h2["dim"]
        i1 = C.ir_mask(parts[n1]["cl"], C.IR_TWO)
        i2 = C.ir_mask(parts[n2]["cl"], C.IR_TWO)
        block = basis_block(d1, d2, np.where(i1)[0], np.where(i2)[0])
        d = C.coproduct(h1, h2)
        dop = C.coproduct_op(h1, h2)
        tests = {}
        for s in ("A", "B"):
            r = C.r_factor(h1, h2, s)
            rp = C.r_apply(r, block)
            nr = C.opnorm(rp)
            for x in C.KEYS:
                own = x[-1] == s if x[1:] != "z" else x[0] == s
                src = d[x] if own else dop[x]
                cols = src.cols(i1, i2)
                res = C.r_apply(r, cols) - dop[x].apply(rp)
                tag = ("T1" if s == "A" else "T2") if own else ("T3" if s == "A" else "T4")
                tests[f"{tag}:R{s}:{x}"] = C.opnorm(res) / (nr * max(1.0, C.opnorm(cols)))
            tests[f"terms:R{s}"] = float(len(r["S"].terms))
        worst = max(v for k, v in tests.items() if not k.startswith("terms"))
        out["products"][n1 + n2] = {"tests": tests, "worst": worst}
    out["worst"] = max(r["worst"] for r in out["products"].values())
    return out


def qybe_rung(design: str, area: int) -> dict:
    nsh, p = C.n_q(area), C.p_of(area)
    part = C.particle("f", nsh, p, design)
    h = part["hop"]
    n = h["dim"]
    ir = ir_index(part["cl"], C.IR_QYBE)
    k = len(ir)
    tensor = np.zeros((n, n, n, k ** 3), dtype=complex)
    col = 0
    for a in ir:
        for b in ir:
            for c in ir:
                tensor[a, b, c, col] = 1.0
                col += 1
    out = {"area": area, "p": p, "shells": nsh, "dim": n ** 3, "ir_cols": k ** 3}
    for s in ("A", "B"):
        r = C.r_factor(h, h, s)
        lhs = C.r_apply_tensor(r, C.r_apply_tensor(r, C.r_apply_tensor(r, tensor, (1, 2)), (0, 2)), (0, 1))
        rhs = C.r_apply_tensor(r, C.r_apply_tensor(r, C.r_apply_tensor(r, tensor, (0, 1)), (0, 2)), (1, 2))
        num = C.opnorm((lhs - rhs).reshape(n ** 3, -1))
        den = C.opnorm(lhs.reshape(n ** 3, -1))
        out["R" + s] = num / den
    out["worst"] = max(out["RA"], out["RB"])
    return out


def r_unitarity_diagnostic(design: str, area: int) -> dict:
    """Dense R = R_A (R_B)_21^(-1) on g (x) f at 4 shells: R^dagger R - 1 and the star-flip identities."""
    p = C.p_of(area)
    g = C.particle("g", C.N_RUNIT, p, design)["hop"]
    f = C.particle("f", C.N_RUNIT, p, design)["hop"]

    def full_r(h1, h2):
        d1, d2 = h1["dim"], h2["dim"]
        ra = C.r_dense(C.r_factor(h1, h2, "A"))
        rb_on_21 = C.r_dense(C.r_factor(h2, h1, "B"))
        perm = C.flip(d1, d2)
        rb21 = perm.T @ rb_on_21 @ perm
        return ra @ np.linalg.inv(rb21)

    r = full_r(g, f)
    perm = C.flip(g["dim"], f["dim"])
    r21 = perm.T @ full_r(f, g) @ perm
    eye = np.eye(r.shape[0])
    nr = C.opnorm(r)
    i1 = np.where(C.ir_mask(C.gn_classical(*C.PARTICLES["g"], C.N_RUNIT), C.IR_TWO))[0]
    i2 = np.where(C.ir_mask(C.gn_classical(*C.PARTICLES["f"], C.N_RUNIT), C.IR_TWO))[0]
    ir = np.array([a * f["dim"] + b for a in i1 for b in i2])
    unit = r.conj().T @ r - eye
    return {"area": area, "p": p, "shells": C.N_RUNIT, "dim": int(r.shape[0]),
            "r_dagger_r_minus_1": C.opnorm(unit), "r_dagger_r_minus_1_ir": C.opnorm(unit[:, ir]),
            "r_dagger_minus_r21_rel": C.opnorm(r.conj().T - r21) / nr,
            "r_dagger_minus_r21_inverse_rel": C.opnorm(r.conj().T - np.linalg.inv(r21)) / nr,
            "r_minus_1": C.opnorm(r - eye), "r_minus_1_ir": C.opnorm((r - eye)[:, ir])}


# ---------------------------------------------------------------------------
def design_block(design: str) -> dict:
    clos, coas, rs, qs = [], [], [], []
    for area in C.AREAS:
        clos.append(closure_rung(design, area))
        coas.append(coassoc_rung(design, area))
        rs.append(r_rung(design, area))
        qs.append(qybe_rung(design, area))
        print(f"  {design} A={area}: closure {max(v['closure'] for v in clos[-1]['products'].values()):.3e}, "
              f"R {rs[-1]['worst']:.3e}, QYBE {qs[-1]['worst']:.3e}, coassoc {coas[-1]['max']:.3e}", flush=True)
    hopf = {
        "closure_by_rung": [max(v["closure"] for v in c["products"].values()) for c in clos],
        "r_matrix_by_rung": [r["worst"] for r in rs],
        "qybe_by_rung": [q["worst"] for q in qs],
        "star_compat_by_rung": [max(c["products"][k]["star_compat"] for k in ("gg", "gf")) for c in clos],
        "coassociativity_max": max(c["max"] for c in coas),
        "noncocommutative_min": min(c["products"]["gg"]["noncocommutative"] for c in clos),
    }
    diag = [r_unitarity_diagnostic(design, area) for area in (C.AREAS[0], C.AREAS[len(C.AREAS) // 2], C.AREAS[-1])]
    return {"hopf": hopf, "noncocommutative_by_rung": [c["products"]["gg"]["noncocommutative"] for c in clos],
            "closure_rungs": clos, "coassociativity_rungs": coas, "r_matrix_rungs": rs, "qybe_rungs": qs,
            "r_unitarity_diagnostic": diag}


def main() -> dict:
    out = {"stage": "s2_hopf", "designs": {}}
    for design in C.GATED:
        print(f"design {design}", flush=True)
        out["designs"][design] = design_block(design)
    a = out["designs"]["A"]["hopf"]
    b = out["designs"]["B"]["hopf"]
    C.record_decision("S2", "Hopf layer of design A on two and three particles",
                      "15 defining relations on Drinfeld-Jimbo coproduct images, Lorentz star compatibility at real "
                      "q, coassociativity with matrix-exponential group-likes, R-matrix factor tests T1-T4 and QYBE "
                      "for R_A and R_B, all on IR states",
                      f"closure top {C.fmt(a['closure_by_rung'][-1])}, R top {C.fmt(a['r_matrix_by_rung'][-1])}, QYBE "
                      f"top {C.fmt(a['qybe_by_rung'][-1])}, star max {C.fmt(max(a['star_compat_by_rung']))}, coassoc "
                      f"{C.fmt(a['coassociativity_max'])}, non-cocommutative min {C.fmt(a['noncocommutative_min'])}")
    C.record_decision("S2", "design B Hopf layer is the primitive cocommutative one",
                      "q = 1: primitive coproduct, R = 1, Delta = Delta^op",
                      f"closure max {C.fmt(max(b['closure_by_rung']))}, non-cocommutative min "
                      f"{C.fmt(b['noncocommutative_min'])}")
    C.write_json(C.RESULTS / "s2_hopf.json", out)
    return out


if __name__ == "__main__":
    main()
