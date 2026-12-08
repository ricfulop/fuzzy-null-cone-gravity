"""Stage 2: star structures, invariant inner products and Hermiticity defects.

For 3D-A, 3D-B and the diagnostic 3D-B1 at all ten areas:
  UV  Lorentz star (E_A^* = F_B, A_z^* = B_z): the real space of invariant Hermitian forms on Dirac, g, v,
      Dirac (x) Dirac, g (x) Dirac and g (x) g (two-particle via the coproduct), from the exact Cartan support
      plus a sparse root-vector system; the structural isotropic weight vectors (a_u != b_u, where every
      invariant form has G_uu = 0); the best positivity margin max_{|c| = 1} lambda_min(sum c_k G_k);
      inertia of the best form and of a generic form; G-self-adjointness of L_i and K_i.
      The compact star (E^* = F) is solved the same way as a diagnostic.
  IR  the Lorentz Hermiticity lower bound 2 max |Im lambda| over K_z eigenvectors of f, g, g (x) f, g (x) g
      (valid in every positive inner product), checked against random positive inner products; the
      compact-inner-product Hermiticity defects of L_i and K_i (diagnostic).
A dense unrestricted solver cross-checks the support-restricted one on Dirac, g, v and Dirac (x) Dirac.
Writes results/s2_unitarity.json.
"""
from __future__ import annotations

import math

import common as C  # noqa: E402
import numpy as np

AREAS = C.AREAS
UV_MODULES = {"dirac": ("dirac",), "g": ("g",), "v": ("v",), "dirac_dirac": ("dirac", "dirac"),
              "g_dirac": ("g", "dirac"), "g_g": ("g", "g")}
IR_MODULES = {"f": ("f",), "g": ("g",), "gf": ("g", "f"), "gg": ("g", "g")}
DENSE_CHECK = ("dirac", "g", "v", "dirac_dirac")
DENSE_CHECK_AREAS = (AREAS[0], AREAS[4], AREAS[-1])
MARGIN_AREAS = {"A": (AREAS[0], AREAS[4], AREAS[-1]), "B": (AREAS[0], AREAS[4], AREAS[-1]), "B1": (AREAS[-1],)}
N_RANDOM = C.LADDER["random_inner_products"]


def module_of(names, p, kind):
    if len(names) == 1:
        return C.particle(names[0], p, kind)
    return C.product(names, p, kind)


def dense_forms(m: dict, star: dict, tol: float = 1e-11) -> int:
    """Number of invariant Hermitian forms from the unrestricted real linear system (small modules)."""
    n = m["Az"].shape[0]
    basis = []
    for i in range(n):
        h = np.zeros((n, n), dtype=complex)
        h[i, i] = 1.0
        basis.append(h)
    for i in range(n):
        for j in range(i + 1, n):
            for c in (1.0, 1.0j):
                h = np.zeros((n, n), dtype=complex)
                h[i, j] = c
                h[j, i] = np.conj(c)
                basis.append(h)
    cols = []
    for h in basis:
        eqs = []
        for key in C.KEYS:
            r = m[key].conj().T @ h - h @ m[star[key]]
            eqs.append(r.real.ravel())
            eqs.append(r.imag.ravel())
        cols.append(np.concatenate(eqs))
    a = np.array(cols).T
    s = np.linalg.svd(a, compute_uv=False)
    return int(len(basis) - np.sum(s > tol * s[0]))


def lorentz_self_adjoint_residual(m: dict, g: np.ndarray) -> float:
    lops, kops = C.cartesian(m)
    return max(float(np.max(np.abs(x.conj().T @ g - g @ x))) for x in lops + kops)


def uv_module(m: dict, star_name: str, want_margin: bool) -> dict:
    """Invariant forms of one module; the margin search runs on MARGIN_AREAS and whenever no isotropic
    weight vector exists (otherwise posdef is already false by the isotropic certificate)."""
    star = C.STARS[star_name]
    sol = C.invariant_forms(m, star)
    forms = sol["forms"]
    iso = C.structural_isotropic(m, star)
    iso_numeric = max((abs(f[u, u]) for f in forms for u in iso), default=0.0)
    inv_res = max((C.invariance_residual(m, star, f) for f in forms), default=0.0)
    margin, best = None, None
    if forms and (want_margin or not iso):
        margin, best = C.best_margin(forms)
    rng = np.random.default_rng(11)
    generic = sum(c * f for c, f in zip(rng.standard_normal(len(forms)), forms)) if forms else None
    row = {"dim": int(m["Az"].shape[0]), "forms": len(forms), "support": sol["support"], "gap_rel": sol["gap_rel"],
           "null_rel_max": sol["null_rel_max"], "isotropic_weight_vectors": len(iso),
           "isotropic_numeric_max": iso_numeric, "invariance_residual_max": inv_res,
           "margin": margin, "singlet_dim": C.singlet_dim(m),
           "best_inertia": list(C.inertia(best)) if best is not None else None,
           "generic_inertia": list(C.inertia(generic)) if forms else None}
    if star_name == "lorentz" and forms:
        row["lorentz_self_adjoint_residual"] = max(lorentz_self_adjoint_residual(m, f) for f in forms)
    row["posdef"] = bool(forms and len(iso) == 0 and margin is not None and margin > C.THR["posdef_margin_min"])
    row["certificate"] = bool(len(iso) >= 1 and iso_numeric <= 1e-12)
    return row


def ir_module(m: dict, rng) -> dict:
    lops, kops = C.cartesian(m)
    kz = kops[2]
    off = float(np.max(np.abs(kz - np.diag(np.diag(kz)))))
    lam = np.diag(kz)
    lb = 2.0 * float(np.max(np.abs(lam.imag)))
    wa, wb = C.weights(m)
    lb_exact = 2.0 * float(np.max(np.abs(wa - wb)))
    u = int(np.argmax(np.abs(lam.imag)))
    psi = np.zeros(kz.shape[0], dtype=complex)
    psi[u] = 1.0
    worst_ratio = math.inf
    n = kz.shape[0]
    for _ in range(N_RANDOM):
        a = rng.standard_normal((n, n)) + 1j * rng.standard_normal((n, n))
        g = a.conj().T @ a + 0.1 * np.eye(n)
        kdag = np.linalg.solve(g, kz.conj().T @ g)
        z = (kz - kdag) @ psi
        num = math.sqrt(float(np.real(z.conj() @ g @ z)))
        den = math.sqrt(float(np.real(psi.conj() @ g @ psi)))
        if lb > 0:
            worst_ratio = min(worst_ratio, num / (lb * den))
    herm_l = max(C.opnorm(x - x.conj().T) for x in lops)
    herm_k = max(C.opnorm(x - x.conj().T) for x in kops)
    anti_k = max(C.opnorm(x + x.conj().T) for x in kops)
    return {"dim": n, "kz_offdiag_max": off, "lb": lb, "lb_from_weights": lb_exact,
            "random_inner_product_min_ratio": worst_ratio if math.isfinite(worst_ratio) else None,
            "compact_L_hermiticity_defect": herm_l, "compact_K_hermiticity_defect": herm_k,
            "compact_K_antihermiticity_defect": anti_k}


def rung(kind: str, area: int) -> dict:
    p = C.p_primary(area)
    rng = np.random.default_rng(1000 + area)
    row = {"area": area, "p": p, "uv": {}, "uv_compact": {}, "ir": {}}
    want = area in MARGIN_AREAS[kind]
    for label, names in UV_MODULES.items():
        m = module_of(names, p, kind)
        row["uv"][label] = uv_module(m, "lorentz", want)
        row["uv_compact"][label] = uv_module(m, "compact", want)
    for label, names in IR_MODULES.items():
        row["ir"][label] = ir_module(module_of(names, p, kind), rng)
    row["posdef"] = all(r["posdef"] for r in row["uv"].values())
    row["certificate"] = all(r["certificate"] for r in row["uv"].values())
    if want:
        row["compact_posdef"] = all(r["margin"] is not None and r["margin"] > C.THR["posdef_margin_min"]
                                    for r in row["uv_compact"].values())
    row["ir_herm_lb"] = max(r["lb"] for r in row["ir"].values())
    if area in DENSE_CHECK_AREAS:
        row["dense_cross_check"] = {}
        for label in DENSE_CHECK:
            m = module_of(UV_MODULES[label], p, kind)
            row["dense_cross_check"][label] = {
                "lorentz_dense_forms": dense_forms(m, C.STAR_LORENTZ),
                "lorentz_sparse_forms": row["uv"][label]["forms"],
                "compact_dense_forms": dense_forms(m, C.STAR_COMPACT),
                "compact_sparse_forms": row["uv_compact"][label]["forms"]}
    return row


def slope(values, areas) -> float:
    xs = [math.log(a) for a in areas[-4:]]
    ys = [math.log(v) for v in values[-4:]]
    mx, my = sum(xs) / 4, sum(ys) / 4
    return sum((x - mx) * (y - my) for x, y in zip(xs, ys)) / sum((x - mx) ** 2 for x in xs)


def main() -> dict:
    out: dict = {"stage": "s2_unitarity"}
    for kind in C.KINDS:
        rows = [rung(kind, area) for area in AREAS]
        dense_ok = all(v["lorentz_dense_forms"] == v["lorentz_sparse_forms"]
                       and v["compact_dense_forms"] == v["compact_sparse_forms"]
                       for r in rows if "dense_cross_check" in r for v in r["dense_cross_check"].values())
        naive_l = [max(r["ir"][m]["compact_L_hermiticity_defect"] for m in ("gf", "gg")) for r in rows]
        block = {
            "rows": rows,
            "posdef_by_rung": [r["posdef"] for r in rows],
            "certificate_by_rung": [r["certificate"] for r in rows],
            "ir_herm_lb_by_rung": [r["ir_herm_lb"] for r in rows],
            "ir_herm_lb_by_module_top": {m: rows[-1]["ir"][m]["lb"] for m in IR_MODULES},
            "random_inner_product_min_ratio": min(r["ir"][m]["random_inner_product_min_ratio"] for r in rows
                                                  for m in IR_MODULES),
            "compact_posdef_at_margin_areas": [r["compact_posdef"] for r in rows if "compact_posdef" in r],
            "margin_areas": list(MARGIN_AREAS[kind]),
            "lorentz_margin_max": max(v["margin"] for r in rows for v in r["uv"].values() if v["margin"] is not None),
            "lorentz_margin_by_module_top": {m: rows[-1]["uv"][m]["margin"] for m in UV_MODULES},
            "compact_margin_min": min(v["margin"] for r in rows for v in r["uv_compact"].values() if v["margin"] is not None),
            "singlet_dim_top": {m: rows[-1]["uv"][m]["singlet_dim"] for m in UV_MODULES},
            "lorentz_forms_top": {m: rows[-1]["uv"][m]["forms"] for m in UV_MODULES},
            "lorentz_best_inertia_top": {m: rows[-1]["uv"][m]["best_inertia"] for m in UV_MODULES},
            "lorentz_generic_inertia_top": {m: rows[-1]["uv"][m]["generic_inertia"] for m in UV_MODULES},
            "isotropic_top": {m: rows[-1]["uv"][m]["isotropic_weight_vectors"] for m in UV_MODULES},
            "lorentz_invariance_residual_max": max(max(v["invariance_residual_max"] for v in r["uv"].values())
                                                   for r in rows),
            "lorentz_self_adjoint_residual_max": max(max(v["lorentz_self_adjoint_residual"] for v in r["uv"].values())
                                                     for r in rows),
            "lorentz_gap_min": min(min(v["gap_rel"] for v in r["uv"].values()) for r in rows),
            "compact_gap_min": min(min(v["gap_rel"] for v in r["uv_compact"].values()) for r in rows),
            "null_rel_max": max(max(max(v["null_rel_max"] for v in r[key].values()) for key in ("uv", "uv_compact"))
                                for r in rows),
            "dense_cross_check_agrees": dense_ok,
            "compact_L_two_particle_defect_by_rung": naive_l,
            "compact_L_two_particle_defect_slope": slope(naive_l, AREAS) if min(naive_l) > 0 else None,
            "compact_K_antihermiticity_max": max(max(v["compact_K_antihermiticity_defect"] for v in r["ir"].values())
                                                 for r in rows),
            "compact_K_hermiticity_min": min(min(v["compact_K_hermiticity_defect"] for v in r["ir"].values())
                                             for r in rows),
        }
        out[kind] = block
    C.write_json(C.RESULTS / "s2_unitarity.json", out)
    a, b = out["A"], out["B"]
    C.record_decision("S2", "UV unitarity tested on the exact invariant-form space of the Lorentz star",
                      "the Cartan equations A_z^dagger G = G B_z force G_uv = 0 unless a_u = b_v, so every weight "
                      "vector with a_u != b_u is isotropic for every invariant form; the root-vector equations are "
                      "solved on that support and cross-checked by an unrestricted dense solver",
                      f"posdef at any rung: A={any(a['posdef_by_rung'])}, B={any(b['posdef_by_rung'])}; isotropic "
                      f"weight vectors at the top (A)={a['isotropic_top']}; best margin max A={a['lorentz_margin_max']:.3f}, "
                      f"B={b['lorentz_margin_max']:.3f}; dense cross-check agrees={a['dense_cross_check_agrees'] and b['dense_cross_check_agrees']}")
    C.record_decision("S2", "IR Hermiticity measured by a bound valid in every positive inner product",
                      "K_z = -i(A_z - B_z) is diagonal with eigenvalues -i(a - b); for a K_z eigenvector, "
                      "<psi, (K - K^dagger) psi> = 2 i Im(lambda) |psi|^2, so Cauchy-Schwarz bounds the defect by "
                      "2 |a - b| in any positive inner product, independent of p",
                      f"LB top: A={a['ir_herm_lb_by_module_top']}, B={b['ir_herm_lb_by_module_top']}; random inner "
                      f"products min ratio={min(a['random_inner_product_min_ratio'], b['random_inner_product_min_ratio']):.4f}")
    return out


if __name__ == "__main__":
    res = main()
    for kind in C.KINDS:
        blk = res[kind]
        print(kind, "posdef", blk["posdef_by_rung"], "cert", all(blk["certificate_by_rung"]))
        print("   LB", blk["ir_herm_lb_by_rung"][-1], blk["ir_herm_lb_by_module_top"], "ratio", blk["random_inner_product_min_ratio"])
        print("   forms", blk["lorentz_forms_top"], "inertia", blk["lorentz_best_inertia_top"])
        print("   generic", blk["lorentz_generic_inertia_top"], "iso", blk["isotropic_top"])
        print("   margins lorentz max", blk["lorentz_margin_max"], "compact min", blk["compact_margin_min"],
              "compact posdef", blk["compact_posdef_at_margin_areas"], "by module", blk["lorentz_margin_by_module_top"], "singlets", blk["singlet_dim_top"])
        print("   inv res", blk["lorentz_invariance_residual_max"], "selfadj", blk["lorentz_self_adjoint_residual_max"],
              "gaps", blk["lorentz_gap_min"], blk["compact_gap_min"], "null", blk["null_rel_max"],
              "dense ok", blk["dense_cross_check_agrees"])
        print("   compact L 2p defect", blk["compact_L_two_particle_defect_by_rung"][-1], "slope",
              blk["compact_L_two_particle_defect_slope"], "K anti", blk["compact_K_antihermiticity_max"])
