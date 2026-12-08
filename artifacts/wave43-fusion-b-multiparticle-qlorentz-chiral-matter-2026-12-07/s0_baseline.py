"""Stage 0: baselines inherited from W42-INV2 and W42-INV3, plus single-particle construction validity.

* W42-INV2 2B closed forms P_2B = 2(1 - [5]/5) + 3(1 - [7]/7) (probe |2,+-2;3,+-3>) and
  E_2B = 2(1 - [5]/5) (IR leak on the j = 2 shell) at all ten areas, recomputed from this lane's own
  q-GN generators on the local patch j <= 6 and compared with 40-digit closed forms; the committed
  W42-INV2 values are compared as a cross-check.
* W42-INV3 matter-only Euclidean zero: x log x = 1/k with k = 73/(480 pi^2), 40 digits.
* Construction validity of the single-particle models: U_q(su(1,1)) helicity modules (relations,
  Hermiticity of K_x, K_y) and the q-GN graviton (k0 = 2) and Weyl fermion (k0 = 1/2) modules
  (vector relations and deformed closure [K_a, K_b] = -i eps L_c Phi_p(J)).
Writes results/s0_baseline.json.
"""
from __future__ import annotations

import math

import common as C  # noqa: E402
import mpmath as mp
import numpy as np

AREAS = C.AREAS
PROBES = ((4, 4, 6, 6), (4, -4, 6, -6))       # doubled labels (2 j1, 2 m1, 2 j2, 2 m2)
EPS = {(0, 1, 2): 1, (1, 2, 0): 1, (2, 0, 1): 1, (1, 0, 2): -1, (2, 1, 0): -1, (0, 2, 1): -1}


@mp.workdps(40)
def closed_forms(p: int):
    def qn(n):
        return mp.sin(n * mp.pi / p) / mp.sin(mp.pi / p)
    return 2 * (1 - qn(5) / 5) + 3 * (1 - qn(7) / 7), 2 * (1 - qn(5) / 5)


def inv2_patch(p: int) -> dict:
    basis, idx, g = C.qgn_generators(4, 12, p)
    tot = C.two_sparse(g, g)
    pos = {(a, b, c, d): i * len(basis) + j for (a, b), i in idx.items() for (c, d), j in idx.items()}
    probe = 0.0
    for pr in PROBES:
        v = np.zeros(len(basis) ** 2, dtype=complex)
        v[pos[pr]] = 1.0
        dv = tot[3] @ (tot[4] @ v) - tot[4] @ (tot[3] @ v) + 1j * (tot[2] @ v)
        probe = max(probe, float(np.linalg.norm(dv)))
    lz, kx, ky = g[2], g[3], g[4]
    d1 = (kx @ ky - ky @ kx + 1j * lz).toarray()
    shell2 = [i for i, (j2, _m2) in enumerate(basis) if j2 == 4]
    return {"probe": probe, "ir": C.opnorm(d1[:, shell2])}


@mp.workdps(40)
def inv3_root():
    k = mp.mpf(73) / (480 * mp.pi ** 2)
    f = lambda x: x * mp.log(x) - 1 / k  # noqa: E731
    lo, hi = mp.mpf(1), mp.mpf(128)
    for _ in range(200):
        mid = (lo + hi) / 2
        if f(mid) > 0:
            hi = mid
        else:
            lo = mid
    return (lo + hi) / 2


def rel(res, ref) -> float:
    r = abs(res)
    num = float(r.max()) if getattr(r, "nnz", 1) else 0.0
    den = float(abs(ref).max())
    return num / max(den, 1e-300)


def qgn_validity(k02: int, p: int) -> dict:
    """Vector relations and deformed closure on the full finite q-GN module (shells k0..p - 1 - k0)."""
    import scipy.sparse as sps
    j2_top = 2 * p - 2 - k02
    basis, _idx, g = C.qgn_generators(k02, j2_top, p)
    lx, ly, lz, kx, ky, kz = g
    ks = (-kx, -ky, kz)
    ls = (lx, ly, lz)
    phi = sps.diags(np.array([C.phi_q(j2 / 2.0, p) for (j2, _m2) in basis]))
    vec_res = clo_res = 0.0
    for a in range(3):
        for b in range(3):
            tk = 0 * kx
            tl = 0 * kx
            for (i, j, c), s in EPS.items():
                if i == a and j == b:
                    tk = tk + 1j * s * ks[c]
                    tl = tl - 1j * s * (ls[c] @ phi)
            vec_res = max(vec_res, rel(ls[a] @ ks[b] - ks[b] @ ls[a] - tk, kx))
            clo_res = max(clo_res, rel(ks[a] @ ks[b] - ks[b] @ ks[a] - tl, lx))
    herm = max(rel(op - op.getH(), op) for op in g)
    top_coupling = abs(C.qnum((j2_top + 2 - k02) / 2.0, p) * C.qnum((j2_top + 2 + k02) / 2.0, p))
    return {"k0": k02 / 2.0, "p": p, "dim": len(basis), "top_shell": j2_top / 2.0, "vector_relation_rel": vec_res,
            "closure_rel": clo_res, "hermiticity_rel": herm, "coupling_beyond_top_abs": top_coupling}


def module_validity(kappa2: int, p: int, sign: int) -> dict:
    j0, jp, jm = C.dj_module(kappa2, p, sign)
    target = -np.diag(C.qnum_of_diag(2.0 * np.diag(j0).real, p))
    comm = jp @ jm - jm @ jp
    relation = float(np.max(np.abs(comm - target))) / max(1.0, float(np.max(np.abs(target))))
    weight = max(float(np.max(np.abs(j0 @ jp - jp @ j0 - jp))), float(np.max(np.abs(j0 @ jm - jm @ j0 + jm))))
    x, y, _l = C.boosts(j0, jp, jm)
    herm = max(float(np.max(np.abs(x - x.conj().T))), float(np.max(np.abs(y - y.conj().T))))
    norms = [C.qnum(n + 1, p) * C.qnum(kappa2 + n, p) for n in range(p - kappa2)]
    return {"kappa": kappa2 / 2.0, "p": p, "sign": sign, "dim": int(j0.shape[0]), "relation_rel": relation,
            "weight_relation_abs": weight, "hermiticity_abs": herm, "min_step_norm": min(norms),
            "top_step_norm_abs": abs(C.qnum(p - kappa2 + 1, p) * C.qnum(p, p))}


def main() -> dict:
    out: dict = {"stage": "s0_baseline"}
    prior = C.read_json(C.INV2_DIR / "results" / "s2_inv2b.json")
    prior_rows = {r["area"]: r for r in prior["rows"]}
    rows = []
    for area in AREAS:
        p = C.level_primary(area) + 2
        num = inv2_patch(p)
        cf_probe, cf_ir = closed_forms(p)
        pr = prior_rows[area]
        rows.append({"area": area, "p": p, "probe_numeric": num["probe"], "ir_numeric": num["ir"],
                     "probe_closed_form": float(cf_probe), "ir_closed_form": float(cf_ir),
                     "probe_abs_err": abs(num["probe"] - float(cf_probe)), "ir_abs_err": abs(num["ir"] - float(cf_ir)),
                     "inv2_committed_probe_abs_diff": abs(pr["probe_op"] - num["probe"]),
                     "inv2_committed_ir_abs_diff": abs(pr["ir_leak"] - num["ir"])})
    out["inv2_rows"] = rows
    out["inv2_probe_closed_form_max_abs"] = max(max(r["probe_abs_err"], r["ir_abs_err"]) for r in rows)
    out["inv2_committed_max_abs_diff"] = max(max(r["inv2_committed_probe_abs_diff"], r["inv2_committed_ir_abs_diff"])
                                             for r in rows)
    root = inv3_root()
    out["inv3_euclidean_root_40_digits"] = mp.nstr(root, 30)
    out["inv3_euclidean_root_reference"] = C.INV3_ROOT
    out["inv3_euclidean_root_abs_err"] = abs(float(root) - C.INV3_ROOT)
    out["inv3_log_coefficient_k"] = 73.0 / (480.0 * math.pi ** 2)
    out["kappa_sm48"] = C.KAPPA_SM48
    out["anomaly_sm48"] = "73/30"
    out["weyl_share"] = "144/292"
    mods = [module_validity(k2, p, s) for p in LADDER_SMALL for k2 in (1, 4) for s in (1, -1)]
    out["dj_modules"] = mods
    qgn = [qgn_validity(k02, p) for k02 in (1, 4) for p in LADDER_QGN]
    out["qgn_modules"] = qgn
    validity = 0.0
    for m in mods:
        validity = max(validity, m["relation_rel"], m["weight_relation_abs"], m["hermiticity_abs"],
                       m["top_step_norm_abs"])
        if m["min_step_norm"] <= 0.0:
            validity = max(validity, 1.0)
    for r in qgn:
        validity = max(validity, r["vector_relation_rel"], r["closure_rel"], r["hermiticity_rel"],
                       r["coupling_beyond_top_abs"])
    out["construction_validity_max_rel"] = validity
    C.write_json(C.RESULTS / "s0_baseline.json", out)
    C.record_decision("S0", "W42-INV2 2B closed forms recomputed from this lane's q-GN generators",
                      "the probe and IR defects of the primitive two-particle 2B model only involve shells within one "
                      "boost step, so the patch j <= 6 is exact for them; the committed W42-INV2 values are a "
                      "cross-check",
                      f"max abs err vs 40-digit closed forms={out['inv2_probe_closed_form_max_abs']:.3e}; "
                      f"vs committed={out['inv2_committed_max_abs_diff']:.3e}")
    C.record_decision("S0", "W42-INV3 matter-only Euclidean zero recomputed by 40-digit bisection",
                      "x log x = 480 pi^2/73 is the zero of D(-x) = x - k x^2 log x in INV-3's literal convention",
                      f"root={out['inv3_euclidean_root_40_digits'][:16]}; abs err={out['inv3_euclidean_root_abs_err']:.2e}")
    return out


LADDER_SMALL = C.LADDER["closure_small_p"]
LADDER_QGN = C.LADDER["theorem_a_qgn_p"]


if __name__ == "__main__":
    res = main()
    print("inv2 closed form max abs", res["inv2_probe_closed_form_max_abs"], "committed diff",
          res["inv2_committed_max_abs_diff"])
    print("inv3 root", res["inv3_euclidean_root_40_digits"], res["inv3_euclidean_root_abs_err"])
    print("validity", res["construction_validity_max_rel"])
    print([(r["k0"], r["p"], r["closure_rel"], r["vector_relation_rel"]) for r in res["qgn_modules"]])
