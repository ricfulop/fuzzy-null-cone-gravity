"""Stage 2: Invention 2B, the q-Gel'fand-Naimark deformed Lorentz algebra at a root of unity.

Single graviton: shells 2 <= j <= p - 3, classical rotations, K_z with C_j = i sqrt(w_j/(4 j^2 - 1)) and
w_j = [j - 2]_q [j + 2]_q at q = exp(i pi/p), p = k + 2, k = floor(A/4). In the standard basis
K_std = (-K_x, -K_y, K_z) the relations are [L_a, K_b] = i eps K_c and [K_a, K_b] = -i eps L_c Phi_p(J),
Phi_p(j) = [2j+1]_q/(2j+1); they close exactly on the finite space because w_(p-2) = [p-4]_q [p]_q = 0.
Two gravitons use the primitive coproduct. Diagnostics: Drinfeld-Jimbo U_q(su(1,1)) finite unitary
modules (Hopf boost channel). Writes results/s2_inv2b.json.
"""
from __future__ import annotations

import math

import common as C  # noqa: E402
import mpmath as mp
import numpy as np

AREAS = C.AREAS
PROBES = ((2, 2, 3, 3), (2, -2, 3, -3))
CHI = (3, 3, 3, 3)
LADDER = C.DESIGN["scales"]["numeric_ladders"]
EPS = {(0, 1, 2): 1, (1, 2, 0): 1, (2, 0, 1): 1, (1, 0, 2): -1, (2, 1, 0): -1, (0, 2, 1): -1}


def q_gens(p: int, j_hi=None):
    top = p - 3 if j_hi is None else min(j_hi, p - 3)
    return C.gn_sparse(top, lambda j: C.w_quantum(j, p))


def phi_diag(basis, p):
    return np.array([C.phi_q(j, p) for (j, _m) in basis])


def rel(res, ref) -> float:
    r = abs(res)
    num = float(r.max()) if r.nnz else 0.0
    den = float(abs(ref).max())
    return num / max(den, 1e-300)


def validity_single(p: int) -> dict:
    import scipy.sparse as sps
    basis, _idx, g = q_gens(p)
    lx, ly, lz, kx, ky, kz = g
    ks = (-kx, -ky, kz)
    ls = (lx, ly, lz)
    phi = sps.diags(phi_diag(basis, p))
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
    lxkx = rel(lx @ kx - kx @ lx, kx)
    # structure function (w_{j+1} - w_j)/(2j+1) = [2j+1]_q/(2j+1) (Chebyshev identity)
    cheb = max(abs((C.w_quantum(j + 1, p) - C.w_quantum(j, p)) / (2 * j + 1) - C.phi_q(j, p))
               for j in range(2, p - 2))
    return {"p": p, "dim": len(basis), "vector_relation_rel": vec_res, "closure_rel": clo_res,
            "hermiticity_rel": herm, "lx_kx_rel": lxkx, "chebyshev_structure_abs": cheb,
            "w_p_minus_2": abs(C.w_quantum(p - 2, p)), "min_w_interior": min(C.w_quantum(j, p) for j in range(3, p - 2))}


def validity_two(p: int) -> dict:
    import scipy.sparse as sps
    basis, _idx, g = q_gens(p)
    tot = C.two_sparse(g)
    d = len(basis)
    eye = sps.identity(d, format="csr")
    phi = sps.diags(phi_diag(basis, p))
    lz1 = sps.kron(g[2] @ phi, eye, format="csr")
    lz2 = sps.kron(eye, g[2] @ phi, format="csr")
    res = tot[3] @ tot[4] - tot[4] @ tot[3] + 1j * (lz1 + lz2)
    return {"p": p, "dim": d * d, "coproduct_closure_rel": rel(res, tot[2])}


def analytic_probe(p: int):
    """Closed forms 2(1 - [5]/5) + 3(1 - [7]/7) and 2(1 - [5]/5) at 40 digits, returned as floats."""
    with mp.workdps(40):
        def qn(n):
            return mp.sin(n * mp.pi / p) / mp.sin(mp.pi / p)
        probe = 2 * (1 - qn(5) / 5) + 3 * (1 - qn(7) / 7)
        ir = 2 * (1 - qn(5) / 5)
        return float(probe), float(ir)


def probe_patch(p: int) -> dict:
    basis, _idx, g = q_gens(p, 6)
    _b0, _i0, gc = C.gn_sparse(min(6, p - 3))
    tot = C.two_sparse(g)
    totc = C.two_sparse(gc)
    labels = C.pair_labels(basis, basis)
    pos = {lab: i for i, lab in enumerate(labels)}
    out = {"probe_op": 0.0, "probe_diag": 0.0, "delta": 0.0, "delta_l": 0.0}
    for pr in PROBES:
        v = np.zeros(len(labels), dtype=complex)
        v[pos[pr]] = 1.0
        dv = tot[3] @ (tot[4] @ v) - tot[4] @ (tot[3] @ v) + 1j * (tot[2] @ v)
        out["probe_op"] = max(out["probe_op"], float(np.linalg.norm(dv)))
        out["probe_diag"] = max(out["probe_diag"], float(abs(np.vdot(v, dv))))
        for a in (3, 4):
            out["delta"] = max(out["delta"], float(np.linalg.norm(tot[a] @ v - totc[a] @ v)))
        out["delta_l"] = max(out["delta_l"], float(abs(np.vdot(v, tot[2] @ v).real - (pr[1] + pr[3]))))
    # IR graviton: particle-1 defect restricted to shell j1 = 2
    lz, kx, ky = g[2], g[3], g[4]
    d1 = (kx @ ky - ky @ kx + 1j * lz).toarray()
    shell2 = [i for i, (j, _m) in enumerate(basis) if j == 2]
    out["ir_leak"] = C.opnorm(d1[:, shell2])
    return out


def bw_single(p: int) -> dict:
    _basis, _idx, g = q_gens(p)
    x, l = g[3], g[2]
    y = -1j * (l @ x - x @ l)
    return C.bw_statistics([(x, y, l)])


def bw_two(p: int) -> dict:
    _basis, _idx, g = q_gens(p)
    tot = C.two_sparse(g)
    x, l = tot[3], tot[2]
    y = -1j * (l @ x - x @ l)
    return C.bw_statistics([(x, y, l)])


def signaling_2b(p: int = 9) -> float:
    basis, _idx, g = q_gens(p)
    tot = C.two_sparse(g)
    labels = C.pair_labels(basis, basis)
    pos = {lab: i for i, lab in enumerate(labels)}
    psi = np.zeros(len(labels), dtype=complex)
    chi = np.zeros(len(labels), dtype=complex)
    psi[pos[PROBES[0]]] = 1.0
    chi[pos[CHI]] = 1.0
    return max(C.signaling_fixed(tot[3], tot[4], psi, chi, pp) for pp in ("1/4", "1/2", "3/4"))


def hopf_su11(p: int, kappa2: int) -> dict:
    """Finite unitary lowest-weight module of U_q(su(1,1)): weights kappa..p - kappa (kappa = kappa2/2)."""
    kappa = kappa2 / 2.0
    n_top = p - kappa2
    ns = np.arange(n_top + 1)
    j0 = kappa + ns
    jp_sq = np.array([C.qnum(n + 1, p) * C.qnum(kappa2 + n, p) for n in ns])  # |J_+|^2 on |n> -> |n+1>
    jp_sq[-1] = 0.0 if abs(jp_sq[-1]) < 1e-9 else jp_sq[-1]
    if np.any(jp_sq[:-1] <= 0):
        raise AssertionError("module not unitary")
    jm_sq = np.concatenate([[0.0], jp_sq[:-1]])
    comm = jm_sq - jp_sq  # [J_+, J_-] on |n> = |J_-|n>|^2... (J_+ J_- - J_- J_+)|n>
    target = -np.array([C.qnum(2 * v, p) for v in j0])
    res = float(np.max(np.abs(comm - target)) / max(1.0, float(np.max(np.abs(target)))))
    # boost defect in this channel: K_x = (J_+ + J_-)/2, K_y = (J_+ - J_-)/(2i): [K_x, K_y] + i J_0
    defect = np.abs(j0 - np.array([C.qnum(2 * v, p) for v in j0]) / 2.0)
    return {"p": p, "kappa": kappa, "dim": int(n_top + 1), "relation_rel": res,
            "top_closes": bool(abs(C.qnum(p, p)) < 1e-12),
            "defect_lowest_weight": float(defect[0]), "defect_max": float(defect.max())}


def main() -> dict:
    out: dict = {"stage": "s2_inv2b"}
    val_p = sorted(set(LADDER["2B_single_graviton_p"] + [C.level_of_area(a) + 2 for a in AREAS[:2]]))
    out["validity_single"] = [validity_single(p) for p in val_p]
    out["validity_two"] = [validity_two(p) for p in LADDER["2B_two_graviton_p"]]
    rows = []
    for area in AREAS:
        k = C.level_of_area(area)
        p = k + 2
        pr = probe_patch(p)
        an_probe, an_ir = analytic_probe(p)
        rows.append({"area": area, "k": k, "p": p, **pr,
                     "probe_analytic": float(an_probe), "ir_analytic": float(an_ir),
                     "probe_minus_analytic": abs(pr["probe_op"] - float(an_probe)),
                     "ir_minus_analytic": abs(pr["ir_leak"] - float(an_ir)),
                     "scaling_ratio_probe": float(an_probe * p * p / (32 * math.pi ** 2)),
                     "scaling_ratio_ir": float(an_ir * p * p / (8 * math.pi ** 2)),
                     "bulk_log_dim": 2.0 * math.log(k * k - 4)})
    out["rows"] = rows
    single = [dict(bw_single(p), p=p) for p in LADDER["2B_single_graviton_p"]]
    two = [dict(bw_two(p), p=p) for p in LADDER["2B_two_graviton_p"]]
    out["bw_single"] = single
    out["bw_two"] = two
    out["signaling_max"] = signaling_2b(9)
    out["hopf_su11"] = [hopf_su11(p, k2) for p in (8, 16, 34) for k2 in (2, 3, 4)]
    validity = 0.0
    for r in out["validity_single"]:
        validity = max(validity, r["vector_relation_rel"], r["closure_rel"], r["hermiticity_rel"], r["lx_kx_rel"],
                       r["chebyshev_structure_abs"])
    for r in out["validity_two"]:
        validity = max(validity, r["coproduct_closure_rel"])
    top = rows[-1]
    w34 = (top["probe_diag"] + 9 * top["delta"] + 2 * top["delta"] ** 2 + top["delta_l"] - 50.0 / 7.0)
    bw_rungs = two + single
    gate = {
        "probe_op_by_rung": [r["probe_op"] for r in rows],
        "probe_diag_by_rung": [r["probe_diag"] for r in rows],
        "ir_leak_by_rung": [r["ir_leak"] for r in rows],
        "eps_desc_top": 0.0,
        "delta_top": top["delta"],
        "w34b_slack_top": w34,
        "k_bw_by_numeric_rung": [r["k_bw"] for r in bw_rungs],
        "l_rms_bw_by_numeric_rung": [r["l_rms"] for r in bw_rungs],
        "ir_floor_l_rms_by_numeric_rung": [r["l_rms"] for r in single],
        "kms_residual_max": max(r["kms_residual"] for r in bw_rungs),
        "stationarity_residual_max": max(r["stationarity"] for r in bw_rungs),
        "signaling_max": out["signaling_max"],
        "theorem_a_identity_residual_max": max(r["identity_residual_rel"] for r in bw_rungs),
        "scalar_stress_modular_residual_max": None,
        "k_probe_stationary_by_rung": None,
        "k_probe_stationary_mirror_by_rung": None,
    }
    out["eps_desc_note"] = "q-GN keeps the classical shell labels, so every descendant carries its true cost"
    out["gate_fields"] = gate
    out["construction_validity_max_rel"] = validity
    out["numeric_rung_order"] = ("two-graviton p " + str(LADDER["2B_two_graviton_p"])
                                 + " then single-graviton p " + str(LADDER["2B_single_graviton_p"]))
    C.write_json(C.RESULTS / "s2_inv2b.json", out)
    C.record_decision("S2", "2B probe and IR evaluated on the local patch j <= 6 of the q-GN module",
                      "the defect on the probe and on |2,m1> only involves shells within one boost step; the closed "
                      "forms 2(1 - [5]/5) + 3(1 - [7]/7) and 2(1 - [5]/5) are checked at 40 digits",
                      f"probe top={gate['probe_op_by_rung'][-1]:.6e}; ir top={gate['ir_leak_by_rung'][-1]:.6e}")
    C.record_decision("S2", "2B closure checks use the standard vector components and the exact top shell p - 3",
                      "w_(p-2) = [p - 4][p] = 0 truncates the module, so the deformed closure is exact on the "
                      "finite space; the U_q(su(1,1)) lowest-weight modules are a non-gating diagnostic",
                      f"construction_validity_max_rel={out['construction_validity_max_rel']:.3e}")
    return out


if __name__ == "__main__":
    res = main()
    g = res["gate_fields"]
    for key in ("probe_op_by_rung", "probe_diag_by_rung", "ir_leak_by_rung", "k_bw_by_numeric_rung",
                "l_rms_bw_by_numeric_rung"):
        print(key, ["%.6e" % v for v in g[key]])
    for key in ("delta_top", "w34b_slack_top", "kms_residual_max", "stationarity_residual_max", "signaling_max",
                "theorem_a_identity_residual_max"):
        print(key, g[key])
    print("validity", res["construction_validity_max_rel"])
    print("analytic diffs", max(r["probe_minus_analytic"] for r in res["rows"]),
          max(r["ir_minus_analytic"] for r in res["rows"]))
    print("scaling", [(round(r["scaling_ratio_probe"], 6), round(r["scaling_ratio_ir"], 6)) for r in res["rows"]])
    print("hopf", res["hopf_su11"])
