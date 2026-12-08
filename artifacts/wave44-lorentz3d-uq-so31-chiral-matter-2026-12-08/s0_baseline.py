"""Stage 0: inherited baselines and construction validity.

* W43-FUSION-B reproduction: the 3D-A two-graviton defect at total A-weight 4, |4 - [8]_q/2| at
  q = exp(i pi/p), in 40 digits at all ten areas, against the committed W43 IR series.
* W42-INV2 2B closed forms P_2B = 2(1 - [5]/5) + 3(1 - [7]/7) (probe |2,+-2;3,+-3>) and
  E_2B = 2(1 - [5]/5) (IR leak on the j = 2 shell), recomputed from this lane's q-GN generators in the
  standard vector convention on the local patch j <= 6, against 40-digit closed forms; the committed
  W42-INV2 values are a cross-check.
* Construction validity: the 15 defining relations of U_q(sl2) (x) U_q(sl2) on the single-particle
  modules f, fbar, g, v for 3D-A, 3D-B and 3D-B1 at all ten areas; the q-GN comparison modules
  (Hermiticity, exact [L, L] and [L, K] relations, deformed closure [K_a, K_b] = -i eps L_c Phi_p(J),
  vanishing coupling beyond the top shell) on the Theorem A ladders.
Writes results/s0_baseline.json.
"""
from __future__ import annotations

import common as C  # noqa: E402
import mpmath as mp
import numpy as np

AREAS = C.AREAS
PROBES = ((4, 4, 6, 6), (4, -4, 6, -6))       # doubled labels (2 j1, 2 m1, 2 j2, 2 m2)


@mp.workdps(40)
def inv2_closed_forms(p: int):
    def qn(n):
        return mp.sin(n * mp.pi / p) / mp.sin(mp.pi / p)
    return 2 * (1 - qn(5) / 5) + 3 * (1 - qn(7) / 7), 2 * (1 - qn(5) / 5)


def inv2_patch(p: int) -> dict:
    basis, g = C.qgn_generators(4, 12, p, rephase=False)
    tot = C.primitive_two(g, g)
    n = len(basis)
    pos = {(a, b, c, d): i * n + j for i, (a, b) in enumerate(basis) for j, (c, d) in enumerate(basis)}
    probe = 0.0
    for pr in PROBES:
        v = np.zeros(n * n, dtype=complex)
        v[pos[pr]] = 1.0
        dv = tot[3] @ (tot[4] @ v) - tot[4] @ (tot[3] @ v) + 1j * (tot[2] @ v)
        probe = max(probe, float(np.linalg.norm(dv)))
    d1 = g[3] @ g[4] - g[4] @ g[3] + 1j * g[2]
    shell2 = [i for i, (j2, _m2) in enumerate(basis) if j2 == 4]
    return {"probe": probe, "ir": C.opnorm(d1[:, shell2])}


def rel(res, ref) -> float:
    return float(np.max(np.abs(res))) / max(float(np.max(np.abs(ref))), 1.0)


def hopf_module_validity(m: dict, p: int, kind: str) -> float:
    """Max relative residual of the 15 defining relations on a module."""
    worst = 0.0
    for sec in ("A", "B"):
        z, e, f = m[sec + "z"], m["E" + sec], m["F" + sec]
        target = np.diag([C.qnum(2.0 * w, p, kind) for w in np.diag(z).real])
        worst = max(worst, rel(z @ e - e @ z - e, e), rel(z @ f - f @ z + f, f), rel(e @ f - f @ e - target, target))
    for xa in ("EA", "FA", "Az"):
        for xb in ("EB", "FB", "Bz"):
            worst = max(worst, rel(m[xa] @ m[xb] - m[xb] @ m[xa], m[xa]))
    return worst


def qgn_validity(k02: int, p: int) -> dict:
    basis, g = C.qgn_single(k02, p)
    lops, kops = g[:3], g[3:]
    phi = np.diag([C.phi_q(j2 / 2.0, p) for (j2, _m2) in basis])
    vec_res = clo_res = 0.0
    for a in range(3):
        for b in range(3):
            tk = np.zeros_like(lops[0])
            tl = np.zeros_like(lops[0])
            tll = np.zeros_like(lops[0])
            for (i, j, c), s in C.EPS.items():
                if i == a and j == b:
                    tk = tk + 1j * s * kops[c]
                    tll = tll + 1j * s * lops[c]
                    tl = tl - 1j * s * (lops[c] @ phi)
            vec_res = max(vec_res, rel(lops[a] @ kops[b] - kops[b] @ lops[a] - tk, kops[0]),
                          rel(lops[a] @ lops[b] - lops[b] @ lops[a] - tll, lops[0]))
            clo_res = max(clo_res, rel(kops[a] @ kops[b] - kops[b] @ kops[a] - tl, lops[0]))
    herm = max(rel(op - op.conj().T, op) for op in g)
    j2_top = 2 * p - 2 - k02
    beyond = abs(C.qnum((j2_top + 2 - k02) / 2.0, p, "A") * C.qnum((j2_top + 2 + k02) / 2.0, p, "A"))
    return {"k0": k02 / 2.0, "p": p, "dim": len(basis), "vector_relation_rel": vec_res, "closure_rel": clo_res,
            "hermiticity_rel": herm, "coupling_beyond_top_abs": beyond}


def main() -> dict:
    out: dict = {"stage": "s0_baseline"}
    w43 = C.read_json(C.W43_DIR / "results" / "summary.json")["b1"]["hopf"]["ir_defect_by_rung"]
    w43_rows = []
    for area, ref in zip(AREAS, w43):
        p = C.p_primary(area)
        mine = abs(C.delta_mp(4, p, "A"))
        w43_rows.append({"area": area, "p": p, "delta_A_4": float(mine), "w43_committed": ref,
                         "rel_diff": abs(float(mine) - ref) / ref})
    out["w43_reproduction"] = w43_rows
    out["w43_ir_reproduction_max_rel"] = max(r["rel_diff"] for r in w43_rows)

    prior = C.read_json(C.INV2_DIR / "results" / "s2_inv2b.json")
    prior_rows = {r["area"]: r for r in prior["rows"]}
    rows = []
    for area in AREAS:
        p = C.p_primary(area)
        num = inv2_patch(p)
        cf_probe, cf_ir = inv2_closed_forms(p)
        pr = prior_rows[area]
        rows.append({"area": area, "p": p, "probe_numeric": num["probe"], "ir_numeric": num["ir"],
                     "probe_closed_form": float(cf_probe), "ir_closed_form": float(cf_ir),
                     "probe_abs_err": abs(num["probe"] - float(cf_probe)), "ir_abs_err": abs(num["ir"] - float(cf_ir)),
                     "inv2_committed_probe_abs_diff": abs(pr["probe_op"] - num["probe"]),
                     "inv2_committed_ir_abs_diff": abs(pr["ir_leak"] - num["ir"])})
    out["inv2_rows"] = rows
    out["inv2_qgn_closed_form_max_abs"] = max(max(r["probe_abs_err"], r["ir_abs_err"]) for r in rows)
    out["inv2_committed_max_abs_diff"] = max(max(r["inv2_committed_probe_abs_diff"], r["inv2_committed_ir_abs_diff"])
                                             for r in rows)

    hopf_rows = []
    for kind in C.KINDS:
        for area in AREAS:
            p = C.p_primary(area)
            worst = max(hopf_module_validity(C.particle(n, p, kind), p, kind) for n in ("f", "fbar", "g", "v"))
            hopf_rows.append({"kind": kind, "area": area, "p": p, "relations_rel": worst})
    out["hopf_single_validity"] = hopf_rows
    qgn = [qgn_validity(k02, p) for k02 in (4, 1) for p in C.LADDER["theorem_a_qgn_single_p"]]
    qgn += [qgn_validity(k02, p) for k02 in (4, 1) for p in C.LADDER["theorem_a_qgn_two_p"]]
    out["qgn_modules"] = qgn
    validity = max(r["relations_rel"] for r in hopf_rows)
    for r in qgn:
        validity = max(validity, r["vector_relation_rel"], r["closure_rel"], r["hermiticity_rel"],
                       r["coupling_beyond_top_abs"])
    out["construction_validity_max_rel"] = validity
    out["gate_fields"] = {"w43_ir_reproduction_max_rel": out["w43_ir_reproduction_max_rel"],
                          "inv2_qgn_closed_form_max_abs": out["inv2_qgn_closed_form_max_abs"],
                          "construction_validity_max_rel": validity}
    C.write_json(C.RESULTS / "s0_baseline.json", out)
    C.record_decision("S0", "W43-FUSION-B IR series reproduced as the 3D-A two-graviton defect at total A-weight 4",
                      "on (2,0) (x) (2,0) the deformed commutators reduce to delta(A_z) on the total weight, so the "
                      "W43 so(2,1) defect |M - [2M]_q/2| at M = 4 is the 3D-A worst case on g (x) g",
                      f"max rel diff vs committed W43 series={out['w43_ir_reproduction_max_rel']:.2e}")
    C.record_decision("S0", "W42-INV2 2B closed forms recomputed from this lane's q-GN generators",
                      "the probe and IR defects only involve [K_x, K_y] + i L_z, which is invariant under the "
                      "convention change of (K_x, K_y); the patch j <= 6 is exact for them",
                      f"max abs err vs 40-digit closed forms={out['inv2_qgn_closed_form_max_abs']:.2e}; "
                      f"vs committed W42-INV2={out['inv2_committed_max_abs_diff']:.2e}")
    C.record_decision("S0", "construction validity of the Hopf and q-GN modules",
                      "the 15 defining relations of U_q(sl2) (x) U_q(sl2) on f, fbar, g, v for A, B, B1 at all areas; "
                      "q-GN Hermiticity, exact vector relations and the Phi_p(J)-deformed boost closure",
                      f"max rel residual={validity:.2e}")
    return out


if __name__ == "__main__":
    res = main()
    print("gate", res["gate_fields"])
    print("w43", [(r["area"], r["rel_diff"]) for r in res["w43_reproduction"]][:3])
    print("inv2 committed diff", res["inv2_committed_max_abs_diff"])
    print("qgn", [(r["k0"], r["p"], r["dim"], f"{r['vector_relation_rel']:.1e}", f"{r['closure_rel']:.1e}")
                  for r in res["qgn_modules"]])
