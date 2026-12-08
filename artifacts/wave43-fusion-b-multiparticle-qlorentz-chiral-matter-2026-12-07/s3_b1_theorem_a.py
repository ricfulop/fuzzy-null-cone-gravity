"""Stage 3 (Test B1, Theorem A): Bisognano-Wichmann states rho = exp(-2 pi X)/Z on multi-particle sectors.

Rungs (design_gate.json scales.numeric_ladders):
  H  physical (truncated) sectors of the Hopf product, each a direct sum of unitary modules D_M:
     two gravitons (lowest weights 2 + 2), graviton + Weyl fermion (2 + 1/2), and the single graviton
     D^+_2 and single fermion D^+_(1/2), at p in theorem_a_hopf_p; X = K_x, L = J0, Y = -i[L, X];
  U  full products D^+_2 (x) D^+_2 and D^+_2 (x) D^+_(1/2) with the primitive coproduct, p in
     theorem_a_unbraided_p;
  G  two-particle W42-INV2 q-GN products (graviton x graviton, graviton x fermion), p in theorem_a_qgn_p.
For every rung: ||D||_rho, ||L||_rho, the Theorem A identity residual, stationarity, the KMS residual and,
for H, the helicity floor kappa_tot (L >= kappa_tot on lowest-weight sectors). Empty sectors (the
two-graviton physical sector at p <= 8) are recorded and skipped. Writes results/s3_b1_theorem_a.json.
"""
from __future__ import annotations

import common as C  # noqa: E402
import numpy as np
import scipy.sparse as sps

LADDER = C.LADDER
G2, F2 = 4, 1


def module_block(two_m: int, p: int):
    """Standard unitary D^+_M (2M = two_m) as a sparse (X, Y, L) triple."""
    j0, jp, jm = C.dj_module(two_m, p, 1)
    x, y, l = C.boosts(j0, jp, jm)
    return sps.csr_matrix(x), sps.csr_matrix(y), sps.csr_matrix(l)


def physical_blocks(kappa2_tot: int, p: int) -> list:
    return [module_block(two_m, p) for two_m in range(kappa2_tot, p, 2)]


def unbraided_block(k1: int, k2: int, p: int):
    m1, m2 = C.dj_module(k1, p, 1), C.dj_module(k2, p, 1)
    j0, jp, jm = C.coproduct(m1, m2, p, "prim")
    x, _y, l = C.boosts(j0, jp, jm)
    y = -1j * (l @ x - x @ l)
    return sps.csr_matrix(x), sps.csr_matrix(y), sps.csr_matrix(l)


def shell_phase(basis, k02: int):
    """Exact unitary diag(i^s), s = (2j - 2k0)/2 the shell index: makes the q-GN K_x exactly real."""
    powers = (1.0 + 0.0j, 1.0j, -1.0 + 0.0j, -1.0j)
    return sps.diags([powers[((j2 - k02) // 2) % 4] for (j2, _m2) in basis]).tocsr()


def qgn_block(k1: int, k2: int, p: int):
    b1, _i1, g1 = C.qgn_generators(k1, 2 * p - 2 - k1, p)
    b2, _i2, g2 = C.qgn_generators(k2, 2 * p - 2 - k2, p)
    u = sps.kron(shell_phase(b1, k1), shell_phase(b2, k2), format="csr")
    tot = [(u.conj().T @ g @ u).tocsr() for g in C.two_sparse(g1, g2)]
    x, l = tot[3], tot[2]
    if np.any(x.data.imag):
        raise AssertionError("rephased q-GN K_x is not exactly real")
    y = (-1j * (l @ x - x @ l)).tocsr()
    return x, y, l


def rung(model: str, sector: str, p: int, blocks: list, floor: float, kappa_tot: float) -> dict:
    st = C.bw_statistics(blocks)
    return {"model": model, "sector": sector, "p": p, "floor": floor, "kappa_tot": kappa_tot, "blocks": len(blocks),
            **st, "l_minus_kappa_tot": st["l_rms"] - kappa_tot, "k_minus_l": st["k_bw"] - st["l_rms"]}


def main() -> dict:
    out: dict = {"stage": "s3_b1_theorem_a"}
    rungs = []
    empty = []
    for p in LADDER["theorem_a_hopf_p"]:
        for sector, kt2, blocks in (("two_graviton_physical", G2 + G2, physical_blocks(G2 + G2, p)),
                                    ("graviton_fermion_physical", G2 + F2, physical_blocks(G2 + F2, p)),
                                    ("single_graviton", G2, [module_block(G2, p)]),
                                    ("single_fermion", F2, [module_block(F2, p)])):
            if not blocks:
                empty.append({"model": "H", "sector": sector, "p": p})
                continue
            rungs.append(rung("H", sector, p, blocks, kt2 / 2.0, kt2 / 2.0))
    for p in LADDER["theorem_a_unbraided_p"]:
        rungs.append(rung("U", "two_graviton_full", p, [unbraided_block(G2, G2, p)], 0.0, 4.0))
        rungs.append(rung("U", "graviton_fermion_full", p, [unbraided_block(G2, F2, p)], 0.0, 2.5))
    for p in LADDER["theorem_a_qgn_p"]:
        rungs.append(rung("G", "two_graviton_qgn", p, [qgn_block(G2, G2, p)], 0.0, 0.0))
        rungs.append(rung("G", "graviton_fermion_qgn", p, [qgn_block(G2, F2, p)], 0.0, 0.0))
    out["rungs"] = rungs
    out["empty_sectors"] = empty
    out["gate_fields"] = {
        "identity_residual_max": max(r["identity_residual_rel"] for r in rungs),
        "k_bw_by_rung": [r["k_bw"] for r in rungs],
        "l_rms_by_rung": [r["l_rms"] for r in rungs],
        "floor_by_rung": [r["floor"] for r in rungs],
        "stationarity_max": max(r["stationarity"] for r in rungs),
        "kms_residual_max": max(r["kms_residual"] for r in rungs),
    }
    h = [r for r in rungs if r["model"] == "H"]
    u = [r for r in rungs if r["model"] == "U"]
    out["diagnostics"] = {
        "H_min_l_minus_floor": min(r["l_rms"] - r["floor"] for r in h),
        "U_min_l_minus_kappa_tot": min(r["l_minus_kappa_tot"] for r in u),
        "min_k_minus_l": min(r["k_minus_l"] for r in rungs),
        "rung_order": [f"{r['model']}:{r['sector']}:p={r['p']}" for r in rungs],
    }
    C.write_json(C.RESULTS / "s3_b1_theorem_a.json", out)
    C.record_decision("S3", "H Theorem A rungs use the physical sector as a direct sum of standard unitary modules D_M",
                      "the truncated sector carries the invariant positive form in which Delta(J+-) act on each "
                      "lowest-weight chain by the Shapovalov recursion checked in stage S1; the untruncated product has "
                      "no positive invariant form (full-Hopf certificate), so no KMS state exists on it",
                      f"rungs={len(rungs)}; empty sectors={len(empty)}; identity max="
                      f"{out['gate_fields']['identity_residual_max']:.2e}")
    C.record_decision("S3", "helicity floors are declared for H rungs only; U and G rungs carry floor 0",
                      "design_gate.json defines kappa_tot for H; L_z of the q-GN model takes the value 0, and the U "
                      "bound ||L||_rho >= kappa_tot is reported as a diagnostic",
                      f"H min (l_rms - floor)={out['diagnostics']['H_min_l_minus_floor']:.4f}; U min (l_rms - "
                      f"kappa_tot)={out['diagnostics']['U_min_l_minus_kappa_tot']:.4f}")
    return out


if __name__ == "__main__":
    res = main()
    for r in res["rungs"]:
        print(r["model"], r["sector"], r["p"], "dim", r["dim"], "k_bw %.4f l %.4f floor %.2f" % (r["k_bw"], r["l_rms"], r["floor"]),
              "id %.1e stat %.1e kms %.1e" % (r["identity_residual_rel"], r["stationarity"], r["kms_residual"]))
    print(res["gate_fields"]["identity_residual_max"], res["gate_fields"]["stationarity_max"], res["gate_fields"]["kms_residual_max"])
    print(res["diagnostics"]["H_min_l_minus_floor"], res["diagnostics"]["U_min_l_minus_kappa_tot"], res["diagnostics"]["min_k_minus_l"])
    print(res["empty_sectors"])
