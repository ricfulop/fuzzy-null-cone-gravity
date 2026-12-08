"""Stage 4: Theorem A in 3+1D across the three boost directions.

Hermitian comparison model (W42-INV2 2B q-Gel'fand-Naimark modules at q = exp(i pi/p), standard vector
convention): single graviton (k0 = 2) and single Weyl fermion (k0 = 1/2) at p in theorem_a_qgn_single_p,
two-particle graviton (x) graviton and graviton (x) fermion (primitive coproduct) at p in
theorem_a_qgn_two_p. For every boost direction a and transverse rotation b != a (c the third index):
X = K_a, Y = eps_bac K_c (so [L_b, K_a] = i Y exactly), L = L_b, D = [X, Y] + i L. States: the
Bisognano-Wichmann state exp(-2 pi K_a)/Z (boost-stationary, KMS at beta = 2 pi) and, for single
particles, the tracial state 1/d. Recorded: ||D||_rho, ||L||_rho, the identity
Tr(rho L D) = i (Tr rho Y^2 + Tr rho L^2), stationarity, KMS, the transverse sum Tr rho (L^2 - L_a^2)
against the floor k0, and the spread over the six (a, b) instances.
Diagnostic: the trace form of the identity on the Hopf modules of both designs, Tr(K_c^2) = -Tr(L_b^2)
for the exact pairs, which forbids a positive inner product with Hermitian K_c and L_b.
Writes results/s4_theorem_a_3d.json.
"""
from __future__ import annotations

import common as C  # noqa: E402
import numpy as np

LADDER = C.LADDER
SINGLE = {"graviton": 4, "weyl": 1}
TWO = {"graviton_graviton": (4, 4), "graviton_weyl": (4, 1)}
DIRS = "xyz"


def instances():
    for a in range(3):
        for b in range(3):
            if b != a:
                c = 3 - a - b
                yield a, b, c, C.EPS[(b, a, c)]


def run_module(gens: list, label: str, p: int, states: tuple, k0) -> dict:
    lops, kops = gens[:3], gens[3:]
    rows = []
    trans = []
    for a in range(3):
        eig = C.eigh_hermitian(kops[a])
        per_state = {s: [] for s in states}
        for (aa, b, c, sign) in instances():
            if aa != a:
                continue
            y = sign * kops[c]
            for state in states:
                st = C.theorem_a_stats(kops[a], y, lops[b], state, eig=eig if state == "bw" else None)
                row = {"module": label, "p": p, "boost": DIRS[a], "rotation": DIRS[b], "state": state,
                       "dim": st["dim"], "d_norm": st["d_norm"], "l_norm": st["l_norm"], "y_norm": st["y_norm"],
                       "identity_residual_rel": st["identity_residual_rel"], "stationarity": st["stationarity"],
                       "kms_residual": st["kms_residual"]}
                rows.append(row)
                per_state[state].append(st["l_norm"] ** 2)
        if k0 is not None:
            for state in states:
                trans.append({"module": label, "p": p, "boost": DIRS[a], "state": state,
                              "transverse_sq": sum(per_state[state]), "floor": k0})
    return {"rows": rows, "transverse": trans}


def hopf_trace_diagnostic() -> list:
    out = []
    for kind in ("A", "B"):
        for area in (C.AREAS[0], C.AREAS[-1]):
            p = C.p_primary(area)
            for name in ("f", "g", "dirac"):
                m = C.particle(name, p, kind)
                lops, kops = C.cartesian(m)
                defects = C.defect_ops(m)
                worst = 0.0
                for (a, b, c, sign) in instances():
                    nm1 = f"L{DIRS[b]},K{DIRS[a]}"
                    nm2 = (f"K{DIRS[min(a, c)]},K{DIRS[max(a, c)]}")
                    exact = (not C.pair_is_deformed(nm1)) and (not C.pair_is_deformed(nm2))
                    if not exact:
                        continue
                    lhs = complex(np.trace(kops[c] @ kops[c]))
                    rhs = -complex(np.trace(lops[b] @ lops[b]))
                    worst = max(worst, abs(lhs - rhs) / max(1.0, abs(rhs)))
                kz_tr = complex(np.trace(kops[2] @ kops[2]))
                lx_tr = complex(np.trace(lops[0] @ lops[0]))
                out.append({"kind": kind, "area": area, "p": p, "module": name, "trace_identity_rel_max": worst,
                            "tr_Kz2": kz_tr.real, "tr_Kz2_imag": kz_tr.imag, "tr_Lx2": lx_tr.real,
                            "deformed_pairs": sorted(n for n, d in defects.items() if C.opnorm(d) > 1e-14)})
    return out


def main() -> dict:
    out: dict = {"stage": "s4_theorem_a_3d"}
    rows, trans = [], []
    for name, k02 in SINGLE.items():
        for p in LADDER["theorem_a_qgn_single_p"]:
            _basis, gens = C.qgn_single(k02, p)
            res = run_module(gens, name, p, ("bw", "trace"), k02 / 2.0)
            rows += res["rows"]
            trans += res["transverse"]
    for name, (k1, k2) in TWO.items():
        for p in LADDER["theorem_a_qgn_two_p"]:
            _b1, g1 = C.qgn_single(k1, p)
            _b2, g2 = C.qgn_single(k2, p)
            res = run_module(C.primitive_two(g1, g2), name, p, ("bw",), None)
            rows += res["rows"]
    out["rows"] = rows
    out["transverse"] = trans
    groups = {}
    for r in rows:
        groups.setdefault((r["module"], r["p"], r["state"]), []).append(r["d_norm"])
    spread = max((max(v) - min(v)) / (sum(v) / len(v)) for v in groups.values())
    bw = [r for r in rows if r["state"] == "bw"]
    out["gate_fields"] = {
        "identity_residual_max": max(r["identity_residual_rel"] for r in rows),
        "d_norm_by_instance": [r["d_norm"] for r in rows],
        "l_norm_by_instance": [r["l_norm"] for r in rows],
        "transverse_sq_by_single_rung": [t["transverse_sq"] for t in trans],
        "transverse_floor_by_single_rung": [t["floor"] for t in trans],
        "stationarity_max": max(r["stationarity"] for r in bw),
        "kms_residual_max": max(r["kms_residual"] for r in bw),
        "direction_spread_max": spread,
    }
    out["summary"] = {
        "instances": len(rows), "bw_instances": len(bw),
        "min_d_minus_l": min(r["d_norm"] - r["l_norm"] for r in rows),
        "min_d_over_l": min(r["d_norm"] / r["l_norm"] for r in rows),
        "min_transverse_minus_floor": min(t["transverse_sq"] - t["floor"] for t in trans),
        "bw_d_norm_range": [min(r["d_norm"] for r in bw), max(r["d_norm"] for r in bw)],
        "single_bw_d_norm_top": {n: [r["d_norm"] for r in bw if r["module"] == n and r["p"] == max(LADDER["theorem_a_qgn_single_p"])][0]
                                 for n in SINGLE},
        "single_bw_l_norm_top": {n: [r["l_norm"] for r in bw if r["module"] == n and r["p"] == max(LADDER["theorem_a_qgn_single_p"])][0]
                                 for n in SINGLE},
        "max_dim": max(r["dim"] for r in rows),
    }
    out["hopf_trace_diagnostic"] = hopf_trace_diagnostic()
    C.write_json(C.RESULTS / "s4_theorem_a_3d.json", out)
    g = out["gate_fields"]
    s = out["summary"]
    C.record_decision("S4", "Theorem A generalized to the three boost directions on the Hermitian q-GN model",
                      "for X = K_a and transverse L_b, the exact relation [L_b, K_a] = i eps_bac K_c and [rho, K_a] = 0 give "
                      "Tr(rho L_b D) = i (Tr rho Y^2 + Tr rho L_b^2), hence ||D||_rho >= ||L_b||_rho; rotation covariance "
                      "makes the six (a, b) instances equal",
                      f"instances={s['instances']}; identity max={g['identity_residual_max']:.1e}; min ||D|| - ||L||="
                      f"{s['min_d_minus_l']:.4f}; transverse floor margin min={s['min_transverse_minus_floor']:.4f}; "
                      f"stationarity max={g['stationarity_max']:.1e}; KMS max={g['kms_residual_max']:.1e}; direction "
                      f"spread={g['direction_spread_max']:.1e}")
    return out


if __name__ == "__main__":
    res = main()
    print("gate", {k: v for k, v in res["gate_fields"].items() if not isinstance(v, list)})
    print("summary", res["summary"])
    for d in res["hopf_trace_diagnostic"]:
        print(d["kind"], d["area"], d["module"], f"{d['trace_identity_rel_max']:.1e}", d["tr_Kz2"], d["tr_Lx2"], d["deformed_pairs"])
