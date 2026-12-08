"""Stage 4: Theorem A in all three boost directions on unitary principal-series states.

For each design, boost direction a and transverse b != a: X = K_a, Y = -i [L_b, K_a], D = [K_a, Y] + i L_b.
Single particle (f, g at the physical cutoff, every rung): Bisognano-Wichmann state rho_a = exp(-2 pi K_a)/Z
and the tracial state; two particles (g (x) g, g (x) f at min(N, 3) shells, Drinfeld-Jimbo images for A,
primitive for B): Bisognano-Wichmann states. Records the identity residual
|Tr(rho L D) - i(Tr rho Y^2 + Tr rho L^2)| / (Tr rho Y^2 + Tr rho L^2), ||D||_rho >= ||L_b||_rho, stationarity,
the KMS residual, the transverse floor Tr rho (L^2 - L_a^2) >= |m|, the direction spread and the top-shell
weight of D. Writes results/s4_theorem_a.json.
"""
from __future__ import annotations

import sys
from pathlib import Path

sys.dont_write_bytecode = True
sys.path.insert(0, str(Path(__file__).resolve().parent))

import common as C  # noqa: E402  (pins BLAS threads before NumPy loads)
import numpy as np  # noqa: E402

AXES = ("x", "y", "z")
PAIRS_AB = [(a, b) for a in range(3) for b in range(3) if a != b]


def instance_stats(lops, kops, a: int, b: int, state: str, top, eig=None) -> dict:
    x = kops[a]
    l = lops[b]
    y = -1j * (l @ x - x @ l)
    st = C.theorem_a_stats(x, y, l, state, top=top, eig=eig)
    st["direction"] = AXES[a] + AXES[b]
    return st


def transverse(lops, a: int, eig) -> float:
    vals, vecs = eig
    logw = -C.BETA * vals
    w = np.exp(logw - C.logsumexp(logw))
    l2 = sum(l @ l for l in lops) - lops[a] @ lops[a]
    return float(np.real(np.sum(w * np.einsum("ik,ik->k", vecs.conj(), l2 @ vecs))))


def single_block(design: str) -> dict:
    rows = []
    for area in C.AREAS:
        nsh, p = C.shells(area), C.p_of(area)
        for name in ("f", "g"):
            part = C.particle(name, nsh, p, design)
            lops, kops = part["L"], part["K"]
            top = C.top_mask(part["cl"])
            m = abs(part["cl"]["k0"])
            for state in ("bw", "trace"):
                spread_vals = []
                for a, b in PAIRS_AB:
                    eig = C.eigh_hermitian(kops[a]) if state == "bw" else None
                    st = instance_stats(lops, kops, a, b, state, top, eig)
                    st.update({"area": area, "particle": name, "state": state})
                    if state == "bw" and b == (a + 1) % 3:
                        st["transverse_sq"] = transverse(lops, a, eig)
                        st["transverse_floor"] = m
                    spread_vals.append(st["d_norm"])
                    rows.append(st)
                mean = sum(spread_vals) / len(spread_vals)
                for st in rows[-len(PAIRS_AB):]:
                    st["direction_spread"] = (max(spread_vals) - min(spread_vals)) / mean
        print(f"  {design} single A={area}: done", flush=True)
    return {"rows": rows}


def two_block(design: str) -> dict:
    rows = []
    for area in C.AREAS:
        nsh, p = C.n_ta2(area), C.p_of(area)
        parts = {n: C.particle(n, nsh, p, design) for n in ("f", "g")}
        for n1, n2 in (("g", "g"), ("g", "f")):
            p1, p2 = parts[n1], parts[n2]
            lk, kk = C.two_generators(p1, p2)
            lops = [x.dense() for x in lk]
            kops = [x.dense() for x in kk]
            t1, t2 = C.top_mask(p1["cl"]), C.top_mask(p2["cl"])
            top = (t1[:, None] | t2[None, :]).reshape(-1)
            spread_vals = []
            for a, b in PAIRS_AB:
                st = instance_stats(lops, kops, a, b, "bw", top, C.eigh_hermitian(kops[a]))
                st.update({"area": area, "particle": n1 + n2, "state": "bw"})
                spread_vals.append(st["d_norm"])
                rows.append(st)
            mean = sum(spread_vals) / len(spread_vals)
            for st in rows[-len(PAIRS_AB):]:
                st["direction_spread"] = (max(spread_vals) - min(spread_vals)) / mean
        print(f"  {design} two A={area}: done", flush=True)
    return {"rows": rows}


def design_block(design: str) -> dict:
    single = single_block(design)
    two = two_block(design)
    rows = single["rows"] + two["rows"]
    floors = [r for r in single["rows"] if "transverse_sq" in r]
    gated = {
        "identity_residual_max": max(r["identity_residual_rel"] for r in rows),
        "d_norm_by_instance": [r["d_norm"] for r in rows],
        "l_norm_by_instance": [r["l_norm"] for r in rows],
        "transverse_sq_by_single_entry": [r["transverse_sq"] for r in floors],
        "transverse_floor_by_single_entry": [r["transverse_floor"] for r in floors],
        "stationarity_max": max(r["stationarity"] for r in rows),
        "kms_residual_max": max(r["kms_residual"] for r in rows),
        "direction_spread_max": max(r["direction_spread"] for r in rows),
    }
    ratio = min(r["d_norm"] / r["l_norm"] for r in rows)
    top_w = [r["top_shell_weight"] for r in rows if r["state"] == "bw"]
    return {"gated": gated, "instances": len(rows), "min_d_over_l": ratio,
            "transverse_margin_min": min(r["transverse_sq"] - r["transverse_floor"] for r in floors),
            "top_shell_weight_min_bw": min(top_w), "top_shell_weight_max_bw": max(top_w),
            "single_rows": single["rows"], "two_rows": two["rows"]}


def main() -> dict:
    out = {"stage": "s4_theorem_a", "designs": {}}
    for design in C.GATED:
        print(f"design {design}", flush=True)
        out["designs"][design] = design_block(design)
    a, b = out["designs"]["A"], out["designs"]["B"]
    C.record_decision("S4", "Theorem A holds in all three boost directions on both designs",
                      "Tr(rho L D) = i (Tr rho Y^2 + Tr rho L^2) for every state commuting with K_a, so "
                      "||D||_rho >= ||L_b||_rho by Cauchy-Schwarz; for B, D = [K_a, Y] + i L_b lives on the UV edge, "
                      "so the Bisognano-Wichmann states must weight the top shell",
                      f"A: {a['instances']} instances, identity max {C.fmt(a['gated']['identity_residual_max'])}, "
                      f"min ||D||/||L|| {a['min_d_over_l']:.4f}, transverse margin min {a['transverse_margin_min']:.4f}; "
                      f"B: {b['instances']} instances, identity max {C.fmt(b['gated']['identity_residual_max'])}, "
                      f"direction spread {C.fmt(b['gated']['direction_spread_max'])}, BW top-shell weight of D "
                      f"{b['top_shell_weight_min_bw']:.6f} .. {b['top_shell_weight_max_bw']:.6f}")
    C.write_json(C.RESULTS / "s4_theorem_a.json", out)
    return out


if __name__ == "__main__":
    main()
