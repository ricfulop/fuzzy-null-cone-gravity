"""Zero-cutoff all-spin certification of the repaired coupled witnesses (C1 and M2).

Runs the vendored interval primitives (w2r_core.py), then composes every
witness over explicit cells in the common coordinate B = (2J+1) sqrt(x):

  R_low   J = 0..200, the engine's exact x-bins (identical for every channel)
  T3_C1   J >= 201, x <= 1/10, B in (0, 20]
  T3_C2   J >= 201, x <= 1/10, B in [20, b_tail]           (B^3-rescaled)
  T3_C3   J >= 201, x <= 1/10, B >= b_tail                  (B^3-rescaled)
  T2      J >= 201, x in [1/10, 1]                          (B^3-rescaled)

Each channel's native coordinate is converted into B with an Arb enclosure
(see seam_ledger()).  Outputs results/w2r_engine.json (summary) and
results/w2r_cells.json (every cell's channel bounds, reused by the finite-IR
corridor).
"""
from __future__ import annotations

import json
import os
import sys
import time
from fractions import Fraction as Q
from pathlib import Path
from typing import Any

for _v in ("OMP_NUM_THREADS", "OPENBLAS_NUM_THREADS", "MKL_NUM_THREADS", "VECLIB_MAXIMUM_THREADS", "NUMEXPR_NUM_THREADS"):
    os.environ.setdefault(_v, "1")

LANE = Path(__file__).resolve().parent
if str(LANE) not in sys.path:
    sys.path.insert(0, str(LANE))

from flint import arb, ctx  # noqa: E402

import compose as CM  # noqa: E402
import verdict as V  # noqa: E402  (this lane's frozen rules)
import w2r_core as C  # noqa: E402

RESULTS = LANE / "results"
OFF_NAMES = ("H12_flip", "M13_s", "u13_hg", "M24_s", "u24_hg", "M34_s", "M45_s", "u45_hpsi")
PU_NAMES = {"I2": ("hg_1_psi", 1), "K2": ("hg_1_K", 1), "K3": ("hg_3_K", 3), "I3": ("hg_3_I", 3),
            "H0": ("hh_0", 0), "H4": ("hh_4_K", 4), "P3": ("hpsi_3", 0)}
X20 = Q(400, 403 * 403)


def qs(q: Q) -> str:
    return f"{q.numerator}/{q.denominator}"


def witness_weights(gate: dict[str, Any]) -> dict[str, dict[str, Any]]:
    out = {}
    for wid, spec in gate["witnesses"].items():
        pinned = {k: Q(v) for k, v in spec["w26_1_weights"].items()}
        gamma = Q(spec["gamma_gg"])
        w_new = V.resolve_w_hg(gamma, pinned["w_hg"])
        weights = dict(pinned)
        weights["w_hg"] = w_new
        out[wid] = {"gg_spec": spec["gg_spec"], "dim": int(spec["block_dim"]), "gamma": gamma,
                    "pinned": pinned, "weights": weights, "c1_gg_pinned": Q(spec["c1_gg"])}
    return out


def kappa_bounds() -> dict[str, arb]:
    """kappa(x) = arcsin(sqrt x)/sqrt x is increasing on (0, 1] (positive Taylor coefficients),
    so the angular coordinate b = (2J+1) arcsin sqrt x satisfies B <= b <= kappa(x_max) B."""
    ctx.dps = 60
    x0 = CM.a_of_q(C.X0_Q)
    k0 = (x0.sqrt().asin() / x0.sqrt()).upper()
    x20 = CM.a_of_q(X20)
    kc = (x20.sqrt().asin() / x20.sqrt()).upper()
    return {"kappa0_ub": k0, "kappa20_ub": kc}


def rlow_cells(J: int, gg: dict[str, Any], pu_r: dict[str, Any], off_r: dict[str, Any]) -> list[dict[str, Any]]:
    cells = []
    for k_b, xlo, xhi in C._rlow_bins_for_J(J):
        ing: dict[str, str] = {}
        for name, (cname, joff) in PU_NAMES.items():
            n = J - joff
            if n >= 0:
                ing[name] = CM.qlo(pu_r[cname]["per_n_bin_lb"][n][k_b])
        need = ["u45_hpsi"]
        if J >= 1:
            need.append("u24_hg")
        if J >= 3:
            need += ["u13_hg", "H12_flip"]
        if J % 2 == 0:
            need.append("M13_s")
            if J >= 4:
                need += ["M24_s", "M34_s", "M45_s"]
        for name in need:
            ing[name] = CM.qhi(off_r[name][J][k_b])
        plus = (J % 2 == 0)
        if plus:
            b = gg["rlow"]["per_even_l"][J]["bins"][k_b]
            ing["m11"] = CM.qlo(b["m11_lb"])
            if J > 0:
                ing["m22"] = CM.qlo(b["m22_lb"])
                ing["rho"] = CM.qhi(b["rho_ub"])
        edges = C.RLOW_B_EDGES
        cells.append({
            "zone": "R_low", "J": J, "k_b": k_b, "x_lo": qs(xlo), "x_hi": qs(xhi),
            "B_lo": qs(min(edges[k_b], Q(2 * J + 1))), "B_hi": qs(min(edges[k_b + 1], Q(2 * J + 1))),
            "scale_pow": 0, "plus_block": plus, "ing": ing,
        })
    return cells


def tail_cells(gg: dict[str, Any], pu_t: dict[str, Any], off: dict[str, Any], kap: dict[str, arb]) -> list[dict[str, Any]]:
    t3, t2 = gg["t3"], gg["t2"]
    k0, kc = kap["kappa0_ub"], kap["kappa20_ub"]
    k03 = k0 ** 3
    b_tail = arb(t3["b_tail"])
    comp, sl2t3, sl2 = off["compact_0_20_ub"], off["c_sl2_t3_b4_ub"], off["c_sl2_b4_ub"]
    band2_11 = (t3["A11p"] * (arb(1) - t3["band2_eps11p_ub"])).lower()
    band2_22 = (t3["A22"] * (arb(1) - t3["band2_eps22_ub"])).lower()
    b20k = (arb(20) * kc).upper()
    rho_c1 = max(t3["b1_0_20_rho_ub"], t3["b1_20_tail_rho_ub"])
    rho_c2 = max(t3["b1_20_tail_rho_ub"], t3["band2_rho_ub"])
    B_t2_min = (arb(2 * C.L_CUT + 3) * CM.a_of_q(C.X0_Q).sqrt()).lower()

    def pu(key: str) -> dict[str, str]:
        return {name: CM.qlo(pu_t[cname][key] if not isinstance(key, tuple) else min(pu_t[cname][k] for k in key))
                for name, (cname, _) in PU_NAMES.items()}

    c1 = {"zone": "T3_C1", "J": None, "x_lo": "0/1", "x_hi": qs(X20), "B_lo": "0/1", "B_hi": "20/1",
          "scale_pow": 0, "plus_block": True, "ing": {}}
    c1["ing"].update(pu("raw_0_20_lb"))
    c1["ing"]["m11"] = CM.qlo(min(t3["b1_0_20_m11_lb"], (t3["b1_20_tail_b3_m11_lb"] / b20k ** 3).lower()))
    c1["ing"]["m22"] = CM.qlo(min(t3["b1_0_20_m22_lb"], (t3["b1_20_tail_b3_m22_lb"] / b20k ** 3).lower()))
    c1["ing"]["rho"] = CM.qhi(rho_c1)
    for name in OFF_NAMES:
        c1["ing"][name] = CM.qhi(max(comp[name], (sl2t3[name] / (arb(20) / kc) ** 4).upper()))

    c2 = {"zone": "T3_C2", "J": None, "x_lo": "0/1", "x_hi": qs(C.X0_Q), "B_lo": "20/1", "B_hi": CM.qhi(b_tail),
          "scale_pow": 3, "plus_block": True, "ing": {}}
    c2["ing"].update(pu(("b3_20_60_lb", "b3_t3_tail_lb")))
    c2["ing"]["m11"] = CM.qlo((min(t3["b1_20_tail_b3_m11_lb"], band2_11) / k03).lower())
    c2["ing"]["m22"] = CM.qlo((min(t3["b1_20_tail_b3_m22_lb"], band2_22) / k03).lower())
    c2["ing"]["rho"] = CM.qhi(rho_c2)
    for name in OFF_NAMES:
        c2["ing"][name] = CM.qhi((sl2t3[name] / arb(20)).upper())

    c3 = {"zone": "T3_C3", "J": None, "x_lo": "0/1", "x_hi": qs(C.X0_Q), "B_lo": CM.qlo(b_tail), "B_hi": None,
          "scale_pow": 3, "plus_block": True, "ing": {}}
    c3["ing"].update(pu("b3_t3_tail_lb"))
    c3["ing"]["m11"] = CM.qlo((band2_11 / k03).lower())
    c3["ing"]["m22"] = CM.qlo((band2_22 / k03).lower())
    c3["ing"]["rho"] = CM.qhi(t3["band2_rho_ub"])
    for name in OFF_NAMES:
        c3["ing"][name] = CM.qhi((sl2t3[name] / b_tail).upper())

    c4 = {"zone": "T2", "J": None, "x_lo": qs(C.X0_Q), "x_hi": "1/1", "B_lo": CM.qlo(B_t2_min), "B_hi": None,
          "scale_pow": 3, "plus_block": True, "ing": {},
          # the gamma-gamma T2 floors are raw floors times B_t2_min^3 (valid because B >= B_t2_min)
          "gg_scale_const": CM.qhi(B_t2_min ** 3)}
    c4["ing"].update(pu(("b3_t3_tail_lb", "b3_t2_lb")))
    c4["ing"]["m11"] = CM.qlo((t2["min_m11_lb"] * B_t2_min ** 3).lower())
    c4["ing"]["m22"] = CM.qlo((t2["min_m22_lb"] * B_t2_min ** 3).lower())
    c4["ing"]["rho"] = CM.qhi(t2["max_rho_ub"])
    for name in OFF_NAMES:
        c4["ing"][name] = CM.qhi((sl2[name] / B_t2_min).upper())
    return [c1, c2, c3, c4]


def seam_ledger(gg_by_spec: dict[str, Any], pu_t: dict[str, Any], kap: dict[str, arb]) -> dict[str, Any]:
    """Native coordinate of every channel and the enclosure used for each cell."""
    ctx.dps = 60
    k0, kc = kap["kappa0_ub"], kap["kappa20_ub"]
    checks: dict[str, bool] = {}
    # pu native b = (2n + beta + 1) sqrt x with n = J - j_off; offdiag native B = (2n + a + b + 1) sqrt x.
    pu_native = {"hh_0": (0, 0), "hg_1_psi": (2, 1), "hg_1_K": (2, 1), "hg_3_K": (6, 3), "hg_3_I": (6, 3),
                 "hh_4_K": (8, 4), "hpsi_3": (3, 0)}
    shift = {}
    for cname, (beta, joff) in pu_native.items():
        shift[cname] = -2 * joff + beta + 1 - 1   # native factor = 2J + 1 + shift
    checks["pu_native_equals_B_except_hpsi"] = all(shift[c] == 0 for c in pu_native if c != "hpsi_3") and shift["hpsi_3"] == 3
    off_native = {"H12_flip": (2, 4, 3), "M13_s": (0, 0, 0), "u13_hg": (0, 6, 3), "M24_s": (2, 6, 4), "u24_hg": (0, 2, 1),
                  "M34_s": (4, 4, 4), "M45_s": (3, 5, 4), "u45_hpsi": (3, 0, 0)}
    oshift = {k: -2 * joff + a + b + 1 - 1 for k, (a, b, joff) in off_native.items()}
    checks["offdiag_native_equals_B_except_u45"] = all(oshift[k] == 0 for k in oshift if k != "u45_hpsi") and oshift["u45_hpsi"] == 3
    # hpsi native b <= B + 3 sqrt(x20) <= 21 on T3_C1; the pu raw_0_20 floor covers native b in [0, 21].
    hp = (arb(20) + arb(3) * CM.a_of_q(X20).sqrt()).upper()
    checks["hpsi_compact_native_le_21"] = bool(hp < arb(21))
    # angular gamma-gamma b on T3_C1 is at most 20 kappa20 < b_tail; on T3_C2 at most kappa0 b_tail.
    tails = {spec: arb(g["t3"]["b_tail"]) for spec, g in gg_by_spec.items()}
    checks["angular_c1_below_b_tail"] = all(bool((arb(20) * kc).upper() < t) for t in tails.values())
    checks["kappa0_enclosure_lt_1p0175"] = bool(k0 < arb("1.0175"))
    checks["kappa20_enclosure_lt_1p0005"] = bool(kc < arb("1.0005"))
    checks["b_tail_gt_36"] = all(bool(t > arb(36)) for t in tails.values())
    rows = [
        {"channel": "gamma-gamma (m11, m22, rho, scalars)", "native": "b = (2J+1) arcsin sqrt(x), B <= b <= kappa B",
         "T3_C1": "min(band-1 [0,20] floor, band-1 [20,b_tail] B^3 floor / (20 kappa20)^3)",
         "T3_C2": "min(band-1 [20,b_tail] B^3 floor, band-2 floor) / kappa0^3",
         "T3_C3": "band-2 floor / kappa0^3", "T2": "raw T2 floor times B_t2_min^3"},
        {"channel": "phi_univ (I2, K2, K3, I3, H0, H4)", "native": "b = (2J+1) sqrt(x) = B",
         "T3_C1": "compact floor on native [0, 21]", "T3_C2": "min(compact [20,36] B^3 floor, T3 contour)",
         "T3_C3": "T3 contour", "T2": "min(T3 contour for x <= 1/2, T2a/T2b for x >= 1/2)"},
        {"channel": "phi_univ P3 (h-psi)", "native": "b = (2J+4) sqrt(x) = B + 3 sqrt(x)",
         "T3_C1": "native b <= 20 + 3 sqrt(x20) < 21", "T3_C2": "native b >= B >= 20", "T3_C3": "native b >= b_tail", "T2": "as above"},
        {"channel": "off-diagonals and u-cuts", "native": "SL2 bound C / B_native^4 with B_native >= B; compact Hankel bound in angular b <= 20",
         "T3_C1": "max(compact, C_SL2 / (20 / kappa20)^4)", "T3_C2": "C_SL2,T3 / 20", "T3_C3": "C_SL2,T3 / b_tail", "T2": "C_SL2 / B_t2_min"},
    ]
    return {"kappa0_ub": CM.qhi(k0), "kappa20_ub": CM.qhi(kc), "b_tail": {k: str(v) for k, v in tails.items()},
            "checks": checks, "rows": rows,
            "w26_1_gaps_closed": [
                "T3_C1 gamma-gamma: angular b in (20, 20 kappa20] was outside the band-1 [0,20] floor",
                "T3_C1 off-diagonals: angular b in (20, 20 kappa20] was outside the compact Hankel sup",
                "T3_C2 gamma-gamma: angular b in (b_tail, kappa0 b_tail] lies in band 2",
                "T2 phi_univ: the T2a/T2b floors cover x >= 1/2 only; x in [1/10, 1/2] needs the T3 contour floor",
                "5x5 Sylvester: the last minor subtracted a lower bound of D3; replaced by Schur pivots",
            ]}


def gg_scalar_floors(gg: dict[str, Any]) -> dict[str, Any]:
    """Floors of the gamma-gamma scalars that are not block entries (V_- at even spin, the
    odd-spin scalar) for the finite-IR corridor, per R_low bin and per T3 band-1 zone."""
    r = gg["rlow"]
    even = {}
    for l, d in r["per_even_l"].items():
        if l == 0:
            continue
        vs = d.get("vm_small")
        bins = {}
        for k_b, xlo, xhi in C._rlow_bins_for_J(l):
            bins[str(k_b)] = {"x_lo": qs(xlo), "x_hi": qs(xhi), "lb": CM.qlo(d["bins"][k_b]["v1m_lb"])}
        even[str(l)] = {"m11_lb": CM.qlo(d["m11_lb"]), "m22_lb": CM.qlo(d["m22_lb"]), "v1m_lb": CM.qlo(d["v1m_lb"]),
                        "x_s": None if vs is None else qs(vs["x_s"]),
                        "slope_lb": None if vs is None else CM.qlo(vs["slope_lb"]), "v1m_bins": bins}
    odd = {str(l): CM.qlo(v) for l, v in r["per_odd_l"].items()}
    odd_bins = {}
    for l, vb in r["per_odd_bins"].items():
        odd_bins[str(l)] = {str(k_b): {"x_lo": qs(xlo), "x_hi": qs(xhi), "lb": CM.qlo(vb[k_b])}
                            for k_b, xlo, xhi in C._rlow_bins_for_J(l)}
    t3, t2 = gg["t3"], gg["t2"]
    return {"rlow_min_scalar_lb": CM.qlo(r["min_scalar_lb"]), "rlow_even": even, "rlow_odd": odd, "rlow_odd_bins": odd_bins,
            "t3_b1_0_20_vmvo_lb": CM.qlo(t3["b1_0_20_vmvo_lb"]),
            "t3_b1_20_tail_b3_vmvo_lb": CM.qlo(t3["b1_20_tail_b3_vmvo_lb"]),
            "t3_small_dual": {k: CM.qlo(v) for k, v in t3["small_dual"].items()},
            "t3_band1_min_scalar_lb": CM.qlo(t3["min_scalar_lb"]),
            "t3_band2_A_min": CM.qlo(t3["large_b_floor_lb"]), "t3_band2_eps_max": CM.qhi(t3["band2_eps_max_ub"]),
            "t3_b_tail": str(t3["b_tail"]), "t2_min_scalar_lb": CM.qlo(t2["min_scalar_lb"]),
            "dual_boundary": bool(gg["spec"]["exact_duality_boundary_l0_vm0"])}


def main() -> int:
    t0 = time.time()
    RESULTS.mkdir(parents=True, exist_ok=True)
    gate = V.load_strict_json(LANE / "design_gate.json")
    wits = witness_weights(gate)
    print("=== W26-1R zero-cutoff engine ===", flush=True)
    rlow_tables = C.build_all_rlow_tables(C.L_CUT)
    volt = C.certify_volterra_constants_all(C.L_CUT, C.X0_Q)
    gg_res: dict[str, Any] = {}
    for bname, spec in C.GG_COUPLED_SPECS.items():
        tb = time.time()
        phis = {k: C.expand_om_poly_q([Q(s) for s in spec[c]], ks, 3)
                for k, c, ks in (("g", "cg", C.KS_G), ("f", "cf", C.KS_F), ("h", "ch", C.KS_H), ("0", "c0", C.KS_0), ("b", "cb", C.KS_B))}
        mom = C.mom_phi_q
        assert mom(phis["g"], 0) == Q(spec["target_mu0_g"]) and mom(phis["f"], 0) == Q(spec["target_mu0_f"]) and mom(phis["h"], 0) == Q(spec["target_mu0_h"])
        assert mom(phis["f"], 2) == 0 and mom(phis["h"], 2) == 0
        assert mom(phis["g"], 2) + mom(phis["0"], 2) == 0
        assert mom(phis["0"], 4) + mom(phis["b"], 4) / 4 == 0
        gam = 4 * mom(phis["g"], 2) + 5 * mom(phis["f"], 2) - mom(phis["b"], 2)
        r_low = C.certify_gg_rlow(bname, spec, phis, rlow_tables["gg"], C.L_CUT)
        r_t2 = C.certify_gg_t2(bname, spec, volt, C.L_CUT, C.X0_Q)
        r_t3 = C.certify_gg_t3(bname, spec, phis, volt, C.L_CUT, C.X0_Q)
        gg_res[bname] = {"spec": spec, "phis": phis, "c1_gg_q": phis["g"][1], "c0_gg_q": C.c0_raw_q(phis["g"]),
                         "gamma_q": gam, "rlow": r_low, "t2": r_t2, "t3": r_t3}
        print(f"  gamma-gamma {bname}: R_low {float(r_low['min_scalar_lb']):.3e}, T2 {float(r_t2['min_scalar_lb']):.3e}, "
              f"b_tail {r_t3['b_tail']} ({time.time() - tb:.1f}s)", flush=True)
    pu = C._certify_phi_univ_allspin(rlow_tables, C.L_CUT)
    off = C._certify_all_offdiagonals(rlow_tables, volt, C.L_CUT, C.X0_Q)
    kap = kappa_bounds()
    ctx.dps = 60

    cells_out: dict[str, Any] = {"witnesses": {}, "gg_scalars": {}, "phi_univ_c0_raw": qs(pu["c0_raw_q"])}
    summary: dict[str, Any] = {"witnesses": {}}
    for bname, g in gg_res.items():
        cells_out["gg_scalars"][bname] = gg_scalar_floors(g)
    for wid in sorted(wits):
        wv = wits[wid]
        g = gg_res[wv["gg_spec"]]
        assert g["gamma_q"] == wv["gamma"], f"gamma drift for {wid}"
        assert g["c1_gg_q"] == wv["c1_gg_pinned"], f"c1_gg drift for {wid}"
        cells = []
        for J in range(0, C.L_CUT + 1):
            cells += rlow_cells(J, g, pu["rlow"], off["rlow"])
        cells += tail_cells(g, pu["tail"], off, kap)
        zone_min: dict[str, Any] = {}
        fails = []
        for cell in cells:
            res = CM.compose_cell(cell, wv["weights"], wv["dim"])
            if not res["ok"]:
                fails.append({"zone": cell["zone"], "J": cell["J"], "x": [cell["x_lo"], cell["x_hi"]], "fails": res["fails"]})
            mp = res["min_pivot"]
            if mp is not None:
                z = cell["zone"]
                if z not in zone_min or mp < zone_min[z]:
                    zone_min[z] = mp
        w = wv["weights"]
        wsum = w["w_hg"] + w.get("w_hh", Q(0)) + w.get("w_psipsi", Q(0)) + w.get("w_hpsi", Q(0))
        c1 = g["c1_gg_q"] + 23 * wsum
        c0 = g["c0_gg_q"] + pu["c0_raw_q"] * wsum
        net = V.net_beta2(g["gamma_q"], w["w_hg"])
        summary["witnesses"][wid] = {
            "gg_spec": wv["gg_spec"], "block_dim": wv["dim"],
            "weights_pinned": {k: qs(v) for k, v in wv["pinned"].items()},
            "weights_resolved": {k: qs(v) for k, v in w.items()},
            "weight_rule_followed": w["w_hg"] == V.resolve_w_hg(g["gamma_q"], wv["pinned"]["w_hg"]),
            "gamma_gg": qs(g["gamma_q"]), "net_beta2": qs(net), "net_beta2_nonpositive": net <= 0,
            "c1_tot": qs(c1), "c1_tot_float": float(c1), "c0_tot_eps0_raw": qs(c0), "c0_tot_eps0_float": float(c0),
            "cells": len(cells), "failed_cells": fails[:20], "n_failed_cells": len(fails),
            "all_spin_blocks_certified": not fails,
            "zone_min_pivot_lb": {z: CM.qlo(v) for z, v in sorted(zone_min.items())},
        }
        cells_out["witnesses"][wid] = {"dim": wv["dim"], "gg_spec": wv["gg_spec"],
                                       "weights": {k: qs(v) for k, v in w.items()}, "cells": cells}
        print(f"  witness {wid}: w_hg {qs(w['w_hg'])}, net {float(net):+.6f}, c1 {float(c1):.6f}, "
              f"cells {len(cells)}, failed {len(fails)}", flush=True)

    pu_summary = {}
    for cname, d in pu["rlow"].items():
        pu_summary[cname] = {"rlow_min_lb": CM.qlo(d["min_lb"])}
    for cname, d in pu["tail"].items():
        pu_summary.setdefault(cname, {}).update({k: CM.qlo(v) for k, v in d.items()})
    summary["phi_univ_channels"] = pu_summary
    summary["seam_ledger"] = seam_ledger(gg_res, pu["tail"], kap)
    summary["gg"] = {b: {"c1_gg": qs(g["c1_gg_q"]), "c0_gg_raw": qs(g["c0_gg_q"]), "gamma_gg": qs(g["gamma_q"]),
                         "rlow_min_scalar_lb": CM.qlo(g["rlow"]["min_scalar_lb"]),
                         "t2_min_scalar_lb": CM.qlo(g["t2"]["min_scalar_lb"]),
                         "t3_min_scalar_lb": CM.qlo(g["t3"]["min_scalar_lb"]), "b_tail": str(g["t3"]["b_tail"])}
                     for b, g in gg_res.items()}
    summary["phi_univ_c0_raw"] = qs(pu["c0_raw_q"])
    # No timing in the record (printed below): gate_bounds.py pins this file's SHA-256.
    (RESULTS / "w2r_cells.json").write_text(V.dump_strict_json(cells_out), encoding="utf-8")
    (RESULTS / "w2r_engine.json").write_text(V.dump_strict_json(summary), encoding="utf-8")
    print(f"done in {time.time() - t0:.1f}s", flush=True)
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
