"""Stage 1: Hermiticity, IR boost Hermiticity, spectral bound and the 15 commutators of both designs.

Design A (real q, Curtright-Zachos deformed truncated principal series, Drinfeld-Jimbo coproduct) and
design B (q = 1 spin-cutoff Gel'fand-Naimark control, primitive coproduct) on f, fbar, g at the physical
cutoff N(A) and on g (x) g, g (x) f, f (x) f at N2(A) = min(N(A), 10) shells, with the cutoff dependence at
N2 - 2 on the rungs with N(A) > 10. Also: the q = 1 UV-edge law (block uv_edge_B) and the |q| = 1
diagnostic A1 (never gating). Writes results/s1_unitarity_comm15.json.
"""
from __future__ import annotations

import math
import sys
from pathlib import Path

sys.dont_write_bytecode = True
sys.path.insert(0, str(Path(__file__).resolve().parent))

import common as C  # noqa: E402  (pins BLAS threads before NumPy loads)
import numpy as np  # noqa: E402


LAW_OF = {"LxLy": "ll", "KxKy": "ll", "LxKy": "lk", "LyKx": "lk"}
TWO_PRODUCTS = (("g", "g"), ("g", "f"), ("f", "f"))


def delta_fn(p: int, kind: str):
    def f(x):
        x = np.asarray(x, dtype=complex)
        return 0.5 * (C.qbr(2.0 * x, p, kind) - 2.0 * x)
    return f


def herm_max(mats) -> float:
    return max(float(np.max(np.abs(x - x.conj().T))) for x in mats)


def spectral_im(x: np.ndarray) -> np.ndarray:
    """Imaginary parts of the eigenvalues (general nonsymmetric solver, no Hermitian assumption)."""
    return np.linalg.eigvals(x).imag


# ---------------------------------------------------------------------------
# single particle at the physical cutoff
# ---------------------------------------------------------------------------
def single_rung(design: str, area: int) -> dict:
    nsh, p = C.shells(area), C.p_of(area)
    parts = {name: C.particle(name, nsh, p, design) for name in ("f", "fbar", "g")}
    out = {"area": area, "p": p, "shells": nsh,
           "herm_max": max(herm_max(parts[n]["L"] + parts[n]["K"]) for n in parts), "particles": {}}
    for name in ("f", "g"):
        part = parts[name]
        cl = part["cl"]
        ir = C.ir_mask(cl, C.IR_SINGLE)
        lops, kops = part["L"], part["K"]
        gens = lops + kops
        gnorm = [C.opnorm(g) for g in gens]
        defects = C.defects_dense(lops, kops)
        cf = C.closed_forms_dense(part["hop"]) if design == "A" else {}
        laws = C.cubic_laws(cl["L"][2], cl["K"][2], np.eye(cl["dim"]))
        law_ir = {"ll": C.opnorm(laws[0][:, ir]), "lk": C.opnorm(laws[1][:, ir])}
        pairs = {}
        for (s, t), pn in zip(C.PAIRS, C.PAIR_NAMES):
            d = defects[pn]
            resid = d - cf[pn] if pn in cf else d
            row = {"ir": C.opnorm(d[:, ir]), "full": C.opnorm(d),
                   "closed_form_abs": C.opnorm(resid[:, ir]),
                   "closed_form_rel": C.opnorm(resid[:, ir]) / max(1.0, gnorm[s] * gnorm[t])}
            if design == "A" and pn in C.DEFORMED:
                pred = (math.pi / p) ** 2 * law_ir[LAW_OF[pn]]
                row["law_prediction"] = pred
                row["law_rel_dev"] = abs(row["ir"] - pred) / pred
            pairs[pn] = row
        exact_names = [pn for pn in C.PAIR_NAMES if design == "B" or pn not in C.DEFORMED]
        im = spectral_im(kops[2])
        out["particles"][name] = {
            "dim": cl["dim"], "j_max": abs(cl["k0"]) + nsh,
            "ir_boost": max(C.opnorm((k - k.conj().T)[:, ir]) for k in kops),
            "spectral_lb": 2.0 * float(np.max(np.abs(im))),
            "pairs": pairs, "law_ir": law_ir,
            "worst": max(r["ir"] for r in pairs.values()),
            "exact_pairs": max(pairs[pn]["ir"] for pn in exact_names),
            "closed_form": max(r["closed_form_rel"] for r in pairs.values()),
            "full_worst": max(r["full"] for r in pairs.values()),
            "law_rel_dev_max": max((r.get("law_rel_dev", 0.0) for r in pairs.values()), default=0.0),
            "im_parts": im,
        }
    return out


# ---------------------------------------------------------------------------
# two particles at N2 shells
# ---------------------------------------------------------------------------
def law_kops(p1: dict, p2: dict):
    e1 = np.eye(p1["cl"]["dim"], dtype=complex)
    e2 = np.eye(p2["cl"]["dim"], dtype=complex)
    dl = C.KOp([(1, p1["cl"]["L"][2], e2), (1, e1, p2["cl"]["L"][2])])
    dk = C.KOp([(1, p1["cl"]["K"][2], e2), (1, e1, p2["cl"]["K"][2])])
    ll = ((dl @ dl @ dl) - (dk @ dk @ dl).scale(3.0) - dl).scale(1.0 / 6.0)
    lk = ((dk @ dl @ dl).scale(3.0) - (dk @ dk @ dk) - dk).scale(1.0 / 6.0)
    return {"ll": ll, "lk": lk}


def two_rung(design: str, area: int, nsh2: int, products=TWO_PRODUCTS) -> dict:
    p = C.p_of(area)
    parts = {name: C.particle(name, nsh2, p, design) for name in ("f", "g")}
    ims = {name: spectral_im(parts[name]["K"][2]) for name in parts}
    out = {"area": area, "p": p, "shells": nsh2, "products": {}}
    dfun = delta_fn(p, design)
    for n1, n2 in products:
        p1, p2 = parts[n1], parts[n2]
        d1, d2 = p1["cl"]["dim"], p2["cl"]["dim"]
        lops, kops = C.two_generators(p1, p2)
        gens = lops + kops
        i1 = C.ir_mask(p1["cl"], C.IR_TWO)
        i2 = C.ir_mask(p2["cl"], C.IR_TWO)
        herm_ir = [C.opnorm(C.herm_defect_two(p1, p2, gens[g], g).cols(i1, i2)) for g in range(6)]
        if design == "B":
            full_bound = [C.opnorm(x - x.conj().T) + C.opnorm(y - y.conj().T)
                          for x, y in zip(p1["L"] + p1["K"], p2["L"] + p2["K"])]
        else:
            full_bound = C.star_bounds_two(p1["hop"], p2["hop"])["lorentz"]
        row = {"dims": [d1, d2], "ir_cols": int(i1.sum() * i2.sum()), "herm_ir_by_gen": herm_ir,
               "herm_ir": max(herm_ir), "full_bound_by_gen": full_bound, "full_bound": max(full_bound),
               "ir_boost": max(herm_ir[3:]),
               "spectral_lb": 2.0 * float(np.max(np.abs(np.add.outer(ims[n1], ims[n2]))))}
        if (n1, n2) != ("f", "f"):
            gbound = [g.norm_bound() for g in gens]
            if design == "A":
                da = C.fc_two_cols(p1["hop"], p2["hop"], dfun, "A", i1, i2)
                db = C.fc_two_cols(p1["hop"], p2["hop"], dfun, "B", i1, i2)
                cf = {"LxLy": 1j * (da + db), "KxKy": -1j * (da + db), "LxKy": da - db, "LyKx": -(da - db)}
                laws = law_kops(p1, p2)
                law_ir = {k: C.opnorm(v.cols(i1, i2)) for k, v in laws.items()}
            else:
                cf, law_ir = {}, {}
            pairs = {}
            for (s, t), pn in zip(C.PAIRS, C.PAIR_NAMES):
                d = C.commutator_defect_cols(gens, s, t, i1, i2)
                resid = d - cf[pn] if pn in cf else d
                pr = {"ir": C.opnorm(d), "closed_form_abs": C.opnorm(resid),
                      "closed_form_rel": C.opnorm(resid) / max(1.0, gbound[s] * gbound[t])}
                if pn in cf:
                    pr["closed_form_ir"] = C.opnorm(cf[pn])
                    pred = (math.pi / p) ** 2 * law_ir[LAW_OF[pn]]
                    pr["law_prediction"] = pred
                    pr["law_rel_dev"] = abs(pr["ir"] - pred) / pred
                pairs[pn] = pr
            exact_names = [pn for pn in C.PAIR_NAMES if design == "B" or pn not in C.DEFORMED]
            row.update({"pairs": pairs, "law_ir": law_ir, "norm_bounds": gbound,
                        "worst": max(r["ir"] for r in pairs.values()),
                        "exact_pairs": max(pairs[pn]["ir"] for pn in exact_names),
                        "closed_form": max(r["closed_form_rel"] for r in pairs.values()),
                        "law_rel_dev_max": max((r.get("law_rel_dev", 0.0) for r in pairs.values()), default=0.0)})
        out["products"][n1 + n2] = row
    return out


def ir_metric_vector(two: dict) -> list:
    """The two-particle IR metrics compared between N2 and N2 - 2 (cutoff dependence)."""
    vec = []
    for key in ("gg", "gf"):
        row = two["products"][key]
        vec += list(row["herm_ir_by_gen"])
        for pn in C.PAIR_NAMES:
            pr = row["pairs"][pn]
            vec += [pr["ir"], pr["closed_form_abs"], pr.get("closed_form_ir", 0.0)]
    return vec


# ---------------------------------------------------------------------------
# q = 1 UV edge
# ---------------------------------------------------------------------------
def edge_rung(area: int) -> dict:
    nsh = C.shells(area)
    rows = {}
    for name in ("f", "fbar", "g", "f_rho0"):
        k02, rho = C.PARTICLES[name]
        cl = C.gn_classical(k02, rho, nsh)
        lops, kops = cl["L"], cl["K"]
        k0 = cl["k0"]
        jmax = abs(k0) + nsh
        _a, c_abs2, _c = C.gn_coeffs(k0, rho)
        lam = (2.0 * jmax + 3.0) * c_abs2(jmax + 1.0)
        top = C.top_mask(cl).astype(float)
        rels, norms = [], []
        for a, b, c in ((0, 1, 2), (1, 2, 0), (2, 0, 1)):
            d = kops[a] @ kops[b] - kops[b] @ kops[a] + 1j * lops[c]
            e = 1j * lam * lops[c] * top[None, :]
            rels.append(C.opnorm(d - e) / C.opnorm(e))
            norms.append(C.opnorm(d))
            off_top = ~C.top_mask(cl)
            rels.append(float(np.max(np.abs(d[:, off_top]))) / C.opnorm(e))
        closed = jmax * (2.0 * jmax + 3.0) * c_abs2(jmax + 1.0)
        rels.append(abs(norms[0] - closed) / closed)
        rows[name] = {"j_max": jmax, "lambda": lam, "edge_norm_closed": closed, "edge_norm_numeric": norms,
                      "edge_law_rel_max": max(rels)}
    return {"area": area, "shells": nsh, "rows": rows,
            "edge_norm": max(rows["f"]["edge_norm_closed"], rows["g"]["edge_norm_closed"]),
            "edge_law_rel_max": max(r["edge_law_rel_max"] for r in rows.values())}


# ---------------------------------------------------------------------------
# |q| = 1 diagnostic (never gating)
# ---------------------------------------------------------------------------
def a1_rung(area: int) -> dict:
    nsh, p = C.n_r(area), C.p_of(area)
    g = C.particle("g", nsh, p, "A1")
    f = C.particle("f", nsh, p, "A1")
    lops, kops = C.two_generators(g, f)
    gens = lops + kops
    i1 = C.ir_mask(g["cl"], C.IR_TWO)
    i2 = C.ir_mask(f["cl"], C.IR_TWO)
    two = [C.opnorm(C.herm_defect_two(g, f, gens[k], k).cols(i1, i2)) for k in range(6)]
    single = max(herm_max(g["L"] + g["K"]), herm_max(f["L"] + f["K"]))
    star = max(max(C.star_residuals(g["hop"])[x] for x in C.KEYS), max(C.star_residuals(f["hop"])[x] for x in C.KEYS))
    return {"area": area, "p": p, "shells": nsh, "single_herm_max": single, "single_star_residual_max": star,
            "two_herm_ir_by_gen": two, "two_herm_ir": max(two), "two_herm_ir_times_p": max(two) * p}


def slope(xs, ys) -> float:
    lx = [math.log(x) for x in xs]
    ly = [math.log(y) for y in ys]
    mx, my = sum(lx) / len(lx), sum(ly) / len(ly)
    return sum((a - mx) * (b - my) for a, b in zip(lx, ly)) / sum((a - mx) ** 2 for a in lx)


# ---------------------------------------------------------------------------
def design_series(design: str) -> dict:
    singles, twos, lows = [], [], []
    for area in C.AREAS:
        s = single_rung(design, area)
        t = two_rung(design, area, C.n_two(area))
        low = None
        if C.shells(area) > C.N_TWO_CAP:
            low = two_rung(design, area, C.n_two(area) - 2, products=(("g", "g"), ("g", "f")))
            cut = max(abs(a - b) for a, b in zip(ir_metric_vector(t), ir_metric_vector(low)))
        else:
            cut = 0.0
        t["cutoff_dependence"] = cut
        singles.append(s)
        twos.append(t)
        lows.append(low)
        print(f"  {design} A={area}: single worst {max(s['particles'][n]['worst'] for n in ('f', 'g')):.3e}, "
              f"two worst {max(t['products'][k]['worst'] for k in ('gg', 'gf')):.3e}, cut {cut:.1e}", flush=True)
    sp = ("f", "g")
    tp = ("gg", "gf")
    uni = {
        "single_herm_by_rung": [s["herm_max"] for s in singles],
        "two_herm_by_rung": [max(max(t["products"][k]["herm_ir"], t["products"][k]["full_bound"])
                                 for k in ("gg", "gf", "ff")) for t in twos],
        "ir_boost_single_by_rung": [max(s["particles"][n]["ir_boost"] for n in sp) for s in singles],
        "ir_boost_two_by_rung": [max(t["products"][k]["ir_boost"] for k in tp) for t in twos],
        "ir_spectral_lb_by_rung": [max(max(s["particles"][n]["spectral_lb"] for n in sp),
                                       max(t["products"][k]["spectral_lb"] for k in tp)) for s, t in zip(singles, twos)],
    }
    zero = (all(s["herm_max"] == 0.0 for s in singles)
            and all(t["products"][k]["herm_ir"] == 0.0 and t["products"][k]["full_bound"] == 0.0
                    for t in twos for k in ("gg", "gf", "ff")))
    uni["herm_exact_zero"] = bool(zero)
    top_s, top_t = singles[-1], twos[-1]
    comm = {
        "single_worst_by_rung": [max(s["particles"][n]["worst"] for n in sp) for s in singles],
        "two_worst_by_rung": [max(t["products"][k]["worst"] for k in tp) for t in twos],
        "exact_pairs_single_by_rung": [max(s["particles"][n]["exact_pairs"] for n in sp) for s in singles],
        "exact_pairs_two_by_rung": [max(t["products"][k]["exact_pairs"] for k in tp) for t in twos],
        "closed_form_single_by_rung": [max(s["particles"][n]["closed_form"] for n in sp) for s in singles],
        "closed_form_two_by_rung": [max(t["products"][k]["closed_form"] for k in tp) for t in twos],
        "cutoff_dependence_by_rung": [t["cutoff_dependence"] for t in twos],
        "asymptotic_single_rel_top": max(top_s["particles"][n]["law_rel_dev_max"] for n in sp),
        "asymptotic_two_rel_top": max(top_t["products"][k]["law_rel_dev_max"] for k in tp),
    }
    deformed = {}
    if design == "A":
        for n in sp:
            deformed[n] = {pn: [s["particles"][n]["pairs"][pn]["ir"] for s in singles] for pn in C.DEFORMED}
            deformed[n + "_law"] = {pn: [s["particles"][n]["pairs"][pn]["law_prediction"] for s in singles]
                                    for pn in C.DEFORMED}
        for k in tp:
            deformed[k] = {pn: [t["products"][k]["pairs"][pn]["ir"] for t in twos] for pn in C.DEFORMED}
            deformed[k + "_law"] = {pn: [t["products"][k]["pairs"][pn]["law_prediction"] for t in twos]
                                    for pn in C.DEFORMED}
    for s in singles:
        for n in sp:
            s["particles"][n].pop("im_parts")
    full_worst = [max(s["particles"][n]["full_worst"] for n in sp) for s in singles]
    return {"unitarity": uni, "comm15": comm, "deformed_pair_series": deformed,
            "single_full_truncation_worst_by_rung": full_worst, "single_rungs": singles, "two_rungs": twos,
            "two_rungs_low": [x for x in lows if x is not None]}


def main() -> dict:
    out = {"stage": "s1_unitarity_comm15", "designs": {}}
    for design in C.GATED:
        print(f"design {design}", flush=True)
        out["designs"][design] = design_series(design)
    edges = [edge_rung(area) for area in C.AREAS]
    out["uv_edge_B"] = {"edge_law_residual_max": max(e["edge_law_rel_max"] for e in edges),
                        "edge_norm_by_rung": [e["edge_norm"] for e in edges], "rungs": edges}
    a1 = [a1_rung(area) for area in C.AREAS]
    tops = a1[-C.THR["monotone_rungs"]:]
    out["a1_diagnostic"] = {"rungs": a1, "two_herm_ir_by_rung": [r["two_herm_ir"] for r in a1],
                            "slope_top": slope([r["area"] for r in tops], [r["two_herm_ir"] for r in tops]),
                            "single_herm_max": max(r["single_herm_max"] for r in a1),
                            "single_star_residual_max": max(r["single_star_residual_max"] for r in a1)}
    w44 = C.read_json(C.W44_DIR / "results" / "s2_unitarity.json")
    out["w44_reference"] = {"ir_herm_lb_by_rung_A": w44["A"]["ir_herm_lb_by_rung"],
                            "ir_herm_lb_by_rung_B": w44["B"]["ir_herm_lb_by_rung"]}
    a, b = out["designs"]["A"], out["designs"]["B"]
    C.record_decision("S1", "IR boost Hermiticity: P3D-A at rounding level, P3D-B exactly 0.0",
                      "the boost K_z of both designs is the compressed classical K_z (A_z, B_z are not deformed), "
                      "Hermitian with real spectrum; the deformed K_x, K_y of design A are Hermitian because the "
                      "Curtright-Zachos star E_A^dagger = F_B is exact and the Drinfeld-Jimbo coproduct is "
                      "star-compatible at real q; W44's finite modules have the p-independent floor 8",
                      f"A: single max {C.fmt(max(a['unitarity']['single_herm_by_rung']))}, two max "
                      f"{C.fmt(max(a['unitarity']['two_herm_by_rung']))}, IR boost two top "
                      f"{C.fmt(a['unitarity']['ir_boost_two_by_rung'][-1])}, spectral lb max "
                      f"{C.fmt(max(a['unitarity']['ir_spectral_lb_by_rung']))}; B: herm exactly zero = "
                      f"{b['unitarity']['herm_exact_zero']}, spectral lb max "
                      f"{C.fmt(max(b['unitarity']['ir_spectral_lb_by_rung']))}")
    C.record_decision("S1", "15 commutators: B exact on IR, A deformed pairs follow (pi/p)^2 cubic laws",
                      "B: compression commutes with L and K moves j by one, so only the top shell sees the [K, K] "
                      "defect; A: the four deformed pairs equal their functional-calculus closed forms and the "
                      "leading (pi/p)^2 laws, the eleven undeformed pairs are exact on IR",
                      f"A single worst top {C.fmt(a['comm15']['single_worst_by_rung'][-1])}, two worst top "
                      f"{C.fmt(a['comm15']['two_worst_by_rung'][-1])}, closed-form max "
                      f"{C.fmt(max(a['comm15']['closed_form_two_by_rung'][-4:]))}, law dev "
                      f"{C.fmt(a['comm15']['asymptotic_two_rel_top'])}; B worst max "
                      f"{C.fmt(max(b['comm15']['two_worst_by_rung']))}")
    C.record_decision("S1", "P3D-B UV-edge law verified at every rung",
                      "[K_a, K_b] + i eps_abc L_c = i eps_abc (2J + 3) |C_(J+1)|^2 L_c P_top on the top shell only; "
                      "edge norm J (2J + 3) |C_(J+1)|^2 grows like J^2/2",
                      f"edge law rel max {C.fmt(out['uv_edge_B']['edge_law_residual_max'])}; edge norm "
                      f"{out['uv_edge_B']['edge_norm_by_rung'][0]:.4g} .. {out['uv_edge_B']['edge_norm_by_rung'][-1]:.4g}")
    C.record_decision("S1", "|q| = 1 diagnostic A1 reproduces the star anti-compatibility",
                      "single-particle star exact, two-particle Drinfeld-Jimbo generators not Hermitian at O(1/p)",
                      f"two-particle IR defect slope over the top rungs {out['a1_diagnostic']['slope_top']:.4f}; "
                      f"top value {C.fmt(out['a1_diagnostic']['two_herm_ir_by_rung'][-1])}")
    C.write_json(C.RESULTS / "s1_unitarity_comm15.json", out)
    return out


if __name__ == "__main__":
    main()
