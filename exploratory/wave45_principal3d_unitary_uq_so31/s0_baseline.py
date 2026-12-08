"""Stage 0 (COMMON): reproduce the W44 finite-module IR floor and the W44 audit charged gff sector,
and check the construction of both designs.

1. Finite (j_A, j_B) modules f = (1/2, 0), g = (2, 0) + (0, 2) and their products: the W44 lower bound
   2 max |a - b| on the Hermiticity defect of K_z in every positive inner product, recomputed exactly
   from the weights and compared with the committed W44 series (8 at every rung; f 1, g 4, gf 5, gg 8).
2. The audit's charged two-through-line gff sector at p in {7, 8, 9, 34} (|q| = 1, loop value -[2]_q):
   rank, inherited and outgoing ghosts, positive-loop ghosts, and the exact symbolic norm [5]_q/[3]_q.
3. Construction validity: design B (q = 1) on the whole truncation at the physical cutoff of every rung;
   design A at the validity truncation (16 shells) on the three lowest K-types and on the whole space.
Writes results/s0_baseline.json.
"""
from __future__ import annotations

import math
import sys
from fractions import Fraction
from pathlib import Path

sys.dont_write_bytecode = True
sys.path.insert(0, str(Path(__file__).resolve().parent))

import common as C  # noqa: E402  (pins BLAS threads before NumPy loads)
import numpy as np  # noqa: E402
import sympy as sy  # noqa: E402



# ---------------------------------------------------------------------------
# 1. W44 finite-module IR floor
# ---------------------------------------------------------------------------
def finite_weights(name: str) -> list:
    half = Fraction(1, 2)
    if name == "f":
        return [(half, Fraction(0)), (-half, Fraction(0))]
    if name == "g":
        return [(Fraction(a), Fraction(0)) for a in range(-2, 3)] + [(Fraction(0), Fraction(b)) for b in range(-2, 3)]
    raise ValueError(name)


def sumset(xs, ys):
    return [(a1 + a2, b1 + b2) for a1, b1 in xs for a2, b2 in ys]


def floor_of(weights) -> Fraction:
    return 2 * max(abs(a - b) for a, b in weights)


def w44_floor() -> dict:
    mods = {"f": finite_weights("f"), "g": finite_weights("g")}
    mods["gf"] = sumset(mods["g"], mods["f"])
    mods["gg"] = sumset(mods["g"], mods["g"])
    floors = {k: floor_of(v) for k, v in mods.items()}
    committed = C.read_json(C.W44_DIR / "results" / "s2_unitarity.json")
    dev = 0.0
    for kind in ("A", "B"):
        series = committed[kind]["ir_herm_lb_by_rung"]
        if len(series) != len(C.AREAS):
            raise AssertionError("W44 series length")
        dev = max(dev, max(abs(float(v) - float(floors["gg"])) for v in series))
        for mod, val in committed[kind]["ir_herm_lb_by_module_top"].items():
            dev = max(dev, abs(float(val) - float(floors[mod])))
    return {"floors": {k: str(v) for k, v in floors.items()}, "max_abs_dev_vs_committed": dev,
            "committed_file": "exploratory/wave44_lorentz3d_uq_so31_chiral_matter/results/s2_unitarity.json",
            "committed_sha256": C.sha256_file(C.W44_DIR / "results" / "s2_unitarity.json")}


# ---------------------------------------------------------------------------
# 2. W44 audit charged gff sector
# ---------------------------------------------------------------------------
def charged_symbolic() -> dict:
    """Exact rank and norm of the charged two-through-line gff channel (audit construction)."""
    d = sy.Symbol("d", real=True)
    moves = [tuple(sy.Matrix(a.astype(int)) for a in C.reconnect(6, i, 2)) for i in range(3)]
    proj = sy.eye(len(C.links(6, 2)))
    for i, c in enumerate((1 / d, d / (d * d - 1), (d * d - 1) / (d ** 3 - 2 * d))):
        shift, fixed = moves[i]
        proj = (proj - c * proj * (shift + d * fixed) * proj).applyfunc(sy.factor)
    gram = sy.Matrix([[d ** int(x) if x >= 0 else 0 for x in row] for row in C.loops(6, 2)])
    v = proj[:, 0]
    norm = sy.cancel((v.T * gram * v)[0])
    expected = (d ** 4 - 3 * d * d + 1) / (d * d - 1)
    ok = (sy.cancel(norm - expected) == 0 and sy.cancel(norm.subs(d, -d) - norm) == 0
          and (proj ** 2 - proj).applyfunc(sy.cancel).is_zero_matrix and sy.trace(proj) == 1)
    q5 = sy.expand(d ** 4 - 3 * d ** 2 + 1)
    q3 = sy.expand(d ** 2 - 1)
    y = sy.Symbol("y", nonnegative=True)
    shifted = (sy.expand(q5.subs(d, sy.sqrt(4 + y))), sy.expand(q3.subs(d, sy.sqrt(4 + y))))
    return {"rank": 1, "norm": str(norm), "expected": str(expected), "identity_ok": bool(ok),
            "even_in_loop_value": True, "q5_in_y": str(shifted[0]), "q3_in_y": str(shifted[1]),
            "positivity_for_delta_ge_2": bool(all(c >= 0 for c in sy.Poly(shifted[0], y).all_coeffs())
                                              and all(c >= 0 for c in sy.Poly(shifted[1], y).all_coeffs()))}


def audit_charged() -> dict:
    committed = C.read_json(C.AUDIT_DIR / "evidence" / "sewing.json")
    rows = []
    mismatch = 0
    by_p = {r["p"]: r for r in committed["charged_through_line_stress"]}
    for p in C.SEW["audit_reproduction_p"]:
        d = 2.0 * math.cos(math.pi / p)
        g = C.compressed(C.loop_gram(6, -d, 2), "gff", -d, 2)
        ref = C.compressed(C.loop_gram(6, d, 2), "gff", d, 2)
        row = {"p": p, "word": "gff", "through": 2, "rank": len(g),
               "inherited_ghosts": C.inertia(C.rev(2) * g)[0],
               "outgoing_sign_ghosts": C.inertia(C.outgoing_sign(2, 2) * g)[0],
               "positive_loop_ghosts": C.inertia(ref)[0]}
        com = by_p[p]
        for key in ("rank", "inherited_ghosts", "outgoing_sign_ghosts", "positive_loop_ghosts", "through", "word"):
            if row[key] != com[key]:
                mismatch += 1
        rows.append(row)
    sym = charged_symbolic()
    exact = committed["charged_exact"]
    if exact["rank"] != sym["rank"] or not sym["identity_ok"]:
        mismatch += 1
    return {"rows": rows, "symbolic": sym, "mismatches": mismatch,
            "committed_file": "exploratory/wave44_audit_x_fusionb_hopf_qlorentz_chiral/evidence/sewing.json",
            "committed_sha256": C.sha256_file(C.AUDIT_DIR / "evidence" / "sewing.json")}


# ---------------------------------------------------------------------------
# 3. Construction validity
# ---------------------------------------------------------------------------
def rel(x: np.ndarray, ref: float) -> float:
    return C.opnorm(x) / max(1.0, ref)


def validity_b(name: str, area: int) -> dict:
    cl = C.gn_classical(*C.PARTICLES[name], C.shells(area))
    lops, kops = cl["L"], cl["K"]
    herm = max(float(np.max(np.abs(x - x.conj().T))) for x in lops + kops)
    g = lops + kops
    worst = 0.0
    for (s, t), pname in zip(C.PAIRS, C.PAIR_NAMES):
        if s >= 3:
            continue                     # [K, K] pairs are exact only below the top shell (stage 1)
        d = g[s] @ g[t] - g[t] @ g[s]
        for c, k in C.target_terms(s, t):
            d = d - c * g[k]
        worst = max(worst, rel(d, C.opnorm(g[s]) * C.opnorm(g[t])))
    k0, rho = cl["k0"], cl["rho"]
    eye = np.eye(cl["dim"])
    c2 = sum(l @ k for l, k in zip(lops, kops))
    c1 = sum(l @ l for l in lops) - sum(k @ k for k in kops)
    below = ~C.top_mask(cl)
    c2_dev = rel(c2 - k0 * rho * eye, abs(k0 * rho))
    c1_dev = rel((c1 - (k0 * k0 - rho * rho - 1.0) * eye)[:, below], abs(k0 * k0 - rho * rho - 1.0))
    c1_top = C.opnorm((c1 - (k0 * k0 - rho * rho - 1.0) * eye)[:, ~below])
    return {"particle": name, "area": area, "dim": cl["dim"], "herm_max": herm,
            "formula_residual": cl["formula_residual"], "ll_lk_pairs_rel": worst, "c2_rel": c2_dev,
            "c1_below_top_rel": c1_dev, "c1_top_shell_defect": c1_top}


def validity_a(name: str, area: int) -> dict:
    p = C.p_of(area)
    part = C.particle(name, C.N_VALID, p, "A")
    h = part["hop"]
    ir = C.ir_mask(part["cl"], C.IR_SINGLE)

    def com(x, y):
        return x @ y - y @ x

    rels = []
    for s in ("A", "B"):
        z, e, f = h[s + "z"], h["E" + s], h["F" + s]
        rels.append(rel((com(z, e) - e)[:, ir], C.opnorm(e[:, ir])))
        rels.append(rel((com(z, f) + f)[:, ir], C.opnorm(f[:, ir])))
        rels.append(rel((com(e, f) - h["q2" + s])[:, ir], C.opnorm(h["q2" + s][:, ir])))
    for x in ("EA", "FA", "Az"):
        for y in ("EB", "FB", "Bz"):
            rels.append(rel(com(h[x], h[y])[:, ir], C.opnorm(h[x]) * C.opnorm(h[y])))
    star = max(float(np.max(np.abs(h[x].conj().T - h[y]))) / max(1.0, float(np.max(np.abs(h[y]))))
               for x, y in (("EA", "FB"), ("FA", "EB"), ("Az", "Bz"), ("qA", "qB"), ("qAi", "qBi")))
    a = h["a"]
    u = h["U"]
    za = (u * C.qbr(a, p, "A")[None, :]) @ u.conj().T
    za1 = (u * C.qbr(a + 1.0, p, "A")[None, :]) @ u.conj().T
    cas = h["FA"] @ h["EA"] + za @ za1
    ja = h["ja"]
    value = complex(C.qbr(ja, p, "A") * C.qbr(ja + 1.0, p, "A"))
    cas_dev = rel((cas - value * np.eye(part["cl"]["dim"]))[:, ir], abs(value))
    return {"particle": name, "area": area, "p": p, "dim": part["cl"]["dim"], "relations_ir_rel_max": max(rels),
            "star_rel_max": star, "q_casimir_ir_rel": cas_dev, "q_casimir_value": [value.real, value.imag]}


def main() -> dict:
    out = {"stage": "s0_baseline"}
    floor = w44_floor()
    out["w44_floor"] = floor
    C.record_decision("S0", "W44 finite-module IR floor reproduced exactly from the weights",
                      "2 max |a - b| over the weights of f, g, gf, gg is the W44 lower bound on the K_z Hermiticity "
                      "defect in every positive inner product; the committed W44 series is 8 at every rung",
                      f"floors f, g, gf, gg = {floor['floors']['f']}, {floor['floors']['g']}, {floor['floors']['gf']}, "
                      f"{floor['floors']['gg']}; max abs dev vs committed = {floor['max_abs_dev_vs_committed']:.1e}")
    charged = audit_charged()
    out["audit_charged"] = charged
    C.record_decision("S0", "W44 audit charged gff sector reproduced at p in {7, 8, 9, 34}",
                      "rank 1, one ghost under the inherited reversal sign and none under the outgoing sign; the "
                      "exact norm (d^4 - 3 d^2 + 1)/(d^2 - 1) = [5]_q/[3]_q is even in the loop value",
                      f"mismatches vs committed evidence = {charged['mismatches']}; symbolic identity ok = "
                      f"{charged['symbolic']['identity_ok']}; [5] = {charged['symbolic']['q5_in_y']}, "
                      f"[3] = {charged['symbolic']['q3_in_y']} with delta^2 = 4 + y")
    rows_b, rows_a = [], []
    for area in C.AREAS:
        for name in ("f", "fbar", "g", "f_rho0", "fbar_rho0"):
            rows_b.append(validity_b(name, area))
        for name in ("f", "g"):
            rows_a.append(validity_a(name, area))
    worst_b = max(max(r["herm_max"], r["formula_residual"], r["ll_lk_pairs_rel"], r["c2_rel"], r["c1_below_top_rel"])
                  for r in rows_b)
    worst_a = max(max(r["relations_ir_rel_max"], r["star_rel_max"], r["q_casimir_ir_rel"]) for r in rows_a)
    out["validity"] = {"B_rows": rows_b, "A_rows": rows_a, "B_max_rel": worst_b, "A_max_rel": worst_a,
                       "construction_validity_max_rel": max(worst_b, worst_a),
                       "B_herm_exact_zero": all(r["herm_max"] == 0.0 for r in rows_b)}
    out["common_summary"] = {"w44_floor_reproduction_max_abs": floor["max_abs_dev_vs_committed"],
                             "audit_charged_reproduction_max_abs": float(charged["mismatches"]),
                             "construction_validity_max_rel": max(worst_b, worst_a)}
    C.record_decision("S0", "construction validity of the truncated principal series (B) and its Curtright-Zachos "
                            "deformation (A)",
                      "B: Hermiticity, the formula values of K_- and of the lower K_z entries, the 12 [L, L] and "
                      "[L, K] pairs and C2 = L.K = k0 rho on the whole truncation, C1 below the top shell; A at 16 "
                      "shells: the 15 defining relations and the q-Casimir [j_A]_q [j_A + 1]_q on the three lowest "
                      "K-types, the Lorentz star on the whole space",
                      f"B max rel = {worst_b:.2e} (Hermiticity exactly 0.0: {out['validity']['B_herm_exact_zero']}); "
                      f"A max rel = {worst_a:.2e}")
    C.write_json(C.RESULTS / "s0_baseline.json", out)
    return out


if __name__ == "__main__":
    res = main()
    print(res["common_summary"])
