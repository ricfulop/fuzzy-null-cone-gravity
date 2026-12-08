"""Stage 1: six-generator q-Lorentz Hopf structure and the 15 Lorentz commutators.

For 3D-A (q = exp(i pi/p)), 3D-B (q = exp(-pi/p)) and the diagnostic 3D-B1 (q = exp(-1/p)) at all ten
areas (p = floor(A/4) + 2), with dense double-precision matrices:
  * the 15 defect operators [G_s, G_t] - (classical right-hand side) on f, g, g (x) f and g (x) g
    (two-particle via the coproduct), their operator norms, and the 40-digit closed forms
    (deformed pairs: max |delta(a) + delta(b)| or max |delta(a) - delta(b)| over weights, delta(x) = x - [2x]/2;
    the other eleven pairs: 0);
  * Hopf closure (15 defining relations on coproduct images) on g (x) g, g (x) f, f (x) fbar,
    Dirac (x) Dirac, g (x) g (x) f, g (x) f (x) fbar, f (x) f (x) f;
  * coassociativity on the three-particle modules;
  * R-matrix intertwining R Delta(X) = Delta^op(X) R (R = R_A (R_B)_21^-1) on g (x) g, g (x) f, f (x) f,
    f (x) fbar and the quantum Yang-Baxter equation on f (x) f (x) f, g (x) f (x) fbar, g (x) g (x) f;
  * star-structure compatibility of the coproduct for the Lorentz star (invariant form [[0, 1], [1, 0]])
    and the compact star (standard form) in both orientations (Delta and Delta^op);
  * diagnostics: braiding eigenvalues on f (x) f and g (x) g, and the 3D-A secondary-level series.
Writes results/s1_hopf_comm15.json.
"""
from __future__ import annotations

import math

import common as C  # noqa: E402
import mpmath as mp
import numpy as np

AREAS = C.AREAS
COMM_MODULES = {"f": ("f",), "g": ("g",), "gf": ("g", "f"), "gg": ("g", "g")}
CLOSURE_MODULES = (("g", "g"), ("g", "f"), ("f", "fbar"), ("dirac", "dirac"), ("g", "g", "f"), ("g", "f", "fbar"),
                   ("f", "f", "f"))
TRIPLES = (("g", "g", "f"), ("g", "f", "fbar"), ("f", "f", "f"))
R_PAIRS = (("g", "g"), ("g", "f"), ("f", "f"), ("f", "fbar"))
STAR_MODULES = ("dirac", "g")


def norm2(m) -> float:
    return C.opnorm(m)


def module_of(names, p, kind, assoc="left"):
    if len(names) == 1:
        return C.particle(names[0], p, kind)
    return C.product(names, p, kind, assoc)


@mp.workdps(40)
def closed_forms(m: dict, p: int, kind: str) -> dict:
    """40-digit closed-form norms of the 15 defect operators on a module with weights (a_u, b_u)."""
    wa, wb = C.weights(m)
    cache = {}

    def dl(x):
        key = round(2 * x)
        if key not in cache:
            cache[key] = C.delta_mp(mp.mpf(key) / 2, p, kind)
        return cache[key]

    plus = max(abs(dl(a) + dl(b)) for a, b in zip(wa, wb))
    minus = max(abs(dl(a) - dl(b)) for a, b in zip(wa, wb))
    worst = max(abs(dl(a)) + abs(dl(b)) for a, b in zip(wa, wb))
    out = {}
    for s, t in C.PAIRS:
        name = f"{C.GEN_NAMES[s]},{C.GEN_NAMES[t]}"
        if name in ("Lx,Ly", "Kx,Ky"):
            out[name] = plus
        elif name in ("Lx,Ky", "Ly,Kx"):
            out[name] = minus
        else:
            out[name] = mp.mpf(0)
    out["worst"] = worst
    return out


def comm15_row(kind: str, area: int, p: int) -> dict:
    row = {"area": area, "p": p}
    exact_max = 0.0
    cf_max = 0.0
    for label, names in COMM_MODULES.items():
        m = module_of(names, p, kind)
        defects = C.defect_ops(m)
        cf = closed_forms(m, p, kind)
        numeric = {name: norm2(d) for name, d in defects.items()}
        for name, val in numeric.items():
            cf_max = max(cf_max, abs(val - float(cf[name])))
            if not C.pair_is_deformed(name):
                exact_max = max(exact_max, val)
        deformed_numeric = {n: v for n, v in numeric.items() if C.pair_is_deformed(n)}
        row[label] = {"worst_closed_form": float(cf["worst"]), "worst_numeric": max(numeric.values()),
                      "deformed_numeric": deformed_numeric, "exact_max_numeric": max(v for n, v in numeric.items()
                                                                                     if not C.pair_is_deformed(n)),
                      "deformed_pairs_above_1e-14": sorted(n for n, v in numeric.items() if v > 1e-14)}
    row["exact_commutators_max_abs"] = exact_max
    row["closed_form_max_abs"] = cf_max
    return row


def rel(res, ref) -> float:
    return norm2(res) / max(1.0, norm2(ref))


def closure_residual(m: dict, p: int, kind: str) -> float:
    worst = 0.0
    for sec in ("A", "B"):
        z, e, f = m[sec + "z"], m["E" + sec], m["F" + sec]
        target = np.diag([C.qnum(2.0 * w, p, kind) for w in np.diag(z).real])
        worst = max(worst, rel(z @ e - e @ z - e, e), rel(z @ f - f @ z + f, f), rel(e @ f - f @ e - target, target))
    for xa in ("EA", "FA", "Az"):
        for xb in ("EB", "FB", "Bz"):
            worst = max(worst, rel(m[xa] @ m[xb] - m[xb] @ m[xa], m[xa]))
    return worst


def r_check(n1: str, n2: str, p: int, kind: str) -> dict:
    m1, m2 = C.particle(n1, p, kind), C.particle(n2, p, kind)
    d1, d2 = m1["Az"].shape[0], m2["Az"].shape[0]
    perm = C.flip(d1, d2)
    r = C.r_double(m1, m2, p, kind)
    d12 = C.coprod(m1, m2, p, kind)
    d21 = C.coprod(m2, m1, p, kind)
    nr = norm2(r)
    worst = 0.0
    for key in C.KEYS:
        op = perm.T @ d21[key] @ perm
        worst = max(worst, norm2(r @ d12[key] - op @ r) / (nr * max(norm2(d12[key]), 1e-300)))
    return {"pair": f"{n1}{n2}", "intertwining_rel": worst, "r_norm": nr}


def qybe(names, p: int, kind: str) -> float:
    m1, m2, m3 = (C.particle(n, p, kind) for n in names)
    d1, d2, d3 = (m["Az"].shape[0] for m in (m1, m2, m3))
    r12 = np.kron(C.r_double(m1, m2, p, kind), np.eye(d3))
    r23 = np.kron(np.eye(d1), C.r_double(m2, m3, p, kind))
    swap = np.kron(np.eye(d1), C.flip(d2, d3))
    r13 = swap.T @ np.kron(C.r_double(m1, m3, p, kind), np.eye(d2)) @ swap
    lhs = r12 @ r13 @ r23
    rhs = r23 @ r13 @ r12
    return norm2(lhs - rhs) / (norm2(r12) * norm2(r13) * norm2(r23))


def lorentz_form(name: str, p: int, kind: str) -> np.ndarray:
    m = C.particle(name, p, kind)
    n = m["Az"].shape[0] // 2
    g = np.zeros((2 * n, 2 * n))
    g[:n, n:] = np.eye(n)
    g[n:, :n] = np.eye(n)
    res = C.invariance_residual(m, C.STAR_LORENTZ, g)
    if res > 1e-12:
        raise AssertionError(f"[[0,1],[1,0]] is not Lorentz-invariant on {name}: {res}")
    return g


def star_check(name: str, p: int, kind: str) -> dict:
    """Coalgebra compatibility of the Lorentz and compact stars on name (x) name, both orientations."""
    m = C.particle(name, p, kind)
    d = m["Az"].shape[0]
    perm = C.flip(d, d)
    dd = C.coprod(m, m, p, kind)
    out = {}
    for star_name, star, g in (("lorentz", C.STAR_LORENTZ, lorentz_form(name, p, kind)),
                               ("compact", C.STAR_COMPACT, np.eye(d))):
        gg = np.kron(g, g)
        ggi = np.linalg.inv(gg)
        compat = anti = 0.0
        for key in C.KEYS:
            starred = ggi @ dd[key].conj().T @ gg
            img = dd[star[key]]
            compat = max(compat, norm2(starred - img))
            anti = max(anti, norm2(starred - perm.T @ img @ perm))
        out[star_name] = {"compatible": compat, "anti_compatible": anti}
    return out


def braid_eigs(name: str, p: int, kind: str) -> dict:
    m = C.particle(name, p, kind)
    d = m["Az"].shape[0]
    br = C.flip(d, d) @ C.r_double(m, m, p, kind)
    ev = np.linalg.eigvals(br)
    mods = np.abs(ev)
    phases = np.angle(ev)
    near_minus_one = int(np.sum(np.abs(ev + 1.0) < 1e-9))
    return {"min_modulus": float(mods.min()), "max_modulus": float(mods.max()),
            "max_phase_dev_from_0_or_pi": float(np.max(np.minimum(np.abs(phases), np.abs(np.abs(phases) - math.pi)))),
            "eigenvalues_equal_to_minus_one": near_minus_one, "dim": d * d}


def hopf_row(kind: str, area: int, p: int) -> dict:
    closure = max(closure_residual(module_of(names, p, kind), p, kind) for names in CLOSURE_MODULES)
    coassoc = 0.0
    for names in TRIPLES:
        left = module_of(names, p, kind, "left")
        right = module_of(names, p, kind, "right")
        coassoc = max(coassoc, max(norm2(left[k] - right[k]) for k in C.KEYS))
    rchecks = [r_check(a, b, p, kind) for a, b in R_PAIRS]
    qy = max(qybe(t, p, kind) for t in TRIPLES)
    stars = {name: star_check(name, p, kind) for name in STAR_MODULES}
    row = {"area": area, "p": p, "closure_rel": closure, "coassociativity_abs": coassoc,
           "r_matrix_rel": max(r["intertwining_rel"] for r in rchecks), "r_checks": rchecks, "qybe_rel": qy,
           "star": stars}
    for star_name in ("lorentz", "compact"):
        for orient in ("compatible", "anti_compatible"):
            row[f"{star_name}_{orient}"] = max(stars[n][star_name][orient] for n in STAR_MODULES)
    row["braid_ff"] = braid_eigs("f", p, kind)
    row["braid_gg"] = braid_eigs("g", p, kind)
    return row


def slope(values, areas) -> float:
    xs = [math.log(a) for a in areas[-4:]]
    ys = [math.log(v) for v in values[-4:]]
    mx, my = sum(xs) / 4, sum(ys) / 4
    return sum((x - mx) * (y - my) for x, y in zip(xs, ys)) / sum((x - mx) ** 2 for x in xs)


def main() -> dict:
    out: dict = {"stage": "s1_hopf_comm15"}
    for kind in C.KINDS:
        comm_rows, hopf_rows = [], []
        for area in AREAS:
            p = C.p_primary(area)
            comm_rows.append(comm15_row(kind, area, p))
            hopf_rows.append(hopf_row(kind, area, p))
        gg = [r["gg"]["worst_closed_form"] for r in comm_rows]
        gf = [r["gf"]["worst_closed_form"] for r in comm_rows]
        lor_c = max(r["lorentz_compatible"] for r in hopf_rows)
        lor_a = max(r["lorentz_anti_compatible"] for r in hopf_rows)
        block = {
            "comm15_rows": comm_rows, "hopf_rows": hopf_rows,
            "gg_worst_by_rung": gg, "gf_worst_by_rung": gf,
            "g_worst_by_rung": [r["g"]["worst_closed_form"] for r in comm_rows],
            "f_worst_by_rung": [r["f"]["worst_closed_form"] for r in comm_rows],
            "gg_slope": slope(gg, AREAS), "gf_slope": slope(gf, AREAS),
            "gg_times_p2_top": gg[-1] * C.p_primary(AREAS[-1]) ** 2,
            "exact_commutators_max_abs": max(r["exact_commutators_max_abs"] for r in comm_rows),
            "closed_form_max_abs": max(r["closed_form_max_abs"] for r in comm_rows),
            "closure_residual_max": max(r["closure_rel"] for r in hopf_rows),
            "coassociativity_residual_max": max(r["coassociativity_abs"] for r in hopf_rows),
            "r_matrix_residual_max": max(r["r_matrix_rel"] for r in hopf_rows),
            "qybe_residual_max": max(r["qybe_rel"] for r in hopf_rows),
            "lorentz_star_compatible_max": lor_c, "lorentz_star_anti_compatible_max": lor_a,
            "lorentz_star_orientation": "compatible" if lor_c <= lor_a else "anti_compatible",
            "star_hopf_residual": min(lor_c, lor_a),
            "compact_star_compatible_max": max(r["compact_compatible"] for r in hopf_rows),
            "compact_star_anti_compatible_max": max(r["compact_anti_compatible"] for r in hopf_rows),
            "lorentz_star_wrong_orientation_by_rung": [max(r["lorentz_compatible"], r["lorentz_anti_compatible"])
                                                       for r in hopf_rows],
            "compact_star_wrong_orientation_by_rung": [max(r["compact_compatible"], r["compact_anti_compatible"])
                                                       for r in hopf_rows],
            "braid_ff_minus_one_eigenvalues": max(r["braid_ff"]["eigenvalues_equal_to_minus_one"] for r in hopf_rows),
            "braid_ff_modulus_range": [min(r["braid_ff"]["min_modulus"] for r in hopf_rows),
                                       max(r["braid_ff"]["max_modulus"] for r in hopf_rows)],
        }
        out[kind] = block
    sec = []
    for area in AREAS:
        p2 = C.level_secondary(area) + 2
        m = C.product(("g", "g"), p2, "A")
        sec.append({"area": area, "p2": p2, "gg_worst_closed_form": float(closed_forms(m, p2, "A")["worst"]),
                    "gg_worst_numeric": max(norm2(d) for d in C.defect_ops(m).values())})
    out["A_secondary_level"] = {"rows": sec, "slope": slope([r["gg_worst_closed_form"] for r in sec], AREAS)}
    C.write_json(C.RESULTS / "s1_hopf_comm15.json", out)
    a, b = out["A"], out["B"]
    C.record_decision("S1", "15 commutators: closed-form series gate, dense numerics verify them at every rung",
                      "the defect operators are diagonal in the weight basis, so their norms are maxima of "
                      "|delta(a) +- delta(b)| over weights, which 40-digit arithmetic gives exactly; dense double "
                      "matrices on f, g, gf, gg check every pair",
                      f"A gg top={a['gg_worst_by_rung'][-1]:.4e} slope={a['gg_slope']:.4f}; B gg top="
                      f"{b['gg_worst_by_rung'][-1]:.4e} slope={b['gg_slope']:.4f}; eleven exact pairs max="
                      f"{max(a['exact_commutators_max_abs'], b['exact_commutators_max_abs']):.1e}; numeric vs closed "
                      f"form max={max(a['closed_form_max_abs'], b['closed_form_max_abs']):.1e}")
    C.record_decision("S1", "Lorentz-star coalgebra orientation read off per design",
                      "a *-structure is Hopf-compatible if (* x *) Delta = Delta *, and anti-compatible if the "
                      "flipped coproduct appears; both are recorded and the gate takes the orientation that holds",
                      f"A: compatible {a['lorentz_star_compatible_max']:.1e}, anti {a['lorentz_star_anti_compatible_max']:.1e}; "
                      f"B: compatible {b['lorentz_star_compatible_max']:.1e}, anti {b['lorentz_star_anti_compatible_max']:.1e}")
    return out


if __name__ == "__main__":
    res = main()
    for kind in C.KINDS:
        blk = res[kind]
        print(kind, "gg top", blk["gg_worst_by_rung"][-1], "slope", blk["gg_slope"], "gf top", blk["gf_worst_by_rung"][-1],
              "gg*p^2", blk["gg_times_p2_top"])
        print("   exact", blk["exact_commutators_max_abs"], "cf", blk["closed_form_max_abs"], "closure",
              blk["closure_residual_max"], "coassoc", blk["coassociativity_residual_max"], "R", blk["r_matrix_residual_max"],
              "qybe", blk["qybe_residual_max"])
        print("   lorentz compat", blk["lorentz_star_compatible_max"], "anti", blk["lorentz_star_anti_compatible_max"],
              "compact compat", blk["compact_star_compatible_max"], "anti", blk["compact_star_anti_compatible_max"])
        print("   braid -1 count", blk["braid_ff_minus_one_eigenvalues"], "modulus", blk["braid_ff_modulus_range"])
    print("secondary slope", res["A_secondary_level"]["slope"])
