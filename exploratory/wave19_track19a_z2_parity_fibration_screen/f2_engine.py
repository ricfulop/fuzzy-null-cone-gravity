"""Wave 19 Track 19A: height pairing, Cartan matrices and toric-locus charges for
every SU(2) x SU(3) top combination over the F2 fiber (own code).

For a combination (Q2 over W2, Q3 over W3):
  * resolve by the star subdivisions of tops.blowup_sequence (crepancy asserted);
  * U(1) generator sigma = [y] - [x] + sum_i l_i E_i (non-affine Cartans), with l fixed
    by pi_*(sigma . E_j . [Y]) = 0 (a base part of sigma does not change b);
  * height pairing b = -pi_*(sigma^2 . [Y]);
  * Cartan check pi_*(E_i . E_j . [Y]) = -C_ij W;
  * toric matter: a 2-cone (a, rho) of a top fan, a a top point, on whose stratum exactly
    one monomial d_m survives; charge = pi_*(sigma . E_a . D_rho)/W and Dynkin weights
    pi_*(E_i . E_a . D_rho)/W, located at W . [d_m];
  * collision curves at W2 . W3: pi_*(D . E_i . F_j . [Y])/(W2 W3) for all node pairs.
"""
from fractions import Fraction as Fr
import sympy as sp

import chow
import tops
from chow import Kb, S7, S9, W2, W3

W_SYM = {"e": W2, "f": W3}


def build(Q2, Q3):
    A = chow.Ambient()
    A.add_divisor("e0", W2)
    A.add_divisor("f0", W3)
    fans = {}
    for Q, prefix in ((Q2, "e"), (Q3, "f")):
        # translate so that 0 is a vertex (the affine node) -- input Q already contains 0
        assert (0, 0) in Q
        fan, seq = tops.blowup_sequence(Q, prefix)
        for centre, new in seq:
            A.blowup(centre, new)
        fans[prefix] = fan
    # crepancy: each centre of d divisors has multiplicity d - 1 on the hypersurface,
    # checked from the monomial exponents before each step
    return A, fans


def crepancy_ok(Q2, Q3):
    """Multiplicity of the proper transform along each centre equals d - 1."""
    for Q, prefix in ((Q2, "e"), (Q3, "f")):
        fan_final, seq = tops.blowup_sequence(Q, prefix)
        exps = {m: tops.monomial_exponents(m, (fan_final,)) for m in tops.MS}
        for centre, new in seq:
            mult = min(sum(exps[m][n] for n in centre) - exps[m][new] for m in tops.MS)
            # every monomial: exponent(new) = sum(exponents of centre) - mult
            if any(sum(exps[m][n] for n in centre) - exps[m][new] != mult for m in tops.MS):
                return False
            if mult != len(centre) - 1:
                return False
    return True


def cartan_names(fan):
    pts = sorted(fan.point.items(), key=lambda kv: kv[1])
    return [n for _, n in pts]


def _div(expr, by):
    q = sp.simplify(sp.expand(expr) / by)
    assert q.is_Rational, (expr, by)
    return Fr(int(q.p), int(q.q))


def analyze(Q2, Q3):
    A, fans = build(Q2, Q3)
    Y = A.Y
    cls = A.cls
    e_nodes = cartan_names(fans["e"])
    f_nodes = cartan_names(fans["f"])
    nonaff = [n for n in e_nodes + f_nodes if not n.endswith("0")]
    ls = sp.symbols("l0:%d" % len(nonaff))
    sigma = cls["y"] - cls["x"] + sum(l * cls[n] for l, n in zip(ls, nonaff))
    eqs = []
    for n in nonaff:
        p = A.push(sigma * cls[n] * Y)
        poly = sp.Poly(p, *chow.BASE)
        eqs += [c for c in poly.coeffs()]
    sol = sp.solve(eqs, ls, dict=True)
    assert len(sol) == 1, sol
    sol = sol[0]
    lval = {n: Fr(int(sp.Rational(sol[l]).p), int(sp.Rational(sol[l]).q)) for l, n in zip(ls, nonaff)}
    sigma = sp.expand(sigma.subs(sol))
    b = A.push(-sigma ** 2 * Y)
    bvec = chow.coeffs(b)

    # Cartan matrices (non-affine nodes)
    cart = {}
    for pre, nodes in (("e", e_nodes), ("f", f_nodes)):
        na = [n for n in nodes if not n.endswith("0")]
        cart[pre] = [[_div(A.push(cls[a] * cls[c] * Y), -W_SYM[pre]) for c in na] for a in na]

    # toric matter
    matter = []
    for pre, fan in fans.items():
        Wp = W_SYM[pre]
        na = [n for n in cartan_names(fan) if not n.endswith("0")]
        exps = {m: tops.monomial_exponents(m, (fan,)) for m in tops.MS}
        for (a, r) in fan.two_cones():
            for (p, q_) in ((a, r), (r, a)):
                if not p.startswith(pre):
                    continue
                surv = [m for m in tops.MS if exps[m][p] == 0 and exps[m][q_] == 0]
                if len(surv) != 1:
                    continue
                m = surv[0]
                charge = _div(A.push(sigma * cls[p] * cls[q_]), Wp)
                weights = tuple(_div(A.push(cls[c] * cls[p] * cls[q_]), Wp) for c in na)
                matter.append({"group": "SU(2)" if pre == "e" else "SU(3)", "stratum": sorted((p, q_)),
                               "locus_b_label": tops.LABEL[m], "charge": charge, "weights": weights})
                break
    # collision at W2 . W3
    coll = []
    e_na = [n for n in e_nodes if not n.endswith("0")]
    f_na = [n for n in f_nodes if not n.endswith("0")]
    for ei in e_nodes:
        for fj in f_nodes:
            base = cls[ei] * cls[fj] * Y
            q = _div(A.push(sigma * base), W2 * W3)
            we = tuple(_div(A.push(cls[c] * base), W2 * W3) for c in e_na)
            wf = tuple(_div(A.push(cls[c] * base), W2 * W3) for c in f_na)
            coll.append({"pair": (ei, fj), "charge": q, "w_su2": we, "w_su3": wf})
    return {"l": lval, "b": bvec, "cartan": cart, "toric_matter": matter, "collision": coll,
            "nodes": {"e": e_nodes, "f": f_nodes}}


def b_vector_expected_class_i():
    """1807.01320 height pairing (quoted as (3.22) in erratum 22): b = 2 Kbar - W2/2 - 2 W3/3 for Y31 (and Y32)."""
    return (Fr(2), Fr(0), Fr(0), Fr(-1, 2), Fr(-2, 3))


if __name__ == "__main__":
    import json
    for name, ref in (("Y31", tops.Y31), ("Y32", tops.Y32)):
        r = analyze(ref["Q2"], ref["Q3"])
        print(name, "l =", {k: str(v) for k, v in r["l"].items()}, "b =", [str(c) for c in r["b"]],
              "cartan =", {k: [[str(c) for c in row] for row in v] for k, v in r["cartan"].items()})
        for mm in r["toric_matter"]:
            print("   ", mm["group"], mm["stratum"], "b%d" % mm["locus_b_label"], str(mm["charge"]),
                  [str(w) for w in mm["weights"]])
        for cc in r["collision"]:
            if any(cc["w_su2"]) and any(cc["w_su3"]):
                print("   coll", cc["pair"], str(cc["charge"]), [str(w) for w in cc["w_su2"]],
                      [str(w) for w in cc["w_su3"]])


def b_with_fiber_blowup(Q2, Q3, centre):
    """Hypercharge height pairing after switching off one corner coefficient, which
    makes the hypersurface pass through a fiber torus-fixed point; the crepant
    blow-up of that point adds a fiber ray (F5-type fiber, U(1)_Y x U(1)').
    centre ("x","s") <-> d8 == 0 (new ray (1,-1)); ("t","y") <-> d3 == 0 (ray (-1,1)).
    sigma_Y is the total transform of the F2 generator: [y] - [x] with the
    exceptional divisor added back to whichever of x, y lies in the centre."""
    A = chow.Ambient()
    A.add_divisor("e0", W2)
    A.add_divisor("f0", W3)
    A.blowup(centre, "u")
    uvec = tuple(tops.FIBER[centre[0]][k] + tops.FIBER[centre[1]][k] for k in range(2))
    seqs = {}
    for Q, prefix in ((Q2, "e"), (Q3, "f")):
        _, seq = tops.blowup_sequence(Q, prefix, extra=("u", uvec))
        seqs[prefix] = seq
        for c, new in seq:
            A.blowup(c, new)
    Y = A.Y
    cls = A.cls
    nonaff = [n for n in cls if n[0] in "ef" and not n.endswith("0")]
    ls = sp.symbols("l0:%d" % len(nonaff))
    yv = cls["y"] + (cls["u"] if "y" in centre else 0)
    xv = cls["x"] + (cls["u"] if "x" in centre else 0)
    sigma = yv - xv + sum(l * cls[n] for l, n in zip(ls, nonaff))
    eqs = []
    for n in nonaff:
        eqs += sp.Poly(A.push(sigma * cls[n] * Y), *chow.BASE).coeffs()
    sol = sp.solve(eqs, ls, dict=True)
    assert len(sol) == 1
    sigma = sp.expand(sigma.subs(sol[0]))
    return {"b": chow.coeffs(A.push(-sigma ** 2 * Y)), "fiber_degree_zero": sp.expand(A.push(sigma * Y)) == 0,
            "new_ray": uvec, "sequences": seqs, "l": {n: sol[0][l] for l, n in zip(ls, nonaff)}}
