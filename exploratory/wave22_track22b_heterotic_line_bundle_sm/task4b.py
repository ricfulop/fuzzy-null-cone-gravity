"""Task 4, amendment A02 (logged in decisions.tsv after the first Task 4 look).

Every C2-PASS model has rank(K) = 3, so the frozen Abelian vacuum (all singlet VEVs zero) keeps a
massless, anomaly-free U(1)_theta (theta . k_a summed = 0, theta . A = 0) under which SM matter is
charged.  Such a vacuum is excluded by fifth-force tests.  This script asks what survives once
theta is broken:

  (1) Universal bound.  theta has no FI term, so its D-flatness needs VEVs of singlets with both
      signs of theta-charge.  Enlarging the VEV set only enlarges the exact lattice.  Hence if,
      for every pair (alpha+, alpha-) of opposite theta-charged downstairs singlets, some QLd, LLe
      or udd instance lies in  Z(1..1) + Lambda_inst + Z A + Z q_alpha+ + Z q_alpha-,  then tier A
      is STOP in every theta-broken vacuum (independent of D/F-flatness details).
  (2) The BCL S(U(4)xU(1)) vacuum: VEVs of the singlets that deform V0 to the monad bundle.
      D-flatness is certified at an exact rational Kahler point; F-flatness is CITED (holomorphic
      monad bundle, arXiv:1404.2767 Sec. 5.3).  U_X(1) charges, B-L, the exact remnant, its action
      on the SM sector and matter parity are computed.
Writes results/task4b.json.
"""
from __future__ import annotations

import json
import os
import sys
from fractions import Fraction
from itertools import product

sys.dont_write_bytecode = True
HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)

import sympy as sp  # noqa: E402

from candidates import AGLP_7862_Z2Z2, BCL_V0  # noqa: E402
from exact_linalg import in_lattice  # noqa: E402
from geometry import dijk_full, slope_vector  # noqa: E402
from lattice_tools import integer_kernel  # noqa: E402
from selection import (anomaly_vector, classify_ops, collect, hd_scenarios, instanton_lattice_rows,  # noqa: E402
                       lattice, operator_instances, remnant_group, tier_a)
from task4 import Y6, matter_parity, singlet_edges, sm_fields  # noqa: E402

DIAG = (1, 1, 1, 1, 1)


def theta_direction(ks):
    K = sp.Matrix([list(k) for k in ks]).T
    M = K.col_join(sp.Matrix([[1] * 5]))
    ns = M.nullspace()
    if len(ns) != 1:
        return None
    v = ns[0]
    den = sp.ilcm(*[sp.fraction(x)[1] for x in v])
    v = [int(x * den) for x in v]
    g = sp.igcd(*v)
    return [x // g for x in v]


def edge_charge(a, b):
    v = [0] * 5
    v[a] += 1
    v[b] -= 1
    return tuple(v)


def dot(a, b):
    return sum(x * y for x, y in zip(a, b))


def sm_sector_constrained(fields, hd, hnf):
    """Does the exact remnant constrain SM-sector monomials beyond hypercharge?
    True iff some hypercharge-neutral integer monomial of SM fields has charge outside the lattice."""
    sm = sm_fields(fields, hd)
    rows = [[Y6[role]] for role, _ in sm]
    ker = integer_kernel(rows)
    bad = []
    for n in ker:
        q = [sum(n[i] * sm[i][1][c] for i in range(len(sm))) for c in range(5)]
        if not in_lattice(q, hnf):
            bad.append({f"{sm[i][0]}{list(sm[i][1])}": n[i] for i in range(len(sm)) if n[i]})
    return (len(bad) > 0), bad[:3]


def pair_bound(ks, fields, theta):
    inst = instanton_lattice_rows(ks)
    A = anomaly_vector(fields)
    tens, fivebars, fives, singlets = collect(fields)
    hds = sorted(hd_scenarios(fivebars))
    edges = singlet_edges(fields)
    charged = [(e, dot(theta, edge_charge(*e))) for e in edges]
    pos = [e for e, c in charged if c > 0]
    neg = [e for e, c in charged if c < 0]
    out = {"theta": theta, "singlet_theta_charges": [[list(e), c] for e, c in charged], "pairs": {}}
    survivors = []
    for hd in hds:
        ops = operator_instances(fields, hd)
        for ep, en in product(pos, neg):
            gens = inst + [A, edge_charge(*ep), edge_charge(*en)]
            hnf = lattice(gens)
            cl = classify_ops(ops, (), hnf)
            v, bad = tier_a(cl)
            out["pairs"][f"hd{list(hd)}_{list(ep)}_{list(en)}"] = {"tier_a": v, "allowed": bad,
                                                                 "remnant": remnant_group(gens)}
            if v == "PASS":
                survivors.append([list(hd), list(ep), list(en)])
    out["n_pairs"] = len(out["pairs"])
    out["survivors"] = survivors
    out["no_theta_breaking_possible"] = (not pos) or (not neg)
    if out["no_theta_breaking_possible"]:
        out["verdict"] = "theta cannot be broken D-flatly by downstairs singlets (one-signed charges)"
    elif not survivors:
        out["verdict"] = "STOP in every theta-broken vacuum"
    else:
        out["verdict"] = "some theta-breaking pairs keep dimension-4 operators exactly forbidden"
    return out


def bcl_vacuum(fields, ks, vev_edges, label):
    """BCL S(U(4)xU(1)) vacuum analysis in the V0 labelling (0-indexed L1..L5)."""
    inst = instanton_lattice_rows(ks)
    A = anomaly_vector(fields)
    P = [edge_charge(*e) for e in vev_edges]
    present = set(tuple(e) for e in singlet_edges(fields))
    gens = inst + [A] + P
    hnf = lattice(gens)
    tens, fivebars, fives, singlets = collect(fields)
    hd = sorted(hd_scenarios(fivebars))[0]
    ops = operator_instances(fields, hd)
    cl = classify_ops(ops, tuple(P), hnf)
    v, bad = tier_a(cl)
    mp, wit = matter_parity(fields, hd, [list(DIAG)] + [list(r) for r in hnf], P)
    cons, cons_ex = sm_sector_constrained(fields, hd, hnf)
    # U_X(1): BCL sign convention Q_X = q . (-1,-1,-1,-1,4) (10 -> -1, 5bar_{a5} -> 3, 1_{a5} -> -5)
    qx = (-1, -1, -1, -1, 4)
    ux = {}
    for f in fields:
        key = f"{f['kind']}:{f['component']}:{f['charge']}"
        ux[key] = dot(qx, f["charge"])
    vev_ux = [dot(qx, p) for p in P]
    inst_ux = sorted(set(dot(qx, r) for r in inst))
    return {
        "label": label, "vev_edges": [list(e) for e in vev_edges],
        "vevs_present_downstairs": all(tuple(e) in present for e in vev_edges),
        "remnant": remnant_group(gens), "tier_a": v, "allowed_dim4": bad, "classified": cl,
        "matter_parity": mp, "matter_parity_violating_monomial": wit,
        "remnant_constrains_sm_beyond_hypercharge": cons, "unconstrained_examples": cons_ex,
        "UX_charges": ux, "UX_of_vevs": vev_ux, "UX_of_instanton_generators": inst_ux,
    }


HYPER = {("10", "Q"): Fraction(1, 6), ("10", "u"): Fraction(-2, 3), ("10", "e"): Fraction(1),
         ("5b", "T"): Fraction(1, 3), ("5b", "D"): Fraction(-1, 2), ("5", "T"): Fraction(-1, 3),
         ("5", "D"): Fraction(1, 2), ("1", "S"): Fraction(0)}
# (number of colours, number of SU(2) components) per left-handed Weyl multiplet component
DIMS = {("10", "Q"): (3, 2), ("10", "u"): (3, 1), ("10", "e"): (1, 1), ("5b", "T"): (3, 1),
        ("5b", "D"): (1, 2), ("5", "T"): (3, 1), ("5", "D"): (1, 2), ("1", "S"): (1, 1)}


def bl_anomalies(fields):
    """U_X(1) and B-L = (4Y - Q_X)/5 charges of the published BCL-V0 spectrum and their anomalies.

    Q_X = q . (-1,-1,-1,-1,4) in BCL's sign convention.  Anomaly coefficients are sums over
    left-handed Weyl fermions of the chiral multiplets (gauginos carry no U(1) charge)."""
    qx = (-1, -1, -1, -1, 4)
    rows = []
    for f in fields:
        key = (f["kind"], f["component"])
        if f["mult"] == 0:
            continue
        x = Fraction(dot(qx, f["charge"]))
        y = HYPER[key]
        bl = (4 * y - x) / 5
        nc, nw = DIMS[key]
        rows.append({"field": f"{f['kind']}:{f['component']}:{f['charge']}", "mult": f["mult"], "Y": y,
                     "QX": x, "BL": bl, "nc": nc, "nw": nw})

    def anom(charge):
        su3 = sum(r["mult"] * r["nw"] * Fraction(1, 2) * r[charge] for r in rows if r["nc"] == 3)
        su2 = sum(r["mult"] * r["nc"] * Fraction(1, 2) * r[charge] for r in rows if r["nw"] == 2)
        dim = [r["mult"] * r["nc"] * r["nw"] for r in rows]
        yy = sum(d * r["Y"] ** 2 * r[charge] for d, r in zip(dim, rows))
        y_qq = sum(d * r["Y"] * r[charge] ** 2 for d, r in zip(dim, rows))
        cubic = sum(d * r[charge] ** 3 for d, r in zip(dim, rows))
        grav = sum(d * r[charge] for d, r in zip(dim, rows))
        return {"SU3^2": str(su3), "SU2^2": str(su2), "Y^2": str(yy), "Y": str(y_qq), "cubic": str(cubic),
                "grav": str(grav)}

    nu_c = sum(r["mult"] for r in rows if r["nc"] == 1 and r["nw"] == 1 and r["Y"] == 0 and r["BL"] != 0)
    table = [{"field": r["field"], "mult": r["mult"], "Y": str(r["Y"]), "QX": str(r["QX"]), "BL": str(r["BL"])}
             for r in rows]
    sm_bl = {r["field"]: str(r["BL"]) for r in rows if r["Y"] != 0 or r["nc"] > 1}
    return {"charges": table, "anomaly_QX": anom("QX"), "anomaly_BL": anom("BL"),
            "n_singlets_with_nonzero_BL": nu_c, "sm_BL_charges": sm_bl}


def bcl_dflat_point():
    """Exact rational Kahler point t with the P_monad D-terms solvable with positive VEVs.

    BCL labels: VEVs 1_{2,1}, 1_{4,1}, 1_{4,3}; mu = -sum c_alpha q_alpha with c > 0 requires
    mu5 = 0, mu2 < 0, mu3 > 0, mu1 + mu2 > 0 (derived from the flow equations; a VEV of the
    singlet of charge e_a - e_b needs mu(L_a) < 0 < mu(L_b), the stable-extension condition).
    """
    dfull = dijk_full({(0, 1, 2): 2, (0, 1, 3): 2, (0, 2, 3): 2, (1, 2, 3): 2}, 4)
    t = [Fraction(2), Fraction(1), Fraction(3), Fraction(2, 3)]
    s = slope_vector(dfull, t)
    mu = [dot(s, k) for k in BCL_V0]
    c1 = -mu[1]
    c2 = mu[0] + mu[1]
    c3 = mu[2]
    recon = [Fraction(0)] * 5
    for c, e in ((c1, (1, 0)), (c2, (3, 0)), (c3, (3, 2))):
        q = edge_charge(*e)
        for i in range(5):
            recon[i] -= c * q[i]
    return {"t": [str(x) for x in t], "s": [str(x) for x in s], "mu": [str(x) for x in mu],
            "vev_squares": [str(c1), str(c2), str(c3)], "all_positive": c1 > 0 and c2 > 0 and c3 > 0,
            "flow_reconstructs_mu": recon == mu, "t_positive": all(x > 0 for x in t),
            "bcl_cone_4_15": {"s.(1,1,-1,-1)": str(dot(s, (1, 1, -1, -1))), "s.(-1,1,0,0)": str(dot(s, (-1, 1, 0, 0))),
                              "s.(1,1,-2,0)": str(dot(s, (1, 1, -2, 0)))}}


def main():
    with open(os.path.join(HERE, "results", "scan.json")) as fh:
        scan = json.load(fh)
    models = dict(AGLP_7862_Z2Z2)
    models["bcl_v0"] = BCL_V0
    res = {"pair_bound": {}}
    for name, ks in models.items():
        passes = scan[name]["c2_pass_configs"]
        if not passes:
            continue
        theta = theta_direction(ks)
        # all C2-PASS configurations share charged content; singlet content can differ: run all
        verdicts = {}
        first = None
        for i, cfg in enumerate(passes):
            pb = pair_bound(ks, cfg["fields"], theta)
            verdicts[pb["verdict"]] = verdicts.get(pb["verdict"], 0) + 1
            if first is None:
                first = pb
        res["pair_bound"][name] = {"by_config_verdicts": verdicts, "first_config": first}
        print(name, "theta", theta, verdicts)
    # BCL S(U(4)xU(1)) vacuum on the published configuration
    pub = scan["bcl_v0"]["published_config"]["fields"]
    res["bcl_na"] = {
        "dflat_point": bcl_dflat_point(),
        "P_monad": bcl_vacuum(pub, BCL_V0, [(1, 0), (3, 0), (3, 2)], "monad VEVs 1_{2,1},1_{4,1},1_{4,3}"),
        "P_BCL_frozen": bcl_vacuum(pub, BCL_V0, [(1, 0), (3, 0), (1, 2), (3, 2)], "frozen P_BCL incl. 1_{2,3}"),
        "B_minus_L": bl_anomalies(pub),
    }
    print("B-L", json.dumps({k: v for k, v in res["bcl_na"]["B_minus_L"].items() if k != "charges"}))
    for k in ("P_monad", "P_BCL_frozen"):
        r = res["bcl_na"][k]
        print(k, r["vevs_present_downstairs"], r["remnant"], r["tier_a"], r["allowed_dim4"], "MP", r["matter_parity"],
              "constrains SM", r["remnant_constrains_sm_beyond_hypercharge"], "UX vevs", r["UX_of_vevs"],
              "UX inst", r["UX_of_instanton_generators"])
        print("   ", {o: r["classified"][o] for o in ("QLd", "LLe", "udd", "LHu", "QQQL", "udue", "mu", "Yu", "Yd", "Ye")})
    print("dflat", res["bcl_na"]["dflat_point"])
    with open(os.path.join(HERE, "results", "task4b.json"), "w") as fh:
        json.dump(res, fh, indent=0, sort_keys=True, allow_nan=False)


if __name__ == "__main__":
    main()
