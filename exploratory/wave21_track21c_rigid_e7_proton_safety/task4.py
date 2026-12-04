"""Task 4: unification, massless hypercharge, vector-like exotics, LSP stability, flagged checks -> task4.json.

* Bulk (133) spectrum per coset from HRR (flux.n_bulk) on the 36 Table-1 slots; vector-like pairs
  min(n, nbar) and chiral excess n - nbar per slot; one-loop Delta b_i of all vector-like pairs
  (GUT-normalized U(1)), and whether they assemble into complete SU(5) multiplets.
* Massless hypercharge: the dP6 embedding of the restricted ambient classes (instantons.DP6) and
  C_rem = x3 - x4 orthogonal to all of them (exact integers; Lean theorem hypercharge_massless).
* LSP stability from the certified remnant classes (stated separately, T003 item 7).
"""
from __future__ import annotations

import json
from fractions import Fraction as Fr

import flux as fx
import instantons as ins
import lattice as lt
import tier_a as ta

COSETS = {"P0": dict(fx.P0, copy="A"), "B45": ta.B45, "C45": ta.C45}
DIMS = {"(1,2)": (1, 2), "(3,1)": (3, 1), "(3b,1)": (3, 1), "(3,2)": (3, 2), "(3b,2)": (3, 2), "(1,1)": (1, 1)}


def delta_b(rep, y, mult):
    d3, d2 = DIMS[rep]
    t3 = Fr(1, 2) if d3 == 3 else Fr(0)
    t2 = Fr(1, 2) if d2 == 2 else Fr(0)
    return (Fr(3, 5) * Fr(y) ** 2 * d3 * d2 * mult, t2 * d3 * mult, t3 * d2 * mult)


def spectrum(name):
    spec = COSETS[name]
    phi = fx.flux_matrix(**{k: spec[k] for k in ("n", "phi5", "phi6")})
    slots = []
    for (rep, y, b), _ in fx.TABLE1:
        slots.append({"rep": rep, "Y": str(y), "b456": list(b), "n": fx.n_bulk(phi, b, y)})
    pairs = []
    db = [Fr(0)] * 3
    for i in range(0, len(slots), 2):
        a, c = slots[i], slots[i + 1]
        assert all(Fr(x).denominator == 1 for x in (a["n"], c["n"])), (a, c)
        vl = min(a["n"], c["n"])
        if vl < 0:
            vl = Fr(0)
        d = delta_b(a["rep"], a["Y"], 2 * vl)        # a pair R + Rbar counts both members
        db = [x + y for x, y in zip(db, d)]
        pairs.append({"rep": a["rep"], "Y": a["Y"], "b456": a["b456"], "n": int(a["n"]), "nbar": int(c["n"]),
                      "vectorlike_pairs": int(vl), "chiral_excess": int(a["n"] - c["n"]),
                      "negative_multiplicity": bool(a["n"] < 0 or c["n"] < 0)})
    by_rep = {}
    for p in pairs:
        key = "%s_%s" % (p["rep"], p["Y"])
        by_rep[key] = by_rep.get(key, 0) + p["vectorlike_pairs"]
    split = (db[0] != db[1]) or (db[1] != db[2])
    return {"pairs": pairs, "vectorlike_pairs_by_rep": by_rep, "total_vectorlike_pairs": sum(by_rep.values()),
            "delta_b_vectorlike": [str(x) for x in db], "delta_b1_minus_b2": str(db[0] - db[1]),
            "delta_b2_minus_b3": str(db[1] - db[2]),
            "complete_su5_multiplets": not split,
            "any_negative_multiplicity": any(p["negative_multiplicity"] for p in pairs)}


def lsp(name):
    spec = COSETS[name]
    gens = lt.lattice_generators(fx.flux_matrix(**{k: spec[k] for k in ("n", "phi5", "phi6")}))
    lat = lt.ChargeLattice(gens)
    ops = lt.operators(spec["copy"])
    cls = {k: [int(x) for x in lat.cls(lt.dynkin456(v))] for k, v in ops.items()}
    rpv_odd = ("QLd", "LLe", "udd", "LHu")
    rpv_even = ("Y_QuHu", "Y_QdHd", "Y_LeHd", "mu_HuHd", "QQQL", "uude")
    order = int(lat.order)
    odd_classes = {k: cls[k] for k in rpv_odd}
    even_classes = {k: cls[k] for k in rpv_even}
    half = [0, 0, order // 2] if order % 2 == 0 else None
    matter_parity_like = (half is not None and all(v == half for v in odd_classes.values())
                          and all(v == [0, 0, 0] for v in even_classes.values()))
    return {"group_order": order, "odd_operator_classes": odd_classes, "even_operator_classes": even_classes,
            "singlet_classes": {k: cls[k] for k in ("S1", "S2", "nuc")},
            "acts_as_matter_parity_on_checked_MSSM_operators": matter_parity_like}


def main(path="task4.json"):
    assert ins.dp6_check()
    crem = (0, 0, 0, 1, -1, 0, 0)
    hyper = {"dp6_images": {k: list(v) for k, v in ins.DP6.items()},
             "C_rem": list(crem), "C_rem_dot_images": [ins.dp6_dot(ins.DP6[k], crem) for k in range(5)],
             "C_rem_squared": ins.dp6_dot(crem, crem), "C_rem_dot_K": ins.dp6_dot(crem, ins.K_DP6),
             "status": "CERTIFIED: C_rem is orthogonal to every restricted ambient class, so the hypercharge flux on C_rem does not lift to a Stuckelberg mass (paper's mechanism; exact integers, Lean hypercharge_massless)"}
    out = {"massless_hypercharge": hyper,
           "tree_level_unification": {"status": "CITED", "source": "2401.00040: all SM gauge factors from the single E7 stack on Sigma, alpha_i^-1 = tau_Sigma at the KK scale (up to flux-induced threshold corrections, not computed)"},
           "spectrum": {k: spectrum(k) for k in COSETS},
           "lsp": {k: lsp(k) for k in COSETS},
           "flagged_not_run": ["G4 + c2/2 integrality of the frozen flux cosets (F002 assumed)",
                               "point-fibre screen of the E7 fibration (erratum 26)",
                               "D3 tadpole beyond the vertical + remainder count (N_D3 = chi/24 - 49 for B45/C45 = 0, P0 = 13; no orientifold or fibral contribution checked)"]}
    t1 = fx.table1_check(fx.flux_matrix(**fx.P0))
    out["P0_table1_reproduced"] = all(w == g for *_, w, g in t1)
    with open(path, "w") as f:
        json.dump(out, f, indent=1, sort_keys=True, allow_nan=False)
        f.write("\n")
    return out


if __name__ == "__main__":
    o = main()
    for k, v in o["spectrum"].items():
        print(k, v["vectorlike_pairs_by_rep"], v["total_vectorlike_pairs"], v["delta_b_vectorlike"], v["complete_su5_multiplets"],
              "neg", v["any_negative_multiplicity"])
        print("   chiral", [(p["rep"], p["Y"], p["b456"], p["chiral_excess"]) for p in v["pairs"] if p["chiral_excess"]])
    for k, v in o["lsp"].items():
        print(k, v)
    print(o["P0_table1_reproduced"])
