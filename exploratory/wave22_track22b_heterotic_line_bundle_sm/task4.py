"""Task 4: S(U(1)^5) selection rules, exact discrete remnant, tier-A C4 and matter parity.

Reads results/scan.json; writes results/task4.json.  Rules frozen in DESIGN_GATE.md section 5.
"""
from __future__ import annotations

import json
import os
import sys

sys.dont_write_bytecode = True
HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)

from candidates import AGLP_7862_Z2Z2, BCL_V0  # noqa: E402
from lattice_tools import integer_kernel, scc_edges  # noqa: E402
from selection import (anomaly_vector, classify_ops, collect, hd_scenarios, instanton_lattice_rows,  # noqa: E402
                       lattice, lattice_rank, operator_instances, remnant_group, tier_a)
from exact_linalg import in_lattice, rank_q  # noqa: E402

DIAG = (1, 1, 1, 1, 1)
# 6Y for the SM components (conjugate fields u, d, e are the left-handed antiquarks/antileptons)
Y6 = {"Q": 1, "u": -4, "e": 6, "d": 2, "L": -3, "Hu": 3, "Hd": -3, "S": 0}


def singlet_edges(fields):
    edges = []
    for f in fields:
        if f["kind"] == "1" and f["mult"] > 0:
            q = f["charge"]
            a = q.index(1)
            b = q.index(-1)
            if (a, b) not in edges:
                edges.append((a, b))
    return edges


def edge_charge(a, b):
    v = [0] * 5
    v[a] += 1
    v[b] -= 1
    return tuple(v)


def content_key(fields):
    return tuple(sorted((f["kind"], f["component"], tuple(f["charge"]), f["mult"]) for f in fields if f["kind"] != "1"))


def sm_fields(fields, hd_sector):
    """SM field list (role, charge) with H_d taken as one doublet of hd_sector."""
    tens, fivebars, fives, singlets = collect(fields)
    out = []
    for s, d in tens.items():
        for comp in ("Q", "u", "e"):
            if d[comp]:
                out.append((comp, s))
    for s, d in fivebars.items():
        if d["T"]:
            out.append(("d", s))
        nL = d["D"] - (1 if s == hd_sector else 0)
        if nL > 0:
            out.append(("L", s))
        if s == hd_sector:
            out.append(("Hd", s))
    for s, d in fives.items():
        if d["D"]:
            out.append(("Hu", s))
    for s in singlets:
        out.append(("S", s))
    return out


def matter_parity(fields, hd_sector, lattice_rows, vev_charges=()):
    """Frozen rule (DESIGN_GATE.md section 5): matter fields Q, u, e, d, L odd; Higgs and VEV'd
    singlets even; every other singlet sector may carry either parity.  Matter parity survives iff
    some choice of those free parities makes the parity function vanish on
        K = {n : sum n_f q_f in Lambda, sum n_f Y_f = 0}.
    K mod 2 is spanned by a Z-basis of K, so this is a GF(2) linear system.  Returns
    (exact?, witness) where the witness is an element of K whose parity is odd for every choice."""
    sm = sm_fields(fields, hd_sector)
    vev = {tuple(v) for v in vev_charges}
    fixed = {"Q": 1, "u": 1, "e": 1, "d": 1, "L": 1, "Hu": 0, "Hd": 0}
    free_idx = [i for i, (role, q) in enumerate(sm) if role == "S" and tuple(q) not in vev]
    rows = []
    for role, q in sm:
        rows.append(list(q) + [Y6[role]])
    for lr in lattice_rows:
        rows.append([-x for x in lr] + [0])
    ker = integer_kernel(rows)
    nf = len(sm)
    # each kernel vector gives the GF(2) equation  sum_free n_s x_s = sum_fixed n_i p_i  (mod 2)
    eqs = []
    for n in ker:
        lhs = [n[i] % 2 for i in free_idx]
        rhs = sum(n[i] * fixed.get(sm[i][0], 0) for i in range(nf)) % 2
        eqs.append([lhs, rhs, [x for x in n[:nf]]])
    piv_row = 0
    for col in range(len(free_idx)):
        pr = next((r for r in range(piv_row, len(eqs)) if eqs[r][0][col]), None)
        if pr is None:
            continue
        eqs[piv_row], eqs[pr] = eqs[pr], eqs[piv_row]
        for r in range(len(eqs)):
            if r != piv_row and eqs[r][0][col]:
                eqs[r] = [[(a + b) % 2 for a, b in zip(eqs[r][0], eqs[piv_row][0])],
                          (eqs[r][1] + eqs[piv_row][1]) % 2,
                          [a + b for a, b in zip(eqs[r][2], eqs[piv_row][2])]]
        piv_row += 1
    for lhs, rhs, comb in eqs:
        if not any(lhs) and rhs:
            mono = {f"{sm[i][0]}{list(sm[i][1])}": comb[i] for i in range(nf) if comb[i]}
            return False, mono
    return True, None


def analyse_config(ks, fields, extra_vev=()):
    inst = instanton_lattice_rows(ks)
    A = anomaly_vector(fields)
    tens, fivebars, fives, singlets = collect(fields)
    hds = sorted(hd_scenarios(fivebars))
    edges = singlet_edges(fields)
    pmax = [edge_charge(a, b) for (a, b) in scc_edges(edges)]
    gens0 = inst + [A]
    hnf0 = lattice(gens0)
    out = {"A": list(A), "A_in_span_of_inst": rank_q([list(DIAG)] + [list(r) for r in inst] + [list(A)]) == lattice_rank(inst),
           "A_in_lattice_of_inst": in_lattice(list(A), lattice(inst)),
           "remnant_P0": remnant_group(gens0), "lattice_P0": hnf0,
           "singlet_edges": edges, "P_max": [list(p) for p in pmax],
           "remnant_Pmax": remnant_group(gens0 + pmax), "hd_scenarios": {}}
    hnfmax = lattice(gens0 + pmax)
    for hd in hds:
        ops = operator_instances(fields, hd)
        cl0 = classify_ops(ops, (), hnf0)
        clm = classify_ops(ops, tuple(pmax), hnfmax)
        v0, bad0 = tier_a(cl0)
        mp0, w0 = matter_parity(fields, hd, [list(DIAG)] + [list(r) for r in hnf0])
        mpm, wm = matter_parity(fields, hd, [list(DIAG)] + [list(r) for r in hnfmax], pmax)
        out["hd_scenarios"][str(list(hd))] = {
            "P0": cl0, "Pmax": clm, "tier_a_P0": v0, "tier_a_P0_allowed": bad0,
            "tier_a_Pmax": tier_a(clm)[0], "matter_parity_P0": mp0, "matter_parity_P0_witness": w0,
            "matter_parity_Pmax": mpm, "matter_parity_Pmax_witness": wm,
            "ops_examples_exact_allowed_P0": {k: [list(map(list, s)) for s, q in ops[k] if in_lattice(list(q), hnf0)][:3]
                                             for k in ("QLd", "LLe", "udd", "LHu", "QQQL", "udue")},
        }
    return out


def real_proton(entry):
    """Frozen real-proton-safety rule applied to one H_d scenario of the specified vacuum (P = empty)."""
    c = entry["P0"]
    if any(c[k]["pertP"] > 0 for k in ("QLd", "LLe", "udd")):
        return "FAIL", "dimension-4 operator allowed perturbatively"
    if any(c[k]["pertP"] > 0 for k in ("QQQL", "udue")):
        return "FAIL", "dimension-5 operator allowed perturbatively with unsuppressed coefficient"
    if entry["tier_a_P0"] != "PASS":
        return "OPEN", "tier A not passed (dimension-4 allowed only non-perturbatively)"
    if any(c[k]["exact"] > 0 for k in ("QQQL", "udue")):
        return "OPEN", "dimension-5 allowed only by the exact (non-perturbative) rule; size needs stabilized moduli"
    return "PASS_CONDITIONAL", "dim-4 and dim-5 exactly forbidden; dim-6 gauge channel needs M_X (assumption)"


def main():
    with open(os.path.join(HERE, "results", "scan.json")) as fh:
        scan = json.load(fh)
    models = dict(AGLP_7862_Z2Z2)
    models["bcl_v0"] = BCL_V0
    res = {}
    for name, ks in models.items():
        passes = scan[name]["c2_pass_configs"]
        entry = {"n_c2_pass": len(passes)}
        if not passes:
            entry["tier_a"] = "STOP (no C2 vacuum)"
            entry["inst_rows"] = [list(r) for r in instanton_lattice_rows(ks)]
            entry["remnant_inst_only"] = remnant_group(instanton_lattice_rows(ks))
            res[name] = entry
            continue
        groups = {}
        for i, cfg in enumerate(passes):
            key = content_key(cfg["fields"])
            groups.setdefault(key, []).append(i)
        entry["n_distinct_charged_contents"] = len(groups)
        analyses = []
        first_pass = None
        for i, cfg in enumerate(passes):
            a = analyse_config(ks, cfg["fields"])
            verdicts = {hd: s["tier_a_P0"] for hd, s in a["hd_scenarios"].items()}
            rec = {"index": i, "w2": cfg["w2"], "chis": cfg["chis"], "tier_a_by_hd": verdicts,
                   "remnant_P0": a["remnant_P0"], "n_singlet_edges": len(a["singlet_edges"]),
                   "remnant_Pmax": a["remnant_Pmax"]}
            analyses.append(rec)
            if first_pass is None and any(v == "PASS" for v in verdicts.values()):
                first_pass = i
        spec = first_pass if first_pass is not None else 0
        detail = analyse_config(ks, passes[spec]["fields"])
        for hd, s in detail["hd_scenarios"].items():
            s["real_proton"] = real_proton(s)
        entry.update({
            "inst_rows": [list(r) for r in instanton_lattice_rows(ks)],
            "tier_a": "PASS" if first_pass is not None else "STOP",
            "specified_vacuum": {"config_index": spec, "w2": passes[spec]["w2"], "chis": passes[spec]["chis"],
                                 "kahler_point": "FI-zero point from tasks12.json", "singlet_vevs": "all zero"},
            "specified_detail": detail,
            "per_config": analyses,
            "tier_a_pass_fraction": sum(1 for r in analyses if any(v == "PASS" for v in r["tier_a_by_hd"].values())),
        })
        res[name] = entry
        hd0 = list(detail["hd_scenarios"].keys())
        print(name, entry["tier_a"], "configs passing tier A:", entry["tier_a_pass_fraction"], "/", len(passes),
              "remnant P0:", detail["remnant_P0"], "A:", detail["A"], "Hd:", hd0,
              [(hd, s["tier_a_P0_allowed"], s["real_proton"][0], s["matter_parity_P0"]) for hd, s in detail["hd_scenarios"].items()])
    with open(os.path.join(HERE, "results", "task4.json"), "w") as fh:
        json.dump(res, fh, indent=0, sort_keys=True, allow_nan=False)


if __name__ == "__main__":
    main()
