"""Summarize measurements and apply the preregistered binary verdict."""
from math import isclose

import numpy as np

from audit import AREAS
from verdict import reduce


def max_comm(row):
    return max(row["comm15"].values())


def tail_behavior(states):
    series = {pair: [row["comm15"][pair] for row in states] for pair in states[0]["comm15"]}
    result = {}
    for key, values in series.items():
        tail = values[-4:]
        result[key] = None if max(tail) < 2e-12 else float(np.polyfit(
            np.log(AREAS[-4:]), np.log(tail), 1)[0])
    return result


def digest(data, algebra, custody, baseline):
    ladder, triples = data["ladder"], data["triples"]
    datasets = {}
    for d in ("A", "B"):
        for n in "gf":
            datasets[d+"_"+n] = [ladder[str(a)][d][n] for a in AREAS]
        for word in ("gg", "gf"):
            datasets[d+"_"+word] = [ladder[str(a)][d]["pairs"][word] for a in AREAS]
        for word in ("ggg", "ggf", "gff"):
            datasets[d+"_"+word] = [triples[str(a)][d][word] for a in AREAS]
    comms = {key: dict(low=max_comm(rows[0]), high=max_comm(rows[-1]),
                       max_boost_star=max(row["boost_star"] for row in rows),
                       tail_log_slopes=tail_behavior(rows))
             for key, rows in datasets.items()}
    ta = {d: dict(count=len(rows), min_ratio=min(r["ratio"] for r in rows),
                  max_residual=max(r["residual"] for r in rows))
          for d, rows in data["theorem_a"].items()}
    edge = [ladder[str(a)]["B"]["edge"] for a in AREAS]
    q1_word = data["sewing"]["q1"]["gff"]
    p_top = str(AREAS[-1])
    core_parts = ("g", "f", "gg", "gf")
    flags = {
        "hermiticity_rounding": all(comms[d+"_"+w]["max_boost_star"] <= 2e-14
                                   for d in "AB" for w in core_parts),
        "all_core_commutators": all(s is None or -2.15 < s < -1.85
                                    for d in "AB" for w in core_parts
                                    for s in comms[d+"_"+w]["tail_log_slopes"].values()),
        "edge": isclose(edge[0]["norm"], 28.4375, abs_tol=1e-10) and
                max(row["relative_residual"] for row in edge) < 1e-12,
        "chirality": all(ladder[str(a)][d]["weyl"]["nullity"] == 0 for a in AREAS for d in "AB") and
                     abs(ladder[p_top]["A"]["gap"]-1) < 1e-6,
        "charged_gff": q1_word["rank"] == 1 and q1_word["outgoing_ghosts"] == 0 and
                       isclose(q1_word["diagram_norm"], 5/3, abs_tol=1e-12),
        "area": abs(data["area"]["top_exponent"]-0.995649) < 5e-7 and
                data["area"]["first_rung_gluing_exact"],
        "theorem_a": all(v["count"] == 360 and abs(v["min_ratio"]-1.894) < 5e-4 and
                         v["max_residual"] < 2e-12 for v in ta.values()),
    }
    complete = (all(len(algebra[p][d]["products"]) == 4 for p in ("34", "16386") for d in ("A", "B"))
                and len(data["triple_braids"]) == 3 and len(data["rho"]["34"]) == 5 and len(triples) == 10)
    amendments = {
        "finite_cross_relation": algebra["34"]["A"]["highest_weight"]["cross_diagonal"] > 1,
        "exchange_norm": data["pairing"]["34"]["full_defect"] > 1,
        "rho_zero_gap": data["rho"]["34"]["0"]["A"]["gap"] == 0,
        "cutoff_sensitive_centrality": max(data["rho"]["34"]["1"]["A"]["centrality"]["5"].values()) > 1e-4,
    }
    custody_ok = (all(custody["source_freeze_parity"].values()) and custody["lineage_verified"] and
                  custody["source_tree_unchanged"] and custody["own_freeze_parity"] and
                  custody["source_files"] == custody["source_mirror_files"] ==
                  custody["source_worktree_and_mirror_matches"] == 39 and
                  all(v == 1 for v in custody["ancestry_exit"].values()))
    evidence = dict(custody=bool(custody_ok), replay=bool(baseline["reproduce_exit"] == 0
                     and baseline["pytest_passed"] == 61 and baseline["lean"]["mutations_killed"] == 73),
                    finite_core=all(flags.values()), extension_complete=bool(complete),
                    extension_amendment=any(amendments.values()))
    return dict(verdict=reduce(evidence), evidence=evidence, finite_core_checks=flags,
                extension_amendments=amendments, commutators=comms, theorem_a=ta,
                edge_first=edge[0], edge_last=edge[-1],
                edge_residual_max=max(row["relative_residual"] for row in edge))
