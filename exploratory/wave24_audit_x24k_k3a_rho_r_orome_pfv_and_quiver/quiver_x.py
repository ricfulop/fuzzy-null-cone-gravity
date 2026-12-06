"""Probe 2: the orientifold FI count at a collapsed del Pezzo, recomputed independently.

Counting lemma (no trace input). A fractional-brane quiver at S = dP_n has
n + 3 nodes (rank K_0(S)); F_0 has 4. Under the orientifold every node is
fixed (SO/Sp, no U(1), no FI term) or sits in an image pair (one U(N), with
zeta_i' = -zeta_i, so sum_i N_i zeta_i = 0 holds identically on the pair).
The FI map therefore has rank at most the number of pairs,
floor(number of nodes / 2). The rho = r stencil needs r = rho(S) = n + 1
(F_0: 2) independent D-term directions, so it is possible only if
floor((n + 3) / 2) >= n + 1, i.e. n <= 1: P^2, F_0, dP_1.

Trace sub-claim (24K). If the orientifold acts on K_0(S) (x) Q as
sigma^* o (dual) with sigma^* = id on Pic(S), the charge parity is
(+, -, +) on the (D7, D5, D3) pieces and the trace is 2 - rho(S) = 1 - n.
An unsigned permutation of the fractional-brane nodes has trace equal to
the number of fixed nodes, which is >= 0; 24K reads trace < 0 as
incompatible with an invariant heart at dP_2 and dP_3.

Controls. Every control below is a fixed-point (dimer point-reflection)
orientifold. Such involutions act on the mesons by signs only and keep the
mesonic U(1)^3 (0707.0298 section 3.2; 2007.14749 section 4), so they are
torus elements: they fix every toric divisor and act as the identity on
Pic of every compact exceptional surface. The (+, -, +) prediction is then
the same for every orientifold of a given geometry, yet:
* PdP3c (Picard rank 4) has 2 fixed nodes (trace +2) against -2;
* C^2/Z_2 x C has 2 fixed nodes (0707.0298 Table 3) or 0 fixed nodes
  (Table 4) for the same predicted trace 0.
So the node trace is not fixed by sigma^* on K_0, and the trace step is
REFUTED as an obstruction (the unsigned-permutation algebra is correct, but
its premises fail in published examples). The counting lemma never uses it.

Scope boundary. 1304.0022 places two dP_0's exchanged by the involution
(sigma(S) = S' != S, h11_- > 0) and finds two FI parameters, one of them
set by an odd modulus b_2. That is the known escape from the cap; it needs
h11_- > 0, which the Lefschetz count excludes on orome and aule.
"""

import json
import sys
import time

import guard_x

SURFACES = [("P2", 0), ("F0", None), ("dP1", 1), ("dP2", 2), ("dP3", 3), ("dP4", 4), ("dP5", 5),
            ("dP6", 6), ("dP7", 7), ("dP8", 8)]

# Published orientifolded quivers used as controls; every ID verified through alphaXiv.
# charges: the compact (D7, D5, D3) classes of the fractional-brane lattice; the
# (+, -, +) trace prediction under sigma^* = id is D7 - D5 + D3.
LITERATURE = [
    {"arxiv": "0707.0298", "ref": "Franco, Hanany, Krefl, Park, Uranga, Vegh, Dimers and Orientifolds, Table 5",
     "geometry": "C3/Z3 (local dP0), fixed-point orientifold", "nodes": 3, "fixed": 1, "pairs": 1,
     "gauge_group": "SO x U or Sp x U", "charges": {"D7": 1, "D5": 1, "D3": 1}},
    {"arxiv": "1706.06128", "ref": "Cicoli et al., Global Orientifolded Quivers with Inflation",
     "geometry": "dP0 quiver in a compact orientifold", "nodes": 3, "fixed": 1, "pairs": 1,
     "gauge_group": "SO/USp x SU", "charges": {"D7": 1, "D5": 1, "D3": 1}},
    {"arxiv": "2007.14749", "ref": "Antinucci, Mancani, Riccioni, Infrared Duality in Unoriented Pseudo del Pezzo",
     "geometry": "PdP3c, fixed-point orientifolds Omega_1 and Omega_2", "nodes": 6, "fixed": 2, "pairs": 2,
     "gauge_group": "SO x SU x SU x Sp (Omega_1) or Sp x SU x SU x SO (Omega_2)",
     "charges": {"D7": 1, "D5": 4, "D3": 1}},
    {"arxiv": "0707.0298", "ref": "Franco, Hanany, Krefl, Park, Uranga, Vegh, Dimers and Orientifolds, Table 3",
     "geometry": "C2/Z2 x C, fixed-point orientifold, first embedding", "nodes": 2, "fixed": 2, "pairs": 0,
     "gauge_group": "Sp x Sp or Sp x SO", "charges": {"D7": 0, "D5": 1, "D3": 1}},
    {"arxiv": "0707.0298", "ref": "Franco, Hanany, Krefl, Park, Uranga, Vegh, Dimers and Orientifolds, Table 4",
     "geometry": "C2/Z2 x C, fixed-point orientifold, second embedding", "nodes": 2, "fixed": 0, "pairs": 1,
     "gauge_group": "U", "charges": {"D7": 0, "D5": 1, "D3": 1}},
]

# Outside the lemma's scope (sigma(S) != S): the known way to more FI terms.
SCOPE_BOUNDARY = [
    {"arxiv": "1304.0022", "ref": "Cicoli, Krippendorf, Mayrhofer, Quevedo, Valandro, D3/D7 Branes at Singularities",
     "geometry": "two dP0 exchanged by the involution", "sigma_fixes_S": False, "h11_minus_positive": True,
     "fi_parameters": 2, "fi_sources": "one even Kahler modulus and one odd modulus b2"},
]


def surface_row(name, n):
    nodes = 4 if name == "F0" else n + 3
    r = 2 if name == "F0" else n + 1
    trace_hyp = 0 if name == "F0" else 1 - n     # 1 - rho + 1 under sigma^* = id
    cap = nodes // 2
    return {"surface": name, "nodes": nodes, "picard_rank_r": r, "image_pair_cap": cap,
            "cap_meets_r": cap >= r, "cap_deficit": max(0, r - cap),
            "trace_if_sigma_trivial_on_pic": trace_hyp,
            "fixed_nodes_if_trace_hypothesis": trace_hyp if trace_hyp >= 0 else None,
            "pairs_if_trace_hypothesis": (nodes - trace_hyp) // 2 if trace_hyp >= 0 else None}


def literature_rows():
    out = []
    for row in LITERATURE:
        ch = row["charges"]
        pred = ch["D7"] - ch["D5"] + ch["D3"]
        node_trace = row["fixed"]                     # unsigned permutation: fixed nodes
        out.append(dict(row, node_trace=node_trace, trace_prediction=pred,
                        consistent_with_trace_claim=node_trace == pred,
                        rank_k0=ch["D7"] + ch["D5"] + ch["D3"],
                        rank_k0_is_nodes=ch["D7"] + ch["D5"] + ch["D3"] == row["nodes"],
                        fi_rank_cap=row["pairs"], pairs_plus_fixed_is_nodes=2 * row["pairs"] + row["fixed"] == row["nodes"]))
    return out


def same_geometry_split(lit):
    """Geometries with one predicted trace but different fixed-node counts across published orientifolds."""
    seen = {}
    for row in lit:
        key = row["geometry"].split(",")[0]
        seen.setdefault(key, set()).add((row["trace_prediction"], row["node_trace"]))
    return sorted(k for k, v in seen.items() if len({p for p, _ in v}) == 1 and len({n for _, n in v}) > 1)


def targets(stencil_path="outputs/stencil_ranks.json", h11=93):
    st = json.load(open(stencil_path))
    rows = {}
    for key, block in st["stencil"].items():
        for s, t in block["targets"].items():
            name = t["surface"]
            n = int(name[2:]) if name.startswith("dP") else (0 if name == "P2" else None)
            cap = surface_row(name, n)["image_pair_cap"]
            r = t["picard_rank_r"]
            rank = {k: v["neutral_rank"] for k, v in t["ranks"].items()}
            rows[f"{key}:{s}"] = {
                "S": int(s), "surface": name, "r": r, "image_pair_cap": cap, "required_neutral": h11 - r,
                "neutral": rank,
                "combined_with_cap": {k: v + min(r, cap) for k, v in rank.items()},
                "rank_obstructed_per_target_cf_deleted": rank["per_target_cf_deleted"] < h11 - r,
                "fi_cap_obstructed": cap < r,
                "coupled_bound_per_target": rank["per_target"] + min(r, cap),
            }
    return rows


def main(out_path="outputs/quiver_lemma.json"):
    gate = guard_x.gate()
    cpu0, wall0 = guard_x.cpu_seconds(), time.time()
    surf = [surface_row(*s) for s in SURFACES]
    lit = literature_rows()
    result = {
        "gate": gate,
        "surfaces": surf,
        "allowed_by_cap": [s["surface"] for s in surf if s["cap_meets_r"]],
        "literature_controls": lit,
        "trace_claim_counterexamples": [f"{r['arxiv']} ({r['geometry'].split(',')[0]})"
                                        for r in lit if not r["consistent_with_trace_claim"]],
        "same_prediction_different_node_trace": same_geometry_split(lit),
        "controls_are_torus_involutions": True,
        "scope_boundary_controls": SCOPE_BOUNDARY,
        "targets": targets(),
    }
    with open(out_path, "w") as handle:
        json.dump(result, handle, indent=1, sort_keys=True, allow_nan=False)
        handle.write("\n")
    guard_x.ledger("quiver_x", cpu0, wall0, "FI cap lemma, literature controls, per-target bounds")
    return result


if __name__ == "__main__":
    res = main(*(sys.argv[1:2]))
    print("allowed", res["allowed_by_cap"], "counterexamples", res["trace_claim_counterexamples"])
    for k, v in res["targets"].items():
        print(k, v["surface"], v["r"], v["image_pair_cap"], v["neutral"], v["coupled_bound_per_target"])
