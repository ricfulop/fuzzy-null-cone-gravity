"""Task 1 (tier A): exact remnant verdict with certificates, from the frozen scans.

Writes tier_a.json: P0 (paper flux) and P20 data, per-scan summaries (box 8 frozen, box 10
frozen stability, boxes 12/14 and n<=7 exploratory probe, AMD002), the passing cosets, and
integer certificates (membership witnesses and Smith characters) consumed by lean/Track21C.lean.
"""
from __future__ import annotations

import collections
import json
import sys
import time
from fractions import Fraction as Fr

import flux as fx
import lattice as lt
import scan as sc

H = Fr(1, 2)
B45 = {"copy": "B", "n": (0, -H, 2, -3 * H), "phi5": (-1, -1, 6, -1), "phi6": (0, -5 * H, 5, 3 * H)}
C45 = {"copy": "C", "n": (0, -H, 2, -3 * H), "phi5": (-1, -1, 6, -1), "phi6": (-1, 3 * H, 1, -5 * H)}
KEY_OPS = ("QLd", "LLe", "udd", "LHu", "mu_HuHd", "Y_QuHu", "Y_QdHd", "Y_LeHd", "Y_LHunu",
           "QQQL", "uude", "TuTd", "TuTdp", "TupTd", "TupTdp", "TuQQ", "TdQL", "S1", "S2", "nuc", "S1S2")


def characters(lat):
    """Smith characters: (y, m) with y.g = 0 mod m on every generator; one per invariant > 1."""
    out = []
    for i, d in enumerate(lat.invariants):
        if d != 1:
            y = [int(x) for x in lat.U[i]]
            for g in lat.gens:
                assert d == 0 or sum(a * b for a, b in zip(y, g)) % d == 0
            out.append({"y": y, "modulus": d})
    return out


def certificate(phi, copy):
    lat = lt.ChargeLattice(lt.lattice_generators(phi))
    ops = lt.operators(copy)
    a = {k: lt.dynkin456(ops[k]) for k in KEY_OPS}
    chars = characters(lat)
    cert = {"generators_sigma_E1_E2_F_sigmaA": lat.gens, "invariants": lat.invariants,
            "unimodular_U": lat.U, "unimodular_V": lat.V, "smith_D": lat.D,
            "characters": chars, "charges": {k: list(v) for k, v in a.items()},
            "membership": {}}
    for k, v in a.items():
        w = lat.witness(v)
        if w is not None:
            cert["membership"][k] = {"in_L": True, "witness": w}
        else:
            vals = [{"y": c["y"], "modulus": c["modulus"],
                     "value": sum(p * q for p, q in zip(c["y"], v)) % c["modulus"] if c["modulus"] else
                     sum(p * q for p, q in zip(c["y"], v))} for c in chars]
            cert["membership"][k] = {"in_L": False, "character_values": vals}
    # differences used by the coincidence argument
    diffs = {"QLd_minus_mu": [x - y for x, y in zip(a["QLd"], a["mu_HuHd"])],
             "LHu_minus_2mu": [x - 2 * y for x, y in zip(a["LHu"], a["mu_HuHd"])],
             "QQQL_plus_mu": [x + y for x, y in zip(a["QQQL"], a["mu_HuHd"])]}
    cert["differences"] = {k: {"vector": v, "witness": lat.witness(v)} for k, v in diffs.items()}
    return cert, lt.tier_a(phi, copy)


def coset_report(name, spec):
    phi = fx.flux_matrix(spec["n"], spec["phi5"], spec["phi6"])
    cert, ta = certificate(phi, spec["copy"])
    rows = fx.primitivity_rows(spec["n"], spec["phi5"], spec["phi6"])
    u = fx.primitive_ray(rows)
    return {
        "name": name, "copy": spec["copy"],
        "n": [str(x) for x in spec["n"]], "phi5": [str(x) for x in spec["phi5"]], "phi6": [str(x) for x in spec["phi6"]],
        "theta_rows_456": [[int(x) for x in fx.theta(phi)[i]] for i in (3, 4, 5)],
        "tadpole_vertical": str(fx.tadpole_vertical(phi)), "tadpole_total": str(fx.tadpole_vertical(phi) + fx.tadpole_remainder()),
        "N_D3": str(49 - fx.tadpole_vertical(phi) - fx.tadpole_remainder()),
        "primitive_u": [str(x) for x in u] if u else None,
        "chi56": {"Q": str(fx.chi56(phi, fx.Q_B)), **{"dc_" + k: str(fx.chi56(phi, v)) for k, v in fx.COPIES.items()},
                  **{k: str(fx.chi56(phi, v)) for k, v in fx.SINGLETS_56.items()}},
        "meets_F003": (fx.chi56(phi, fx.Q_B) == 3 and fx.chi56(phi, fx.COPIES[spec["copy"]]) == 3
                       and all(fx.chi56(phi, fx.COPIES[c]) == 0 for c in fx.COPIES if c != spec["copy"])
                       and fx.chi133(phi, fx.hd_b(spec["copy"])) == 0),
        "group": ta["group"], "order": ta["order"],
        "classes": {k: list(v) for k, v in ta["classes"].items() if k in KEY_OPS},
        "forbidden": ta["forbidden"], "yukawas_allowed": ta["yukawas_allowed"],
        "mu_class": list(ta["mu_class"]), "mu_direct_allowed": ta["mu_direct_allowed"],
        "coincident_with_mu_subgroup": ta["coincident_with_mu_subgroup"],
        "tier_a_pass": ta["tier_a_pass"], "certificate": cert,
    }


def classify(cosets):
    cats = collections.Counter()
    for c in cosets:
        if c["order"] == 0:
            cats["off_target_rank2_massless_U1"] += 1
        elif c["tier_a_pass"]:
            cats["pass"] += 1
        elif not c["forbidden_all"]:
            cats["fail_some_dim4_or_LHu_allowed_exactly"] += 1
        elif c["coincident_any"]:
            cats["fail_coincidence_with_mu"] += 1
        else:
            cats["fail_other"] += 1
    return dict(cats)


def run_scans():
    out = {}
    plan = [("box8_frozen", 8, 4), ("box10_frozen_stability", 10, 4),
            ("box12_probe", 12, 4), ("box14_probe", 14, 4), ("box14_n7_probe", 14, 7)]
    for label, bp, bn in plan:
        t0 = time.process_time()
        res, stats = sc.scan(bn=bn, bp=bp)
        cpu = time.process_time() - t0
        passes = [c for c in res if c["tier_a_pass"]]
        out[label] = {
            "box_phi": bp, "box_n": bn, "stats": stats, "n_cosets": len(res),
            "by_copy": dict(collections.Counter(c["copy"] for c in res)),
            "groups": dict(collections.Counter(json.dumps(c["invariants"]) for c in res)),
            "categories": classify(res), "n_pass": len(passes),
            "passes": [{k: c[k] for k in ("copy", "n", "phi5", "phi6", "tadpole_vertical", "u", "invariants")}
                       for c in passes],
            "cpu_seconds": round(cpu, 1),
        }
        if label in ("box8_frozen", "box10_frozen_stability"):
            out[label]["cosets"] = res
    return out


def main(path="tier_a.json"):
    t0 = time.process_time()
    scans = run_scans()
    p0 = coset_report("P0", {"copy": "A", **fx.P0})
    p20 = coset_report("P20", {"copy": "A", **fx.P20})
    b45 = coset_report("B45", B45)
    c45 = coset_report("C45", C45)
    extra = []
    for p in scans["box10_frozen_stability"]["passes"]:
        spec = {"copy": p["copy"], "n": tuple(Fr(x) for x in p["n"]), "phi5": tuple(Fr(x) for x in p["phi5"]),
                "phi6": tuple(Fr(x) for x in p["phi6"])}
        r = coset_report("pass_" + p["copy"] + "_" + "_".join(p["phi5"]) + "__" + "_".join(p["phi6"]), spec)
        extra.append({k: r[k] for k in ("name", "copy", "n", "phi5", "phi6", "tadpole_vertical", "N_D3", "group",
                                        "classes", "tier_a_pass", "primitive_u")})
    verdict = {
        "tier_A": "PASS" if scans["box8_frozen"]["n_pass"] > 0 else "STOP",
        "paper_coset_P0": "STOP (Z6 remnant; RPV class = mu class, LHu class = 2 mu class)",
        "witness_cosets": ["B45", "C45"],
        "conditions": [
            "G003 integral Lefschetz: the axion and instanton lattice is spanned by the toric divisors of B",
            "F002 quantization coset of App. B (other H4 cosets out of scope)",
            "instanton charges are the vertical E3 charges Theta_{i,D}; fibral or other non-ambient sectors could enlarge L",
            "G4 + c2/2 integrality, the point-fibre screen (erratum 26) and the D3 tadpole beyond the count are flagged, not run",
            "every passing coset saturates the tadpole: vertical 45 + remainder 4 = chi/24 = 49, so N_D3 = 0",
        ],
    }
    cosets = {lab: scans[lab].pop("cosets") for lab in ("box8_frozen", "box10_frozen_stability")}
    data = {"verdict": verdict, "P0": p0, "P20": p20, "B45": b45, "C45": c45, "box10_passes": extra,
            "scans": scans, "cpu_seconds_total": round(time.process_time() - t0, 1)}
    with open(path, "w", encoding="utf-8") as fh:
        json.dump(data, fh, indent=1, allow_nan=False)
        fh.write("\n")
    with open(path.replace(".json", "_cosets.json"), "w", encoding="utf-8") as fh:
        json.dump(cosets, fh, separators=(",", ":"), allow_nan=False)
        fh.write("\n")
    return data


if __name__ == "__main__":
    d = main(sys.argv[1] if len(sys.argv) > 1 else "tier_a.json")
    print(json.dumps(d["verdict"], indent=1))
    for k in ("P0", "P20", "B45", "C45"):
        r = d[k]
        print(k, r["group"], "meets_F003", r["meets_F003"], "pass", r["tier_a_pass"], "N_D3", r["N_D3"],
              "mu_class", r["mu_class"], {o: r["classes"][o] for o in ("QLd", "LHu", "mu_HuHd", "QQQL")})
    for lab, s in d["scans"].items():
        print(lab, s["n_cosets"], s["categories"], s["cpu_seconds"])
    print("cpu", d["cpu_seconds_total"])
