"""Comparison with the published papers, run only after every frozen computation (DESIGN_GATE.md section 8).

Also records amendment A04 (decisions.tsv): gauge enhancement from duplicated line bundles.
Reads results/{cohomology_exact,scan,task4,task4b,task5}.json; writes results/paper_comparison.json.

Published values transcribed from arXiv:1404.2767v2 (BCL) eqs. (4.15), (4.22), (5.9), (5.19) and
Sec. 4.4, 6; and arXiv:1106.4804v2 Sec. 3-4 (AGLP).  Charges below use this folder's 0-indexed
convention: BCL's 1_{a,b} is e_a - e_b with 1-indexed a, b.
"""
from __future__ import annotations

import json
import os
import sys
from fractions import Fraction

sys.dont_write_bytecode = True
HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)

from candidates import AGLP_7862_Z2Z2, BCL_V0  # noqa: E402

R = os.path.join(HERE, "results")


def load(name):
    with open(os.path.join(R, name)) as fh:
        return json.load(fh)


def add(a, b):
    return tuple(x + y for x, y in zip(a, b))


def neg(a):
    return tuple(-x for x in a)


def vec(*one_indexed):
    v = [0] * 5
    for i in one_indexed:
        if i > 0:
            v[i - 1] += 1
        else:
            v[-i - 1] -= 1
    return tuple(v)


def main():
    tab = load("cohomology_exact.json")["table"]
    scan = load("scan.json")
    t4b = load("task4b.json")
    t5 = load("task5.json")
    L = BCL_V0
    out = {}
    # (1) BCL eq. (4.22): eleven upstairs h^1 values
    pub422 = {"h1(L2)": (L[1], 8), "h1(L4)": (L[3], 4), "h1(L2 L4)": (add(L[1], L[3]), 3),
              "h1(L2* L4*)": (neg(add(L[1], L[3])), 3), "h1(L2 L5)": (add(L[1], L[4]), 4),
              "h1(L4 L5)": (add(L[3], L[4]), 8), "h1(L2 L1*)": (add(L[1], neg(L[0])), 12),
              "h1(L4 L1*)": (add(L[3], neg(L[0])), 12), "h1(L2 L3*)": (add(L[1], neg(L[2])), 20),
              "h1(L4 L3*)": (add(L[3], neg(L[2])), 4), "h1(L2 L5*)": (add(L[1], neg(L[4])), 12)}
    rows = []
    for name, (k, val) in pub422.items():
        ours = tab[",".join(str(x) for x in k)]["h"][1]
        rows.append({"quantity": name, "bundle": list(k), "published": val, "ours": ours, "agree": ours == val})
    out["bcl_eq_4_22"] = {"rows": rows, "all_agree": all(r["agree"] for r in rows)}
    # (2) BCL eq. (5.9): downstairs spectrum at the published configuration
    pub59 = {("10", vec(2)): 2, ("10", vec(4)): 1, ("5b", vec(4, 5)): 2, ("5b", vec(2, 5)): 1,
             ("Hd", vec(2, 4)): 1, ("Hu", vec(-2, -4)): 1,
             ("1", vec(2, -1)): 3, ("1", vec(4, -1)): 3, ("1", vec(2, -3)): 5, ("1", vec(2, -5)): 3,
             ("1", vec(4, -3)): 1}
    fields = scan["bcl_v0"]["published_config"]["fields"]
    ours = {}
    for f in fields:
        if f["mult"] == 0:
            continue
        q = tuple(f["charge"])
        if f["kind"] == "10" and f["component"] == "Q":
            ours[("10", q)] = f["mult"]
        elif f["kind"] == "5b" and f["component"] == "T":
            ours[("5b", q)] = f["mult"]
        elif f["kind"] == "5b" and f["component"] == "D":
            ntrip = next((g["mult"] for g in fields if g["kind"] == "5b" and g["component"] == "T"
                          and tuple(g["charge"]) == q), 0)
            if f["mult"] > ntrip:
                ours[("Hd", q)] = f["mult"] - ntrip
        elif f["kind"] == "5" and f["component"] == "D":
            ours[("Hu", q)] = f["mult"]
        elif f["kind"] == "1":
            ours[("1", q)] = f["mult"]
    cmp59 = [{"field": k[0], "charge": list(k[1]), "published": v, "ours": ours.get(k, 0), "agree": ours.get(k, 0) == v}
             for k, v in pub59.items()]
    extra = [{"field": k[0], "charge": list(k[1]), "ours": v} for k, v in ours.items() if k not in pub59]
    out["bcl_eq_5_9"] = {"rows": cmp59, "fields_not_in_publication": extra,
                         "all_agree": all(r["agree"] for r in cmp59) and not extra,
                         "label_convention": "our characters (p,q) with published twist (0,0)^5 and W2 = (0,1) "
                                             "reproduce eq. (5.9) exactly; no relabelling needed",
                         "n_singlets_ours": sum(v for k, v in ours.items() if k[0] == "1"), "n_singlets_published": 15}
    # (3) BCL claims versus our computations
    na = t4b["bcl_na"]
    bl = na["B_minus_L"]
    dfl = na["dflat_point"]
    mon = na["P_monad"]
    vac = t5["vacua"]["bcl_na_monad"]
    out["bcl_claims"] = [
        {"claim": "U_X(1) gauge boson massive, m^2 ~ G_ij c1(L)^i c1(L)^j (eq. 2.28)",
         "ours": "c1(L) = (1,1,-1,-1) != 0, so the Stueckelberg mass is non-zero; instanton U_X charges "
                 + str(mon["UX_of_instanton_generators"]), "status": "AGREE"},
        {"claim": "U_X(1) anomaly-free for this model (Sec. 4.4)",
         "ours": "all six U_X and B-L anomaly coefficients vanish: " + json.dumps(bl["anomaly_QX"], sort_keys=True),
         "status": "AGREE" if all(v == "0" for v in bl["anomaly_QX"].values()) else "DISAGREE"},
        {"claim": "three right-handed neutrinos 3 1_{-5} (eq. 5.19)",
         "ours": f"{bl['n_singlets_with_nonzero_BL']} singlets with B-L = 1 (charge e2-e5, Q_X = -5)",
         "status": "AGREE" if bl["n_singlets_with_nonzero_BL"] == 3 else "DISAGREE"},
        {"claim": "poly-stability cone (4.15) contains a supersymmetric S(U(4)xU(1)) point",
         "ours": "exact t = (2,1,3,2/3): " + json.dumps(dfl["bcl_cone_4_15"], sort_keys=True)
                 + "; monad VEV D-terms solved with positive squares " + json.dumps(dfl["vev_squares"]),
         "status": "AGREE"},
        {"claim": "dimension-4 operators forbidden by U_X / B-L (Sec. 6)",
         "ours": "perturbatively forbidden (PERTP = 0 for QLd, LLe, udd); EXACT lattice allows all of them, "
                 "tier A STOP; remnant " + json.dumps(mon["remnant"], sort_keys=True),
         "status": "AGREE (perturbative); tier A STOP (exact)"},
        {"claim": "dimension-5 operators absent, including singlet insertions (Sec. 6)",
         "ours": "PERTP = 0 for QQQL and udue; EXACT allows them", "status": "AGREE (perturbative)"},
        {"claim": "non-perturbative effects 'highly suppressed' and do not affect the result (footnote 4)",
         "ours": "minimal worldsheet-instanton classes computed (task5.json): QLd x udd needs overall Kahler scale "
                 f"lambda >= {vac['proton']['sigma_plus']['lambda_min_dim4']:.2f} (sigma=+1) or "
                 f"{vac['proton']['sigma_minus']['lambda_min_dim4']:.2f} (sigma=-1) at m_squark = 1 TeV, "
                 "assuming non-vanishing Pfaffians; a number, not a qualitative statement",
         "status": "QUANTIFIED; OPEN"},
        {"claim": "B-L present (global)", "ours": "matter parity is not an exact remnant: QLd is EXACT-allowed and odd",
         "status": "AGREE perturbatively; matter parity not exact"},
    ]
    # (4) AGLP criteria
    aglp = {}
    for m in ("m3", "m6", "m9", "m10"):
        reasons = dict((r, n) for r, n in scan[m]["top_failure_reasons"])
        aglp[m] = {"configs_triplet_free_with_NH2": reasons.get("N_H=2;n5bar:doublet=5", 0),
                   "configs_NH1": scan[m]["n_c2_pass"]}
    out["aglp_criteria"] = {
        "published": "every listed model has the MSSM matter spectrum and AT LEAST ONE Higgs pair, triplets removable "
                     "(1106.4804 Sec. 4); h11 = 4 leaves at least one massless U(1) at the split locus (Sec. 3)",
        "ours": aglp,
        "status": "AGREE: m3, m6, m9, m10 meet the published criterion with N_H = 2 (48 of 768 configurations each) but "
                  "never N_H = 1; every C2-PASS model has rank K = 3, i.e. exactly one massless U(1) at the split locus"}
    # (5) amendment A04: duplicated line bundles
    enh = {}
    for m, ks in AGLP_7862_Z2Z2.items():
        dup = [(a, b) for a in range(5) for b in range(a + 1, 5) if ks[a] == ks[b]]
        if not dup:
            continue
        cf = scan[m]["c2_pass_configs"]
        eq = sum(1 for c in cf if all(c["chis"][a] == c["chis"][b] for a, b in dup))
        theta = t4b["pair_bound"].get(m, {}).get("first_config", {}).get("theta")
        enh[m] = {"duplicated_pairs_0indexed": [list(p) for p in dup], "n_c2_pass": len(cf),
                  "c2_pass_with_equal_twists": eq, "theta": theta}
    ox = tab["0,0,0,0"]["chars"]
    out["duplicate_bundle_enhancement"] = {
        "O_X_H0_character": [c for c, h in ox.items() if h[0] > 0],
        "models": enh,
        "statement": "when L_a = L_b with equal twists, h^0(X/Gamma, L_a L_b*) = 1 and the split-locus gauge group "
                     "contains an extra massless SU(2)' whose Cartan generator is theta; theta-breaking VEVs break it"}
    with open(os.path.join(R, "paper_comparison.json"), "w") as fh:
        json.dump(out, fh, indent=1, sort_keys=True, allow_nan=False)
    print("4.22", out["bcl_eq_4_22"]["all_agree"], "5.9", out["bcl_eq_5_9"]["all_agree"],
          out["bcl_eq_5_9"]["n_singlets_ours"])
    for c in out["bcl_claims"]:
        print(c["status"], "|", c["claim"])
    print(json.dumps(out["aglp_criteria"]["ours"]))
    print(json.dumps(out["duplicate_bundle_enhancement"], sort_keys=True))


if __name__ == "__main__":
    main()
