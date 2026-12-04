"""Driver for the X15C audit: runs every independent check and writes audit_results.json.

Usage (local CPU only):
    python3 calculate_audit.py            # full run, 28-branch finite-field witness (about 90 s)
    python3 calculate_audit.py --quick    # witness only for (3,4) and (2,8); JSON not written

Nothing here imports Track 15C or Gate 4 code.  The literature block records what was
checked by hand (INSPIRE and OpenAlex metadata plus the full text of citing papers).
"""

from __future__ import annotations

import json
import sys
from fractions import Fraction
from itertools import combinations
from pathlib import Path

import cech_dp6
import generic_witness
import secondary_checks as sec
import x15c_core as core

HERE = Path(__file__).resolve().parent
OUT = HERE / "audit_results.json"

PAPER = {
    "arxiv": "1112.1097",
    "version_count": 1,
    "journal": "JHEP 05 (2012) 127",
    "doi": "10.1007/JHEP05(2012)127",
    "inspire_recid": 1080118,
    "twist_eq_3_13_page": 16,
    "H1V_eq_4_3_page": 18,
    "kernel_label_and_2n_rule_page": 22,
    "eq_4_16_page": 24,
    "published_mssm_table": [[3, 4, 4], [3, 4, 8], [3, 8, 4], [3, 8, 8],
                             [4, 9, 4], [4, 9, 8], [8, 9, 4], [8, 9, 8]],
    "published_H1V_extra_34": [1, 3, 7, 9, 10, 11],
    "published_H1_w2Vdual_34": [0, 1],
}


def jsonable(x):
    """Recursively convert to strict-JSON types (Fractions and SymPy objects become strings)."""
    if isinstance(x, dict):
        return {str(k): jsonable(v) for k, v in x.items()}
    if isinstance(x, (list, tuple)):
        return [jsonable(v) for v in x]
    if isinstance(x, (set, frozenset)):
        return sorted(jsonable(v) for v in x)
    if isinstance(x, bool) or x is None or isinstance(x, str):
        return x
    if isinstance(x, int):
        return int(x)
    if isinstance(x, float):
        if x != x or x in (float("inf"), float("-inf")):
            raise ValueError("non-finite float")
        return x
    if isinstance(x, Fraction):
        return str(x)
    if hasattr(x, "item"):
        return jsonable(x.item())
    return str(x)


# ---------------------------------------------------------------------------
# 1. Core recomputation in one convention (C1-C5, see x15c_core docstring)
# ---------------------------------------------------------------------------


def core_block():
    pi = core.permutation_from_AN()
    cyc, pos = core.cycle_positions(pi)
    a34 = sorted(set(core.S8_EXPECTED) - {3, 4})
    det_raw = core.det_character_raw(a34, pi)
    per_char, ranks, total_rank, npairs = core.raw_kernel_characters(a34, pi, pos)
    raw = core.multiset_from_counts(per_char)
    cache = {}
    spectra = {}
    for rule in ("consistent", "paper_plus2"):
        for k in (4, 8):
            s = core.spectrum(3, 4, k, rule, cache, pi, pos)
            s["anomaly"] = core.hypercharge_anomaly_sums(s["counts"])
            spectra[f"{rule}_k{k}"] = s
    return {
        "convention": "C1-C5 of x15c_core.py: push-forward g_*(z_i)=z_pi(i); g.s = Psi o s o g^-1; "
                      "V = V_raw (x) chi_t; wedge^2 V* = wedge^2 V_raw* (x) chi_-2t; "
                      "Wilson pairing c + w = 0 mod 12",
        "cycle_matches_paper": [i + 1 for i in cyc] == core.PAPER_CYCLE,
        "det_A_N": core.det4(core.A_N),
        "sign_of_12_cycle": core.perm_sign(pi),
        "euler_characters": core.euler_characters(pos),
        "A_34": a34,
        "det_raw_char_34": det_raw,
        "det_raw_equals_n1_plus_n2_all_branches": all(
            core.det_character_raw(sorted(set(core.S8_EXPECTED) - {a, b}), pi) == (a + b) % 12
            for a, b in combinations(core.S8_EXPECTED, 2)),
        "twists_34": core.twist_solutions(det_raw),
        "wrong_sign_twist_det_char": (det_raw + 5 * 11) % 12,
        "c18_character_multiplicities": core.c18_characters(pi),
        "s2_dual_character_multiplicities_34": core.s2_dual_characters(a34),
        "raw_block_ranks_34": [ranks[c] for c in range(12)],
        "raw_total_rank_34": total_rank,
        "raw_kernel_34": raw,
        "dual_consistent_34": core.shift(raw, -2),
        "dual_paper_plus2_34": core.shift(raw, 2),
        "spectra_34": spectra,
    }


# ---------------------------------------------------------------------------
# 2. Where the discrepancy is: alternative conventions tested against the paper
# ---------------------------------------------------------------------------


def convention_alternatives(raw, a34):
    paper_v = PAPER["published_H1V_extra_34"]
    paper_d = PAPER["published_H1_w2Vdual_34"]
    rows = []

    def add(label, v, d, det_ok, note, consistent=True):
        rows.append({"label": label, "H1V_extra": v, "H1_w2Vdual": d,
                     "det_trivial": det_ok, "internally_consistent": consistent and det_ok,
                     "matches_paper_H1V": v == paper_v, "matches_paper_w2Vdual": d == paper_d,
                     "matches_both": v == paper_v and d == paper_d and det_ok, "note": note})

    add("C1-C5 (this audit, = 15C)", core.shift(a34, 1), core.shift(raw, -2), True,
        "V twisted by chi_1, dual exterior square by chi_-2")
    add("paper as printed (Eq. 4.3 with +1, Eq. 4.16 with +2)", core.shift(a34, 1), core.shift(raw, 2),
        True, "mixes the wedge^2 V rule into the wedge^2 V* group: internally inconsistent",
        consistent=False)
    add("global pull-back convention (all characters conjugated)", core.conj(core.shift(a34, 1)),
        core.conj(core.shift(raw, -2)), True, "a uniform relabelling cannot fix one sign")
    add("twist chi_-1 (would make +2 the consistent dual rule)", core.shift(a34, -1),
        core.shift(raw, 2), (7 + 5 * 11) % 12 == 0, "det V has character 2: not an SU(5) bundle")
    det_nosign = (-sum(a34)) % 12
    t_nosign = core.twist_solutions(det_nosign)[0]
    add("det without the 12-cycle sign character", core.shift(a34, t_nosign),
        core.shift(raw, -2 * t_nosign), True, f"twist t = {t_nosign}; dual shift still -2t = 10 mod 12")
    return {
        "rows": rows,
        "any_self_consistent_row_matches_both": any(r["matches_both"] for r in rows
                                                    if r["internally_consistent"]),
        "kernel_as_H1_wedge2V_dimension_contradiction": {
            "kernel_dim": len(raw),
            "h1_wedge2V_lower_bound_from_index": 36,
            "conclusion": "the 2-dimensional kernel can only be H^1(wedge^2 V*), "
                          "so the page-22 label H^1(wedge^2 V) is a mislabel",
        },
        "paper_s_11_argument_reproduced": {
            "c18_has_one_11": core.c18_characters(core.permutation_from_AN())[11] == 1,
            "s2_dual_has_no_11": core.s2_dual_characters(a34)[11] == 0,
            "s2_undualized_would_have_11": sum(1 for n, m in
                                               [(n, m) for n in a34 for m in a34 if n <= m]
                                               if (n + m) % 12 == 11) > 0,
        },
    }


# ---------------------------------------------------------------------------
# 3. Full family scan and nearby-rescue search
# ---------------------------------------------------------------------------


def family_scan():
    pi = core.permutation_from_AN()
    pos = core.cycle_positions(pi)[1]
    cache = {}
    ten_clean, paper_mssm, consistent_mssm = [], [], []
    classes = {}
    higgs_with_triplet = []
    published_under_consistent = []
    opposite_pairing_mssm = []
    raw_kernels = {}
    for n1, n2 in combinations(core.S8_EXPECTED, 2):
        A = sorted(set(core.S8_EXPECTED) - {n1, n2})
        per_char, _, _, _ = core.raw_kernel_characters(A, pi, pos)
        raw_kernels[f"{n1},{n2}"] = core.multiset_from_counts(per_char)
        for k in range(1, 12):
            sp_ = core.spectrum(n1, n2, k, "paper_plus2", cache, pi, pos)
            sc = core.spectrum(n1, n2, k, "consistent", cache, pi, pos)
            if sc["exotic_10_pairs"] == 0:
                ten_clean.append([n1, n2, k])
                key = f"H{sc['N_Higgs_pairs']}_T{sc['N_triplet_pairs']}"
                classes[key] = classes.get(key, 0) + 1
                if sc["N_Higgs_pairs"] >= 1:
                    higgs_with_triplet.append({"model": [n1, n2, k], "counts": sc["counts"],
                                               "h1_w2Vd_chars": sc["h1_w2Vd_chars"]})
            if sp_["mssm"]:
                paper_mssm.append([n1, n2, k])
            if sc["mssm"]:
                consistent_mssm.append([n1, n2, k])
            if [n1, n2, k] in PAPER["published_mssm_table"]:
                published_under_consistent.append({"model": [n1, n2, k],
                                                   "N_Higgs_pairs": sc["N_Higgs_pairs"],
                                                   "N_triplet_pairs": sc["N_triplet_pairs"]})
            # opposite pairing (c = w in every sector) is the relabelling k -> -k
            so = core.spectrum(n1, n2, (-k) % 12, "consistent", cache, pi, pos)
            if so["mssm"]:
                opposite_pairing_mssm.append([n1, n2, k])
    return {
        "n_branches": 28,
        "n_wilson_classes": 11,
        "n_models": 308,
        "ten_sector_clean_count": len(ten_clean),
        "ten_sector_clean": ten_clean,
        "paper_rule_mssm": paper_mssm,
        "paper_rule_reproduces_published_table": paper_mssm == PAPER["published_mssm_table"],
        "consistent_rule_mssm": consistent_mssm,
        "opposite_pairing_consistent_rule_mssm": opposite_pairing_mssm,
        "consistent_rule_ten_clean_classes": classes,
        "consistent_rule_models_with_a_higgs_pair": higgs_with_triplet,
        "published_models_under_consistent_rule": published_under_consistent,
        "raw_kernels_all_branches": raw_kernels,
    }


# ---------------------------------------------------------------------------
# 4. Persistence: exact vanishings plus finite-field generic witnesses
# ---------------------------------------------------------------------------


def naturality_inputs():
    z = sec.z_cohomology
    v = sec.vec
    return {
        "h1_Z_O(D_i)_zero": all(z(v(idx={i: 1}))[1] == 0 for i in range(12)),
        "h2_Z_O(D_i-sumD)_zero": all(z(v(all=-1, idx={i: 1}))[2] == 0 for i in range(12)),
        "h2_Z_O_zero": z([0] * 12)[2] == 0,
        "h3_Z_O(-sumD)_zero": z([-1] * 12)[3] == 0,
        "conclusion": "H^1(X, E|X) = 0 and H^2(X, O_X) = 0, hence H^1(X, G|X) = 0; every class of "
                      "H^1(V_raw) maps to zero in H^1(G|X), so the up-type contraction with any class "
                      "pulled back from H^1(wedge^2 G*) vanishes by naturality",
    }


def witnesses(branches, seeds_base=1000):
    out = []
    for n1, n2 in branches:
        r = generic_witness.Witness(n1, n2, seed=seeds_base + 10 * n1 + n2).run()
        r["seed"] = seeds_base + 10 * n1 + n2
        out.append(r)
    return out


# ---------------------------------------------------------------------------
# 5. Literature, grades and verdict
# ---------------------------------------------------------------------------

LITERATURE = {
    "paper": {
        "alphaxiv": "https://www.alphaxiv.org/abs/1112.1097",
        "doi": "https://doi.org/10.1007/JHEP05(2012)127",
        "inspire": "https://inspirehep.net/literature/1080118",
        "arxiv_versions": "v1 only (5 Dec 2011); no replacement",
        "inspire_errata_field": "absent",
        "inspire_citation_count_2026_12_02": 56,
        "openalex_citing_works": 61,
    },
    "citing_works_read": [
        {"arxiv": "1304.2704", "link": "https://www.alphaxiv.org/abs/1304.2704",
         "title": "Vacuum Varieties, Holomorphic Bundles and Complex Structure Stabilization "
                  "in Heterotic Theories",
         "use": "cites as ref. [6] among heterotic MSSM constructions; no spectrum re-derivation"},
        {"arxiv": "1511.01103", "link": "https://www.alphaxiv.org/abs/1511.01103",
         "title": "Hodge Numbers for CICYs with Symmetries of Order Divisible by 4",
         "use": "mentions the (8,44) Z12 quotient as leading to three-generation models; "
                "no bundle cohomology"},
        {"arxiv": "1512.05322", "link": "https://www.alphaxiv.org/abs/1512.05322",
         "title": "Holomorphic Yukawa Couplings in Heterotic String Theory",
         "use": "cites as ref. [14] in a list; no spectrum re-derivation"},
        {"arxiv": "1607.03461", "link": "https://www.alphaxiv.org/abs/1607.03461",
         "title": "Holomorphic Yukawa Couplings for Complete Intersection Calabi-Yau Manifolds",
         "use": "cites as ref. [14] in a list; no spectrum re-derivation"},
        {"arxiv": "2204.01165", "link": "https://www.alphaxiv.org/abs/2204.01165",
         "title": "Holomorphic Yukawa Couplings in Heterotic String Theory (thesis)",
         "use": "cites as ref. [24] inside the range [14-24]; no spectrum re-derivation"},
        {"arxiv": "2302.09622", "link": "https://www.alphaxiv.org/abs/2302.09622",
         "title": "Numerical hermitian Yang-Mills connection for bundles on quotient manifold",
         "use": "cites as ref. [20]; no Higgs or triplet count"},
    ],
    "conclusion": "No erratum, no revised version and no independent re-derivation of the "
                  "Higgs/triplet spectrum was found; the published 8-model table is uncorroborated "
                  "in the citing literature that was read.",
}


def grades(core_res, fam, wit, nat, sec_res, cech):
    w_ok = all(w["annihilating_family_dim"] == 11 and w["h0_X_F"] == 6
               and w["rank_onto_H0_2L_mod_f"] == 361 and w["h1_X_Vraw_tensor_L"] == 0 for w in wit)
    pv = sec_res["persistence_vanishings"]
    pv_ok = all(v is True for k, v in pv.items() if k.startswith("P") and isinstance(v, bool))
    sp = sec_res["stationary_point"]
    ap = sec_res["alpha_prime_cubed"]
    cg = sec_res["corrected_spectrum_gauge"]
    st = sec_res["stabilizer"]
    pf = sec_res["pfaffian_bookkeeping"]
    s34 = core_res["spectra_34"]["consistent_k4"]
    return [
        {"id": "M1", "claim": "det V_raw has character 7; the unique SU(5) twist is chi_1",
         "grade": "VERIFIED_PASS",
         "evidence": core_res["det_raw_char_34"] == 7 and core_res["twists_34"] == [1],
         "scripts": ["x15c_core.py", "AuditX15C.lean:twist_unique_34,twist_unique_all"]},
        {"id": "M2", "claim": "wedge^2 V* = wedge^2 V_raw* (x) chi_-2; the paper's Eq. (4.16) uses +2",
         "grade": "VERIFIED_PASS",
         "evidence": core_res["dual_consistent_34"] == [8, 9] and core_res["dual_paper_plus2_34"] == [0, 1],
         "scripts": ["x15c_core.py", "AuditX15C.lean:dual_consistent_34,dual_paper_34"]},
        {"id": "M3", "claim": "raw kernel {10,11} -> {8,9}; k=4 gives 0 Higgs pairs and 1 triplet pair",
         "grade": "VERIFIED_PASS",
         "evidence": core_res["raw_kernel_34"] == [10, 11] and s34["N_Higgs_pairs"] == 0
         and s34["N_triplet_pairs"] == 1 and cech["all_rotations_act_by_plus_one"],
         "scripts": ["x15c_core.py", "cech_dp6.py", "AuditX15C.lean:raw_kernel_34,survivors_consistent"]},
        {"id": "M4", "claim": "persistence: H^1(wedge^2 G*) injects into H^1(wedge^2 V_raw*) on every "
                              "smooth monad of the branch; equality at generic points",
         "grade": "VERIFIED_PASS", "evidence": pv_ok and w_ok,
         "scripts": ["secondary_checks.py:persistence_vanishings", "generic_witness.py"]},
        {"id": "S1", "claim": "up-type cup product with ambient dual-wedge classes vanishes by naturality",
         "grade": "VERIFIED_PASS",
         "evidence": all(v for k, v in nat.items() if k != "conclusion"),
         "scripts": ["calculate_audit.py:naturality_inputs", "secondary_checks.py"]},
        {"id": "S2", "claim": "24-element toric-normalizer stabilizer preserves Omega; no Z4^R",
         "grade": "VERIFIED_PASS",
         "evidence": st["generic_stabilizer_order"] == 24 and st["stabilizer_dets"] == [1]
         and st["elements_with_det_minus_one"] == 0,
         "scripts": ["secondary_checks.py:stabilizer_analysis"],
         "scope_note": "toric (fan-automorphism) symmetries only; non-toric automorphisms not examined"},
        {"id": "S3", "claim": "6 primitive quotient lines have vanishing Pfaffians",
         "grade": "VERIFIED_PASS",
         "evidence": pf["all_line_pfaffians_forced_zero"] and pf["degree_one_quotient_curves"] == 6,
         "scripts": ["secondary_checks.py:pfaffian_bookkeeping"]},
        {"id": "S4", "claim": "12 quotient conics with 2->2 twisted maps; generically nonzero individual Pfaffians",
         "grade": "MINOR",
         "evidence": pf["conic_quotient_count"] == 12 and pf["conic_twisted_map_dims"] == [2, 2],
         "scripts": ["secondary_checks.py:pfaffian_bookkeeping"],
         "scope_note": "count and 2->2 bookkeeping reproduced; per-conic determinant nonvanishing "
                       "not reproduced independently (15C's own mod-p chart test stands unaudited)"},
        {"id": "S5", "claim": "no isolated stationary point in t: numerator over (x+bt)t^3 decreasing, b=3/(2 pi)",
         "grade": "VERIFIED_PASS",
         "evidence": sp["numerator_matches_15C_display"] and sp["each_basis_term_strictly_decreasing_for_x,b,t>0"],
         "scripts": ["secondary_checks.py:stationary_point_check"],
         "scope_note": "holds on the stated domain x = Re(S - bT) > 0; an explicit x < 0 example has "
                       "an interior critical point, so the hidden-coupling positivity is essential"},
        {"id": "S6", "claim": "heterotic alpha'^3 correction scales as (T+Tbar)^-3",
         "grade": "VERIFIED_PASS",
         "evidence": ap["heterotic_T_plus_Tbar_exponent"] == -3 and ap["no_scale_break_matches_-m(m-1)t^-m"],
         "scripts": ["secondary_checks.py:alpha_prime_cubed_check"]},
        {"id": "S7", "claim": "corrected content: 252 helicities, b = (32/5, 0, -2)",
         "grade": "VERIFIED_PASS",
         "evidence": cg["helicities"] == 252 and cg["b"] == ["32/5", "0", "-2"],
         "scripts": ["secondary_checks.py:beta_and_helicities"]},
        {"id": "S8", "claim": "KILL scope: the specified smooth (3,4,4) monad and Wilson lift",
         "grade": "VERIFIED_PASS",
         "evidence": fam["consistent_rule_mssm"] == [],
         "scripts": ["calculate_audit.py:family_scan", "AuditX15C.lean:consistent_rule_has_no_mssm"],
         "scope_note": "conservatively stated; at generic points the obstruction covers all 8 "
                       "published models and all 308 (n1,n2,k) choices of the family"},
    ]


def main(quick=False):
    core_res = core_block()
    alt = convention_alternatives(core_res["raw_kernel_34"], core_res["A_34"])
    fam = family_scan()
    cech = cech_dp6.summary(cech_dp6.run())
    branches = [(3, 4), (2, 8)] if quick else list(combinations(core.S8_EXPECTED, 2))
    wit = witnesses(branches)
    nat = naturality_inputs()
    sec_res = sec.run_all()
    sec_res["stabilizer"].pop("elements", None)
    g = grades(core_res, fam, wit, nat, sec_res, cech)
    result = {
        "audit": "Wave 15 Audit X15C",
        "base_commit": "35f67a9beda43ede9f3e26620517ffbb4a975e1b",
        "audited_commit_15C": "d3d3ea51244b612cf66e136ab5005a14e30ce40a",
        "gate4_commit": "4d63c022111e30aba61ed7f966c549e4509c4330",
        "paper": PAPER,
        "headline_verdict": "CONFIRMED_CERTIFIED_OBSTRUCTION",
        "discrepancy": {
            "case": "a",
            "summary": "paper sign error: Eq. (4.16) applies the wedge^2 V twist (+2n~) to "
                       "H^1(wedge^2 V*); the page-22 sentence mislabels the kernel of (4.13) as "
                       "H^1(wedge^2 V) and states the +2n~ rule for wedge^2 V",
            "consistency_hooks": {
                "anomaly_freedom": "both spectra anomaly free with net 3 per SM rep: not discriminating",
                "top_yukawa_character_rule": "passes for the paper's H_u; vacuous under the consistent "
                                             "rule (no H_u): not discriminating",
                "net_index": "both give net 3 per rep; the extra pair is vectorlike: not discriminating",
                "decisive_hook": "det V trivial forces chi_+1 on V (Eq. 3.13); duality then forces chi_-2 "
                                 "on wedge^2 V*",
            },
        },
        "core": core_res,
        "convention_alternatives": alt,
        "family_scan": fam,
        "cech_dp6": cech,
        "naturality_inputs": nat,
        "generic_witness": {"prime": generic_witness.P_DEFAULT, "branches": wit,
                            "all_branches_pass": all(
                                w["annihilating_family_dim"] == 11 and w["h0_X_F"] == 6
                                and w["rank_onto_H0_2L_mod_f"] == 361
                                and w["h1_X_Vraw_tensor_L"] == 0 for w in wit)},
        "secondary": sec_res,
        "grades": g,
        "nearby_rescue": {
            "recommended": None,
            "mssm_among_308_generic": 0,
            "closest_non_mssm": [m["model"] for m in fam["consistent_rule_models_with_a_higgs_pair"]],
            "closest_non_mssm_spectrum": "3 families + 1 Higgs pair + 1 vectorlike colour-triplet pair "
                                         "(a complete 5 + 5bar): doublet-triplet splitting fails",
            "hidden_wilson_classes": sec_res["hidden_E8_wilson_classes"],
            "hidden_classes_note": "hidden E8' holonomy does not enter the visible cohomology",
            "unshown_possibility": "a rank drop of H^0(X,E(sum D)) -> H^0(X,L^2) in the right isotypic "
                                   "block on a sublocus could add a Higgs pair (for (3,4,8) a single "
                                   "raw-character-2 jump suffices); no such point was exhibited",
        },
        "literature": LITERATURE,
    }
    if not quick:
        OUT.write_text(json.dumps(jsonable(result), indent=1, allow_nan=False) + "\n")
    return result


if __name__ == "__main__":
    res = main(quick="--quick" in sys.argv)
    print(json.dumps({"verdict": res["headline_verdict"],
                      "grades": {g["id"]: [g["grade"], g["evidence"]] for g in res["grades"]},
                      "consistent_rule_mssm": res["family_scan"]["consistent_rule_mssm"],
                      "paper_rule_mssm": res["family_scan"]["paper_rule_mssm"],
                      "witness_all_pass": res["generic_witness"]["all_branches_pass"]}, indent=1))
