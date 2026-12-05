"""Literature table (erratum 4): every arXiv ID this audit relies on, each read through alphaXiv.

`role` says why the ID appears: "24M-cited" means 24M's own report/design relies on it and this
audit re-read it; "audit" means the audit itself relies on it.  IDs that 24M carries only inside
archived inherited inputs (inputs/24h/source_notes.txt: 1208.0876, 2511.07520, 2610.36728) were
verified by the 24H/X24H cycle and are not relied on by any claim here; they are listed as such.
"""
import common as c

PAPERS = [
    {"id": "2103.12728", "version": "v2", "role": "24M-cited",
     "title": "Gravitational Effective Field Theory Islands, Low-Spin Dominance, and the Four-Graviton Amplitude",
     "authors": "Z. Bern, D. Kosmopoulos, A. Zhiboedov",
     "used_for": "Eqs. (3.17), (6.11)-(6.13): a3 enters the MHV forward sum rule as a3^2 (coefficient -1, "
                 "factor-two control -2); (F33)-(F35): pure-GR one-loop all-plus/single-minus rational "
                 "sources and the universal soft triangle used for the B_soft/A_soft dressing; §§6.1-6.2 "
                 "string reference points."},
    {"id": "1711.05526", "version": "v2", "role": "24M-cited",
     "title": "Loop Amplitudes in an Extended Gravity Theory",
     "authors": "D. C. Dunbar, J. H. Godwin, G. R. Jehu, W. B. Perkins",
     "used_for": "§4, Eqs. (39)-(55): one-loop four-graviton amplitudes with one R^3 insertion from "
                 "four-dimensional cuts. All-plus: Born triangles and bubbles, R^4 rational term left "
                 "uncomputed (Eq. 47). Single-minus: bubble sum and UV cancellation only (Eqs. 50-54). "
                 "Basis of F04 DATA-GAP-CONFIRMED."},
    {"id": "1502.06698", "version": "v2", "role": "24M-cited",
     "title": "On the modular structure of the genus-one Type II superstring low energy expansion",
     "authors": "E. D'Hoker, M. B. Green, P. Vanhove",
     "used_for": "§2.2.1, Eqs. (2.2), (2.6)-(2.9): tree Gamma ratio, 3/sigma_3 + 2 zeta(3) + ...; the "
                 "type-II tree reference point (a3 = 0) in 24M's control table."},
    {"id": "2102.08951", "version": "v2", "role": "24M-cited",
     "title": "Sharp Boundaries for the Swampland",
     "authors": "S. Caron-Huot, D. Mazac, L. Rastelli, D. Simmons-Duffin",
     "used_for": "§3.1, Eqs. (3.6)-(3.16): improved sum rule plus null constraints X_k that remove the "
                 "contact tower; §3.7: in D = 4 positivity only for b < b_max, leading-log bound Eq. (3.34). "
                 "Context for why one fixed-weight finite-IR row cannot isolate a3 (audit inference)."},
    {"id": "2201.06602", "version": "v1", "role": "audit",
     "title": "Causality constraints on corrections to Einstein gravity",
     "authors": "S. Caron-Huot, Y.-Z. Li, J. Parra-Martinez, D. Simmons-Duffin",
     "used_for": "Four-dimensional graviton scattering: |g3|^2 (R^3) and g4 (R^4) bounded through improved "
                 "sum rules with null constraints, finite up to an IR logarithm log(M/m_IR) (Eqs. 3.4, 4.4, "
                 "4.5). Supports the 'improved / null-constraint sum rule needed' reading of the structural "
                 "obstruction and of the G0 gate."},
    {"id": "2203.08164", "version": "v2", "role": "audit",
     "title": "Bounding Violations of the Weak Gravity Conjecture",
     "authors": "J. Henriksson, B. McPeak, F. Russo, A. Vichi",
     "used_for": "Eq. (2.12) (and Table 3) four-photon EFT basis: 2 coefficients at four derivatives "
                 "(g2, f2), 3 at six (g3, f3, h3). Validates the finite-field contact counter (P4 = 2, P6 = 3)."},
    {"id": "2510.12138", "version": "v1", "role": "audit",
     "title": "Causal Bounds on EFTs with anomalies with a Pseudoscalar, Photons, and Gravitons",
     "authors": "Z. Dong, J. Jeong, A. Pomarol",
     "used_for": "Photon-graviton three-point couplings (Eqs. 2.1-2.4: kappa, kappa_g anomaly couplings, "
                 "kappa_1 for RFF, kappa_3 for R^3) and bounds on kappa*kappa_g and kappa_1 (§4). Its Table 2 "
                 "has no entry for h+ h+ gamma+ gamma- and its caption says unlisted amplitudes involve none "
                 "of these couplings, while the audit's gluing finds a minimal-coupling x kappa_3 (a3) "
                 "graviton-exchange residue in gamma+ gamma- h+ h+ (OPEN discrepancy, not resolved here)."},
    {"id": "2610.19149", "version": "v2", "role": "audit",
     "title": "Infrared-Finite Positivity Bounds in 4D Gravity",
     "authors": "Z. Dong",
     "used_for": "Boundary-reflection (two Dirichlet walls) IR-finite positivity bound in D = 4, EFT bounds "
                 "stated for four scalars: a candidate frozen finite-IR scheme for the graviton-photon G0 "
                 "gate; not used for any number."},
    {"id": "1407.5597", "version": "v1", "role": "audit",
     "title": "Causality Constraints on Corrections to the Graviton Three-Point Coupling",
     "authors": "X. O. Camanho, J. D. Edelstein, J. Maldacena, A. Zhiboedov",
     "used_for": "§3.2: in D = 4 the +++ and --- three-graviton structures come from (Riemann)^3 in one "
                 "parity-even and one parity-violating combination; Eq. (3.10): minimal F^2 and non-minimal "
                 "RFF graviton-photon-photon structures. Used in the three-point coupling count."},
    {"id": "2002.12374", "version": "v2", "role": "audit",
     "title": "The Two-Loop Four-Graviton Scattering Amplitudes",
     "authors": "S. Abreu, F. Febres Cordero, H. Ita, M. Jaquier, B. Page, M. S. Ruf, V. Sotnikov",
     "used_for": "Amplitudes through O(kappa^6): the R^3 counterterm enters only as a tree insertion (its "
                 "three-point vertex is O(kappa^5)), GB up to one loop; one-loop EH amplitudes are needed "
                 "through O(eps). No one-loop R^3-inserted (single-minus or all-plus) amplitude. Supports "
                 "F04 DATA-GAP-CONFIRMED; its numerical-unitarity method is the realistic route to the data."},
    {"id": "2603.15755", "version": "v2", "role": "audit",
     "title": "Negative running of gravitational positivity",
     "authors": "J. Fernandez, M. Ruhdorfer, J. Serra",
     "used_for": "One-loop running of the leading scalar, photon and graviton EFT coefficients; Eq. (D.4) "
                 "is the full one-loop four-photon MHV amplitude with a graviton and N_V minimally coupled "
                 "vectors in the loop (boxes, triangles, bubbles and a rational term; polynomial finite "
                 "terms absorbed into counterterms). Its non-minimal graviton coupling is sigma C^2; no "
                 "R^3-inserted one-loop amplitude. Listed as a light-spectrum input for the graviton-photon "
                 "route."},
    {"id": "2408.03439", "version": "v1", "role": "audit",
     "title": "Matching and positivity beyond minimal coupling",
     "authors": "E. Alviani, A. Falkowski",
     "used_for": "(Gravi-)Compton amplitudes of a massive spinning particle with multipoles, matched at one "
                 "loop onto four-photon (EHEFT, Eqs. 3.3-3.5, 5.1) and four-graviton (GREFT, Eq. 5.3) Wilson "
                 "coefficients; context only (it has no mixed photon-graviton amplitude)."},
]
INHERITED_NOT_RELIED_ON = ["1208.0876", "2511.07520", "2610.36728"]
# What the verified sources do and do not contain (read, not computed); inputs to the F04 grade.
F04_SOURCE_FACTS = {
    "dunbar_single_minus_full_finite_given": False,
    "dunbar_all_plus_rational_R4_term_computed": False,
    "abreu_one_loop_R3_insertion_given": False,
    "fernandez_R3_inserted_finite_parts_given": False,
    "cut_inventory_matches_source": True,
    "cheap_derivation_found": False,
    "obtainable_by": ("a new one-loop computation of the R^3-inserted all-plus and single-minus amplitudes "
                      "with rational terms (D-dimensional or numerical unitarity, as in 2002.12374), then "
                      "the 24E finite-transfer conversion"),
    "obtain_cost": ("specialist analytic or numerical-unitarity work of order weeks (not a CPU-budget item); "
                    "once available, conversion plus a certified C1 enclosure costs ~5 core-seconds per "
                    "column (measured here for the soft part)"),
}
# The exchange table of 2510.12138 (Table 2) has no entry for h+ h+ gamma+ gamma-, so no
# minimal-coupling x kappa_3 entry for gamma+ gamma- h+ h+ (config D).
MIXED_TABLE_LISTS_MIN_KAPPA3_IN_CONFIG_D = False
# 24M F08 (OPEN): "Scheme-valid g0 inequality and Standard Model coverage unestablished".  Neither is
# supplied by any verified source nor derived by the audit.
F08_SOURCE_FACTS = {"scheme_valid_g0_inequality_found": False, "standard_model_coverage_found": False}


def main():
    ids = [p["id"] for p in PAPERS]
    assert len(ids) == len(set(ids))
    c.write_json("results/literature.json", {
        "verified_through": "alphaXiv (answer_pdf_queries / paper content), version read from the PDF header",
        "papers": PAPERS, "inherited_ids_not_relied_on": INHERITED_NOT_RELIED_ON,
        "f04_source_facts": F04_SOURCE_FACTS,
        "mixed_table_lists_min_kappa3_in_config_D": MIXED_TABLE_LISTS_MIN_KAPPA3_IN_CONFIG_D,
        "f08_source_facts": F08_SOURCE_FACTS,
        "n_verified": len(PAPERS)})


if __name__ == "__main__":
    main()
