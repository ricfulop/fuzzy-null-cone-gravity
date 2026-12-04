"""Erratum 51: every verdict of Audit X23G is computed here from per-item grades.

Inputs: outputs/audit_core.json (exact/numerical checks) plus the audit judgments below.
The family rule is 23G's frozen design-gate rule (a49bf9f design_gate.json "verdict_rule"),
applied to the auditor's grades:
  REOPEN-CANDIDATE  if an eligible published row has T1 = T3 = PASS;
  REOPEN-POSSIBLE   else if a documented database window is POSSIBLE (chi_hat window PASS and no
                    certified FAIL among its preconditions);
  NO-REOPEN         otherwise (scoped to the screened evidence).
"""
import copy
from collections import Counter

SEVERITIES = ("CRITICAL", "MAJOR", "MINOR", "VERIFIED_PASS", "OPEN")

# Audit judgment that is not a computation: App. A's T3 (explicit compact three-family spectrum).
# Source 1206.5237 Sec. 5: the Wijnholt-Verlinde dP8 model needs five non-trivial dP8 two-cycles,
# hence h11 >= 9; App. A has h11 = 4 and only proposes the quiver ("can lead to").
APPA_T3 = "OPEN"


def row_grades(core, appa_t3=APPA_T3):
    """T1 from the auditor's recomputed u (>= 2 PASS); T3 only matters for T1-PASS rows."""
    out = {}
    for r in core["table_23g"]["rows"]:
        name = r["row"]
        t1 = "PASS" if r["u_auditor"] >= 2 else "FAIL"
        if name == "dP8 exchange App. A":
            t1 = core["appendix_a"]["stretch_grade"]  # exact rational-bound grade
            t3 = appa_t3
        else:
            t3 = "NOT_GRADED"
        eligible = name not in ("Anti-D3 h11=2 reference", "P11169 high-tadpole", "Racetrack I/II",
                                "T-brane M2,36 I2/I3/I4 (catalogue max)")
        out[name] = {"eligible": eligible, "T1": t1, "T3": t3}
    return out


def database_grades(core):
    ks = core["ks_11_491"]
    lo = ks["low_charge"]
    window = "PASS" if lo["chi_hat"] <= -550 else "FAIL"
    diagonal = "PASS" if ks["any_diagonal_divisor"] else "FAIL"
    # every D7 support forced into multiples of the K3 class: fibre form rank h11 - 1 and D1 ~ D2
    chiral = "FAIL" if (ks["fibre_form_rank_on_H11"] == 10 and ks["D1_D2_same_class"]) else "OPEN"
    return {"ks_11_491_low_charge": {"chi_hat_window": window, "diagonal_dP": diagonal,
                                     "chiral_sector": chiral}}


def database_status(db):
    for lead in db.values():
        if lead["chi_hat_window"] == "PASS" and "FAIL" not in (lead["diagonal_dP"], lead["chiral_sector"]):
            return "POSSIBLE"
    return "NONE"


def family_verdict(rows, db_status):
    if any(r["eligible"] and r["T1"] == "PASS" and r["T3"] == "PASS" for r in rows.values()):
        return "REOPEN-CANDIDATE"
    if db_status == "POSSIBLE":
        return "REOPEN-POSSIBLE"
    return "NO-REOPEN"


def f3_status(core):
    a = core["appendix_a"]
    ok = (a["stretch_grade"] == "PASS" and a["chi_hat"] == -420 and a["DZ"]["cube"] == 9
          and a["DZ"]["diagonal_defect"] == 0 and a["DZ"]["euler"] == 3 and a["o7_cube"] == 0)
    return "CONFIRMED" if ok else "REFUTED"


def f7_status(db):
    lead = db["ks_11_491_low_charge"]
    if lead["chi_hat_window"] != "PASS":
        return "REFUTED"
    if lead["diagonal_dP"] == "FAIL":
        return "REFUTED"
    if lead["diagonal_dP"] == "OPEN":
        return "UNDETERMINED"
    return "CONFIRMED"


NEXT_STEP = {
    "NO-REOPEN": ("STOP (recommendation). Record the leading-order diagonal type IIB LVS family as "
                  "NO-REOPEN on the screened evidence. Reopen only with a geometry that has an "
                  "exchanged dP8 pair with at least five independent restricted two-cycles "
                  "(h11 >= 9), an invariant diagonal hole with |chi_hat| above its kappa threshold "
                  "(366.85 for P2), and a flux sector that stabilizes all h21_- + 1 moduli inside "
                  "the D3 budget (symmetric-locus fluxes are the only known route)."),
    "REOPEN-POSSIBLE": ("Check divisor diagonality, E3/D7 charges and D7 chirality on the "
                        "documented database window (under 1 core-hour)."),
    "REOPEN-CANDIDATE": ("Compute the all-moduli Hessian and the compact spectrum on the "
                         "candidate row."),
}

# Per-finding grades (audit judgments with evidence pointers; see findings.tsv and report.md).
FINDINGS = [
    ("G-F1", "VERIFIED_PASS", "certified+numerical", "23G F1 formula and thresholds",
     "u^3 = 9 kappa chi_hat^2 zeta^2/[32 N^2 (2pi)^6]; 1100.55894044 / 550.279470221 / 366.852980147 "
     "reproduced; Lean brackets; first correction g_s/(3a) matches exact N=1 SUGRA to 1.2e-5"),
    ("G-F2", "VERIFIED_PASS", "certified", "23G F2 curvature crossing",
     "dP5 pair crossing |chi_hat| = 74.883551 (Lean bracket 74.883-74.884); X23E flux-shift physics "
     "taken as given"),
    ("G-F3", "VERIFIED_PASS", "certified", "23G F3 App. A stretch pass",
     "D_Z = P2 diagonal (cube 9, chi 3); O7 = D_W2 + D_W5, cube 0, chi(O7) = 36; chi_hat = -420; "
     "u = 2.188776858 (rational-bound PASS); E3 on D_Z is the source's own LVS (Sec. A.3)"),
    ("G-F4", "VERIFIED_PASS", "numerical", "23G F4 control rows",
     "1.43946, 0.42550 and catalogue max 0.96297 reproduced from 23G's tabulated chi_hat and kappa"),
    ("G-F5", "OPEN", "literature", "23G F5 comparators",
     "KKLT and non-standard-potential rows cannot be graded by the LVS Euler bound; agreed OPEN"),
    ("G-F6", "VERIFIED_PASS", "certified", "23G F6 Kreuzer-Skarke count",
     "30,108 pairs; 112 selected; 429 polytopes; per-pair counts and response hashes equal 112/112"),
    ("G-F7", "CRITICAL", "certified", "23G F7 (11,491) database lead",
     "no divisor with D^3 > 0 is diagonal on this CY in any toric FRST phase; the REOPEN-POSSIBLE "
     "recommendation rests on this lead; F7 REFUTED"),
    ("G-F8", "MINOR", "inference+literature", "23G F8 flux budget",
     "24 covering units confirmed (SO(8) and Whitney); C1 needs all h21_- + 1 = 252 moduli fixed, "
     "refined tadpole conjecture needs > 168 at generic points (7x short); not framed by 23G"),
    ("G-F9", "OPEN", "scope", "23G F9 limits", "agreed; see Honest Open Limits"),
    ("A01", "VERIFIED_PASS", "certified", "(11,491) low-charge reflection identified",
     "z1 -> -z1 (equivalently z2): O7 = two K3 fibres D1, D2 (chi 24, cube 0), no O3, |Q_Op| = 8, "
     "chi_hat = -960 exactly (sharpens 23G's -784), h21_+/- = 240/251"),
    ("A02", "MAJOR", "inference", "(11,491) low-charge D7 sector has zero net chirality",
     "fibre form kappa(D1,.,.) has rank 10 on H11 (dim 11); every D7 support allowed by the D7 "
     "tadpole is a multiple of the K3 class with c1(N) = 0; index vanishes (2610.28730 Sec. IV C)"),
    ("A03", "MINOR", "certified", "2204.13115 labels D_{i>5} as dP1",
     "they are Hirzebruch surfaces (heuristic F0, F2 x3, F4 x2, F6, F8, F10, F12); kappa_ssi > 0 "
     "certifies non-del-Pezzo for z8, z10, z12-z15; tadpole numbers unaffected"),
    ("A04", "MINOR", "certified", "1206.5237 App. A D3 charge -19 mixes units",
     "covering total before flux is -20 (O7 6, O3 2, SO(8) stack 12); same pattern in 1312.0014 "
     "Eq. (3.32); no effect on chi_hat or u"),
    ("A05", "VERIFIED_PASS", "numerical", "exact N=1 SUGRA check of the leading formula",
     "u_SUGRA 2.194109386 vs first order 2.194082023 (App. A data, g_s 0.1, a 2pi); Hessian "
     "positive; V < 0; u independent of A and W0"),
    ("A06", "OPEN", "inference", "tail fibration screen and its loophole",
     "429/429 tail polytopes genus-one fibred, every fibration over a base with rho >= 2, none over "
     "P2; a diagonal hole needs a phase where no fibration is a morphism; App. A is such a phase"),
    ("A07", "OPEN", "literature", "App. A C2/C4 route",
     "WV dP8 quiver: massless extra U(1)s at h11 = 4 (source Sec. 5), three Higgs generations; no "
     "known exact matter parity for the non-toric dP8 quiver; strict tier A unsupported"),
    ("A08", "MINOR", "certified", "23G hygiene: database grade omits its own precondition",
     "reproduce.py grades the (11,491) window PASS without the diagonal-divisor condition stated in "
     "F7; severity tally and next step are literals; otherwise clean (55 pass, Lean 117, 3 "
     "mutations, 38/38 handoff fields caught, grade flips work)"),
    ("A09", "VERIFIED_PASS", "literature", "literature completeness",
     "no explicit global chiral type IIB LVS model missing from 23G's corpus; one relevant no-go "
     "(2610.28730) postdates the corpus and is used in A02"),
]


def tally(findings=FINDINGS):
    c = Counter(f[1] for f in findings)
    return {s: c.get(s, 0) for s in SEVERITIES}


def compute(core, appa_t3=APPA_T3, db_override=None, findings=FINDINGS):
    rows = row_grades(core, appa_t3)
    db = db_override if db_override is not None else database_grades(core)
    status = database_status(db)
    fam = family_verdict(rows, status)
    return {
        "row_grades": rows, "database_grades": db, "database_status": status,
        "family_verdict": fam, "F3": f3_status(core), "F7": f7_status(db),
        "next_step": NEXT_STEP[fam], "severity_tally": tally(findings),
        "grades_23G_findings": {f[0][2:]: f[1] for f in findings if f[0].startswith("G-")},
    }


def flipped(core, which):
    """Return the verdict after flipping one grade (used by the erratum 51 tests)."""
    if which == "appA_T3_PASS":
        return compute(core, appa_t3="PASS")["family_verdict"]
    if which == "diagonal_OPEN_chiral_OPEN":
        db = copy.deepcopy(database_grades(core))
        db["ks_11_491_low_charge"]["diagonal_dP"] = "OPEN"
        db["ks_11_491_low_charge"]["chiral_sector"] = "OPEN"
        return compute(core, db_override=db)["family_verdict"]
    if which == "diagonal_OPEN_only":
        db = copy.deepcopy(database_grades(core))
        db["ks_11_491_low_charge"]["diagonal_dP"] = "OPEN"
        return compute(core, db_override=db)["family_verdict"]
    raise KeyError(which)
