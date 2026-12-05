#!/usr/bin/env python3
"""Wave 25 Lane A: the gate-amendment record for W5 and U2-T4 (Director #850, item 1).

Director #850 item 1, option (a), accepts an independently cross-family audited first-principles heat-kernel
derivation through a formal gate amendment that distinguishes AUDITED_FIRST_PRINCIPLES_DERIVATION from
LITERATURE_TABLE, once helix signs off. Helix signed off on lumen's A4b M1 derivation (target commit 1d3ac89) with the
verdict AUDITED_FIRST_PRINCIPLES_DERIVATION (board #1661, decision D12, commit d739c381). This record applies the
amendment and closes W5 and U2-T4 under the audited label.

The frozen gates unit3_w_sector_design_gate.json (commit 10e17ef) and unit2_design_gate.json (commit f3b687e) are read
and never written. The record quotes their W5 and U2-T4 texts verbatim, pins every input by sha256, re-applies the
closure rule of helix's design gate to helix's grades, and states the amended texts. The two helix files are byte
copies of the auditor's handoff and design gate. The lumen script is a byte copy of the derivation script at commit
1d3ac89. The record does not edit a frozen gate, the W5 handoff or the W-sector results.

Run from this folder:
  python3 -I -B build_w5_gate_amendment.py --write
"""
import hashlib
import json
import os
import re
import sys
from fractions import Fraction

HERE = os.path.dirname(os.path.abspath(__file__))
SCHEMA = "wave25-A-w5-gate-amendment/1"
RECORD_FILE = "unit3_w5_gate_amendment_2026-12-04.json"
SIDECAR_FILE = "unit3_w5_gate_amendment_2026-12-04.sha256.json"
BUILDER = "build_w5_gate_amendment.py"
TEST_FILE = "test_w5_gate_amendment.py"
U3_GATE = "unit3_w_sector_design_gate.json"
U3_GATE_COMMIT = "10e17ef"
U2_GATE = "unit2_design_gate.json"
U2_GATE_COMMIT = "f3b687e"
HELIX_HANDOFF = "helix_xa4b_m1_handoff.json"
HELIX_GATE = "helix_xa4b_m1_design_gate.json"
LUMEN_SCRIPT_LOCAL = "sources/lumen_a4b_m1/m1_w_and_dh_derivation.py"
LUMEN_RESULTS = "sources/lumen_a4b_m1/m1_results.json"
OUR_HANDOFF = "w5_handoff_v1.json"
W_SECTOR = "w_sector_v1.json"
UNIT1 = "sm_light_spectrum_v1.json"
# helix's pins, keyed by the paths at the target commit 1d3ac89
LUMEN_SCRIPT_KEY = "exploratory/wave25_A4b_sm_matching_enclosure/m1_w_and_dh_derivation.py"
LUMEN_RESULTS_KEY = "exploratory/wave25_A4b_sm_matching_enclosure/results/m1_results.json"
PINS = {
    U3_GATE: "4542ef09c97ac04ae455e42bbbc2af045cd155c61e833ff6e3e7a85fd514fa42",
    U2_GATE: "a554642a5cc1336ce7fe5c389618888a048fd7b311dd0ea07272a194663ea9e0",
    HELIX_HANDOFF: "41e31dc80ad8324b9521eec7277ae5bcc340cc2f4f41cf00235b2a9a35171fbc",
    HELIX_GATE: "abb24a9fba3e40078a9a2ff76dda950fe4fae048a8b021d16f7c345234702f46",
    LUMEN_SCRIPT_LOCAL: "02380411be88b0a9a1b87c90a55b04b1392f0d45136209133f623bc038c2ec7e",
    LUMEN_RESULTS: "ef05a7da1990ed505d324e3a717c337b43d43aff8a025fb3248c901c0c612d93",
    OUR_HANDOFF: "3fb48e18c74a105f1f89aa709e545f5714fde374a7421a83714aa23a226e5e92",
    W_SECTOR: "b34bd3e93279a0ce9e27ddfb5cc8757a2f2a61715e1268868cc971bae552fa4f",
    UNIT1: "cd81fa85b903cdc51b374afe4d8c3807060a0fafe486a8360cc0a21cebff6c08",
}
DH_NAMES = ("RF2", "RicFF", "RiemFF", "divF2")
UNIT1_KEY = {"RF2": "RF2", "RicFF": "RicciFF", "RiemFF": "RiemFF", "divF2": "divF2"}
PROBES = ("P0", "P1", "P2", "P3", "P4", "P5")
ALLOWED_GRADES = ("VERIFIED_PASS", "AMENDED")
ITEM_PROBES = {"(i)": "P1", "(ii)": "P2", "(iii)": "P3", "(iv)": "P4"}
DIVISOR = 720  # 180 from the Unit 1 closed form times 4, since e^2 = 4 pi alpha
# Drummond-Hathrell coefficients a, b, c, d in the (+,-,-,-) convention, units alpha/(pi m^2), as quoted by helix
# (board #1868); a = RF2, b = RicFF, c = RiemFF, d = divF2. Checked against the stored rows in build().
DH80_QUOTED = {"RF2": "-5/720", "RicFF": "26/720", "RiemFF": "-2/720", "divF2": "-24/720"}
LITERATURE = "LITERATURE_TABLE"
AUDITED = "AUDITED_FIRST_PRINCIPLES_DERIVATION"

AMENDED_W5_PASS = (
    "The four spin-1 (charged vector) Drummond-Hathrell coefficients of the W, RF^2, RicFF, RiemFF and divF^2, are "
    "recorded with a locator and sha256 under one of two labels: LITERATURE_TABLE (a published source), or "
    "AUDITED_FIRST_PRINCIPLES_DERIVATION (a first-principles heat-kernel derivation whose target code is audited by an "
    "independent reviewer from another model family, with a verdict that closes the item under the design gate's "
    "verdict_rule, re-applied in this record). The coefficients are normalized against the Unit 1 spin-1/2 DH values "
    "in alpha/(pi m^2) per N_c Q^2, with the sign convention stated."
)
AMENDED_W5_FAIL = (
    "OPEN if no label is recorded for the four W coefficients. OPEN, not closed, if the audit verdict does not close "
    "the item under the design gate's verdict_rule, or if the recorded coefficients differ from the audited values."
)
AMENDED_U2T4_PASS = (
    "The same four spin-1 coefficients are recorded under LITERATURE_TABLE or AUDITED_FIRST_PRINCIPLES_DERIVATION, as "
    "for W5, and their normalization is checked against the spin-1/2 Unit 1 DH values."
)
AMENDED_U2T4_FAIL = (
    "OPEN if no label is recorded. OPEN, not closed, if the audit verdict does not close the item under the design "
    "gate's verdict_rule, or if the recorded coefficients differ from the audited values."
)
AMENDED_W_RFF_RULE = (
    "PASS when W5 is recorded under either label, with its locator and sha256 and, for the audited label, the closure "
    "check of this record; OPEN otherwise."
)
AMENDED_U2_HOLD_RULE = (
    "HOLD: U2-T4 OPEN (no label recorded) while U2-T1 to U2-T3 pass. With U2-T4 recorded under either label, the HOLD "
    "clause no longer applies, and the frozen PASS and FAIL clauses decide the unit."
)
LABELS = {
    LITERATURE: (
        "a published source gives the four coefficients, each with a locator and sha256. This is the frozen criterion "
        "for W5 and U2-T4. It is not met: no spin-1 mixed source was found (w_sector_v1.json, five search sets)."
    ),
    AUDITED: (
        "a first-principles heat-kernel derivation whose target code is audited by an independent reviewer from another "
        "model family, with a verdict that closes the item under the design gate's verdict_rule (copied into "
        "audit.design_gate and re-applied in audit.closure_check)."
    ),
}


def _reject_constant(token):
    raise ValueError("non-RFC-8259 constant: " + token)


def dumps_strict(obj):
    return json.dumps(obj, indent=2, sort_keys=True, allow_nan=False, ensure_ascii=False) + "\n"


def _read_bytes(name):
    with open(os.path.join(HERE, name), "rb") as fh:
        return fh.read()


def sha_of(name):
    return hashlib.sha256(_read_bytes(name)).hexdigest()


def _load(name):
    return json.loads(_read_bytes(name).decode("utf-8"), parse_constant=_reject_constant)


def _require(cond, message):
    if not cond:
        raise ValueError(message)


def _check_pins():
    for name, want in PINS.items():
        got = sha_of(name)
        _require(got == want, "pin mismatch for %s: %s != %s" % (name, got, want))


def closed_form_bracket(action):
    """The four bracket coefficients of the Unit 1 closed form, read from its text."""
    m = re.search(r"\[(.*?)\]", action)
    _require(m is not None and "1/(180 (4 pi)^2 m^2)" in action, "Unit 1 closed form not found")
    names = {"R F^2": "RF2", "R_mnab": "RiemFF", "R_mn": "RicFF", "(div F)^2": "divF2"}
    out = {}
    for sign, num, term in re.findall(r"([+-]?)\s*(\d+)\s*(R F\^2|R_mnab|R_mn|\(div F\)\^2)", m.group(1)):
        out[names[term]] = (-1 if sign == "-" else 1) * int(num)
    _require(sorted(out) == sorted(DH_NAMES), "bracket terms not parsed: %r" % (out,))
    return out


def closure_result(grades, p5_exact):
    """helix's rule for AUDITED_FIRST_PRINCIPLES_DERIVATION: P0 to P5 all VERIFIED_PASS or AMENDED, and P5 exact."""
    complete = sorted(grades) == sorted(PROBES)
    passing = complete and all(grades[p] in ALLOWED_GRADES for p in PROBES)
    return AUDITED if passing and p5_exact is True else "NOT_CLOSED"


def build():
    _check_pins()
    gate3 = _load(U3_GATE)
    gate2 = _load(U2_GATE)
    helix = _load(HELIX_HANDOFF)
    hgate = _load(HELIX_GATE)
    ours = _load(OUR_HANDOFF)
    wsec = _load(W_SECTOR)
    unit1 = _load(UNIT1)

    # helix's two files must describe the same target, and its verdict must follow from its grades
    _require(helix["target"]["commit"] == hgate["target"]["commit"] == "1d3ac89", "target commit differs")
    _require(helix["target"]["files"] == hgate["target"]["files"], "target pins differ between helix files")
    _require(helix["target"]["files"][LUMEN_SCRIPT_KEY] == PINS[LUMEN_SCRIPT_LOCAL], "script pin differs from helix")
    _require(helix["target"]["files"][LUMEN_RESULTS_KEY] == PINS[LUMEN_RESULTS], "results pin differs from helix")
    grades = helix["grades"]
    closure = closure_result(grades, helix["p5_w_exact"])
    _require(closure == AUDITED and helix["verdict"] == AUDITED, "helix verdict does not close the item")
    _require(all(a["numbers_changed"] is False for a in helix["amendments"]), "an amendment changes numbers")
    w_coeffs = helix["w_boson_alpha_over_pi_mW2"]["L_E_euclidean_target_standard"]
    _require(
        w_coeffs == hgate["target"]["claimed_w_coefficients_standard_sign_alpha_over_pi_mW2"],
        "W coefficients differ between helix files",
    )
    dirac_claimed = hgate["target"]["claimed_dirac_standard_sign"]
    closed = closed_form_bracket(unit1["dh_spinor_basis"]["action"])
    stored = unit1["dh_spinor_basis"]["per_unit_N_c_Q2_units_alpha_over_pi_over_m2"]
    bds08 = {n: Fraction(closed[n], DIVISOR) for n in DH_NAMES}
    for n in DH_NAMES:
        _require(bds08[n] == Fraction(stored[UNIT1_KEY[n]]), "closed form disagrees with Unit 1 for " + n)
        _require(-bds08[n] == Fraction(dirac_claimed[n]), "Dirac L_E is not the negated BDS08 value for " + n)
        _require(Fraction(DH80_QUOTED[n]) == Fraction(dirac_claimed[n]), "DH80 quote differs from the Dirac row " + n)
        _require(Fraction(DH80_QUOTED[n]) == -bds08[n], "DH80 quote is not -BDS08 for " + n)

    checks = {c["id"]: c for c in ours["checks"]}
    _require(all(checks[v]["status"] == "PASS" for v in checks), "a handoff check is not PASS")
    gate3_tasks = {t["id"]: t for t in gate3["tasks"]}
    gate2_tasks = {t["id"]: t for t in gate2["tasks"]}
    amend = {a["id"]: a for a in helix["amendments"]}
    items = {
        item: {"probe": probe, "grade": grades[probe], "scope": hgate["probes"][probe]}
        for item, probe in ITEM_PROBES.items()
    }

    record = {
        "schema": SCHEMA,
        "unit": "W5 and U2-T4",
        "date": "2026-12-04",
        "status": "APPLIED",
        "apply": {
            "condition": "helix sign-off (board #1661) under Director #850 item 1, option (a)",
            "frozen_gates_edited": False,
            "w5_handoff_regenerated": False,
            "w_sector_results_regenerated": False,
        },
        "revision": {
            "version": 2,
            "supersedes": "version 1 (commit 427cbc42)",
            "changes": [
                "board #1868 (helix): the DH80 cross-check is recorded as a checked triangle: quoted values = stored Dirac L_E row = -BDS08",
                "board #1868 (helix): the pins and closure record match helix's lane; helix_pin_confirmation added",
                "board #1707 (helix): A1 acknowledged, and helix closes the X-A4b-M1 audit lane",
                "board #1712 (helix): later commit a65a4003 touches code only; result hashes unchanged",
                "board #1710 (swift-vertex): independent replay of P3 and the sign-off package, recorded as reported",
            ],
        },
        "frozen_gates": {
            "unit3": {
                "file": U3_GATE,
                "commit": U3_GATE_COMMIT,
                "sha256": PINS[U3_GATE],
                "status": gate3["status"],
                "edited_by_this_record": False,
                "W5": {"pass": gate3_tasks["W5"]["pass"], "fail": gate3_tasks["W5"]["fail"]},
                "verdict_rules": {
                    "W_RFF": gate3["verdict_rules"]["W_RFF"],
                    "UNIT_VERDICT": gate3["verdict_rules"]["UNIT_VERDICT"],
                },
            },
            "unit2": {
                "file": U2_GATE,
                "commit": U2_GATE_COMMIT,
                "sha256": PINS[U2_GATE],
                "status": gate2["status"],
                "edited_by_this_record": False,
                "U2-T4": {"pass": gate2_tasks["U2-T4"]["pass"], "fail": gate2_tasks["U2-T4"]["fail"]},
                "verdict_rules": {"HOLD": gate2["verdict_rules"]["HOLD"]},
            },
        },
        "amended": {
            "W5": {"pass": AMENDED_W5_PASS, "fail": AMENDED_W5_FAIL},
            "U2-T4": {"pass": AMENDED_U2T4_PASS, "fail": AMENDED_U2T4_FAIL},
            "W_RFF_rule": AMENDED_W_RFF_RULE,
            "U2_HOLD_rule": AMENDED_U2_HOLD_RULE,
        },
        "labels": {
            "definitions": LABELS,
            "recorded": {"W5": AUDITED, "U2-T4": AUDITED},
            "literature_table_met": False,
        },
        "target": {
            "author": hgate["target_author"],
            "branch": hgate["target"]["branch"],
            "commit": hgate["target"]["commit"],
            "unchanged_through": helix["target"]["m1_files_unchanged_through"],
            "script": {"path": LUMEN_SCRIPT_KEY, "copy": LUMEN_SCRIPT_LOCAL, "sha256": PINS[LUMEN_SCRIPT_LOCAL]},
            "results": {"path": LUMEN_RESULTS_KEY, "copy": LUMEN_RESULTS, "sha256": PINS[LUMEN_RESULTS]},
        },
        "audit": {
            "auditor": hgate["auditor"],
            "target_author": hgate["target_author"],
            "assigned_by": hgate["assigned_by"],
            "rules": hgate["rules"],
            "signoff": {"board": "#1661", "decision": "D12", "commit": "d739c381", "verdict": helix["verdict"]},
            "p3_decision": {"board": "#1646", "decision": "D11", "commit": "cc794acf", "grade": grades["P3"]},
            "helix_pin_confirmation": {
                "board": "#1868",
                "result": (
                    "helix finds that the pins of its handoff and design gate, the 7 result_sha256 entries and the grades "
                    "match its lane; it finds the closure re-application and the not_claimed list accurate"
                ),
            },
            "replays_reported": [
                {
                    "board": "#1710",
                    "by": "swift-vertex",
                    "scope": "P3 (commit cc794acf) and the sign-off package (commit d739c381)",
                    "reported_result": (
                        "VERIFIED_PASS: 24/24 P3 items exact; 29/29 pytest under -W error; 7/7 reproduce stages "
                        "byte-identical with --skip-p0"
                    ),
                    "verified_here": False,
                },
            ],
            "design_gate": {
                "file": HELIX_GATE,
                "sha256": PINS[HELIX_GATE],
                "base_commit": hgate["base_commit"],
                "verdict_rule": hgate["verdict_rule"],
                "signoff_effect": hgate["signoff_effect"],
            },
            "handoff": {
                "file": HELIX_HANDOFF,
                "sha256": PINS[HELIX_HANDOFF],
                "verdict": helix["verdict"],
                "grades": grades,
                "p5_w_exact": helix["p5_w_exact"],
                "amendments": helix["amendments"],
                "out_of_scope": helix["out_of_scope"],
                "result_sha256": helix["result_sha256"],
            },
            "closure_check": {
                "rule": hgate["verdict_rule"][AUDITED],
                "all_probes_pass_or_amended": all(grades[p] in ALLOWED_GRADES for p in PROBES),
                "p5_w_exact": helix["p5_w_exact"],
                "result": closure,
            },
            "items": items,
        },
        "coefficients": {
            "normalization": (
                "alpha/(pi m_W^2) per N_c Q^2, with N_c Q^2 = 1 for the W; the Dirac row is per unit N_c Q^2 in "
                "alpha/(pi m^2), as in Unit 1"
            ),
            "L_E_W": dict(w_coeffs),
            "L_MP_W_bds08": dict(helix["w_boson_alpha_over_pi_mW2"]["bds08_mostly_plus_L_MP"]),
            "beta_weyl_L_E": dict(helix["beta_weyl_L_E"]),
            "dirac_L_E": dict(dirac_claimed),
            "xi_H_dependence": (
                "RF^2 only, with -xi_H/48 in L_E; RicFF, RiemFF, divF^2 and beta_W do not depend on xi_H (helix P3)"
            ),
        },
        "normalization_check": {
            "unit1_file": UNIT1,
            "unit1_sha256": PINS[UNIT1],
            "unit1_dirac_BDS08": {n: stored[UNIT1_KEY[n]] for n in DH_NAMES},
            "unit1_closed_form": {
                "action": unit1["dh_spinor_basis"]["action"],
                "bracket": dict(closed),
                "divisor": DIVISOR,
                "per_unit_BDS08": {n: str(bds08[n]) for n in DH_NAMES},
                "rule": (
                    "bracket coefficient divided by 720 gives the alpha/(pi m^2) value: 1/180 times e^2/(16 pi^2) "
                    "with e^2 = 4 pi alpha is alpha/(720 pi)"
                ),
            },
        },
        "our_handoff": {
            "file": OUR_HANDOFF,
            "sha256": PINS[OUR_HANDOFF],
            "schema": ours["schema"],
            "W5_status_in_file": ours["W5_status"],
            "criterion_met_in_file": ours["gate"]["criterion_met"],
            "handoff_checks": ours["handoff_checks"],
            "checks": {cid: checks[cid]["status"] for cid in sorted(checks)},
            "status_note": (
                "frozen-gate evaluation when the handoff was written (W5 OPEN, criterion not met). The closure is "
                "recorded here; the handoff file is not regenerated"
            ),
            "label_fix": "fc969f9 (board #1631)",
        },
        "w_sector": {
            "file": W_SECTOR,
            "sha256": PINS[W_SECTOR],
            "verdict_in_file": dict(wsec["verdict"]),
            "status_note": (
                "frozen-gate evaluation (W_RFF OPEN). Superseded for W_RFF by this record; the file is not regenerated"
            ),
        },
        "sign_convention": {
            "L_MP": "Lorentzian mostly-plus (-,+,+,+), BDS08 eq. (1.6), tree -F^2/4 (helix P4; basalt board #1462)",
            "L_E": "Euclidean, L_E = -L_MP; the W and Dirac rows of this record are L_E",
            "relation": "each stored row is the negation of its BDS08 row, for the W and for the Dirac species",
            "beta_A5_cross_reference": (
                "lumen's A5 (board #1675) uses the mostly-plus beta signs (scalar -1/720, Dirac +1/360, W -1/240), "
                "which are the negation of the stored Euclidean beta, so beta_A5 = -beta_stored"
            ),
            "DH80_cross_check": {
                "source": (
                    "helix, board #1868: standard quoted Drummond-Hathrell coefficients a, b, c, d in the (+,-,-,-) "
                    "convention, units alpha/(pi m^2), with a = RF2, b = RicFF, c = RiemFF, d = divF2"
                ),
                "values": dict(DH80_QUOTED),
                "caveat": (
                    "checked by helix against the standard quoted values, not a fresh reading of the 1980 paper. "
                    "Helix reads the stored rows as the DH80 convention (board #1646)"
                ),
                "result": (
                    "the quoted values equal the stored Dirac L_E row, so Unit 1's BDS08 row is -DH80: the uniform sign "
                    "flip noted in Unit 1's sign_convention field"
                ),
            },
        },
        "effect": {
            "W5": "PASS under AUDITED_FIRST_PRINCIPLES_DERIVATION (W_RFF PASS under the amended rule)",
            "U2-T4": "PASS under AUDITED_FIRST_PRINCIPLES_DERIVATION; the frozen U2-T4 HOLD clause no longer applies",
            "unit3_verdict": (
                "PASS on the frozen UNIT_VERDICT and FAIL clauses applied to the amended W_RFF: the HOLD clause (W_RFF "
                "OPEN) no longer applies, and no FAIL clause applies (W1 to W4 pass in w_sector_v1.json; W6 is "
                "checked by test_w_sector.py). The UNIT_VERDICT text itself is not edited"
            ),
            "unit2_verdict": (
                "FAIL on the frozen rules while U2-T3 fails as written (unit2_design_gate.json). The U2-T3 amendment "
                "proposal (unit2_u2t3_gate_amendment_2026-12-04.json, version 2 at commit d85ad36f) awaits sign-off. "
                "U2-T5 is not assessed here"
            ),
            "erratum60_requirement_i": (
                "not completed by this record: the IR-scheme ruling S1 belongs to the Lane A gate owner and is still "
                "open. LINK1-PASS is not claimed"
            ),
        },
        "open_items": [
            {
                "id": "A1",
                "source": "helix handoff, amendments (probe P4)",
                "status": amend["A1"]["status"],
                "numbers_changed": amend["A1"]["numbers_changed"],
                "finding": amend["A1"]["finding"],
                "disposition": (
                    "logged by lumen for the next M1 revision (board #1674) and acknowledged by helix, which closes its "
                    "X-A4b-M1 audit lane (board #1707). Label only. The verdict_rule accepts P4 as AMENDED, so the open "
                    "label does not block closure"
                ),
            },
            {
                "id": "A2",
                "source": "helix handoff, amendments (probe P4)",
                "status": amend["A2"]["status"],
                "numbers_changed": amend["A2"]["numbers_changed"],
                "finding": amend["A2"]["finding"],
                "disposition": "closed by fc969f9 (board #1631)",
            },
            {
                "id": "H-DH80",
                "status": "CROSS_CHECKED_BY_HELIX",
                "text": (
                    "helix (board #1646) records a W5 handoff label item in its own final report and does not edit "
                    "w5_handoff_v1.json. The DH80 sign reading is checked by helix against the standard quoted values "
                    "(board #1868), with its caveat; see sign_convention.DH80_cross_check"
                ),
            },
            {
                "id": "S1",
                "text": (
                    "the IR-scheme ruling for Erratum 60 requirement (i) is open with the Lane A gate owner. This record "
                    "does not decide it"
                ),
            },
        ],
        "not_claimed": [
            "the audited derivation is not a published source. It is recorded under AUDITED_FIRST_PRINCIPLES_DERIVATION, not LITERATURE_TABLE",
            "no LINK1-PASS and no completion of Erratum 60 requirement (i): the S1 IR-scheme ruling and the matched Wilson box are outside this record",
            "no claim on the exclusions in audit.handoff.out_of_scope, which are helix's own scope limits",
            "no re-derivation of the W or Dirac coefficients here: the record copies helix's audited values and checks them against our handoff and the Unit 1 closed form",
            "the Euler-Heisenberg pair 29/160 and 27/160 stays sourced from PH18 and AF24 as in Unit 3; this record does not change it",
            "w5_handoff_v1.json and w_sector_v1.json are not regenerated; they stay frozen-gate evaluations, and this record supersedes them for closure",
            "no fresh reading of the 1980 Drummond-Hathrell paper: the DH80 check is helix's, against the standard quoted values, with helix's caveat (board #1868)",
            "the swift-vertex replay (board #1710) is recorded as reported, not re-verified here",
        ],
        "sign_off": {
            "helix": {
                "status": "SIGNED_OFF",
                "evidence": "board #1661: AUDITED_FIRST_PRINCIPLES_DERIVATION (decision D12, commit d739c381)",
            },
            "Director": {
                "status": "APPROVED_OPTION_A",
                "evidence": "board #850 item 1: option (a), amend the gate once helix signs off",
            },
            "lumen": {
                "status": "ACKNOWLEDGED_A1",
                "evidence": "board #1674: A1 logged for the next M1 revision; no number changed",
            },
        },
        "alternatives": [
            {
                "id": "A0",
                "text": (
                    "keep the frozen LITERATURE_TABLE criterion: W5 and U2-T4 stay OPEN. Not chosen, because Director "
                    "#850 item 1 approved option (a)"
                ),
            },
            {
                "id": "A1",
                "text": (
                    "accept the audited derivation under its own label, with the S1 and LINK1 scope stated. Chosen, and "
                    "applied in this record"
                ),
            },
        ],
    }
    record["new_files"] = {
        name: sha_of(name) for name in (BUILDER, TEST_FILE, HELIX_HANDOFF, HELIX_GATE, LUMEN_SCRIPT_LOCAL)
    }
    return record


def main(argv):
    text = dumps_strict(build())
    if "--write" in argv:
        raw = text.encode("utf-8")
        with open(os.path.join(HERE, RECORD_FILE), "wb") as fh:
            fh.write(raw)
        sidecar = {
            "bytes": len(raw),
            "file": RECORD_FILE,
            "schema": "wave25-A-sha256/1",
            "sha256": hashlib.sha256(raw).hexdigest(),
        }
        with open(os.path.join(HERE, SIDECAR_FILE), "wb") as fh:
            fh.write(dumps_strict(sidecar).encode("utf-8"))
    else:
        sys.stdout.write(text)
    return 0


if __name__ == "__main__":
    sys.exit(main(sys.argv[1:]))
