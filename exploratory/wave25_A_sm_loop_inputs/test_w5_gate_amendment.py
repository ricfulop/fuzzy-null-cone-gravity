"""Wave 25 Lane A: tests for the W5 and U2-T4 gate-amendment record (Director #850, item 1).

The record comes from build_w5_gate_amendment.py. These tests check that it is strict RFC-8259 JSON and matches the
builder; that each pinned input still hashes to its pin; that the frozen gate texts are quoted verbatim and the gates
are unedited; that helix's closure rule holds for helix's grades; that the W and Dirac coefficients agree across the
handoffs and the Unit 1 closed form; and that a change to each headline number is caught.

Run from this folder:
  python3 -I -B -m pytest -p no:cacheprovider -W error -q test_w5_gate_amendment.py
"""
import copy
import hashlib
import json
import os
import re
from fractions import Fraction

import pytest

import build_w5_gate_amendment as bw

HERE = os.path.dirname(os.path.abspath(__file__))
BANNED = chr(111) + chr(114) + chr(120)  # built at run time, never written literally
NEW_FILES = [
    bw.BUILDER,
    bw.TEST_FILE,
    bw.RECORD_FILE,
    bw.SIDECAR_FILE,
    bw.HELIX_HANDOFF,
    bw.HELIX_GATE,
    bw.LUMEN_SCRIPT_LOCAL,
]
PROBES = ("P0", "P1", "P2", "P3", "P4", "P5")
ALLOWED = ("VERIFIED_PASS", "AMENDED")
ITEM_PROBES = {"(i)": "P1", "(ii)": "P2", "(iii)": "P3", "(iv)": "P4"}
DH_NAMES = ("RF2", "RicFF", "RiemFF", "divF2")
UNIT1_KEY = {"RF2": "RF2", "RicFF": "RicciFF", "RiemFF": "RiemFF", "divF2": "divF2"}
AUDITED = "AUDITED_FIRST_PRINCIPLES_DERIVATION"


def _reject(token):
    raise ValueError("non-RFC-8259 constant: " + token)


def _read(name):
    with open(os.path.join(HERE, name), "rb") as fh:
        return fh.read()


def _strict_load(raw):
    return json.loads(raw.decode("utf-8"), parse_constant=_reject)


def _sha(name):
    return hashlib.sha256(_read(name)).hexdigest()


def _linear(expr):
    """Parse an expression such as '-3/32 - xi_H/48' into (constant, xi_H coefficient), exactly, without eval."""
    const, xi = Fraction(0), Fraction(0)
    for sign, body in re.findall(r"([+-]?)([^+-]+)", expr.replace(" ", "")):
        s = -1 if sign == "-" else 1
        if body.startswith("xi_H"):
            rest = body[len("xi_H"):]
            assert rest == "" or rest.startswith("/"), expr
            xi += s * (Fraction(1) if rest == "" else Fraction(1) / Fraction(rest[1:]))
        else:
            const += s * Fraction(body)
    return const, xi


def _bracket(action):
    """The bracket of the Unit 1 closed form, parsed from its text."""
    m = re.search(r"\[(.*?)\]", action)
    assert m and "1/(180 (4 pi)^2 m^2)" in action, action
    names = {"R F^2": "RF2", "R_mnab": "RiemFF", "R_mn": "RicFF", "(div F)^2": "divF2"}
    out = {}
    for sign, num, term in re.findall(r"([+-]?)\s*(\d+)\s*(R F\^2|R_mnab|R_mn|\(div F\)\^2)", m.group(1)):
        out[names[term]] = (-1 if sign == "-" else 1) * int(num)
    assert sorted(out) == sorted(DH_NAMES), out
    return out


def _closure(grades, p5_exact):
    """helix's AUDITED_FIRST_PRINCIPLES_DERIVATION rule, written independently of the builder."""
    if sorted(grades) == sorted(PROBES) and all(grades[p] in ALLOWED for p in PROBES) and p5_exact is True:
        return AUDITED
    return "NOT_CLOSED"


def _problems(rec):
    """Recheck the record against the source files. Returns the disagreements; an empty list means it agrees."""
    out = []
    h = _strict_load(_read(bw.HELIX_HANDOFF))
    g = _strict_load(_read(bw.HELIX_GATE))
    g3 = _strict_load(_read(bw.U3_GATE))
    g2 = _strict_load(_read(bw.U2_GATE))
    ours = _strict_load(_read(bw.OUR_HANDOFF))
    unit1 = _strict_load(_read(bw.UNIT1))
    t3 = {t["id"]: t for t in g3["tasks"]}
    t2 = {t["id"]: t for t in g2["tasks"]}
    grades = h["grades"]
    aud = rec["audit"]

    if aud["handoff"]["grades"] != grades:
        out.append("grades")
    if aud["handoff"]["p5_w_exact"] != h["p5_w_exact"]:
        out.append("p5_w_exact")
    if aud["handoff"]["verdict"] != h["verdict"]:
        out.append("verdict")
    if aud["handoff"]["amendments"] != h["amendments"]:
        out.append("amendments")
    if aud["handoff"]["out_of_scope"] != h["out_of_scope"]:
        out.append("out_of_scope")
    if aud["handoff"]["result_sha256"] != h["result_sha256"]:
        out.append("result_sha256")
    if aud["handoff"]["sha256"] != _sha(bw.HELIX_HANDOFF):
        out.append("helix handoff pin")
    if aud["design_gate"]["sha256"] != _sha(bw.HELIX_GATE):
        out.append("helix gate pin")
    if aud["closure_check"]["result"] != _closure(grades, h["p5_w_exact"]):
        out.append("closure result")
    if aud["closure_check"]["rule"] != g["verdict_rule"][AUDITED]:
        out.append("closure rule text")
    for item, probe in ITEM_PROBES.items():
        want = {"probe": probe, "grade": grades[probe], "scope": g["probes"][probe]}
        if aud["items"].get(item) != want:
            out.append("item " + item)
    if rec["labels"]["recorded"].get("W5") != AUDITED:
        out.append("label W5")
    if rec["labels"]["recorded"].get("U2-T4") != AUDITED:
        out.append("label U2-T4")

    hw = h["w_boson_alpha_over_pi_mW2"]
    if rec["coefficients"]["L_E_W"] != hw["L_E_euclidean_target_standard"]:
        out.append("L_E_W")
    if rec["coefficients"]["L_MP_W_bds08"] != hw["bds08_mostly_plus_L_MP"]:
        out.append("L_MP_W")
    if rec["coefficients"]["beta_weyl_L_E"] != h["beta_weyl_L_E"]:
        out.append("beta_weyl_L_E")
    if rec["coefficients"]["dirac_L_E"] != g["target"]["claimed_dirac_standard_sign"]:
        out.append("dirac_L_E")

    stored = unit1["dh_spinor_basis"]["per_unit_N_c_Q2_units_alpha_over_pi_over_m2"]
    action = unit1["dh_spinor_basis"]["action"]
    closed = _bracket(action)
    nc = rec["normalization_check"]
    if nc["unit1_closed_form"]["action"] != action:
        out.append("closed-form action")
    if nc["unit1_closed_form"]["bracket"] != closed:
        out.append("closed-form bracket")
    for n in DH_NAMES:
        if nc["unit1_dirac_BDS08"][n] != stored[UNIT1_KEY[n]]:
            out.append("unit1 " + n)
        if Fraction(closed[n], 720) != Fraction(stored[UNIT1_KEY[n]]):
            out.append("closed form " + n)
    dh80 = rec["sign_convention"]["DH80_cross_check"]["values"]
    for n in DH_NAMES:
        if Fraction(dh80[n]) != Fraction(rec["coefficients"]["dirac_L_E"][n]):
            out.append("DH80 quote differs from the Dirac row " + n)
        if Fraction(dh80[n]) != -Fraction(closed[n], 720):
            out.append("DH80 quote is not -BDS08 " + n)

    if rec["frozen_gates"]["unit3"]["W5"] != {"pass": t3["W5"]["pass"], "fail": t3["W5"]["fail"]}:
        out.append("frozen W5 text")
    if rec["frozen_gates"]["unit2"]["U2-T4"] != {"pass": t2["U2-T4"]["pass"], "fail": t2["U2-T4"]["fail"]}:
        out.append("frozen U2-T4 text")
    if rec["frozen_gates"]["unit3"]["verdict_rules"]["UNIT_VERDICT"] != g3["verdict_rules"]["UNIT_VERDICT"]:
        out.append("frozen UNIT_VERDICT text")
    if rec["frozen_gates"]["unit3"]["sha256"] != _sha(bw.U3_GATE):
        out.append("frozen U3 gate pin")
    if rec["frozen_gates"]["unit2"]["sha256"] != _sha(bw.U2_GATE):
        out.append("frozen U2 gate pin")

    checks = {c["id"]: c["status"] for c in ours["checks"]}
    if rec["our_handoff"]["checks"] != checks:
        out.append("our handoff checks")
    for name, sha in rec["new_files"].items():
        if _sha(name) != sha:
            out.append("new file " + name)
    return out


MUTATIONS = [
    ("W RF2 xi_H coefficient", lambda r: r["coefficients"]["L_E_W"].update(RF2="-3/32 - xi_H/24")),
    ("W RiemFF constant", lambda r: r["coefficients"]["L_E_W"].update(RiemFF="1/120")),
    ("W Weyl beta", lambda r: r["coefficients"]["beta_weyl_L_E"].update(w_boson="1/120")),
    ("Dirac RF2 in L_E", lambda r: r["coefficients"]["dirac_L_E"].update(RF2="-1/145")),
    ("Unit 1 Dirac RicFF", lambda r: r["normalization_check"]["unit1_dirac_BDS08"].update(RicFF="13/360")),
    ("helix grade P4", lambda r: r["audit"]["handoff"]["grades"].update(P4="VERIFIED_PASS")),
    ("helix P5 exactness", lambda r: r["audit"]["handoff"].update(p5_w_exact=False)),
    ("helix verdict", lambda r: r["audit"]["handoff"].update(verdict="CONFIRMED_WITH_CORRECTIONS")),
    ("closure result", lambda r: r["audit"]["closure_check"].update(result="NOT_CLOSED")),
    ("W5 label", lambda r: r["labels"]["recorded"].update(W5="LITERATURE_TABLE")),
    ("U2-T4 label", lambda r: r["labels"]["recorded"].update({"U2-T4": "LITERATURE_TABLE"})),
    (
        "frozen W5 pass text",
        lambda r: r["frozen_gates"]["unit3"]["W5"].update(
            {"pass": r["frozen_gates"]["unit3"]["W5"]["pass"].replace("normalized", "normalised")}
        ),
    ),
    ("frozen U3 gate pin", lambda r: r["frozen_gates"]["unit3"].update(sha256="0" * 64)),
    ("item (iv) probe", lambda r: r["audit"]["items"]["(iv)"].update(probe="P3")),
    ("DH80 quoted b", lambda r: r["sign_convention"]["DH80_cross_check"]["values"].update(RicFF="26/721")),
    ("new-file pin", lambda r: r["new_files"].update({bw.BUILDER: "0" * 64})),
]


def test_record_is_strict_canonical_json():
    raw = _read(bw.RECORD_FILE)
    rec = _strict_load(raw)
    assert raw.endswith(b"\n")
    assert raw.decode("utf-8") == bw.dumps_strict(rec)


def test_record_matches_builder():
    assert _read(bw.RECORD_FILE).decode("utf-8") == bw.dumps_strict(bw.build())


def test_sidecar_pins_record():
    raw = _read(bw.RECORD_FILE)
    side = _strict_load(_read(bw.SIDECAR_FILE))
    assert side == {
        "bytes": len(raw),
        "file": bw.RECORD_FILE,
        "schema": "wave25-A-sha256/1",
        "sha256": hashlib.sha256(raw).hexdigest(),
    }


def test_inputs_match_their_pins():
    for name, want in bw.PINS.items():
        assert _sha(name) == want, name


def test_record_agrees_with_source_files():
    rec = _strict_load(_read(bw.RECORD_FILE))
    assert _problems(rec) == []


def test_frozen_gates_unedited_and_amended_texts_differ():
    rec = _strict_load(_read(bw.RECORD_FILE))
    assert rec["frozen_gates"]["unit3"]["edited_by_this_record"] is False
    assert rec["frozen_gates"]["unit2"]["edited_by_this_record"] is False
    assert rec["amended"]["W5"]["pass"] != rec["frozen_gates"]["unit3"]["W5"]["pass"]
    assert rec["amended"]["W5"]["fail"] != rec["frozen_gates"]["unit3"]["W5"]["fail"]
    assert rec["amended"]["U2-T4"]["pass"] != rec["frozen_gates"]["unit2"]["U2-T4"]["pass"]
    assert rec["amended"]["U2-T4"]["fail"] != rec["frozen_gates"]["unit2"]["U2-T4"]["fail"]


def test_helix_closure_rule_holds_for_its_grades():
    h = _strict_load(_read(bw.HELIX_HANDOFF))
    assert set(h["grades"]) == set(PROBES)
    assert all(h["grades"][p] in ALLOWED for p in PROBES)
    assert h["p5_w_exact"] is True
    assert h["verdict"] == AUDITED
    assert _closure(h["grades"], h["p5_w_exact"]) == AUDITED
    assert all(a["numbers_changed"] is False for a in h["amendments"])
    rec = _strict_load(_read(bw.RECORD_FILE))
    assert rec["audit"]["closure_check"]["result"] == AUDITED
    assert rec["labels"]["literature_table_met"] is False
    assert rec["status"] == "APPLIED"


def test_items_map_to_probes_with_helix_scope():
    rec = _strict_load(_read(bw.RECORD_FILE))
    h = _strict_load(_read(bw.HELIX_HANDOFF))
    g = _strict_load(_read(bw.HELIX_GATE))
    for item, probe in ITEM_PROBES.items():
        entry = rec["audit"]["items"][item]
        assert entry["probe"] == probe
        assert entry["grade"] == h["grades"][probe]
        assert entry["scope"] == g["probes"][probe]
        assert entry["scope"].startswith(item)


def test_w_coefficients_sign_and_xi_dependence():
    coeffs = _strict_load(_read(bw.RECORD_FILE))["coefficients"]
    for n in DH_NAMES:
        c0, cx = _linear(coeffs["L_E_W"][n])
        b0, bx = _linear(coeffs["L_MP_W_bds08"][n])
        assert (b0, bx) == (-c0, -cx), n  # BDS08 is the negation of L_E
    assert _linear(coeffs["L_E_W"]["RF2"]) == (Fraction(-3, 32), Fraction(-1, 48))
    for n in ("RicFF", "RiemFF", "divF2"):
        assert _linear(coeffs["L_E_W"][n])[1] == 0, n


def test_w_coefficients_match_our_handoff_checks():
    rec = _strict_load(_read(bw.RECORD_FILE))
    ours = _strict_load(_read(bw.OUR_HANDOFF))
    checks = {c["id"]: c for c in ours["checks"]}
    v4 = checks["V4"]["detail"]["w_bds08_xi0"]
    for n in DH_NAMES:
        assert _linear(rec["coefficients"]["L_MP_W_bds08"][n])[0] == Fraction(v4[UNIT1_KEY[n]]), n
    assert checks["V5"]["detail"]["w_boson"] == "-1/48"
    for cid in ("V3", "V4", "V5", "V6", "V7"):
        assert checks[cid]["status"] == "PASS", cid


def test_beta_follows_spin_rule_and_ratio():
    rec = _strict_load(_read(bw.RECORD_FILE))
    ours = _strict_load(_read(bw.OUR_HANDOFF))
    beta = rec["coefficients"]["beta_weyl_L_E"]

    def rule(two_s):
        return Fraction((-1) ** two_s * (two_s + 1), 720)

    assert Fraction(beta["complex_scalar"]) == rule(0)
    assert Fraction(beta["dirac"]) == rule(1)
    assert Fraction(beta["w_boson"]) == rule(2)
    v6 = {c["id"]: c for c in ours["checks"]}["V6"]["detail"]
    assert v6 == {"complex_scalar": beta["complex_scalar"], "dirac_spinor": beta["dirac"], "w_boson": beta["w_boson"]}
    assert Fraction(beta["w_boson"]) / Fraction(beta["dirac"]) == Fraction(-3, 2)


def test_dirac_coefficients_follow_from_the_unit1_closed_form():
    rec = _strict_load(_read(bw.RECORD_FILE))
    unit1 = _strict_load(_read(bw.UNIT1))
    spec = unit1["dh_spinor_basis"]
    assert "1/(180 (4 pi)^2 m^2)" in spec["action"]
    bracket = _bracket(spec["action"])
    stored = spec["per_unit_N_c_Q2_units_alpha_over_pi_over_m2"]
    for n in DH_NAMES:
        bds08 = Fraction(bracket[n], 180 * 4)  # e^2 = 4 pi alpha turns 1/(16 pi^2) into alpha/(4 pi)
        assert bds08 == Fraction(stored[UNIT1_KEY[n]]), n
        assert -bds08 == Fraction(rec["coefficients"]["dirac_L_E"][n]), n
    assert rec["normalization_check"]["unit1_closed_form"]["bracket"] == bracket


def test_dh80_cross_check_is_a_consistent_triangle():
    rec = _strict_load(_read(bw.RECORD_FILE))
    check = rec["sign_convention"]["DH80_cross_check"]
    unit1 = _strict_load(_read(bw.UNIT1))
    spec = unit1["dh_spinor_basis"]
    stored = spec["per_unit_N_c_Q2_units_alpha_over_pi_over_m2"]
    bracket = _bracket(spec["action"])
    assert check["source"].startswith("helix, board #1868")
    assert "not a fresh reading" in check["caveat"]
    for n in DH_NAMES:
        quoted = Fraction(check["values"][n])
        assert quoted == Fraction(rec["coefficients"]["dirac_L_E"][n]), n  # quoted DH80 = stored Dirac L_E
        assert quoted == -Fraction(stored[UNIT1_KEY[n]]), n  # = -BDS08 (Unit 1)
        assert quoted == -Fraction(bracket[n], 720), n  # = -(closed-form bracket)/720


def test_scope_statements_are_recorded():
    rec = _strict_load(_read(bw.RECORD_FILE))
    h = _strict_load(_read(bw.HELIX_HANDOFF))
    assert rec["audit"]["handoff"]["out_of_scope"] == h["out_of_scope"]
    assert any("LINK1-PASS" in s for s in rec["not_claimed"])
    assert any(item.get("id") == "S1" for item in rec["open_items"])
    assert "not completed" in rec["effect"]["erratum60_requirement_i"]


def test_new_file_pins_in_record():
    rec = _strict_load(_read(bw.RECORD_FILE))
    assert set(rec["new_files"]) == {bw.BUILDER, bw.TEST_FILE, bw.HELIX_HANDOFF, bw.HELIX_GATE, bw.LUMEN_SCRIPT_LOCAL}
    for name, sha in rec["new_files"].items():
        assert _sha(name) == sha, name


def test_banned_token_absent_from_new_files():
    for name in NEW_FILES:
        assert BANNED not in name.lower(), name
        assert BANNED not in _read(name).decode("utf-8").lower(), name


@pytest.mark.parametrize("name,mutate", MUTATIONS, ids=[m[0] for m in MUTATIONS])
def test_mutation_is_caught(name, mutate):
    rec = _strict_load(_read(bw.RECORD_FILE))
    assert _problems(rec) == []  # control: the record itself is clean
    m = copy.deepcopy(rec)
    mutate(m)
    assert m != rec, name  # the mutation really changed the record
    assert _problems(m), name
