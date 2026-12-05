"""Wave 25 Lane A, U2-T3 gate amendment version 3: approvals, handles, findings and record integrity.

Run from this folder:
  python3 -I -B build_u2t3_gate_amendment_v3.py
  python3 -I -B -m pytest -p no:cacheprovider -W error -rs -q test_u2t3_gate_amendment_v3.py
"""
import copy
import hashlib
import os
import re
import sys

import pytest

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)
import build_u2t3_gate_amendment_v3 as bv3  # noqa: E402

BANNED = chr(111) + chr(114) + chr(120)
GATE_FILE = "unit2_design_gate.json"
GATE_SHA = "a554642a5cc1336ce7fe5c389618888a048fd7b311dd0ea07272a194663ea9e0"
NEW_FILES = [
    bv3.V3_FILE,
    bv3.V3_SHA_FILE,
    "build_u2t3_gate_amendment_v3.py",
    "test_u2t3_gate_amendment_v3.py",
]
CHANGEABLE_TOP = ("date", "status", "sign_off", "verifications", "not_claimed", "revision")
CHANGEABLE_PATHS = (
    ("evidence", "closed_form_crosscheck", "source"),
    ("evidence", "tt_identity", "scope"),
)
OLD_1237 = re.compile(r"(?<![\w-])pumice, board post #1237")
OLD_1612 = re.compile(r"(?<![\w-])pumice #1612")
EXPECTED_CITES = {
    "boron": ["#2823"],
    "pumice": ["#1625", "#2827"],
    "Director": ["#2784", "#2823"],
}
EXPECTED_VERIFICATIONS = [
    ("swift-pumice", "#2718"),
    ("pumice", "#2739"),
    ("pumice", "#2790"),
    ("argon", "#2782"),
]
REVISION_PIECES = (
    "F01",
    "F02",
    "#2782",
    "#2718",
    "#2827",
    "#2823",
    "#2784",
    "#2998",
    "#3036",
    "zero verdict impact",
)


def _record():
    return bv3.load_strict(bv3.V3_FILE)


def _version2():
    return bv3.load_strict(bv3.V2_FILE)


def _read_bytes(name):
    with open(os.path.join(HERE, name), "rb") as fh:
        return fh.read()


def _content_view(rec):
    view = copy.deepcopy(rec)
    for key in CHANGEABLE_TOP:
        view.pop(key, None)
    for path in CHANGEABLE_PATHS:
        node = view
        for key in path[:-1]:
            node = node[key]
        node.pop(path[-1], None)
    return view


def _strings(obj, path=()):
    if isinstance(obj, dict):
        for key, value in obj.items():
            yield from _strings(value, path + (key,))
    elif isinstance(obj, list):
        for index, value in enumerate(obj):
            yield from _strings(value, path + (index,))
    elif isinstance(obj, str):
        yield path, obj


def check_record(rec, v2):
    """Return the failed checks for a version-3 record; an empty list means it passes."""
    fails = []
    signoff = rec.get("sign_off", [])
    roles = [s.get("role") for s in signoff]
    if roles != ["boron", "pumice", "Director"]:
        fails.append("sign_off roles are %r" % (roles,))
    by_role = {s.get("role"): s for s in signoff}
    for s in signoff:
        if s.get("status") != "APPROVED":
            fails.append("sign_off %s is not APPROVED" % (s.get("role"),))
    for role, cites in EXPECTED_CITES.items():
        source = by_role.get(role, {}).get("source", "")
        for cite in cites:
            if cite not in source:
                fails.append("%s source does not cite %s" % (role, cite))
    for s in signoff:
        if "#2806" in s.get("source", "") or "#2718" in s.get("source", ""):
            fails.append("a verification is recorded as a sign-off")
    if rec.get("status") != "APPROVED":
        fails.append("record status is %r" % (rec.get("status"),))
    source_1237 = rec["evidence"]["closed_form_crosscheck"]["source"]
    if not source_1237.startswith("swift-pumice, board post #1237"):
        fails.append("#1237 is not credited to swift-pumice")
    if "(swift-pumice #1612)" not in rec["evidence"]["tt_identity"]["scope"]:
        fails.append("#1612 is not credited to swift-pumice")
    if "no U2-T3 verdict is issued by this record" not in rec.get("not_claimed", []):
        fails.append("the no-verdict clause is missing")
    if rec["revision"].get("version_2_changes") != v2["revision"]["changes"]:
        fails.append("version 2 history is not kept verbatim")
    ver = rec.get("verifications", [])
    for handle, cite in EXPECTED_VERIFICATIONS:
        if not any(v.get("handle") == handle and cite in v.get("source", "") for v in ver):
            fails.append("verification %s by %s is missing" % (cite, handle))
    changes = " ".join(rec["revision"].get("changes", []))
    for piece in REVISION_PIECES:
        if piece not in changes:
            fails.append("revision does not mention %s" % (piece,))
    for path, text in _strings(rec):
        if path[:2] == ("revision", "version_2_changes"):
            continue
        if OLD_1237.search(text) or OLD_1612.search(text):
            fails.append("old handle at %r" % (path,))
    if _content_view(rec) != _content_view(v2):
        fails.append("content outside the changeable fields differs from version 2")
    return fails


def _finding(rec, fid):
    return next(f for f in rec["findings"] if f["id"] == fid)


def _set(*keys_and_value):
    """Return an editor that sets a nested key path: _set(("a", "b"), value)."""
    path, value = keys_and_value

    def edit(m):
        node = m
        for key in path[:-1]:
            node = node[key]
        node[path[-1]] = value

    return edit


MUTANTS = [
    ("boron back to PENDING", lambda m: m["sign_off"][0].update(status="PENDING")),
    ("Director back to PENDING", lambda m: m["sign_off"][2].update(status="PENDING")),
    ("#1237 credited to pumice", _set(("evidence", "closed_form_crosscheck", "source"), bv3.V2_SOURCE_1237)),
    (
        "#1612 credited to pumice",
        lambda m: m["evidence"]["tt_identity"].update(
            scope=m["evidence"]["tt_identity"]["scope"].replace(bv3.V3_SCOPE_1612, bv3.V2_SCOPE_1612)
        ),
    ),
    (
        "swift-pumice added as a sign-off role",
        lambda m: m["sign_off"].append(
            {"role": "swift-pumice", "status": "APPROVED", "source": "#2806", "note": "mutant"}
        ),
    ),
    ("pumice line without #1625", lambda m: m["sign_off"][1].update(source="#2827")),
    ("#2806 cited as the pumice sign-off", lambda m: m["sign_off"][1].update(source=m["sign_off"][1]["source"] + "; #2806")),
    ("#2718 recorded as a sign-off", lambda m: m["sign_off"][1].update(source=m["sign_off"][1]["source"] + "; #2718")),
    ("no-verdict clause removed", lambda m: m.update(not_claimed=[x for x in m["not_claimed"] if "no U2-T3 verdict" not in x])),
    ("record status reverted", lambda m: m.update(status="PROPOSED_NOT_APPLIED")),
    ("APPLIED before the Director confirms", lambda m: m.update(status="APPLIED")),
    ("tolerance changed", lambda m: m["proposed_amendment"]["tolerance"].update(threshold="1e-5 relative at beta = 1e-4")),
    ("frozen-gate hash changed", lambda m: m["frozen_gate"].update(sha256="0" * 64)),
    ("finding F1 coefficient changed", lambda m: _finding(m, "F1")["computed"]["same"].update(coefficient="1/4")),
    (
        "F01 dropped from the changelog",
        lambda m: m["revision"].update(changes=[c.replace("F01", "F0x") for c in m["revision"]["changes"]]),
    ),
    (
        "swift-pumice verification removed",
        lambda m: m.update(verifications=[v for v in m["verifications"] if v["handle"] != "swift-pumice"]),
    ),
    ("argon audit removed", lambda m: m.update(verifications=[v for v in m["verifications"] if v["handle"] != "argon"])),
    ("version 2 history altered", lambda m: m["revision"]["version_2_changes"].__setitem__(0, "edited")),
    ("pumice #1612 reinstated in the changelog", lambda m: m["revision"]["changes"].append("credit: pumice #1612")),
    ("applies_when text changed", lambda m: m.update(applies_when="changed")),
]


def test_version_2_is_pinned_and_unedited():
    assert bv3.sha256_file(bv3.V2_FILE) == bv3.V2_SHA256


def test_claim_check_results_pin_matches_disk():
    assert bv3.sha256_file(bv3.RESULTS_FILE) == bv3.RESULTS_SHA256


def test_frozen_gate_is_unedited_and_recorded():
    assert hashlib.sha256(_read_bytes(GATE_FILE)).hexdigest() == GATE_SHA
    rec = _record()
    assert rec["frozen_gate"]["sha256"] == GATE_SHA
    assert rec["frozen_gate"]["edited_by_this_record"] is False


def test_version_3_passes_every_check():
    assert check_record(_record(), _version2()) == []


def test_checker_refuses_version_2_as_a_version_3_record():
    assert check_record(_version2(), _version2()) != []


def test_sign_off_roles_statuses_and_applies_when():
    rec = _record()
    assert [s["role"] for s in rec["sign_off"]] == ["boron", "pumice", "Director"]
    assert [s["status"] for s in rec["sign_off"]] == ["APPROVED", "APPROVED", "APPROVED"]
    assert rec["status"] == "APPROVED"


def test_swift_pumice_verifies_and_does_not_sign():
    rec = _record()
    assert all(s["role"] != "swift-pumice" for s in rec["sign_off"])
    assert all("#2806" not in s["source"] for s in rec["sign_off"])
    assert any(v["handle"] == "swift-pumice" and "#2718" in v["source"] for v in rec["verifications"])


def test_handle_credit_for_closed_forms_and_gauge_scope():
    rec = _record()
    assert rec["evidence"]["closed_form_crosscheck"]["source"].startswith(
        "swift-pumice, board post #1237"
    )
    assert "(swift-pumice #1612)" in rec["evidence"]["tt_identity"]["scope"]
    pumice = next(s for s in rec["sign_off"] if s["role"] == "pumice")
    assert "#1625" in pumice["source"] and "#1625" in pumice["note"]


def test_findings_are_carried_not_corrected():
    text = " ".join(_record()["revision"]["changes"])
    assert "not corrected" in text
    for piece in ("F01", "F02", "#2782", "zero verdict impact", "3a6ed644"):
        assert piece in text, piece
    assert any("F01" in x and "F02" in x for x in _record()["not_claimed"])


def test_record_is_strict_rfc8259_and_canonical():
    raw = _read_bytes(bv3.V3_FILE).decode("utf-8")
    assert raw == bv3.dumps_strict(bv3.loads_strict(raw))


def test_each_mutant_is_refused():
    rec, v2 = _record(), _version2()
    missed = []
    for label, edit in MUTANTS:
        m = copy.deepcopy(rec)
        edit(m)
        assert m != rec, label
        if check_record(m, v2) == []:
            missed.append(label)
    assert missed == []


def test_builder_reproduces_the_version_3_bytes():
    assert _read_bytes(bv3.V3_FILE) == bv3.build_text().encode("utf-8")


def test_sidecar_matches_version_3():
    raw = _read_bytes(bv3.V3_FILE)
    side = bv3.load_strict(bv3.V3_SHA_FILE)
    assert side == {
        "bytes": len(raw),
        "file": bv3.V3_FILE,
        "schema": "wave25-A-sha256/1",
        "sha256": hashlib.sha256(raw).hexdigest(),
    }
    assert _read_bytes(bv3.V3_SHA_FILE) == bv3.dumps_strict(side).encode("utf-8")


def test_strict_json_refuses_duplicates_and_nonfinite_numbers():
    with pytest.raises(ValueError):
        bv3.loads_strict('{"a": 1, "a": 2}')
    with pytest.raises(ValueError):
        bv3.loads_strict('{"a": NaN}')
    with pytest.raises(ValueError):
        bv3.loads_strict('{"a": Infinity}')
    with pytest.raises(ValueError):
        bv3.loads_strict('{"a": -Infinity}')
    assert bv3.loads_strict('{"a": 1.5}') == {"a": 1.5}


def test_banned_token_absent_from_new_files_and_names():
    for name in NEW_FILES:
        assert BANNED not in name.lower()
        assert BANNED not in _read_bytes(name).decode("utf-8").lower(), name
