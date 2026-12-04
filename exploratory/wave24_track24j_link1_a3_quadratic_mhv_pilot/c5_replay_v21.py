"""Part C: replay 17 (24E) + 20 (X24E) + 15 (24H adversaries) + 25 (X24H adversaries) + 8 (V-series)
records through C5 v2.1 against the classes pre-registered in design_gate.json, and measure each fix.

Every record (raw, reviewed and adversarial) is written to c5/records/. Synthetic admissions are
test-only and keyed by payload digest, as in X24H; production admissions stay empty.
"""
from copy import deepcopy
from fractions import Fraction as F
import hashlib
import json
from pathlib import Path
import shutil
import sys
import tempfile

sys.path.insert(0, str(Path(__file__).resolve().parent))
import common24j as c  # noqa: E402
import c5_interface_v21 as v21  # noqa: E402
import verdict  # noqa: E402


def archived_records():
    runs = c.read_json("inputs/24e/c5_runs.json")["runs"]
    audit = c.read_json("inputs/x24e/adversarial_records.json")
    out = []
    for name, entry in runs.items():
        out.append(("24E", name, entry["record"],
                    dict(entry["record"], matching_provenance=v21.expected_provenance("24E", name))))
    for name, rec in audit.items():
        out.append(("X24E", name, rec, dict(rec, matching_provenance=v21.expected_provenance("X24E", name))))
    return out


def _base():
    recs = {(g, n): rev for g, n, _, rev in archived_records()}
    return deepcopy(recs[("24E", "PC4_origin")]), deepcopy(recs[("24E", "PC1_T6")])


def adversaries_24h():
    base, _ = _base()
    out = []

    def add(name, mutation):
        r = deepcopy(base)
        mutation(r)
        out.append((name, r, None, False))
    add("digest_forgery", lambda r: r["matching_provenance"].update(sha256="0" * 64))
    add("commit_forgery", lambda r: r["matching_provenance"].update(commit="0" * 40))
    add("path_forgery", lambda r: r["matching_provenance"].update(local_path="../evidence"))
    add("source_swap", lambda r: r["matching_provenance"].update(source="24E:PC3_string_tree_box"))
    add("coefficient_swap", lambda r: r["coefficients"].__setitem__(0, ["1/9", "1/8"]))
    add("domain_swap", lambda r: r.update(lnE=["-6", "-6"]))
    add("tolerance_swap", lambda r: r["scheme"].update(tolerance=[0, 0, 0, 1]))
    add("keyhole_as_native", lambda r: r["scheme"].update(name="keyhole_genus_one"))
    add("both_agree", lambda r: r.update(E=["1/1000", "1/1000"]))
    add("missing_cutoff", lambda r: r.pop("lnE"))
    add("boolean_species", lambda r: r["light_content"].update(gravitons=True))
    add("boolean_coefficient", lambda r: r["coefficients"].__setitem__(0, [False, 1]))
    add("reversed_coefficients", lambda r: r["coefficients"].__setitem__(0, ["1", "0"]))
    add("missing_provenance", lambda r: r.pop("matching_provenance"))
    add("off_slice", lambda r: r["slice"].update(f0="-1/1000"))
    return out


def adversaries_x24h():
    """X24H's 25 records (c5_audit.adversaries at 77f7b57), re-expressed with v2.1 provenance."""
    base, pc1 = _base()
    keyhole = c.read_json("inputs/x24e/adversarial_records.json")["keyhole_zero_unsubstantiated"]
    other_sha = v21.ARCHIVES["X24E"]["sha256"]
    shift = [["-1/50", "1/50"]] * 4
    out = []

    def add(name, record, admission=None, tamper=False):
        out.append((name, record, admission, tamper))

    def admitted(record, kind="native", **extra):
        ref = v21.expected_provenance("24E", "audit-synthetic-admission")
        record["matching_provenance"] = ref
        return dict({"provenance": ref, "scope": "synthetic admission (test only)", "kind": kind}, **extra)

    def outside(value, direction, gap=F(1, 10 ** 20)):
        return value + gap if direction > 0 else value - gap

    add("A01_tampered_evidence_bytes", deepcopy(base), tamper=True)
    r = deepcopy(base); r["matching_provenance"]["sha256"] = other_sha
    add("A02_right_path_wrong_hash", r)
    r = deepcopy(base); r["matching_provenance"]["commit"] = c.C24H
    add("A03_right_path_other_real_commit", r)
    r = deepcopy(base); r["normalization"] = dict(r["normalization"], mass_powers=[6, 10, 12, 16])
    add("A04_attested_but_misnormalized_mass_powers", r)
    r = deepcopy(base); r["normalization"] = dict(r["normalization"], units="M_gap = 1, 8 pi G kept, lambda = G_N M_gap^2")
    add("A05_allowlisted_misnormalized_units", r, admitted(r))
    r = deepcopy(base); r["cap_normalization"] = "x^-4"
    add("A06_allowlisted_wrong_cap", r, admitted(r))
    r = deepcopy(base); r["coefficients"] = [["-3183", "-3183"], ["0", "0"], ["0", "0"], ["0", "0"]]
    add("A07_allowlisted_rescaled_by_8pi", r, admitted(r))
    r = deepcopy(keyhole)
    add("A08_conversion_box_too_narrow", r, admitted(r, kind="conversion", target_scheme=v21.NATIVE,
                                                      finite_transfer_coefficients=[["0", "0"]] * 4,
                                                      conversion_shift=shift))
    r = deepcopy(keyhole)
    image = [[str(F(lo) - F(1, 50)), str(F(hi) + F(1, 50))] for lo, hi in keyhole["coefficients"]]
    add("A09_conversion_box_adequate", r, admitted(r, kind="conversion", target_scheme=v21.NATIVE,
                                                    finite_transfer_coefficients=image, conversion_shift=shift))
    r = deepcopy(base); r["lnE"] = ["-10", "-10"]
    add("A10_lnE_lower_edge_point", r, admitted(r))
    r = deepcopy(base); r["lnE"] = ["-42587/10000", "-42587/10000"]
    add("A11_lnE_upper_edge_point", r, admitted(r))
    r = deepcopy(base); r["lnE"] = [str(F(-10) - F(1, 10 ** 30)), "-10"]
    add("A12_lnE_below_lower_edge", r, admitted(r))
    r = deepcopy(base); r["lnE"] = ["-42587/10000", str(F(-42587, 10000) + F(1, 10 ** 30))]
    add("A13_lnE_above_upper_edge", r, admitted(r))
    r = deepcopy(base); r.pop("lnE"); r["E"] = [str(outside(v21.EDGE["lower"][1], 1)), "1/100"]
    add("A14_E_just_inside_lower_edge", r, admitted(r))
    r = deepcopy(base); r.pop("lnE"); r["E"] = [str(outside(v21.EDGE["lower"][0], -1)), "1/100"]
    add("A15_E_just_below_lower_edge", r, admitted(r))
    r = deepcopy(base); r.pop("lnE"); r["E"] = ["1/1000", str(outside(v21.EDGE["upper"][1], 1))]
    add("A16_E_just_above_upper_edge", r, admitted(r))
    r = deepcopy(base); r["lambda"] = ["1/1600", "1/100"]
    add("A17_lambda_closed_full_window", r, admitted(r))
    r = deepcopy(base); r["lambda"] = [str(F(1, 1600) - F(1, 10 ** 30)), "1/800"]
    add("A18_lambda_below_edge", r, admitted(r))
    r = deepcopy(pc1); r["note"] = "rider field"
    add("A19_extra_field_rider", r)
    r = deepcopy(pc1); r["matching_provenance"] = dict(r["matching_provenance"], arxiv_equation="(3.12)")
    add("A20_provenance_extra_key", r)
    r = deepcopy(base); r["coefficients"][0] = ["0/1", "0"]
    add("A21_equivalent_rational_spelling", r)
    r = deepcopy(base); r["lambda"] = [0.00125, 0.00125]
    add("A22_float_lambda", r)
    r = deepcopy(keyhole)
    add("A23_conversion_wrong_target", r, admitted(r, kind="conversion", target_scheme="keyhole_genus_one",
                                                    finite_transfer_coefficients=[["0", "0"]] * 4,
                                                    conversion_shift=shift))
    r = deepcopy(base); r.pop("lnE"); r["E"] = ["1/1000", str(outside(v21.EDGE["upper"][0], -1))]
    add("A25_E_just_inside_upper_edge", r, admitted(r))
    r = deepcopy(base)
    adm = admitted(r)
    missing = dict(adm["provenance"], local_path="inputs/24e/missing.json")
    r["matching_provenance"] = missing
    adm["provenance"] = missing
    add("A24_admission_missing_evidence", r, adm)
    return out


def v_series():
    base, pc1 = _base()
    keyhole = c.read_json("inputs/x24e/adversarial_records.json")["keyhole_zero_unsubstantiated"]
    out = []

    def admitted(record, kind="native", **extra):
        ref = v21.expected_provenance("24E", "audit-synthetic-admission")
        record["matching_provenance"] = ref
        return dict({"provenance": ref, "scope": "synthetic admission (test only)", "kind": kind}, **extra)

    r = deepcopy(base)
    r["matching_provenance"] = {"source": "24E:PC4_origin", "path": "inputs/24e/c5_runs.json",
                                "commit": c.C24E, "sha256": v21.ARCHIVES["24E"]["sha256"]}
    out.append(("V01_legacy_v2_provenance_path_absent_at_commit", r, None, False))
    r = deepcopy(base); r["matching_provenance"] = v21.expected_provenance("24E", "PC4_origin", binding="sha256-only")
    out.append(("V02_sha256_only_binding_replay", r, None, False))
    r = deepcopy(base); r["matching_provenance"] = dict(r["matching_provenance"], commit=c.C24H)
    out.append(("V03_repo_path_at_wrong_commit", r, None, False))
    r = deepcopy(keyhole)
    out.append(("V04_conversion_without_declared_shift", r,
                admitted(r, kind="conversion", target_scheme=v21.NATIVE,
                         finite_transfer_coefficients=[["-1", "1"]] * 4), False))
    r = deepcopy(base); r.pop("lnE"); r["E"] = ["1/1000", "1/100"]
    out.append(("V05_E_interior", r, admitted(r), False))
    r = deepcopy(base); r.pop("lnE"); r["E"] = ["1/10000000", "1/100"]
    out.append(("V06_E_far_below_window", r, admitted(r), False))
    out.append(("V07_replay_scope_in_class_result", deepcopy(pc1), None, False))
    r = deepcopy(base); r["lambda"] = ["1/800", "1/400"]
    out.append(("V08_admission_scope_in_class_result", r, admitted(r), False))
    return out


def tamper_root(tmp):
    shutil.copytree(c.ROOT / "inputs", Path(tmp) / "inputs")
    path = Path(tmp) / "inputs/24e/c5_runs.json"
    data = path.read_bytes()
    path.write_bytes(data[:-1] + b" " + data[-1:])
    return Path(tmp)


def classify_all(own, tampered, items, expected):
    rows = []
    for name, record, admission, tamper in items:
        clf = tampered if tamper else own
        clf.admissions = {v21.payload_digest(record): admission} if admission else {}
        try:
            got = clf.classify(record)
            crashed = False
        except Exception as error:      # a crash is itself a measured failure (X03)
            got, crashed = {"class": "CRASH", "reason": repr(error)}, True
        clf.admissions = {}
        rows.append({"name": name, "expected": expected[name], "got": got["class"], "crashed": crashed,
                     "scope": got.get("scope"), "qualified_class": got.get("qualified_class"),
                     "provenance_binding": got.get("provenance_binding"), "reason": got.get("reason", "")})
    return rows


def link1_checks():
    """X06 measured checks on verdict.link1 with synthetic approvals and 24H's committed fixtures."""
    definition = verdict.load_definition()
    roles = list(definition["required_artifacts"])
    refs = {}
    for role in roles:
        rel = f"{c.DIR24H}/fixtures/{role}.json"
        data = verdict.committed_bytes(c.C24H, rel)
        refs[role] = {"commit": c.C24H, "path": rel, "sha256": hashlib.sha256(data).hexdigest()}
    certified = {g: "CERTIFIED" for g in definition["grades"]}
    reach = verdict.link1(certified, refs, "synthetic-only", approvals=refs)["verdict"]
    production = verdict.link1(certified, refs, "synthetic-only")["verdict"]
    empty_def = dict(definition, required_artifacts={})
    empty = verdict.link1(certified, refs, "synthetic-only", approvals=refs, definition=empty_def)["verdict"]

    def resolve_list(commit, path):
        data = verdict.committed_bytes(commit, path)
        if path.endswith("spectrum.json"):
            doc = json.loads(data)
            doc["ir_scheme"] = ["scheme A", "scheme B"]
            data = json.dumps(doc).encode()
        return data
    refs_list = dict(refs)
    refs_list["spectrum"] = dict(refs["spectrum"], sha256=hashlib.sha256(resolve_list(c.C24H, refs["spectrum"]["path"])).hexdigest())
    ir_list = verdict.link1(certified, refs_list, "synthetic-only", approvals=refs_list, resolve=resolve_list)["verdict"]

    def resolve_two(commit, path):
        data = verdict.committed_bytes(commit, path)
        if path.endswith("normalization.json"):
            doc = json.loads(data)
            doc["ir_scheme"] = "another scheme"
            data = json.dumps(doc).encode()
        return data
    refs_two = dict(refs)
    refs_two["normalization"] = dict(refs["normalization"], sha256=hashlib.sha256(resolve_two(c.C24H, refs["normalization"]["path"])).hexdigest())
    ir_two = verdict.link1(certified, refs_two, "synthetic-only", approvals=refs_two, resolve=resolve_two)["verdict"]
    tampered = verdict.load_definition(digest="0" * 64)      # wrong pin: must not load
    original = verdict.load_definition
    verdict.load_definition = lambda: tampered                # the entry point sees a failed pin
    try:
        pinned = verdict.link1(certified, refs, "synthetic-only", approvals=refs)
    finally:
        verdict.load_definition = original
    one_missing = dict(certified, **{"L1-g": "OPEN"})
    open_g = verdict.link1(one_missing, refs, "synthetic-only", approvals=refs)["verdict"]
    return {"synthetic_reachability": reach, "production_with_fixture_refs": production,
            "empty_role_table": empty, "ir_scheme_list": ir_list, "ir_scheme_two_values": ir_two,
            "definition_digest_mismatch_detected": tampered is None,
            "definition_digest_mismatch_verdict": pinned["verdict"],
            "one_grade_open": open_g}


def run():
    gate = c.read_json("design_gate.json")["c5_v21"]
    exp = gate["expected"]
    own = v21.Classifier()
    with tempfile.TemporaryDirectory() as tmp:
        tampered = v21.Classifier(root=tamper_root(tmp))
        arch = archived_records()
        groups = {
            "24E": classify_all(own, tampered, [(n, rev, None, False) for g, n, raw, rev in arch if g == "24E"],
                                {n: v["reviewed"] for n, v in exp["24E"].items()}),
            "X24E": classify_all(own, tampered, [(n, rev, None, False) for g, n, raw, rev in arch if g == "X24E"],
                                 {n: v["reviewed"] for n, v in exp["X24E"].items()}),
            "24H_adversarial": classify_all(own, tampered, adversaries_24h(), exp["24H_adversarial"]),
            "X24H_adversarial": classify_all(own, tampered, adversaries_x24h(), exp["X24H_adversarial"]),
            "V_series": classify_all(own, tampered, v_series(), exp["V_series"]),
        }
        raw = classify_all(own, tampered, [(f"{g}:{n}", r, None, False) for g, n, r, _ in arch],
                           {f"{g}:{n}": exp[g][n]["raw"] for g, n, _, _ in arch})
    by = {r["name"]: r for grp in groups.values() for r in grp}
    replay_scopes = [r["scope"] for r in groups["24E"] + groups["X24E"] if r["got"] in ("PASS", "REJECT")]
    fixes = {
        "X02": by["A08_conversion_box_too_narrow"]["got"] == "UNDECIDED"
        and by["A09_conversion_box_adequate"]["got"] == "PASS"
        and by["V04_conversion_without_declared_shift"]["got"] == "UNDECIDED",
        "X03": all(by[n]["got"] == "PASS" and not by[n]["crashed"]
                   for n in ("A14_E_just_inside_lower_edge", "A25_E_just_inside_upper_edge")),
        "X04": bool(replay_scopes) and all(s == "REPLAY-BENCHMARK" for s in replay_scopes)
        and by["V07_replay_scope_in_class_result"]["qualified_class"] == "PASS[REPLAY-BENCHMARK]"
        and by["V08_admission_scope_in_class_result"]["qualified_class"] == "PASS[REVIEWED-ADMISSION]"
        and by["V01_legacy_v2_provenance_path_absent_at_commit"]["got"] == "UNDECIDED"
        and v21.committed_sha(c.C24E, "inputs/24e/c5_runs.json") is None
        and v21.committed_sha(c.C24E, v21.ARCHIVES["24E"]["repo_path"]) == v21.ARCHIVES["24E"]["sha256"]
        and by["V02_sha256_only_binding_replay"]["provenance_binding"] == "sha256-only",
    }
    l1 = link1_checks()
    fixes["X06"] = (l1["synthetic_reachability"] == "LINK1-PASS" and l1["production_with_fixture_refs"] == "LINK1-CONDITIONAL"
                    and l1["empty_role_table"] == "LINK1-CONDITIONAL" and l1["ir_scheme_list"] == "LINK1-CONDITIONAL"
                    and l1["ir_scheme_two_values"] == "LINK1-CONDITIONAL" and l1["definition_digest_mismatch_detected"]
                    and l1["definition_digest_mismatch_verdict"] == "LINK1-CONDITIONAL"
                    and l1["one_grade_open"] == "LINK1-CONDITIONAL")
    return {"groups": groups, "raw_unreviewed": raw, "fixes": fixes, "link1_checks": l1,
            "expected_count": gate["expected_count"],
            "counts": {g: len(v) for g, v in groups.items()}}


def write_records():
    out = {"24E_and_X24E_raw_and_reviewed": [{"group": g, "name": n, "raw": raw, "reviewed": rev}
                                             for g, n, raw, rev in archived_records()]}
    for label, items in (("24H_adversarial", adversaries_24h()), ("X24H_adversarial", adversaries_x24h()),
                         ("V_series", v_series())):
        out[label] = [{"name": n, "record": r, "synthetic_admission": a, "tampered_evidence": t} for n, r, a, t in items]
    for label, data in out.items():
        c.write_json(f"c5/records/{label}.json", data)


if __name__ == "__main__":
    res = c.guarded("C", "c5_v21_replay", run)
    res["grade"] = verdict.c5_grade(res)
    c.write_json("c5/replay_v21.json", res)
    write_records()
    print(res["grade"], res["fixes"], file=sys.stderr)
