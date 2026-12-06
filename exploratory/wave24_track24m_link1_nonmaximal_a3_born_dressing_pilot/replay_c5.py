"""Evaluate frozen C5 records. JSON outputs are deterministic and do not require Git."""
import argparse
from copy import deepcopy
import hashlib
import json
from pathlib import Path
import tempfile

import c5_interface_v22 as interface
import link1_contract as contract
from meter import wait_load
from row_model import ROOT, dumps, read_json

LEGACY = "c5/records/"
AUDIT = "inputs/x24j/c5_adversaries.json"


def link_checks():
    roles = contract.load_definition()["required_artifacts"]
    docs = {
        "spectrum": {"spectrum": "Standard Model", "thresholds": ["synthetic"], "ir_scheme": "synthetic-E"},
        "normalization": {"conventions": ["synthetic"], "ir_scheme": "synthetic-E"},
        "mixed_wilson_boxes": {key: ["synthetic"] for key in ("four-graviton", "graviton-photon", "graviton-fermion")},
        "common_certificate": {key: ["synthetic"] for key in ("four-graviton", "graviton-photon",
                                                              "graviton-fermion", "certificate")},
        "rigorous_l1d": {"grade": "CERTIFIED", "matching_enclosure": ["synthetic"]},
        "sm_positive_control": {"spectrum": "Standard Model", "grade": "PASS",
                                "control": ["synthetic"], "certificate": ["synthetic"]}
    }
    grades = {grade: "CERTIFIED" for grade in contract.load_definition()["grades"]}

    def score(active_grades=grades, production=False, path=contract.DEFINITION_PATH):
        blobs = {f"{role}.json": dumps(dict(doc, role=role, contract="synthetic")).encode()
                 for role, doc in docs.items()}
        refs = {role: {"commit": "a" * 40, "path": f"{role}.json",
                       "sha256": hashlib.sha256(blobs[f"{role}.json"]).hexdigest()} for role in roles}
        if contract.load_definition(path) is None:
            return "LINK1-CONDITIONAL"
        return contract.link1(active_grades, refs, "synthetic", approvals=None if production else refs,
                              resolve=lambda _, path: blobs.get(path))["verdict"]

    positive = score()
    docs["spectrum"]["ir_scheme"] = ["synthetic-E"]
    list_grade = score()
    docs["spectrum"]["ir_scheme"] = "synthetic-E"
    with tempfile.TemporaryDirectory(dir=ROOT) as scratch:
        mutated = Path(scratch) / "definition.json"
        mutated.write_bytes((ROOT / contract.DEFINITION_PATH).read_bytes() + b"\n")
        bad_digest = score(path=mutated)
    return {"synthetic_positive": positive, "single_item_ir_list": list_grade,
            "definition_bytes_digest_mismatch": bad_digest, "production_with_fixture": score(production=True),
            "grade_flip": score(dict(grades, **{"L1-g": "OPEN"}))}


def own_records(audit):
    positive = audit["records"]["reviewed_conversion_positive"]
    cases = {}
    for name, field, value in [
        ("four_scalar_shifts", "conversion_shift", [0] * 4),
        ("five_shift_components", "conversion_shift", [[0, 0]] * 5),
        ("nonvector_converted", "finite_transfer_coefficients", {}),
        ("reversed_shift", "conversion_shift", [[0, 0]] * 3 + [[1, 0]]),
        ("nonnumeric_shift", "conversion_shift", [[0, 0]] * 3 + [["NaN", 0]]),
        ("bool_converted_bound", "finite_transfer_coefficients", [[False, 0]] + [[0, 0]] * 3),
    ]:
        cases[name] = deepcopy(positive)
        cases[name]["admission"][field] = value
    cases["missing_converted"] = deepcopy(positive)
    del cases["missing_converted"]["admission"]["finite_transfer_coefficients"]
    cases["nonobject_record"] = {"record": [], "admission": None}
    unlisted = deepcopy(audit["records"]["reviewed_sha_only"]["record"])
    unlisted["matching_provenance"] = interface.expected_provenance("24E", "PC4_origin", "sha256-only")
    unlisted["note"] = "payload mutation"
    cases["bare_byte_reference_without_authored_payload"] = {"record": unlisted, "admission": None}
    cases["nonzero_tolerance_conversion"] = deepcopy(positive)
    cases["nonzero_tolerance_conversion"]["record"]["scheme"]["tolerance"] = ["0", "0", "0", "1/50"]
    return {name: {key: case[key] for key in ("record", "admission")} for name, case in cases.items()}


def replay(mode):
    expected = read_json("inputs/24j/design_gate.json")["c5_v21"]["expected"]
    audit = read_json(AUDIT)
    gate = read_json("design_gate.json")
    output = {}
    with tempfile.TemporaryDirectory(dir=ROOT) as scratch:
        path = Path(scratch)
        (path / "evidence.json").write_bytes(b'{"fixture":"synthetic"}\n')
        empty = path / "missing"
        empty.mkdir()
        normal = interface.Classifier()
        missing = interface.Classifier(root=empty)
        synthetic = interface.Classifier(root=path)

        def add(name, record, want, admission=None, clf=normal, qualified=False):
            clf.admissions = {interface.payload_digest(record): admission} if admission else {}
            out = clf.classify(record)
            if mode == "archive" and isinstance(record, dict):
                ref = record.get("matching_provenance") or {}
                if "commit" in ref and want in ("PASS", "REJECT"):
                    want = "UNDECIDED"
            output[name] = {"expected": want, "qualified_expected": qualified, "result": out}

        for item in read_json(LEGACY + "24E_and_X24E_raw_and_reviewed.json"):
            g, n = item["group"], item["name"]
            for form in ("raw", "reviewed"):
                add(f"{form}/{g}/{n}", item[form], expected[g][n][form])
            portable = dict(item["reviewed"], matching_provenance=interface.expected_provenance(g, n, "sha256-only"))
            add(f"byte/{g}/{n}", portable, expected[g][n]["reviewed"])
        for group in ("24H_adversarial", "X24H_adversarial", "V_series"):
            for item in read_json(LEGACY + group + ".json"):
                add(f"{group}/{item['name']}", item["record"], expected[group][item["name"]],
                    item["synthetic_admission"], missing if item["tampered_evidence"] else normal)
        for name, item in audit["records"].items():
            want = item["expected"]
            if name in {"empty_converted_box", "truncated_shift", "reversed_conversion_interval"}:
                want = "INVALID[CONVERSION]"
            add(f"X24J/{name}", item["record"], want, item["admission"],
                missing if name == "tampered_sha_only" else synthetic, qualified=True)
        for name, item in own_records(audit).items():
            add(f"24M/{name}", item["record"], gate["c5"]["new_expected"][name], item["admission"],
                normal if name == "bare_byte_reference_without_authored_payload" else synthetic, qualified=True)
    return {"records": output, "link1": link_checks()}


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--mode", choices=("git", "archive"), required=True)
    args = parser.parse_args()
    wait_load()
    print(dumps(replay(args.mode)), end="")
