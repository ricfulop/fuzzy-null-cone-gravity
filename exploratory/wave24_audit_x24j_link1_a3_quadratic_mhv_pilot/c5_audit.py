"""Generate independent C5 adversaries and drive the archived classifier as a subprocess."""
from copy import deepcopy
from decimal import Decimal, localcontext
import json
import os
from pathlib import Path
import sys
from tempfile import TemporaryDirectory

from audit_io import HERE, digest, guarded, write
from replay_upstream import command, snapshot

# Test-only CLI appended to a disposable copy. The independent audit never
# imports the archived classifier, its replay helper or the verdict module.
CLASSIFY_CLI = r"""
if __name__ == "__main__":
    request = json.loads(Path(sys.argv[1]).read_text())
    out = {}
    for case in request:
        classifier = Classifier(root=case.get("root"))
        if case.get("admission") is not None:
            classifier.admissions[payload_digest(case["record"])] = case["admission"]
        try:
            out[case["name"]] = classifier.classify(case["record"])
        except Exception as error:
            out[case["name"]] = {"qualified_class": "CRASH", "reason": repr(error)}
    print(json.dumps(out, sort_keys=True, allow_nan=False))
"""

VERDICT_CLI = r"""
if __name__ == "__main__":
    definitions = Path(ROOT / DEFINITION_PATH)
    pristine = definitions.read_bytes()
    defn = load_definition()
    contract = "audit-synthetic"
    docs = {
        "spectrum": {"spectrum": "Standard Model", "thresholds": ["synthetic"], "ir_scheme": "synthetic-E"},
        "normalization": {"conventions": ["synthetic"]},
        "mixed_wilson_boxes": {ch: ["synthetic"] for ch in ("four-graviton", "graviton-photon", "graviton-fermion")},
        "common_certificate": {ch: ["synthetic"] for ch in ("four-graviton", "graviton-photon", "graviton-fermion", "certificate")},
        "rigorous_l1d": {"grade": "CERTIFIED", "matching_enclosure": ["synthetic"]},
        "sm_positive_control": {"spectrum": "Standard Model", "grade": "PASS", "control": ["synthetic"], "certificate": ["synthetic"]},
    }
    grades = {name: "CERTIFIED" for name in defn["grades"]}
    def score():
        blobs = {f"{role}.json": json.dumps(dict(doc, role=role, contract=contract)).encode()
                 for role, doc in docs.items()}
        refs = {role: {"commit": "a"*40, "path": role+".json",
                       "sha256": hashlib.sha256(blobs[role+".json"]).hexdigest()} for role in docs}
        return link1(grades, refs, contract, approvals=refs, resolve=lambda c,p: blobs.get(p))["verdict"]

    outcomes = {"synthetic_positive": score()}
    docs["spectrum"]["ir_scheme"] = ["synthetic-E"]
    outcomes["single_item_ir_list"] = score()
    docs["spectrum"]["ir_scheme"] = "synthetic-E"
    definitions.write_bytes(pristine + b"\n")
    try:
        outcomes["definition_bytes_digest_mismatch"] = score()
    finally:
        definitions.write_bytes(pristine)
    print(json.dumps(outcomes, sort_keys=True, allow_nan=False))
"""


def prepared(root, tmp):
    fixture_data = json.loads((root/"c5/records/24E_and_X24E_raw_and_reviewed.json").read_text())
    base = next(row["raw"] for row in fixture_data if row["name"] == "PC4_origin")
    sha = {"source": "audit:synthetic", "local_path": "evidence.json", "binding": "sha256-only",
           "sha256": digest(b'{"fixture":"synthetic"}\n')}
    evidence_root = Path(tmp)/"evidence"
    tampered = Path(tmp)/"tampered"
    for path, data in ((evidence_root, b'{"fixture":"synthetic"}\n'),
                       (tampered, b'{"fixture":"changed"}\n')):
        path.mkdir()
        (path/"evidence.json").write_bytes(data)

    cases = []

    def add(name, expected, change=None, convert=False, alt_root=None, native_admission=False):
        r = deepcopy(base)
        r["matching_provenance"] = deepcopy(sha)
        admission = None
        if convert or native_admission:
            admission = {"provenance": deepcopy(sha), "kind": "native"}
        if convert:
            r["scheme"]["name"] = "audit_keyhole"
            admission.update(kind="conversion", target_scheme="finite_transfer_mu_E",
                             finite_transfer_coefficients=[["0", "0"] for _ in range(4)],
                             conversion_shift=[["0", "0"] for _ in range(4)])
        if change:
            change(r, admission)
        cases.append({"name": name, "record": r, "expected": expected,
                      "root": str(alt_root or evidence_root), "admission": admission})

    add("reviewed_sha_only", "PASS[REVIEWED-ADMISSION]", native_admission=True)
    add("tampered_sha_only", "UNDECIDED[UNVERIFIED]", native_admission=True, alt_root=tampered)
    add("uppercase_digest", "UNDECIDED[UNVERIFIED]",
        lambda r, _: r["matching_provenance"].update(sha256=sha["sha256"].upper()))
    add("shifted_outside", "UNDECIDED[UNVERIFIED]",
        lambda _, a: a["conversion_shift"].__setitem__(3, ["1/3", "1/3"]), convert=True)
    add("empty_converted_box", "UNDECIDED[UNVERIFIED]",
        lambda _, a: a.update(finite_transfer_coefficients=[]), convert=True)
    def omitted_tail(record, admission):
        record["coefficients"][3] = ["100000000", "100000000"]
        admission["conversion_shift"].pop()

    add("truncated_shift", "UNDECIDED[UNVERIFIED]", omitted_tail, convert=True)

    def complete_tail(record, admission):
        record["coefficients"][3] = ["100000000", "100000000"]
        admission["finite_transfer_coefficients"][3] = ["100000000", "100000000"]

    add("complete_large_tail", "REJECT[REVIEWED-CONVERSION]", complete_tail, convert=True)
    add("reversed_conversion_interval", "UNDECIDED[UNVERIFIED]",
        lambda _, a: a["finite_transfer_coefficients"].__setitem__(2, ["1", "-1"]), convert=True)
    add("reviewed_conversion_positive", "PASS[REVIEWED-CONVERSION]", convert=True)
    add("second_cutoff_false", "INVALID[PARSE]", lambda r, _: r.update(E=False), native_admission=True)
    add("lambda_rational_just_outside", "INVALID[PARSE]",
        lambda r, _: r.update(**{"lambda": ["0.00062499999999999999999999", "1/800"]}))
    add("boolean_tolerance", "INVALID[PARSE]",
        lambda r, _: r["scheme"].update(tolerance=[0, 0, False, 0]), native_admission=True)
    add("nonobject_slice", "INVALID[PARSE]", lambda r, _: r.update(slice=["maximal"]), native_admission=True)
    for name, ell in (("lower", "-10"), ("upper", "-4.2587")):
        with localcontext() as ctx:
            ctx.prec = 140
            edge = str(Decimal(ell).exp())

        def set_edge(record, _, edge=edge, side=name):
            record.pop("lnE")
            record["E"] = [edge, "1/100"] if side == "lower" else ["1/1000", edge]

        add(f"{name}_edge_inseparable", "INVALID[PARSE]", set_edge, native_admission=True)
    return cases


def output_of(command_result):
    code, out = command_result
    if code:
        raise RuntimeError(out)
    return json.loads(out)


def main():
    with TemporaryDirectory(prefix="c5-snapshot-", dir=HERE) as tmp:
        root = snapshot(tmp)
        cases = prepared(root, tmp)
        fixture = json.loads((root/"c5/records/V_series.json").read_text())
        archived_cases = [dict(name=d["name"], record=d["record"], admission=d["synthetic_admission"])
                          for d in fixture]
        inputs = Path(tmp)/"probe.json"
        inputs.write_text(json.dumps(cases + archived_cases, allow_nan=False))
        for filename, snippet in (("c5_interface_v21.py", "import sys\n" + CLASSIFY_CLI),
                                  ("verdict.py", VERDICT_CLI)):
            path = root/filename
            path.write_text(path.read_text() + "\n" + snippet)
        modes = {"git": dict(os.environ, TMPDIR=tmp),
                 "archive": dict(os.environ, TMPDIR=tmp, GIT_CEILING_DIRECTORIES=tmp)}
        results = {}
        for mode, env in modes.items():
            result = guarded(f"c5_adversaries_{mode}", lambda: output_of(command(
                [sys.executable, "-B", "c5_interface_v21.py", str(inputs)], root, env)))
            results[mode] = result
        ans = guarded("c5_adversaries_verdict", lambda: output_of(command(
            [sys.executable, "-B", "verdict.py"], root, modes["git"])))
        records = {
            case["name"]: {"expected": case["expected"], "record": case["record"], "admission": case["admission"],
                           **{mode: results[mode][case["name"]] for mode in modes}} for case in cases
        }
        observed = {}
        for case in archived_cases:
            name = case["name"]
            inside, outside = (results[mode][name] for mode in modes)
            if inside["qualified_class"] != outside["qualified_class"]:
                observed[name] = {"git": inside, "archive": outside}
        write("c5_adversaries.json", {"records": records, "link1_definition": ans, "archive_vseries_changes": observed})


if __name__ == "__main__":
    main()
