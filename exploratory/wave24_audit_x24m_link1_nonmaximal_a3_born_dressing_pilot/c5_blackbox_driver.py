"""Black-box driver: runs 24M's C5 v2.2 classifier object as the system under test.

Executed by c5_audit.py as `python3 -I -B c5_blackbox_driver.py --sut DIR --cases FILE --env NAME
--roots JSON` in a child process.  -I keeps this folder off sys.path; the SUT folder is put first,
so the classifier and its own helpers load from the 24M checkout under test and nothing from 24M is
imported into the audit's own computations.  Admissions are injected the way 24M's harness does
(a one-entry registry keyed by the record's payload digest).  Any exception escaping classify() is
reported as CRASH (a v2.2 requirement is that exceptions become INVALID).
"""
import argparse
import json
from pathlib import Path
import sys
import tempfile
import traceback


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--sut", required=True)
    ap.add_argument("--cases", required=True)
    ap.add_argument("--env", required=True, choices=("git", "archive"))
    ap.add_argument("--roots", required=True, help="JSON object: root name -> absolute directory")
    args = ap.parse_args()
    sys.path.insert(0, str(Path(args.sut).resolve()))
    import c5_interface_v22 as sut  # system under test, loaded from the SUT checkout

    roots = json.loads(args.roots)
    cases = json.loads(Path(args.cases).read_text())["cases"]
    out = {}
    with tempfile.TemporaryDirectory() as scratch:
        synth = Path(scratch) / "synthetic"
        synth.mkdir()
        (synth / "evidence.json").write_bytes(b'{"fixture":"synthetic"}\n')
        missing = Path(scratch) / "missing"
        missing.mkdir()
        named = dict(roots, synthetic=str(synth), missing=str(missing))
        for case in cases:
            if case["kind"] != "driver" or case["env"] not in ("both", args.env):
                continue
            root = None if case["root"] == "sut" else named[case["root"]]
            try:
                clf = sut.Classifier(root=root)
                rec = case["record"]
                clf.admissions = ({sut.payload_digest(rec): case["admission"]} if case["admission"] else {})
                res = clf.classify(rec)
                out[case["id"]] = {"qualified_class": res.get("qualified_class"), "reason": res.get("reason"),
                                   "replay_policy": res.get("replay_policy"),
                                   "has_replay_policy_key": "replay_policy" in res}
            except Exception as error:  # noqa: BLE001 - a crash is a measured outcome
                out[case["id"]] = {"qualified_class": "CRASH", "reason": f"{type(error).__name__}: {error}",
                                   "trace_tail": traceback.format_exc().splitlines()[-3:]}
    print(json.dumps(out, indent=2, sort_keys=True, allow_nan=False))


if __name__ == "__main__":
    main()
