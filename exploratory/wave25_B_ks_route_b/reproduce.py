"""Reproduce lane B stage 0 and the B3 verification, in this folder.

  python3 -I reproduce.py --offline   re-verify every committed output (no network)
  python3 -I reproduce.py --live      re-run the range-read census over the pinned catalogue
                                      (network, about 18 minutes, about 2.6 GB of range reads;
                                      it reads the h11 and h12 columns only), then re-run the
                                      cross-check and rebuild the handoff pins

--offline checks, in order:
  1. design_gate.json is frozen and its primary window matches the code;
  2. census_stage0.json recomputes exactly from census_hodge_pairs.json;
  3. crosscheck_external.json recomputes exactly from its pinned inputs;
  4. b2_stage1_replay.json recomputes exactly from the pinned B2 export;
  5. wave25_B_handoff.json verifies its headline fields and every sha256 pin;
  6. scan_reconciliation.json recomputes from its pinned B1, B2, B1 v2 and B1b inputs;
  7. the crosswalk replay of D29 to D42 passes, and each pinned voxel, pulsar and prism input has its digest.
"""

from __future__ import annotations

import argparse
import os
import sys

HERE = os.path.dirname(os.path.abspath(__file__))
if HERE not in sys.path:
    sys.path.insert(0, HERE)

import census_stage0 as cs  # noqa: E402
import crosscheck_external as xc  # noqa: E402
import crosswalk_replay as cw  # noqa: E402
import handoff as hf  # noqa: E402
import reconcile_scans as rc  # noqa: E402
import replay_b2_stage1 as rb  # noqa: E402
import strict_json as sj  # noqa: E402


def _strict(path: str):
    return sj.load(path)


def check_gate() -> dict:
    gate = _strict(os.path.join(HERE, "design_gate.json"))
    if gate.get("status") != "FROZEN_BEFORE_ANY_SWEEP":
        raise SystemExit("design gate is not frozen")
    if gate["primary_window"]["h12_max"] != cs.PRIMARY_WINDOW["h12_max"]:
        raise SystemExit("primary window differs from the frozen gate")
    if gate["primary_window"]["h11_min"] != cs.PRIMARY_WINDOW["h11_min"]:
        raise SystemExit("primary window lower bound differs from the frozen gate")
    return gate


def crosswalk_problems() -> list:
    """Replay the D29 to D42 crosswalk. Return each failed check, or the refusal of a pinned input whose bytes changed."""
    try:
        results = cw.replay()
    except ValueError as error:
        return [str(error)]
    failed = []
    for name, passed, detail in results:
        if not passed:
            failed.append(name if detail == "" else "%s | %s" % (name, detail))
    return failed


def offline() -> list:
    """Return a list of mismatches. An empty list means every committed output verifies."""
    problems: list = []
    check_gate()

    census = _strict(os.path.join(HERE, "census_stage0.json"))
    pairs = _strict(os.path.join(HERE, "census_hodge_pairs.json"))
    problems += ["census: " + p for p in cs.verify_document(census, pairs)]

    committed_xc = _strict(os.path.join(HERE, "crosscheck_external.json"))
    rows, header = xc.read_alltoric(xc.ALLTORIC)
    fresh_xc = xc.build_document(cs.table_from_pairs(pairs), rows, header, _strict(xc.X23G))
    if fresh_xc != committed_xc:
        problems.append("crosscheck_external.json does not recompute from its pinned inputs")

    committed_rp = _strict(os.path.join(HERE, "b2_stage1_replay.json"))
    fresh_rp = rb.replay(os.path.join(HERE, "inputs", "pulsar_e0375d0_stage1_pfv_results.json"))
    for key in ("checks_total", "checks_failed", "decision", "input_sha256"):
        if committed_rp[key] != fresh_rp[key]:
            problems.append("b2 replay field %s differs: committed %r, fresh %r" % (key, committed_rp[key],
                                                                                 fresh_rp[key]))
    if fresh_rp["checks_failed"] != 0:
        problems.append("b2 replay has failing checks")

    problems += ["handoff: " + p for p in hf.verify()]
    problems += ["scan reconciliation: " + p for p in rc.verify()]
    problems += ["crosswalk replay: " + p for p in crosswalk_problems()]
    return problems


def summary() -> None:
    census = _strict(os.path.join(HERE, "census_stage0.json"))
    primary = census["windows"]["primary"]
    print("census decision", census["decision"], "| total rows", census["total_rows"], "of KS total", cs.KS_TOTAL_ROWS)
    print("distinct Hodge pairs", census["checks"]["C1_distinct_hodge_pairs"]["observed"])
    print("primary window h11>=%d, h12<=%d: rows %d, distinct pairs %d" % (
        primary["h11_min"], primary["h12_max"], primary["rows"], primary["distinct_pairs"]))
    xcd = _strict(os.path.join(HERE, "crosscheck_external.json"))
    print("external cross-check", xcd["decision"], "| checks", len(xcd["checks"]))
    rp = _strict(os.path.join(HERE, "b2_stage1_replay.json"))
    print("B2 stage 1 replay", rp["decision"], "| checks", rp["checks_total"], "failed", rp["checks_failed"],
          "| not replayed", len(rp["not_replayed"]))
    results = cw.replay()
    passed = sum(1 for _, ok, _ in results if ok)
    print("crosswalk replay", "PASS" if passed == len(results) else "FAIL", "| checks %d/%d" % (passed, len(results)))


def live() -> None:
    result = cs.run("http", None, None)
    cs.write_outputs(result, HERE, "http")
    print("live census written; decision", result["summary"]["decision"])
    if xc.main() != 0:
        raise SystemExit("external cross-check failed after the live census")
    hf.build()
    print("handoff pins rebuilt")


def main(argv: list | None = None) -> int:
    parser = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    group = parser.add_mutually_exclusive_group(required=True)
    group.add_argument("--offline", action="store_true")
    group.add_argument("--live", action="store_true")
    args = parser.parse_args(argv)
    if args.live:
        live()
    problems = offline()
    for line in problems:
        print("MISMATCH", line)
    if problems:
        return 1
    summary()
    print("all committed outputs verify")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
