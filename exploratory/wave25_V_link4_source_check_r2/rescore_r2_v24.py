"""Addendum to round 2: re-score R2-08 to R2-15 on the claim text of lattice's v2.4.

Source of the claim text: lattice commit fa0d123c (exploratory/wave25_E_cosmo_numass:
report.md v2.4 section and decisions D36 to D44), board post 2070.

Only the claim-side identifiers of these eight checks change. Claim values, relations
and units, every source side and every retrieval id are asserted unchanged. The round-2
record (checks_r2_input.json, checks_r2.json, decisions_r2.tsv, report_r2.md,
design_gate.json) is read here and never written. Verdicts come only from
verdict_r2.classify, with the round-2 rules.

Run from this folder:  PYTHONDONTWRITEBYTECODE=1 python3 -B rescore_r2_v24.py
Writes rescore_r2_v24.json (RFC 8259, ASCII, no NaN).
"""

import copy
import hashlib
import json
import sys
from pathlib import Path

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE))

from run_checks_r2 import load_strict  # noqa: E402
from verdict_r2 import VERDICTS, classify, validate  # noqa: E402

RESCORED = tuple("R2-%02d" % n for n in range(8, 16))

# Claim-side identifiers: (round-2 input, v2.4 text). A not_stated value counts as omitted.
CHANGES = {
    "R2-08": ({"data_set": "nufit6_ic24_skatm", "sigma_level": "not_stated"},
              {"data_set": "nufit6_ic24_skatm", "sigma_level": "1sigma"}),
    "R2-09": ({"ordering": "NO", "data_set": "nufit6_ic24_skatm", "sigma_level": "not_stated"},
              {"ordering": "NO", "data_set": "nufit6_ic24_skatm", "sigma_level": "1sigma"}),
    "R2-10": ({"ordering": "IO", "data_set": "nufit6_ic24_skatm", "sigma_level": "not_stated"},
              {"ordering": "IO", "data_set": "nufit6_ic24_skatm", "sigma_level": "1sigma"}),
    "R2-11": ({"cl": "95%", "model": "LCDM", "data_set": "desi_dr2_plus_cmb"},
              {"cl": "95%", "model": "LCDM", "data_set": "desi_dr2_plus_cmb"}),
    "R2-12": ({"cl": "95%", "model": "w0waCDM", "data_set": "not_stated"},
              {"cl": "95%", "model": "w0waCDM", "data_set": "desi_dr2_plus_cmb"}),
    "R2-13": ({"cl": "95%", "method": "feldman_cousins", "data_set": "not_stated"},
              {"cl": "95%", "method": "feldman_cousins", "data_set": "desi_dr2_plus_cmb", "model": "LCDM"}),
    "R2-14": ({"data_set": "euclid_alone", "sigma_level": "1sigma"},
              {"data_set": "euclid_alone", "sigma_level": "1sigma", "model": "LCDM"}),
    "R2-15": ({"data_set": "euclid_plus_planck", "sigma_level": "1sigma"},
              {"data_set": "euclid_plus_planck", "sigma_level": "1sigma", "model": "LCDM"}),
}

# Round-2 verdicts of the eight checks (provenance; asserted against checks_r2.json).
ROUND2 = {
    "R2-08": "AMBIGUOUS", "R2-09": "AMBIGUOUS", "R2-10": "AMBIGUOUS", "R2-11": "VERIFIED",
    "R2-12": "AMBIGUOUS", "R2-13": "AMBIGUOUS", "R2-14": "AMBIGUOUS", "R2-15": "AMBIGUOUS",
}

# Reviewer's expectations for the v2.4 text. The sources were re-read for this addendum:
# NuFIT Table 1 blocks (arXiv:2410.05380, saved lines 524-745), the cosmology abstract and
# tables (arXiv:2503.14744 lines 459-490, 3103; arXiv:2503.14738v3 lines 3180-3188, 5548-5560,
# 5612-5613, 5844, 5915), and the Euclid abstract and body (arXiv:2405.06047 lines 572-576,
# 5933-5941). Open limits 14 and 15 are unchanged by these verdicts.
EXPECTED_V24 = {
    "R2-08": "VERIFIED", "R2-09": "VERIFIED", "R2-10": "VERIFIED", "R2-11": "VERIFIED",
    "R2-12": "VERIFIED", "R2-13": "VERIFIED", "R2-14": "VERIFIED", "R2-15": "VERIFIED",
}


def _sha256(path):
    return hashlib.sha256(path.read_bytes()).hexdigest()


def _without_identifiers(block):
    return {key: value for key, value in block.items() if key != "identifiers"}


def run():
    """One row per check, in input order. Raises AssertionError if a guard or expectation fails."""
    base = load_strict(HERE / "checks_r2_input.json")
    round2 = {row["check_id"]: row for row in load_strict(HERE / "checks_r2.json")["checks"]}
    rows = []
    for rec in base["checks"]:
        cid = rec["check_id"]
        before = round2[cid]
        new = copy.deepcopy(rec)
        if cid in CHANGES:
            old_ids, new_ids = CHANGES[cid]
            assert rec["claim"]["identifiers"] == old_ids, (cid, rec["claim"]["identifiers"])
            assert before["verdict"] == ROUND2[cid], (cid, before["verdict"])
            new["claim"]["identifiers"] = dict(new_ids)
            assert _without_identifiers(new["claim"]) == _without_identifiers(rec["claim"]), cid
            assert new["source"] == rec["source"], cid
        assert new["retrieval_ids"] == rec["retrieval_ids"], cid
        validate(new)
        verdict, findings = classify(new)
        if cid in CHANGES:
            assert verdict == EXPECTED_V24[cid], (cid, verdict)
        else:
            assert verdict == before["verdict"], (cid, verdict, before["verdict"])
        rows.append({
            "check_id": cid,
            "rescored": cid in CHANGES,
            "round2_verdict": before["verdict"],
            "round2_findings": [{"class": f["class"], "kind": f["kind"], "field": f["field"]}
                                for f in before["findings"]],
            "claim_identifiers_round2": rec["claim"]["identifiers"],
            "claim_identifiers_v24": new["claim"]["identifiers"],
            "v24_verdict": verdict,
            "v24_findings": findings,
        })
    return rows


def main():
    rows = run()
    result = {
        "schema": "wave25-v-link4-r2-rescore-v24/v1",
        "claim_text": "lattice commit fa0d123c, exploratory/wave25_E_cosmo_numass report.md v2.4 section and decisions D36-D44; board post 2070",
        "scope": ("Addendum to round 2. Only the claim-side identifiers of R2-08 to R2-15 change. "
                  "Claim values, relations and units, every source side and every retrieval id are "
                  "asserted unchanged. The round-2 record is read, not written."),
        "verdict_classes": list(VERDICTS),
        "round2_inputs_sha256": {name: _sha256(HERE / name)
                                 for name in ("checks_r2_input.json", "checks_r2.json", "design_gate.json")},
        "rescored": list(RESCORED),
        "counts_round2_rescored": {v: sum(1 for r in rows if r["rescored"] and r["round2_verdict"] == v)
                                   for v in VERDICTS},
        "counts_v24_rescored": {v: sum(1 for r in rows if r["rescored"] and r["v24_verdict"] == v)
                                for v in VERDICTS},
        "counts_v24_all": {v: sum(1 for r in rows if r["v24_verdict"] == v) for v in VERDICTS},
        "checks": rows,
    }
    text = json.dumps(result, indent=2, ensure_ascii=True, allow_nan=False) + "\n"
    (HERE / "rescore_r2_v24.json").write_text(text, encoding="utf-8")
    for row in rows:
        if row["rescored"]:
            kinds = ", ".join(f["kind"] for f in row["round2_findings"]) or "-"
            print("%-6s round2 %-10s [%s] -> v2.4 %s" % (row["check_id"], row["round2_verdict"], kinds,
                                                       row["v24_verdict"]))
    print("v2.4 counts (all 24):", result["counts_v24_all"])


if __name__ == "__main__":
    main()
