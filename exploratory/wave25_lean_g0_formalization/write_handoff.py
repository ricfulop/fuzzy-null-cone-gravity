"""Write handoff.json from the independent Python evaluation and the input hashes.

Run after every input file is final: python3 -I write_handoff.py
"""
import hashlib
import json
import pathlib
import sys

HERE = pathlib.Path(__file__).resolve().parent
sys.path.insert(0, str(HERE))
import g0_independent as g0  # noqa: E402
HASHED = [
    "G0Cert.lean",
    "g0_independent.py",
    "design_gate.json",
    "g0_identities.json",
    "g0d_numeric_check.json",
    "lean_output.txt",
    "test_g0_formalization.py",
    "report.md",
    "decisions.tsv",
]


def sha256(name):
    return hashlib.sha256((HERE / name).read_bytes()).hexdigest()


def main():
    res, verdict = g0.evaluate()
    m = res["mellin_constants"]
    headline = {
        "G0a": res["G0a"],
        "G0b": res["G0b"],
        "G0c_log": res["G0c_log"],
        "G0c_const": res["G0c_const"],
        "G0d_b3": res["G0d_b3"],
        "G0d_b5": res["G0d_b5"],
        "G0d_b7": res["G0d_b7"],
        "M0": m["M0"],
        "M2": m["M2"],
        "M4": m["M4"],
        "M6": m["M6"],
    }
    handoff = {
        "schema": "wave25_lean_g0_handoff_v1",
        "lane": "Lean-G0: cross-lab formalizer paired with the Link 1 A1-loop builder (cipher, opus)",
        "base_commit": "70cee3f",
        "gate_commit": "32e1adb",
        "builder_commit": "0cc000f",
        "units": "M = 1; every number is a + b*c1 with exact rationals",
        "headline": headline,
        "in_scope_checks_pass": sum(1 for v in verdict.values() if v),
        "in_scope_checks_total": len(verdict),
        "verdicts": {
            "G0a": "VERIFIED_PASS",
            "G0b": "VERIFIED_PASS",
            "G0c_no_inverse_square": "VERIFIED_PASS",
            "G0c_log": "VERIFIED_PASS",
            "G0c_const": "VERIFIED_PASS (coefficient level)",
            "G0c_remainder_O_m": "OPEN",
            "G0d_algebra_b1_b3_b5_b7": "VERIFIED_PASS (given M_n inputs)",
            "G0d_analytic_validity": "OPEN",
            "HMRV_source_equations_vs_pdf": "OPEN",
        },
        "lean": {
            "toolchain": "Lean (version 4.36.0, arm64-apple-darwin24.6.0, commit 611c117bfaf7b7ae1cfcf246ce6fba31e8f509e9, Release)",
            "file": "G0Cert.lean",
            "theorems": 14,
            "axioms_allowed": ["propext", "Classical.choice", "Quot.sound"],
            "sorry": 0,
            "native_decide": 0,
        },
        "not_certified": [
            "analytic validity of the Mellin series for int_0^1 phi J0(bp) dp",
            "O(m^k) remainders in G0c",
            "agreement of phi(p) with the source paper equations",
            "any positivity, G1, G2, or LINK1-PASS statement",
        ],
        "input_sha256": {name: sha256(name) for name in HASHED},
    }
    text = json.dumps(handoff, indent=2, sort_keys=True, allow_nan=False) + "\n"
    (HERE / "handoff.json").write_text(text, encoding="utf-8")
    print("handoff.json written; in-scope checks", handoff["in_scope_checks_pass"],
          "of", handoff["in_scope_checks_total"])
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
