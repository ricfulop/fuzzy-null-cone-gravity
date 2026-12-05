"""Write handoff.json from source_audit_results.json and the hashes of the final inputs.

Run after every listed input is final: python3 -I write_handoff.py
"""
import hashlib
import json
import pathlib

HERE = pathlib.Path(__file__).resolve().parent
HASHED = [
    "design_gate.json",
    "design_gate_amendment_1.json",
    "SourceAudit.lean",
    "lean_output.txt",
    "source_audit.py",
    "source_audit_results.json",
    "decisions.tsv",
    "report.md",
    "test_source_audit.py",
]


def sha256(name):
    return hashlib.sha256((HERE / name).read_bytes()).hexdigest()


def main():
    res = json.loads((HERE / "source_audit_results.json").read_text(encoding="utf-8"),
                     parse_constant=lambda c: (_ for _ in ()).throw(ValueError(c)))
    v = res["verdicts"]
    e = res["endpoint_E1_NUMERICAL"]
    handoff = {
        "schema": "wave25_hmrv_ex1_source_audit_handoff_v1",
        "lane": "Source transcription audit of HMRV arXiv:2203.08164v2 Example 1 (Link 1 G0/G1 kernels)",
        "base_commit": "70cee3f",
        "gate_commit": "5da058f",
        "amendment_commit": "996b347",
        "builder": "cipher (opus, Claude family; same family as this auditor, flagged)",
        "headline": {
            "S1_S4_exact_pass": v["S1_S4_exact_pass"],
            "K_pass": v["K_pass"],
            "E1_primary_pass": v["E1_primary_pass"],
            "E1_secondary_pass": v["E1_secondary_pass"],
        },
        "overall_E1_under_preregistered_rule": "NOT_PASSED (secondary rule failed at b = 750; see report)",
        "per_c1_primary": {c1: {"rel_dev_a9": f["rel_dev_a"], "primary_pass": f["primary_pass"]}
                           for c1, f in e["per_c1"].items()},
        "mutations_fail_on_all_c1": {k: v2["fails_on_all_c1"] for k, v2 in e["mutations"].items()},
        "lean": {
            "toolchain": "Lean 4.36.0, pinned at /Users/ricfulop/.elan/toolchains/leanprover--lean4---v4.36.0",
            "file": "SourceAudit.lean",
            "theorems": 14,
            "axioms_allowed": ["propext", "Classical.choice", "Quot.sound"],
            "sorry": 0,
            "native_decide": 0,
            "live_mutants_breaking_compilation": 3,
        },
        "verdict_labels": {
            "S1_S4": "VERIFIED_PASS (exact; Python and Lean)",
            "K1_K3": "VERIFIED_PASS, NUMERICAL (mpmath, 50 digits)",
            "E1_primary": "VERIFIED_PASS, NUMERICAL (fit; 6.6e-4 and 6.4e-4 relative)",
            "E1_secondary": "FAIL under the pre-registered rule (ill-posed near cos = 0)",
            "text_level_items": "read and consistent; OPEN for re-derivation",
        },
        "not_certified": [
            "PDF typesetting (extraction used, not the PDF image)",
            "Bessel-limit identification (3.18)-(3.20) beyond the text",
            "analytic validity of the asymptotic series beyond the p = 1 leading term",
            "any positivity, G1 (R_low, R_tail) or G2 statement",
        ],
        "cross_family": "NOT cross-family: auditor and builder are both Claude-family. Non-Claude re-run requested.",
        "input_sha256": {name: sha256(name) for name in HASHED},
    }
    text = json.dumps(handoff, indent=2, sort_keys=True, allow_nan=False) + "\n"
    (HERE / "handoff.json").write_text(text, encoding="utf-8")
    print("handoff.json written; headline", handoff["headline"])
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
