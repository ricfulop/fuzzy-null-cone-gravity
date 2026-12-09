"""Tests for the W48-XDESERT custody/replay record and the report-number and flag audits."""
from __future__ import annotations

import ast
import json
import math
import subprocess
import sys
from pathlib import Path

sys.dont_write_bytecode = True

LANE = Path(__file__).resolve().parents[1]
if str(LANE) not in sys.path:
    sys.path.insert(0, str(LANE))

import report_audit as ra  # noqa: E402

CUSTODY = LANE / "results" / "custody.json"
AUDIT_JSON = LANE / "results" / "report_audit.json"
OWN_FILES = [
    LANE / "custody_replay.py",
    LANE / "report_audit.py",
    CUSTODY,
    AUDIT_JSON,
    LANE / "tests" / "test_custody_and_report_audit.py",
    LANE / "notes" / "custody_and_report_audit.md",
]


def _strict(path: Path) -> dict:
    def bad(x: str) -> None:
        raise ValueError(f"non-finite constant {x}")

    return json.loads(path.read_text(encoding="utf-8"), parse_constant=bad)


def _run(script: str, *args: str) -> subprocess.CompletedProcess[str]:
    return subprocess.run([sys.executable, "-B", script, *args], cwd=LANE, capture_output=True, text=True)


# --- custody / replay -------------------------------------------------------
def test_custody_check_passes() -> None:
    r = _run("custody_replay.py", "--check")
    assert r.returncode == 0, r.stdout + r.stderr


def test_r1_clauses_hold() -> None:
    c = _strict(CUSTODY)["r1"]
    assert [c[k] for k in "abcde"] == [False] * 5
    assert c["fired_a_to_e"] is False
    d = c["details"]
    assert d["lane_tree_audit"] == d["lane_tree_baseline"] == d["mirror_tree_baseline"]
    assert d["lane_file_count_baseline"] == 20
    assert d["task0_is_ancestor_of_audit_rc"] == 0
    assert set(d["quarantined"]) == set(ra.DESIGN["quarantined_commits"])
    for q in d["quarantined"].values():
        assert q["object_type"] == "commit"
        assert q["rc_vs_audit"] == q["rc_vs_baseline"] == q["rc_vs_head"] == 1


def test_a10_replays_recorded() -> None:
    a = _strict(CUSTODY)["a10"]
    assert a["fired"] is False
    assert a["reproduce_audit_commit"]["exit_code"] == 0
    assert a["reproduce_main_portability"]["exit_code"] == 0
    assert a["reproduce_audit_commit"]["stdout_last_lines"][-1] == "DESERT_COMPLETE_JOINT_SOLUTION_FOUND"
    assert (a["reproduce_audit_commit"]["stdout_sha256_timing_stripped"]
            == a["reproduce_main_portability"]["stdout_sha256_timing_stripped"])
    assert (a["pytest"]["passed"], a["pytest"]["failed"], a["pytest"]["errors"]) == (20, 0, 0)
    ind = a["lean"]["independent"]
    assert (ind["theorems"], ind["sorry"], ind["warnings"], ind["errors"]) == (22, 0, 0, 0)
    assert ind["mutations_rejected"] == ind["mutations_total"] == 22
    assert a["lean"]["w47_verify_lean_check"]["exit_code"] == 0
    assert a["clones"] == {"audit_clone_clean_after": True, "main_clone_clean_after": True}


# --- report-number audit -----------------------------------------------------
def test_report_audit_check_passes() -> None:
    r = _run("report_audit.py", "--check")
    assert r.returncode == 0, r.stdout + r.stderr


def _claims() -> list[dict]:
    return _strict(AUDIT_JSON)["claims"]


def _find(line: int, needle: str) -> dict:
    hits = [c for c in _claims() if c["report_line"] == line and needle in c["substring"]]
    assert len(hits) >= 1, (line, needle)
    return hits[0]


def test_counts_and_a3() -> None:
    d = _strict(AUDIT_JSON)
    assert sum(d["counts"].values()) == d["n_claims"] == len(d["claims"]) == len(ra.CLAIMS)
    assert d["counts"]["MATCH"] < d["n_claims"]
    assert d["a3_fired"] is True
    assert {(r["report_line"], r["class"]) for r in d["non_match"]} == {
        (9, "UNSUPPORTED"), (35, "CONTRADICTS_CODE"), (43, "CONTRADICTS_CODE"), (84, "UNSUPPORTED"),
        (86, "MISMATCH"), (103, "MISMATCH"),
    }


def test_lambda_hs_contradicts_code() -> None:
    for line in (35, 43):
        hits = [c for c in _claims() if c["report_line"] == line and c["substring"] == r"$\lambda_{HS} = 0.06$"]
        assert len(hits) == 1
        c = hits[0]
        assert c["class"] == "CONTRADICTS_CODE"
        assert math.isclose(c["support_value"], math.sqrt(4 * 0.04 * 0.05), rel_tol=1e-12)


def test_sigma_vev_and_majorana_masses() -> None:
    assert _find(84, r"\langle\sigma\rangle")["class"] == "UNSUPPORTED"
    for needle in (r"$M_R = (2\times 10^{11}", r"8\times 10^{11}", r"3\times 10^{12})\text{ GeV}$"):
        assert _find(87, needle)["class"] == "MATCH"


def test_dim7_recount() -> None:
    scan = ra.independent_scan()
    assert scan["total"] == 631 and scan["z3_only_dB1_le9"] == 86
    assert scan["collapse_to_dim6_total"] == 20
    assert scan["collapse_to_dim6_by_uv_dim"] == {"7": 10, "8": 10}
    assert _find(86, "Twenty dim-7")["class"] == "MISMATCH"


def test_rung_claims() -> None:
    assert _find(103, "& 7 rungs")["support_value"] == 5
    assert _find(103, "min_coupled >= 285.9")["class"] == "MISMATCH"
    assert _find(103, "All 4 rungs")["class"] == "MATCH"


def test_classifier_rule_on_synthetic_claims() -> None:
    saved = ra.CLAIMS
    try:
        line = ra.report_lines()[21]
        ra.CLAIMS = [
            (22, "**`1.447e+16`**", "1.447e16", 1.0, "J:" + ra.N1U + "M_U_GeV", "out"),
            (22, "**`1.447e+16`**", "1.449e16", 1.0, "J:" + ra.N1U + "M_U_GeV", "out"),
            (22, "**`1.447e+16`**", "1.449e16", 1.0, "J:" + ra.N1U + "M_U_GeV", "in"),
            (22, "**`1.447e+16`**", "1", 1.0, "NONE:synthetic", "out"),
        ]
        assert "**`1.447e+16`**" in line
        got = [c["class"] for c in ra.classify_claims()]
        assert got == ["MATCH", "MISMATCH", "CONTRADICTS_CODE", "UNSUPPORTED"]
        ra.CLAIMS = [(22, "not on this line", "1", 1.0, "NONE:x", "out")]
        try:
            ra.classify_claims()
        except AssertionError:
            pass
        else:
            raise AssertionError("missing substring was not rejected")
    finally:
        ra.CLAIMS = saved


def test_unit_of_last_digit() -> None:
    assert ra.unit_of("0.02841") == 1e-5
    assert math.isclose(ra.unit_of("1.447e16"), 1e13)
    assert ra.unit_of("20") == 1.0


# --- flag audit ---------------------------------------------------------------
def _flags() -> dict[str, dict]:
    return {f["flag"]: f for f in _strict(AUDIT_JSON)["flags"]}


def test_flag_classes() -> None:
    f = _flags()
    for arch, line in (("C1a_N1_unbroken_Z3lep", 79), ("C1a_N2_broken_Z3lep_flavon", 99), ("C1b_PatiSalam", 117)):
        row = f[f"candidates.{arch}.full_2loop_consistent_rges"]
        assert (row["class"], row["file_line"]) == ("HARD_CODED_TRUE", f"reproduce.py:{line}")
    assert f["global_checks.pati_salam_2loop_audit_resolved"]["class"] == "CONSTANT_STRUCTURE_COUNT"
    assert f["global_checks.lean_certificate_and_reproducibility_verified"]["class"] == "SELF_ATTESTED"
    assert f["C2.N1.dim6_proton_decay_exact_zero"]["class"] == "HARD_CODED_TRUE"
    assert f["C2.N1.passes_N1_criteria[cpt term]"]["class"] == "IDENTITY_BY_CONSTRUCTION"
    assert f["C1.unification.found"]["class"] == "RECOMPUTED"
    assert f["C3.passes_C3_criteria"]["class"] == "RECOMPUTED"
    assert _strict(AUDIT_JSON)["a4_fired"] is True


def test_findings_recorded() -> None:
    d = _strict(AUDIT_JSON)
    assert d["identifier_findings"][0]["expected"] == "417c8bef2b3726c30a28f50eb7ae417347029945"
    assert d["identifier_findings"][0]["printed_length"] == 39
    assert any(x["file_line"] == "pillar_c2.py:38" for x in d["code_comment_findings"])


# --- hygiene --------------------------------------------------------------------
def test_hygiene_of_own_files() -> None:
    banned = chr(111) + chr(114) + chr(120)
    for p in OWN_FILES:
        text = p.read_text(encoding="utf-8")
        assert banned not in text.lower(), p.name
        assert "/" + "Us" + "ers/" not in text, p.name
    for p in (CUSTODY, AUDIT_JSON):
        raw = p.read_text(encoding="utf-8")
        assert raw == json.dumps(json.loads(raw), sort_keys=True, indent=1, allow_nan=False) + "\n"
        keys: list[str] = []

        def walk(o: object) -> None:
            if isinstance(o, dict):
                keys.extend(o)
                for v in o.values():
                    walk(v)
            elif isinstance(o, list):
                for v in o:
                    walk(v)

        walk(json.loads(raw))
        assert not [k for k in keys if any(t in k.lower() for t in ("time", "date", "second", "elapsed"))]
    assert not list(LANE.rglob("__pycache__"))


def test_stdlib_only_and_no_w47_imports() -> None:
    allowed = set(sys.stdlib_module_names) | {"__future__"}
    for name in ("custody_replay.py", "report_audit.py"):
        tree = ast.parse((LANE / name).read_text(encoding="utf-8"))
        for node in ast.walk(tree):
            if isinstance(node, ast.Import):
                mods = [a.name.split(".")[0] for a in node.names]
            elif isinstance(node, ast.ImportFrom):
                mods = [(node.module or "").split(".")[0]]
            else:
                continue
            assert set(mods) <= allowed, (name, mods)
