"""Tests for the X22C audit: handoff integrity, headline numbers, tables, report, Lean, hygiene, git scope."""
import copy
import csv
import hashlib
import json
import os
import re
import subprocess
import sys
from collections import Counter
from fractions import Fraction
from math import gcd
from pathlib import Path

import pytest

sys.dont_write_bytecode = True
import reproduce  # noqa: E402
import verify_lean  # noqa: E402

HERE = Path(__file__).resolve().parent
PREFIX = "exploratory/wave22_audit_x22c_g2_m_theory_stopgo"
MIRROR = Path("/Users/ricfulop/.local/share/openresearch/files/scratch-db17dab4/"
              "wave22-audit-x22c-g2-m-theory-stopgo-2026-12-03")
EXPECTED_FILES = {
    "report.md", "findings.tsv", "literature_audit.tsv", "decisions.tsv", "wave23_handoff.json",
    "reproduce.py", "test_audit.py", "conftest.py", "downloads_manifest.tsv", "Audit.lean",
    "verify_lean.py", "lean_verification.txt",
}
BANNED = bytes((111, 114, 120))
# 22C's literature.tsv ids (provenance: git show 1311fad:<22C folder>/literature.tsv, column id).
IDS_22C = (
    "hep-th/0109152", "hep-ph/0201018", "hep-th/0701034", "1204.2795", "math/0012189", "1207.4470",
    "math/0203158", "1707.09325", "1512.05114", "hep-th/0612096", "2309.12869", "0807.3346",
    "1212.6457", "1805.02612", "2604.14704", "2506.15482", "hep-th/0302021", "hep-th/0303243",
    "hep-th/0205184", "hep-th/0108165", "hep-th/0107143", "hep-th/0111179", "0905.1968",
    "1812.06072", "2203.10102", "1708.07215", "1811.00063", "2304.01193", "2608.21238", "0801.0478",
    "1004.5138", "1803.02343", "1102.0556", "hep-th/0211269", "joyce-1996-i", "barbuta-thesis",
)


def read_text(name):
    with (HERE / name).open(encoding="utf-8") as handle:
        return handle.read()


def strict_json(name):
    def reject(value):
        raise ValueError(value)

    def unique(pairs):
        result = dict(pairs)
        if len(result) != len(pairs):
            raise ValueError("duplicate key")
        return result

    return json.loads(read_text(name), parse_constant=reject, object_pairs_hook=unique)


def rows(name):
    with (HERE / name).open(encoding="utf-8", newline="") as handle:
        return list(csv.DictReader(handle, delimiter="\t"))


REBUILT = reproduce.json_text(reproduce.build_handoff())


def check_handoff(value):
    assert reproduce.json_text(value) == REBUILT


def node_paths(value, prefix=()):
    if isinstance(value, dict):
        for key, child in value.items():
            yield (*prefix, key)
            yield from node_paths(child, (*prefix, key))
    elif isinstance(value, list):
        for index, child in enumerate(value):
            yield (*prefix, index)
            yield from node_paths(child, (*prefix, index))


def perturb(value):
    if isinstance(value, bool):
        return not value
    if isinstance(value, int):
        return value + 1
    if isinstance(value, float):
        return value + 0.5
    if isinstance(value, str):
        return value + " (altered)"
    if isinstance(value, list):
        return value + [0]
    if isinstance(value, dict):
        return {**value, "altered": 0}
    raise TypeError(type(value))


HANDOFF_PATHS = list(node_paths(json.loads(REBUILT)))


# ---------------------------------------------------------------- handoff integrity
def test_handoff_regenerates_byte_for_byte():
    assert read_text("wave23_handoff.json") == reproduce.json_text(reproduce.build_handoff()) == REBUILT
    check_handoff(strict_json("wave23_handoff.json"))


@pytest.mark.parametrize("path", HANDOFF_PATHS, ids=lambda p: ".".join(map(str, p)))
def test_every_handoff_node_rejects_perturbation(path):
    mutated = copy.deepcopy(strict_json("wave23_handoff.json"))
    container = mutated
    for key in path[:-1]:
        container = container[key]
    container[path[-1]] = perturb(container[path[-1]])
    with pytest.raises(AssertionError):
        check_handoff(mutated)


def test_every_leaf_is_covered():
    leaves = [p for p in HANDOFF_PATHS]
    assert len(leaves) == len(set(leaves)) and len(leaves) > 100


# ---------------------------------------------------------------- headline numbers (independent)
def test_verdict_fields():
    h = strict_json("wave23_handoff.json")
    assert (h["stop_status"], h["recommendation"], h["g2_strikes_recommended"]) == ("CONFIRMED", "HOLD", 1)
    assert (h["c1"], h["c2"], h["c4_tier_a"], h["c4_tier_b"]) == (
        "OPEN", "UNESTABLISHED", "UNESTABLISHED", "UNDECIDED")
    assert (h["gate_passes_earned"], h["new_conditional_falsifiers"], h["spend_remote_usd"]) == (0, 0, 0)
    assert h["cpu_core_hours_upper_bound"] <= 6
    assert h["audited_commits"] == {"design_gate": reproduce.GATE_SHA, "results": reproduce.RESULTS_SHA}


def test_severity_tallies_from_tables():
    findings = rows("findings.tsv")
    claims = [r for r in findings if r["scope"] == "22C_claim"]
    audit = [r for r in findings if r["scope"] == "audit"]
    assert [r["id"] for r in claims] == list(reproduce.CLAIMS_22C)
    assert [r["id"] for r in audit] == [f"A{i:02d}" for i in range(1, 12)]
    original = Counter(r["original_severity"] for r in claims)
    assert [original[s] for s in reproduce.SEVERITIES] == [1, 3, 1, 3, 2]
    regraded = Counter(r["audit_severity"] for r in claims)
    assert [regraded[s] for s in reproduce.SEVERITIES] == [1, 3, 1, 3, 2]
    new = Counter(r["audit_severity"] for r in audit)
    assert [new[s] for s in reproduce.SEVERITIES] == [0, 1, 4, 4, 2]
    h = strict_json("wave23_handoff.json")
    assert list(h["per_claim_tally"].values()) == [1, 3, 1, 3, 2]
    assert list(h["audit_findings_tally"].values()) == [0, 1, 4, 4, 2]
    assert h["per_claim_changed_from_22c"] == 0


def test_literature_counts_from_table():
    lit = rows("literature_audit.tsv")
    ids = [r["id"] for r in lit]
    assert len(ids) == len(set(ids)) == 65
    assert set(IDS_22C) <= set(ids)
    sampled = [r for r in lit if r["origin"] == "22C_arxiv" and r["check"] == "ALPHAXIV_ORIGINAL_READ"]
    assert len(sampled) >= 10
    assert all(r["check"] == "INSTITUTIONAL_ORIGINAL_READ" for r in lit if r["origin"] == "22C_original")
    new = [r for r in lit if r["origin"] == "X22C_new"]
    assert len(new) == 29 and all(r["criterion_a"] == "0" for r in new)
    assert [r["id"] for r in lit if r["verdict"] == "CORRECTION"] == ["hep-th/0111179"]
    h = strict_json("wave23_handoff.json")["literature"]
    assert (h["22c_ids_opened_via_alphaxiv"], h["22c_ids_reference_list_crosscheck"],
            h["22c_ids_title_id_only"], h["new_ids_opened_via_alphaxiv"],
            h["new_ids_abstract_screen"]) == (14, 13, 7, 9, 20)


def totient(n):
    return sum(1 for k in range(1, n + 1) if gcd(k, n) == 1)


def test_crystallographic_orders_independent():
    # SU(2)-type exponent multisets have at most two distinct values, so a rational characteristic
    # polynomial needs phi(n) <= 2.
    expected = [n for n in range(2, 13) if totient(n) <= 2]
    checks = strict_json("wave23_handoff.json")["exact_checks"]
    assert checks["allowed_lattice_cyclic_orders_le_12"] == expected == [2, 3, 4, 6]
    assert 5 not in expected and checks["z5_complex_weight_sums_mod_5"] == [1, 2, 3, 4]
    assert checks["so7_element_fixes_a_line"] is True


def test_akkl_charges_from_closed_forms():
    # AKKL eq. 3.4 closed forms: mu = -5s + N/2, QQQL = 5s - N/2, L H_u = N/2, 10 5bar 5bar = 5s.
    def closed(n, s):
        return {"mu": (-5 * s + n // 2) % n, "d5_qqql": (5 * s - n // 2) % n,
                "d3_lhu": (n // 2) % n, "d4_trilinear": (5 * s) % n}

    checks = strict_json("wave23_handoff.json")["exact_checks"]
    for key, n in (("akkl_z4_sigma1", 4), ("akkl_z6_sigma1", 6)):
        table = checks[key]
        assert {k: table[k] for k in closed(n, 1)} == closed(n, 1)
        assert table["up_yukawa"] == table["down_yukawa"] == table["triplet_mass"] == 0
    z2 = checks["akkl_z6_residual_z2"]
    assert (z2["mu"], z2["d5_qqql"], z2["d3_lhu"], z2["d4_trilinear"]) == (0, 0, 1, 1)
    assert checks["identity_violations"] == 0 and checks["identity_charge_tuples_checked"] == 60709
    assert checks["akkl_subgroups_allowing_mu_but_forbidding_d5"] == 0
    assert checks["akkl_subgroup_cases_checked"] == 828


def test_twisted_deviation_symbolic():
    y = {"Q": Fraction(1, 6), "u": Fraction(-2, 3), "d": Fraction(1, 3), "L": Fraction(-1, 2)}
    for t10, t5 in ((Fraction(1), Fraction(0)), (Fraction(3, 7), Fraction(-2, 5)), (Fraction(2), Fraction(2))):
        deviation = t10 * (y["Q"] - y["u"]) + t5 * (y["L"] - y["d"])
        assert deviation == Fraction(5, 6) * (t10 - t5) == reproduce.twisted_deviation(t10, t5)
    assert strict_json("wave23_handoff.json")["exact_checks"]["twisted_deviation_coefficient"] == "5/6"


def test_barbuta_chart_independent():
    def count(a, b, d):
        return sum(1 for i in range(d // a + 1) if (d - a * i) % b == 0)

    b = strict_json("wave23_handoff.json")["exact_checks"]["barbuta"]
    assert (gcd(5, 10), (1 + 4) % 5, count(5, 10, 20) - 1) == (5, 0, b["a4_curve_k3_crossings"]) == (5, 0, 2)
    assert (gcd(4, 10), (1 + 5) % 2, count(4, 10, 20) - 1) == (2, 0, b["a1_curve_k3_crossings"]) == (2, 0, 1)
    assert b["k3_singularities"] == ["A1", "A4", "A4"]
    assert b["jump_point_orders"] == [4, 10] and b["coordinate_points_on_generic_k3"] == 0
    assert (b["gauge_stratum_codimension"], b["jump_stratum_codimension"]) == (4, 6)
    topo = strict_json("wave23_handoff.json")["exact_checks"]["locus_topology_inference"]
    assert topo == {"a4_locus_monodromy": [[-1, 0], [0, -1]], "a4_locus_b1": 1,
                    "a4_locus_h1_torsion": [2, 2], "a1_locus_h1_order": 1}


def test_22c_exact_checks_reproduced():
    checks = reproduce.exact_checks()
    assert reproduce.recompute_22c(checks) == reproduce.REPORTED_22C
    assert strict_json("wave23_handoff.json")["reported_22c_exact_checks_reproduced"] is True
    assert checks["joyce_a1_tori"] == 3 * 16 // 4 == 12 and checks["joyce_resolved_b2_b3"] == [12, 43]


# ---------------------------------------------------------------- key-input mutations
def test_key_input_mutations_change_results():
    curves, _ = reproduce.chart_strata((1, 4, 5, 10))
    assert sorted(c["ade"] for c in curves) == ["A1", "A4"]
    mutated, _ = reproduce.chart_strata((1, 3, 6, 10))
    assert "A4" not in {c["ade"] for c in mutated}
    assert reproduce.twisted_deviation(Fraction(1), Fraction(1)) == 0
    assert reproduce.twisted_deviation(Fraction(1), Fraction(0)) != 0
    findings = rows("findings.tsv")
    findings[0]["audit_severity"] = "MAJOR"
    claims = [r for r in findings if r["scope"] == "22C_claim"]
    assert list(reproduce.tally(claims).values()) != [1, 3, 1, 3, 2]
    assert reproduce.akkl_ops(4, 1)["d5_qqql"] != reproduce.akkl_ops(4, 2)["d5_qqql"]


# ---------------------------------------------------------------- tables and report
@pytest.mark.parametrize("name,key", [("findings.tsv", "id"), ("literature_audit.tsv", "id"),
                                      ("decisions.tsv", "id"), ("downloads_manifest.tsv", "name")])
def test_tables_unique_and_complete(name, key):
    table = rows(name)
    assert table and len(table) == len({r[key] for r in table})
    assert len(table) == len({tuple(r.values()) for r in table})
    assert all(None not in r and all(r.values()) for r in table)
    if name == "findings.tsv":
        assert all(r["audit_severity"] in reproduce.SEVERITIES for r in table)


def test_downloads_manifest():
    entry = rows("downloads_manifest.tsv")[0]
    assert re.fullmatch(r"[0-9a-f]{64}", entry["sha256"]) and entry["url"].startswith("https://")
    barbuta = [r for r in rows("literature_audit.tsv") if r["id"] == "barbuta-thesis"][0]
    assert barbuta["url"] == entry["url"]
    local = Path(entry["local_copy"])
    assert not str(local).startswith(str(HERE))
    if local.is_file():
        digest = hashlib.sha256()
        with local.open("rb") as handle:
            digest.update(handle.read())
        assert digest.hexdigest() == entry["sha256"]
        assert local.stat().st_size == int(entry["bytes"])


def test_report_structure_and_consistency():
    report = read_text("report.md")
    h = strict_json("wave23_handoff.json")
    assert report.startswith("# Wave 22 Audit X22C")
    assert "**Verdict: STOP CONFIRMED (scoped). Recommend HOLD" in report
    for probe in range(1, 7):
        section = report.split(f"## Probe {probe} ", 1)[1].split("\n## ", 1)[0]
        assert re.search(r"^Verdict: ", section, re.M), probe
        assert f"| {probe} · " in report
    for row in rows("findings.tsv"):
        if row["scope"] == "22C_claim":
            line = f"| {row['id']} | {row['original_severity']} | {row['audit_severity']} | {row['status']} |"
            assert line in report, line
            assert h["per_claim"][row["id"]] == row["audit_severity"]
        else:
            assert f"**{row['id']} · {row['audit_severity']}" in report, row["id"]
    for severity, claims, audit in zip(reproduce.SEVERITIES, h["per_claim_tally"].values(),
                                       h["audit_findings_tally"].values()):
        assert f"| {severity} | {claims} | {audit} |" in report
    for text in ("60,709", "828", "{2, 3, 4, 6}", "14 of 34", "29 new IDs", "(5/6)(θ₁₀ − θ₅̄)",
                 "2 K3 crossings", "codimension 6", "$0 remote spend", reproduce.BASE_SHA,
                 reproduce.GATE_SHA, reproduce.RESULTS_SHA, "Core Link 3"):
        assert text in report, text
    assert "- **Certified (exact or rigorous).**" in report and "- **Numerical.** None." in report
    assert report.rstrip("\n").rsplit("\n## ", 1)[1].startswith("Honest Open Limits\n")


def test_decisions_have_rationale():
    decisions = rows("decisions.tsv")
    assert [d["id"] for d in decisions] == [f"D{i:02d}" for i in range(1, len(decisions) + 1)]
    assert len({d["decision"] for d in decisions}) == len(decisions)


# ---------------------------------------------------------------- Lean
def test_lean_build_axioms_and_live_mutations():
    record = verify_lean.run()
    assert record == read_text("lean_verification.txt")
    assert "theorems: 10; warnings: 0; sorry: 0; native_decide: 0" in record
    assert "live mutations rejected: 8/8" in record
    for line in record.splitlines():
        if line.startswith("axioms "):
            used = line.split(": ", 1)[1]
            assert used == "none" or set(used.split(", ")) <= verify_lean.ALLOWED_AXIOMS


def test_lean_source_is_pure_init_without_sorry():
    code = verify_lean.strip_comments(read_text("Audit.lean"))
    assert re.search(r"\b(?:sorry|native_decide|admit)\b", code) is None
    assert [ln.strip() for ln in code.splitlines() if ln.strip().startswith("import")] == ["import Init"]
    assert len(verify_lean.MUTATIONS) >= 3


# ---------------------------------------------------------------- hygiene
def deliverables():
    return sorted(p for p in HERE.rglob("*") if p.is_file() and "__pycache__" not in p.parts)


def test_inventory():
    assert {p.name for p in deliverables()} == EXPECTED_FILES


def test_text_hygiene():
    controls = (set(range(32)) - {9, 10}) | {127}
    for path in deliverables():
        relative = f"{PREFIX}/{path.relative_to(HERE).as_posix()}"
        assert BANNED not in relative.lower().encode(), relative
        with path.open("rb") as handle:
            data = handle.read()
        data.decode("utf-8")
        assert BANNED not in data.lower(), path.name
        assert not set(data) & controls, path.name
        if path.suffix == ".json":
            strict_json(path.name)
    assert BANNED not in HERE.name.lower().encode()


def test_required_environment():
    expected = {"OMP_NUM_THREADS": "2", "OPENBLAS_NUM_THREADS": "2", "MKL_NUM_THREADS": "2",
                "TORCH_NUM_THREADS": "4", "ELAN_OFFLINE": "1", "PYTHONDONTWRITEBYTECODE": "1"}
    assert {key: os.environ.get(key) for key in expected} == expected


# ---------------------------------------------------------------- git scope
def git(*args):
    return subprocess.run(["git", *args], cwd=HERE, capture_output=True, text=True, check=False)


def test_git_scope_or_declared_mirror():
    top = git("rev-parse", "--show-toplevel")
    in_repo = top.returncode == 0 and (Path(top.stdout.strip()) / PREFIX).resolve() == HERE
    if not in_repo:
        assert HERE == MIRROR.resolve(), "neither the repository folder nor the declared mirror"
        assert {p.name for p in deliverables()} == EXPECTED_FILES
        return
    base, gate, results = reproduce.BASE_SHA, reproduce.GATE_SHA, reproduce.RESULTS_SHA
    assert git("merge-base", "--is-ancestor", base, "HEAD").returncode == 0
    for commit in (*reproduce.QUARANTINED, results, gate):
        assert git("merge-base", "--is-ancestor", commit, "HEAD").returncode == 1, commit
    changed = git("diff", "--name-only", base, "HEAD").stdout.split()
    assert all(path.startswith(PREFIX + "/") for path in changed), changed
    status = [line[3:] for line in git("status", "--porcelain", "--untracked-files=all").stdout.splitlines()]
    assert all(path.startswith(PREFIX + "/") for path in status), status
    assert BANNED not in git("log", "--format=%B", f"{base}..HEAD").stdout.lower().encode()
    # 22C provenance read through git show only.
    assert git("rev-parse", f"{gate}^").stdout.strip() == base
    assert git("rev-parse", f"{results}^").stdout.strip() == gate
    frozen = [f"{reproduce.TRACK_PREFIX}{n}" for n in ("criteria.json", "screen.py", "test_design.py")]
    assert git("diff", "--name-only", gate, results, "--", *frozen).stdout == ""
    shown = git("show", f"{results}:{reproduce.TRACK_PREFIX}wave23_handoff.json")
    assert json.loads(shown.stdout)["exact_checks"] == reproduce.REPORTED_22C
    literature = git("show", f"{results}:{reproduce.TRACK_PREFIX}literature.tsv").stdout
    assert tuple(line.split("\t")[0] for line in literature.splitlines()[1:]) == IDS_22C
