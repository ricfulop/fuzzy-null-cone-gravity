"""Tests for the X24C audit: reproduction, handoff field mutations, erratum-51 grade flips,
erratum-33 reachability, Lean linkage and mutations, and the deliverable hygiene contract."""
from __future__ import annotations

import ast
import copy
import json
import re
import struct
import subprocess
from fractions import Fraction as Fr
from pathlib import Path

import pytest

import findings as F
import reproduce as R
import thresholds
import verdict as V
import verify_lean

HERE = Path(__file__).resolve().parent
RES = json.loads((HERE / "results.json").read_text())
HAND = json.loads((HERE / "wave24_handoff.json").read_text())
BAD = bytes([111, 114, 120])
PDFFONTS = "/opt/homebrew/bin/pdffonts"


def _files():
    return sorted(p for p in HERE.rglob("*") if p.is_file() and "__pycache__" not in p.parts
                  and not p.name.endswith(".pyc"))


# ---------------------------------------------------------------- reproduction

@pytest.fixture(scope="module")
def rerun():
    return R.run()


def test_results_reproduce_exactly(rerun):
    assert rerun == RES


def test_handoff_equals_build_from_results():
    assert HAND == R.build_handoff(RES)


def test_findings_tsv_matches_results(tmp_path):
    R.write_findings_tsv(RES, tmp_path / "f.tsv")
    assert (tmp_path / "f.tsv").read_bytes() == (HERE / "findings.tsv").read_bytes()
    rows = (HERE / "findings.tsv").read_text().splitlines()[1:]
    assert len(rows) == len(F.GRADES_24C) + len(F.AUDIT) == 32


def test_severity_tally_computed():
    tally = {k: 0 for k in ("CRITICAL", "MAJOR", "MINOR", "OPEN", "VERIFIED_PASS")}
    for line in (HERE / "findings.tsv").read_text().splitlines()[1:]:
        tally[line.split("\t")[2]] += 1
    assert tally == RES["severity_tally"] == HAND["severity_tally"]
    assert tally == {"CRITICAL": 0, "MAJOR": 5, "MINOR": 6, "OPEN": 9, "VERIFIED_PASS": 12}


# ---------------------------------------------------------------- handoff: one mutation per field

def _leaves(o, path=()):
    if isinstance(o, dict):
        for k, v in o.items():
            yield from _leaves(v, path + (k,))
    elif isinstance(o, list):
        for i, v in enumerate(o):
            yield from _leaves(v, path + (i,))
    else:
        yield path, o


def _mutate(v):
    if isinstance(v, bool):
        return not v
    if isinstance(v, int):
        return v + 1
    if isinstance(v, float):
        return v * 1.01 + 1e-6
    if isinstance(v, str):
        return v + " (mutated)"
    if v is None:
        return 0
    raise TypeError(type(v))


def _set(o, path, val):
    for k in path[:-1]:
        o = o[k]
    o[path[-1]] = val


def handoff_ok(h, r) -> bool:
    return h == R.build_handoff(r)


def test_every_handoff_field_mutation_detected():
    paths = list(_leaves(HAND))
    assert len(paths) >= 60
    for path, val in paths:
        h = copy.deepcopy(HAND)
        _set(h, path, _mutate(val))
        assert not handoff_ok(h, RES), path


def test_handoff_semantic_fields():
    assert HAND["audited_commit"] == "a52a69b8a7e3fded14c5124961e6089502ddfe5e"
    assert HAND["base"] == "35f67a9beda43ede9f3e26620517ffbb4a975e1b"
    assert HAND["remote_spend_USD"] == 0 and HAND["pushed"] is False and HAND["pull_request_opened"] is False
    assert HAND["per_target"]["BHOP"]["M02"] == "M02-CONDITIONAL"
    for t in R.SHEETS_22B:
        assert HAND["per_target"][t]["M02"] == "M02-FAIL (scoped)"
        assert HAND["per_target"][t]["grades"]["gauge"] == "FAIL"
    assert HAND["gauge_gate"]["22B"] == "INFEASIBLE IN THESE VACUA"
    assert HAND["gauge_gate"]["BHOP"].startswith("NOT DECIDED")
    assert HAND["m7_order0_RPV_surviving"] == {"LLe": 0, "QLd": 0, "udd": 0}


# ---------------------------------------------------------------- exact gauge certificates (own arithmetic)

def _box():
    return [(Fr(a), Fr(b)) for a, b in RES["thresholds"]["farkas_22B"]["t_box"]]


def _farkas_bound(t_box, xmax=Fr(288, 125)):
    sp = {k: thresholds.rel(v) for k, v in thresholds.species_vectors().items()}
    y = (Fr(-1), Fr(2, 5))
    yt = sum(min(y[i] * t_box[i][0], y[i] * t_box[i][1]) for i in range(2))
    split = -sum(abs(y[0] * w[0] + y[1] * w[1]) for w in sp.values()) * xmax
    trip = (Fr(1, 5), Fr(1, 2))
    assert y[0] * trip[0] + y[1] * trip[1] == 0
    return (yt + split) / (y[0] * -6 + y[1] * 3)


def test_farkas_bound_exact():
    assert _farkas_bound(_box()) == Fr(107431, 18000)
    assert str(Fr(107431, 18000)) == RES["thresholds"]["farkas_22B"]["ell_XY_lower_bound"]
    lo, hi = RES["thresholds"]["farkas_22B"]["split_window"]
    assert Fr(hi) == Fr(288, 125) == -Fr(lo)


def test_nosplit_certificate_exact():
    (t1lo, t1hi), (t2lo, t2hi) = _box()
    assert t1hi + 2 * t2hi == Fr(-9333, 500) < 0
    assert 1 * Fr(1, 5) + 2 * Fr(1, 2) > 0 and 1 * -6 + 2 * 3 == 0


def test_key_input_mutation_moves_bound_and_verdict():
    box = _box()
    shifted = [(box[0][0] + 20, box[0][1] + 20), box[1]]          # t1 up by 20 (string-loop units / 2 pi)
    new = _farkas_bound(shifted)
    assert new == Fr(107431, 18000) - Fr(20 * 5, 36) and new < Fr(3857, 1000)
    th = copy.deepcopy(RES["thresholds"])
    th["farkas_22B"]["ell_XY_lower_bound_float"] = float(new)
    vd = V.classify(R.evidence(th, RES["operators_22B"]))
    assert vd["m2"]["grades"]["gauge"] == "OPEN" and vd["m2"]["M02"] == "M02-CONDITIONAL"
    assert V.classify(R.evidence(RES["thresholds"], RES["operators_22B"]))["m2"]["M02"] == "M02-FAIL (scoped)"


def test_supply_below_requirement():
    hd = RES["thresholds"]["ell_max_headline"]
    assert 2 * hd["Z2_complex1D_gs1"] < 3.87 < 5.968
    assert RES["proton"]["D6_XY"]["ell_XY_max_from_D6"] < 5.968
    bh = RES["thresholds"]["scans_1e11"]["c_required"]["BHOP_minmax_min_over_envelope"]
    assert hd["Z3_complex1D_gs1"] < bh < Fr(7, 3) * hd["Z3_complex1D_gs1"]


def test_species_sum_and_bhop_T():
    tot, ref, ok = thresholds.check_species_total(thresholds.species_vectors())
    assert ok and tuple(ref) == (Fr(5, 2), Fr(25, 6), Fr(4))
    assert RES["thresholds"]["BHOP_T_sum"] == ["8", "6", "5"] and RES["thresholds"]["BHOP_generators"] == 32


# ---------------------------------------------------------------- erratum 51 / erratum 33

def test_verdicts_recomputed_from_evidence():
    ev = R.evidence(RES["thresholds"], RES["operators_22B"])
    assert R.clean(V.classify(ev)) == RES["verdicts"]
    assert V.recommendation(RES["verdicts"]) == RES["recommendation"]


def _pass_evidence():
    return {"freeze": {"complete": True}, "operators": ["COMPUTED", "EXACT_ZERO"],
            "lifetimes": {"lower": {"e_pi": 3e34, "nu_K": 7e33}, "limits": {"e_pi": 2.4e34, "nu_K": 5.9e33}},
            "gauge": {"residual": 0.01, "tolerance": 0.05},
            "higgs": {"spectrum_complete": True, "roots_in_band": True}}


def test_all_pass_reachable():
    vd = V.classify({"synthetic": _pass_evidence()})
    assert vd["synthetic"]["M02"] == "M02-PASS"
    assert V.recommendation(vd) == "PASS"


@pytest.mark.parametrize("gate,patch", [
    ("freeze", {"complete": True, "obstructed": True}),
    ("operators", ["COMPUTED", "FAIL"]),
    ("lifetimes", {"lower": {"e_pi": 1e34, "nu_K": 7e33}, "limits": {"e_pi": 2.4e34, "nu_K": 5.9e33}}),
    ("gauge", {"fitted": True}),
    ("gauge", {"residual": 0.5, "tolerance": 0.05}),
    ("gauge", {"required_lower": 6.0, "achievable_upper": 3.9, "certified": True}),
    ("higgs", {"spectrum_complete": True, "roots_in_band": False}),
])
def test_each_fail_class_reachable(gate, patch):
    ev = _pass_evidence()
    ev[gate] = patch
    vd = V.classify({"s": ev})["s"]
    assert vd["grades"][gate] == "FAIL" and vd["M02"] == "M02-FAIL (scoped)"


@pytest.mark.parametrize("target", ["BHOP", "m2", "m7", "BCL-V0"])
def test_grade_flip_changes_own_verdict(target):
    g = dict(RES["verdicts"][target]["grades"])
    base = V.m02(g)
    assert base == RES["verdicts"][target]["M02"]
    for gate in V.GATES:
        flipped = dict(g, **{gate: "FAIL"})
        assert V.m02(flipped) == "M02-FAIL (scoped)"
    if target == "BHOP":
        assert V.m02({k: "PASS" for k in V.GATES}) == "M02-PASS"
        assert base == "M02-CONDITIONAL"
    else:
        assert base == "M02-FAIL (scoped)"
        assert V.m02(dict(g, gauge="OPEN")) == "M02-CONDITIONAL"


def test_bhop_evidence_flip_to_certified_fail():
    ev = R.evidence(RES["thresholds"], RES["operators_22B"])["BHOP"]
    ev = copy.deepcopy(ev)
    ev["gauge"]["certified"] = True
    ev["gauge"]["achievable_upper"] = ev["gauge"]["base_upper"]
    vd = V.classify({"BHOP": ev})["BHOP"]
    assert vd["grades"]["gauge"] == "FAIL" and vd["gauge_feasibility"] == "INFEASIBLE IN THESE VACUA"


def test_m02_rejects_bad_grades():
    with pytest.raises(ValueError):
        V.m02({"freeze": "PASS"})
    with pytest.raises(ValueError):
        V.m02({k: "MAYBE" for k in V.GATES})


# ---------------------------------------------------------------- Lean

LEAN_DEFS = {
    "bMSSM": [198, 30, -90], "bSM": [123, -95, -210],
    "xBL": [1, -1, -1, -3, 3, 3], "y6": [1, -4, 2, -3, 6, 0],
    "tXY": [25, 15, 10], "tXpYp": [1, 15, 10], "tU3": [8, 0, 5], "tWR": [6, 0, 0],
}


def _lean_list(src, name):
    m = re.search(rf"^def {name}\s*: List Int := \[([^\]]*)\]", src, flags=re.M)
    return [int(x) for x in m.group(1).split(",")]


def test_lean_constants_linked_to_python():
    src = (HERE / "AuditX24C.lean").read_text(encoding="utf-8")
    for k, v in LEAN_DEFS.items():
        assert _lean_list(src, k) == v, k
    sp = thresholds.species_vectors()
    full30 = {"sQ": sp["Qt1"], "sU": sp["ut1"], "sD": sp["dt1"], "sL": sp["Lt1"], "sE": sp["et1"],
              "gluino": sp["gluino"], "wino": sp["wino"], "higgsinos": sp["higgsinos"], "heavyH": sp["heavyHiggs"]}
    for k, v in full30.items():
        m = re.search(rf"^def {k}\s*: List Int := \[([^\]]*)\]", src, flags=re.M)
        assert [int(x) for x in m.group(1).split(",")] == [int(30 * c) for c in v], k
    bh = RES["thresholds"]["BHOP_classes"]
    for k, lean in (("XY", "tXY"), ("XpYp", "tXpYp"), ("U3", "tU3"), ("WR", "tWR")):
        assert [int(5 * Fr(c)) for c in bh[k]["T"]] == LEAN_DEFS[lean], k
    x = RES["bhop_dflat"]["x_charges"]
    assert [x[f] for f in ("Q", "u", "d", "L", "e", "N")] == LEAN_DEFS["xBL"]
    y = RES["bhop_dflat"]["y6_charges"]
    assert [y[f] for f in ("Q", "u", "d", "L", "e", "N")] == LEAN_DEFS["y6"]


def test_lean_compiles_clean_with_live_mutations():
    r = verify_lean.check()
    committed = json.loads((HERE / "lean_results.json").read_text())
    assert r == committed
    assert r["returncode"] == 0 and r["output_empty"] and r["warnings"] == 0 and r["errors"] == 0
    assert r["sorry"] == 0 and r["native_decide"] == 0 and r["imports"] == []
    assert r["axioms_ok"] and "UNPARSED" not in r["axioms_used"]
    assert all(m["applied"] and m["rejected"] for m in r["mutations"]) and r["mutations_live"] >= 3
    assert r["theorems"] >= 20


# ---------------------------------------------------------------- hygiene

def test_banned_token_absent_everywhere():
    for p in _files():
        rel = str(p.relative_to(HERE.parent)).lower().encode()
        assert BAD not in rel, rel
        assert BAD not in p.read_bytes().lower(), p.name


def test_strict_json():
    def bad_const(c):
        raise ValueError(c)
    for p in _files():
        if p.suffix == ".json":
            obj = json.loads(p.read_text(encoding="ascii"), parse_constant=bad_const)
            json.dumps(obj, allow_nan=False)


def test_report_contract():
    raw = (HERE / "report.md").read_bytes()
    assert not any((b < 0x20 and b not in (0x09, 0x0A)) or b == 0x7F for b in raw)
    text = raw.decode("utf-8")
    heads = re.findall(r"^## (.+)$", text, flags=re.M)
    assert heads[-1].strip() == "Honest Open Limits"
    for lab in ("CRITICAL", "MAJOR", "MINOR", "VERIFIED_PASS", "OPEN"):
        assert lab in text
    assert "Certified" in text and "Numerical" in text
    for t in R.TARGETS:
        assert t in text
    for fid in [f"A{i:02d}" for i in range(1, 16)]:
        assert fid in text


def test_decisions_tsv_unique():
    rows = (HERE / "decisions.tsv").read_text().splitlines()
    assert len(rows) == len(set(rows)) and len(rows) >= 10
    n = rows[0].count("\t")
    assert all(r.count("\t") == n for r in rows)


def test_no_foreign_pdfs_or_data():
    allowed = {".py", ".json", ".md", ".tsv", ".lean", ".png", ".pdf"}
    for p in _files():
        assert p.suffix in allowed, p.name
        if p.suffix == ".pdf":
            assert p.parent.name == "figures" and p.name == "x24c_audit.pdf"


def test_own_code_imports_only():
    own = {p.stem for p in HERE.glob("*.py")}
    ok = {"__future__", "ast", "copy", "hashlib", "json", "math", "os", "re", "struct", "subprocess", "sys",
          "time", "fractions", "pathlib", "itertools", "functools", "collections", "numpy", "scipy",
          "matplotlib", "pytest"}
    for p in HERE.glob("*.py"):
        tree = ast.parse(p.read_text(encoding="utf-8"))
        for node in ast.walk(tree):
            if isinstance(node, ast.Import):
                names = [a.name.split(".")[0] for a in node.names]
            elif isinstance(node, ast.ImportFrom):
                names = [(node.module or "").split(".")[0]]
            else:
                continue
            for n in names:
                assert n in ok or n in own, (p.name, n)


def test_figure_fonts_and_dpi():
    pdf = HERE / "figures" / "x24c_audit.pdf"
    png = HERE / "figures" / "x24c_audit.png"
    out = subprocess.run([PDFFONTS, str(pdf)], capture_output=True, text=True, check=True).stdout
    names = {ln.split()[0].split("+")[-1] for ln in out.splitlines()[2:] if ln.strip()}
    assert names and names <= {"ArialMT", "Arial-BoldMT"}
    data = png.read_bytes()
    i = data.index(b"pHYs")
    ppx, ppy, unit = struct.unpack(">IIB", data[i + 4:i + 13])
    assert unit == 1 and abs(ppx * 0.0254 - 300) < 0.5 and abs(ppy * 0.0254 - 300) < 0.5
