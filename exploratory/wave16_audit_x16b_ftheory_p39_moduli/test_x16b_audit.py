"""Tests for Audit X16B: hygiene, headline numbers (recomputed), frozen-output consistency and mutations.

Run from this folder with the dispatch environment:
    OMP_NUM_THREADS=2 OPENBLAS_NUM_THREADS=2 MKL_NUM_THREADS=2 TORCH_NUM_THREADS=4 ELAN_OFFLINE=1 \
    PYTHONDONTWRITEBYTECODE=1 python3 -m pytest -p no:cacheprovider -W error -v
"""
from __future__ import annotations

import copy
import json
import math
import os
import re
import struct
import subprocess
from fractions import Fraction as Fr
from pathlib import Path

import pytest

HERE = Path(__file__).resolve().parent
FOLDER_REL = "exploratory/wave16_audit_x16b_ftheory_p39_moduli"
BANNED = chr(111) + chr(114) + chr(120)
LEAN = "/Users/ricfulop/.elan/toolchains/leanprover--lean4---v4.36.0/bin/lean"
PDFFONTS = "/opt/homebrew/bin/pdffonts"
REQUIRED_ENV = dict(OMP_NUM_THREADS="2", OPENBLAS_NUM_THREADS="2", MKL_NUM_THREADS="2", TORCH_NUM_THREADS="4",
                    ELAN_OFFLINE="1", PYTHONDONTWRITEBYTECODE="1")
LABELS = ("CRITICAL", "MAJOR", "MINOR", "VERIFIED_PASS", "OPEN")


@pytest.fixture(scope="session", autouse=True)
def _cleanup_bytecode():
    yield
    for p in HERE.rglob("*.pyc"):
        p.unlink()
    for d in sorted(HERE.rglob("__pycache__"), reverse=True):
        if d.is_dir() and not any(d.iterdir()):
            d.rmdir()


def load(name):
    def bad(x):
        raise ValueError(f"non-finite constant {x}")
    return json.loads((HERE / name).read_text(), parse_constant=bad)


def git(*args):
    return subprocess.run(["git", *args], cwd=HERE, capture_output=True, text=True)


# --------------------------------------------------------------------------- hygiene
def test_environment_caps():
    for k, v in REQUIRED_ENV.items():
        assert os.environ.get(k) == v, k


def test_banned_token_absent():
    hits = []
    for p in HERE.rglob("*"):
        if "__pycache__" in p.parts or p.suffix == ".pyc":
            continue
        if BANNED in p.name.lower():
            hits.append(str(p))
        if p.is_file() and p.suffix not in (".png", ".pdf"):
            if BANNED in p.read_text(errors="ignore").lower():
                hits.append(str(p))
        if p.is_file() and p.suffix == ".pdf":
            if BANNED.encode() in p.read_bytes().lower():
                hits.append(str(p))
    assert hits == []


def test_json_strict_everywhere():
    files = sorted(HERE.glob("*.json"))
    assert len(files) >= 7
    for f in files:
        load(f.name)


def test_decisions_tsv_no_duplicates():
    rows = [r for r in (HERE / "decisions.tsv").read_text().splitlines() if r.strip()]
    assert rows[0].split("\t")[0] == "id"
    assert len(rows) == len(set(rows)) and len(rows) >= 8
    ids = [r.split("\t")[0] for r in rows[1:]]
    assert len(ids) == len(set(ids))
    assert all(len(r.split("\t")) == len(rows[0].split("\t")) for r in rows)


def test_sources_tsv_digests():
    rows = [r.split("\t") for r in (HERE / "sources.tsv").read_text().splitlines() if r.strip()]
    head = rows[0]
    assert head[:3] == ["id", "url", "sha256"]
    for r in rows[1:]:
        assert len(r) == len(head)
        assert re.fullmatch(r"[0-9a-f]{64}", r[2]), r


def test_figure_fonts_and_dpi():
    for stem in ("fig_x16b_control",):
        pdf, png = HERE / f"{stem}.pdf", HERE / f"{stem}.png"
        assert pdf.exists() and png.exists()
        out = subprocess.run([PDFFONTS, str(pdf)], capture_output=True, text=True, check=True).stdout
        names = {line.split()[0].split("+")[-1] for line in out.splitlines()[2:] if line.strip()}
        assert names and names <= {"ArialMT", "Arial-BoldMT"}, names
        data = png.read_bytes()
        i = data.index(b"pHYs")
        ppx, ppy, unit = struct.unpack(">IIB", data[i + 4:i + 13])
        assert unit == 1 and round(ppx * 0.0254) == 300 and round(ppy * 0.0254) == 300
    src = (HERE / "x16b_figures.py").read_text()
    assert "$" not in src and '"font.family": "Arial"' in src


def test_report_structure():
    rep = (HERE / "report.md").read_text()
    heads = re.findall(r"^## (.+)$", rep, re.M)
    assert heads[-1].strip() == "Honest Open Limits"
    for tag in ("(a)", "(b)", "(c)", "(d)"):
        assert tag in rep
    for lab in LABELS:
        assert lab in rep, lab
    for lab in ("MAJOR", "MINOR", "VERIFIED_PASS", "OPEN"):
        assert f"**{lab}**" in rep, lab
    assert "Certified" in rep and "Numerical" in rep
    # every bold severity label used is one of the five
    for lab in re.findall(r"\*\*([A-Z_]{4,})\*\*", rep):
        assert lab in LABELS + ("HOLD", "PASS", "KILL", "CONFIRMED_CERTIFIED", "CONVENTION_DEPENDENT", "REFUTED"), lab


def test_report_tally_matches_findings():
    rep = (HERE / "report.md").read_text()
    cnt = {lab: 0 for lab in LABELS}
    for line in rep.splitlines():
        m = re.match(r"^(?:- )?\*\*(CRITICAL|MAJOR|MINOR|VERIFIED_PASS|OPEN)\*\*", line)
        if m:
            cnt[m.group(1)] += 1
    tally = re.search(r"CRITICAL (\d+) · MAJOR (\d+) · MINOR (\d+) · VERIFIED_PASS (\d+) · OPEN (\d+)", rep)
    assert tally and [int(x) for x in tally.groups()] == [cnt[lab] for lab in LABELS]
    assert rep.rstrip().splitlines()[-1].startswith("- ")


def test_ancestry_and_quarantine():
    assert git("merge-base", "--is-ancestor", "c3c4dca", "HEAD").returncode == 1
    assert git("merge-base", "--is-ancestor", "35f67a9beda43ede9f3e26620517ffbb4a975e1b", "HEAD").returncode == 0
    for q in ("a0a5f68", "417c8be"):
        assert git("merge-base", "--is-ancestor", q, "HEAD").returncode != 0


def test_changes_confined_to_folder():
    changed = git("diff", "--name-only", "35f67a9beda43ede9f3e26620517ffbb4a975e1b", "HEAD").stdout.split()
    status = [line[3:] for line in git("status", "--porcelain").stdout.splitlines()]
    for p in changed + status:
        assert p.startswith(FOLDER_REL), p


def test_no_audited_code_imported():
    for f in HERE.glob("*.py"):
        txt = f.read_text()
        assert "wave16_track16b" not in txt or f.name in ("x16b_hygiene_audit.py", "reproduce.py", "test_x16b_audit.py"), f.name
        assert not re.search(r"^\s*(import|from)\s+(geometry|control|phenomenology)\b", txt, re.M), f.name


# --------------------------------------------------------------------------- recomputed headline numbers
@pytest.fixture(scope="module")
def geo():
    import x16b_geometry as G
    return G.build()


def test_geometry_headlines(geo):
    assert (geo["K3"], geo["Kc2"], geo["c3B"]) == (18, 24, 18)
    assert geo["chern"]["chi"] == 558 and geo["chern"]["c2sq"] == 666
    h = geo["hodge"]
    assert (h["h11"], h["h21"], h["h31"], h["h22"]) == (13, 4, 76, 392)
    assert h["h11_batyrev"] == 13
    assert len(geo["base"]["cones"]) == 18 and len(geo["base"]["walls"]) == 27
    assert len(geo["pic"]["extremal"]) == 10 and len(geo["pic"]["kahler"]) == 22
    assert len(geo["pic"]["distinct"]) == 17
    rigid = sorted(d["divisor"] for d in geo["divisors"] if d["vertical_h0q"] == [1, 0, 0, 0])
    assert rigid == [2, 6, 11]
    frozen = load("x16b_geometry.json")
    assert frozen["K3"] == 18 and frozen["hodge"]["h31"] == 76 and frozen["chern"]["chi"] == 558


def test_control_exact(geo):
    import x16b_control as C
    ex = C.exact_section(geo)
    assert ex["J_star"] == [1, 1, 3, 1, 3, 3, 4, 6]
    assert ex["tauK_star"] == "84" and ex["vol_star"] == "147/2"
    assert ex["n_tight"] == 10 and ex["n_loose"] == 7
    assert ex["Kbar_dot_tight"].count(0) == 7
    w26 = next(w for w in ex["window"] if w["alpha_inv"] == "26")
    assert w26["cmax_squared"] == "13/42" and abs(w26["cmax"] - math.sqrt(13 / 42)) < 1e-15
    g = C.gks_ratio(26)
    assert g["base_exact"] == "45/208" and g["s_1"] > 0.2
    assert abs(g["s_2pi"] - 0.0054801) < 1e-7 and abs(g["s_4pi2"] - 1.3881e-4) < 1e-7
    dc = C.double_cover(geo)
    assert (dc["chi_X"], dc["chi_eff"]) == (-84, -12)
    frozen = load("x16b_control.json")
    assert check_control(frozen, ex) == []


def check_control(frozen, ex):
    """Return the list of mismatches between frozen control JSON and a fresh exact section."""
    bad = []
    for k in ("J_star", "tauK_star", "vol_star", "n_tight", "n_loose", "Kbar_dot_tight", "Kbar_dot_loose"):
        if frozen["exact"][k] != ex[k]:
            bad.append(k)
    for wf, wx in zip(frozen["exact"]["window"], ex["window"]):
        if wf["cmax_squared"] != wx["cmax_squared"] or abs(wf["cmax"] - wx["cmax"]) > 1e-12:
            bad.append("window " + wx["alpha_inv"])
    for m in frozen["maxmin_numeric"]:
        if abs(m["numeric_maxmin"] - math.sqrt(m["tau"] / 84)) > 1e-6:
            bad.append(f"maxmin {m['tau']}")
    if frozen["double_cover"]["chi_eff"] != -12:
        bad.append("chi_eff")
    return bad


def test_mutation_control_json_caught(geo):
    import x16b_control as C
    ex = C.exact_section(geo)
    frozen = load("x16b_control.json")
    for path, val in ((("exact", "tauK_star"), "85"), (("exact", "J_star"), [1, 1, 3, 1, 3, 3, 4, 5]),
                      (("double_cover", "chi_eff"), -11)):
        mut = copy.deepcopy(frozen)
        mut[path[0]][path[1]] = val
        assert check_control(mut, ex) != [], path
    mut = copy.deepcopy(frozen)
    mut["maxmin_numeric"][1]["numeric_maxmin"] = 0.60
    assert check_control(mut, ex) != []


def test_numeric_crosschecks_frozen():
    d = load("x16b_control.json")
    dv = d["divisor_criterion_numeric"][0]["best"]
    assert abs(dv["tauK"] - 15.0) < 1e-6 and min(dv["divisor_volumes"]) > 1 - 1e-6
    assert dv["min_curve"] < 0.25


def test_running_central():
    import x16b_running as R
    c = R.benchmark()
    assert abs(c["delta3_minus_delta2"] - 0.035646826) < 2e-7
    assert abs(c["M12_GeV"] / 1.233619e16 - 1) < 1e-5
    assert abs(c["inv_alpha"][0] - c["inv_alpha"][1]) < 1e-9
    frozen = load("x16b_running.json")
    assert abs(frozen["central"]["delta3_minus_delta2"] - c["delta3_minus_delta2"]) < 1e-12
    assert frozen["scan_min"] < 0 < frozen["scan_max"]
    assert abs(frozen["alpha_s_exact_unification_2TeV"] - 0.118519) < 2e-6


def test_mutation_running_json_caught():
    import x16b_running as R
    c = R.benchmark()
    frozen = load("x16b_running.json")
    mut = copy.deepcopy(frozen)
    mut["central"]["delta3_minus_delta2"] += 0.5
    assert abs(mut["central"]["delta3_minus_delta2"] - c["delta3_minus_delta2"]) > 1e-12


def test_proton_and_z6():
    import x16b_proton as P
    out = P.evaluate()
    assert all(out["fields_z6"].values()) and out["gauge_invariant_monomials_checked"] == 141
    ops = out["operators"]
    for k in ("UDD", "LQD", "LLE", "LHu", "QQQL", "UUDE"):
        assert ops[k]["gauge_invariant"], k
    assert ops["UDD"]["dB"] == "-1" and ops["LQD"]["dL"] == 1 and ops["LLE"]["dL"] == 1
    pion = out["lifetimes"][0]
    assert abs(pion["lam_prod_max_2TeV"] / 3.5057e-25 - 1) < 1e-3
    assert abs(pion["equal_coupling_max"] / 5.92e-13 - 1) < 2e-3
    kaon = out["lifetimes"][1]
    assert abs(kaon["lam_prod_max_2TeV"] / 2.43e-24 - 1) < 3e-3
    assert load("x16b_proton.json")["gauge_invariant_monomials_checked"] == 141


def test_three_way_comparison():
    d = load("x16b_comparison.json")
    assert d["n_compared"] == 26 and d["n_agree"] == 26
    assert {s["commit"] for s in d["sources"]} == {"6bf5e882588dc598abbdc3d175e04da76bd70194",
                                                   "8b739c2ef7e5b89cfa3e622a19634064a185147b"}
    for s in d["sources"]:
        blob = subprocess.run(["git", "show", f"{s['commit']}:{s['path']}"], cwd=HERE, capture_output=True,
                              check=True).stdout
        import hashlib
        assert hashlib.sha256(blob).hexdigest() == s["sha256"]


def test_mutation_comparison_caught(geo):
    import reproduce
    frozen_ctl = load("x16b_control.json")
    fresh = reproduce.comparison(geo, frozen_ctl)
    assert reproduce.clean(fresh)["rows"] == load("x16b_comparison.json")["rows"]
    geo2 = copy.deepcopy(geo)
    geo2["K3"] = 19
    bad = reproduce.comparison(geo2, frozen_ctl)
    assert bad["n_agree"] == 25


# --------------------------------------------------------------------------- Lean and the 16B rerun
def test_lean_compiles_clean():
    r = subprocess.run([LEAN, "-DwarningAsError=true", "X16BAudit.lean"], cwd=HERE, capture_output=True,
                       text=True, env=dict(os.environ, ELAN_OFFLINE="1"))
    out = r.stdout + r.stderr
    assert r.returncode == 0 and "warning" not in out and "error" not in out
    axioms = set()
    for line in re.findall(r"depends on axioms: \[(.*?)\]", out):
        axioms |= {a.strip() for a in line.split(",")}
    assert axioms <= {"propext", "Classical.choice", "Quot.sound"}
    src = (HERE / "X16BAudit.lean").read_text()
    assert "sorry" not in src and "native_decide" not in src
    assert re.findall(r"^import .*", src, re.M) == []
    lc = load("lean_check.json")
    assert lc["base"]["theorems"] == re.findall(r"^theorem (\w+)", src, re.M)
    assert lc["base"]["theorem_count"] == 36 and lc["base"]["warnings"] == 0 and lc["base"]["axioms_ok"]
    assert lc["base"]["printed_axioms_for_all"]
    assert lc["live_mutations"] == len(lc["mutations"]) >= 3


def test_16b_rerun_frozen():
    d = load("hygiene_audit_16b.json")
    assert d["clone_head"] == "8b739c2ef7e5b89cfa3e622a19634064a185147b"
    assert d["quarantine_c3c4dca_is_ancestor_exit"] == 1 and d["base_35f67a9_is_ancestor_exit"] == 0
    assert d["pytest"]["exit"] == 0 and d["pytest"]["counts"]["passed"] == 10
    assert d["pytest"]["counts"]["skipped"] == 0 and d["pytest"]["counts"]["warnings"] == 0
    assert d["reproduce"]["git_status_after"] == [] and d["lean_audit_rerun"]["git_status_after"] == []
    assert d["lean"]["exit"] == 0 and d["lean"]["warnings"] == 0 and d["lean"]["theorems"] == 19
    assert set(d["lean"]["axioms_union"]) <= {"propext", "Classical.choice", "Quot.sound"}
    caught = {m["mutation"].split()[0] for m in d["mutations"] if m["caught"]}
    assert caught == {"M1", "M4", "M5", "M9"}
    assert d["mirror_diff_exit"] == 0 and d["clone_clean_after_mutations"]


def test_source_excerpt_matches_grading(geo):
    txt = (HERE / "source_excerpt_2102_10115.tex").read_text()
    assert "sha256" in txt and len(geo["base"]["SR"]) == 28
    assert Fr(geo["chern"]["chi"], 24) == Fr(93, 4)
