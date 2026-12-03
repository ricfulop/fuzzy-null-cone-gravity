"""Audit X16C test suite: hygiene contract, headline numbers, live exact replays and mutations.

Run from this folder: pytest -p no:cacheprovider -W error -v
"""
from __future__ import annotations

import copy
import csv
import json
import re
import subprocess
from fractions import Fraction
from pathlib import Path

import pytest

D = Path(__file__).resolve().parent
BASE = "35f67a9beda43ede9f3e26620517ffbb4a975e1b"
C16 = "0983877386e3b877fdb9db16eba6cb2cad2876e9"
BANNED = "".join(map(chr, (111, 114, 120)))


@pytest.fixture(scope="session", autouse=True)
def remove_bytecode():
    yield
    for path in D.rglob("*.pyc"):
        path.unlink()
    for path in sorted(D.rglob("__pycache__"), reverse=True):
        path.rmdir()


def res(name):
    return json.loads((D / "results" / name).read_text())


def git(*args, check=True):
    return subprocess.run(["git", *args], cwd=D, capture_output=True, text=True, check=check)


# ----------------------------------------------------------------------------- hygiene

def test_git_base_quarantine_and_no_merge():
    assert git("merge-base", "--is-ancestor", BASE, "HEAD").returncode == 0
    assert git("merge-base", "--is-ancestor", "c3c4dca", "HEAD", check=False).returncode == 1
    assert git("merge-base", "--is-ancestor", C16, "HEAD", check=False).returncode == 1  # 16C never merged
    changed = git("diff", "--name-only", BASE, "HEAD").stdout.split()
    changed += [l[3:] for l in git("status", "--porcelain").stdout.splitlines()]
    root = "exploratory/wave16_audit_x16c_one_loop_island/"
    assert all(p.startswith(root) or p.startswith("exploratory/wave16_audit_x16c_one_loop_island") for p in changed if p)
    log = git("log", "--format=%B", f"{BASE}..HEAD").stdout.lower()
    assert BANNED not in log


def test_banned_token_and_strict_json():
    def reject(v):
        raise AssertionError(f"non-finite JSON constant {v}")
    for f in D.rglob("*"):
        if not f.is_file() or f.suffix in (".png", ".pdf", ".pyc") or "__pycache__" in f.parts:
            continue
        assert BANNED not in str(f.relative_to(D)).lower()
        text = f.read_text()
        assert BANNED not in text.lower(), f.name
        if f.suffix == ".json":
            json.loads(text, parse_constant=reject)


def test_decisions_and_report():
    rows = list(csv.reader((D / "decisions.tsv").read_text().splitlines(), delimiter="\t"))
    assert rows[0] == ["id", "choice", "reason"]
    assert len(rows) == len({tuple(r) for r in rows}) and len({r[0] for r in rows}) == len(rows)
    assert all(len(r) == 3 for r in rows)
    rep = (D / "report.md").read_text()
    for tag in ("CRITICAL", "MAJOR", "MINOR", "VERIFIED_PASS", "OPEN", "VALIDATED_FINITE_ONLY"):
        assert tag in rep
    assert rep.count("## Honest Open Limits") == 1
    assert rep.rsplit("\n## ", 1)[-1].startswith("Honest Open Limits")
    assert "certified" in rep.lower() and "numerical" in rep.lower()


def test_figures_arial_dpi_no_mathtext():
    from PIL import Image
    pngs = list((D / "figures").glob("*.png"))
    assert pngs
    for png in pngs:
        with Image.open(png) as im:
            assert all(abs(v - 300) < 0.5 for v in im.info["dpi"])
        pdf = png.with_suffix(".pdf")
        out = subprocess.check_output(["/opt/homebrew/bin/pdffonts", str(pdf)], text=True).splitlines()[2:]
        fonts = {line.split()[0].split("+")[-1] for line in out if line.strip()}
        assert fonts and fonts <= {"ArialMT", "Arial-BoldMT"}, fonts
    assert chr(36) not in (D / "figures.py").read_text()


def test_vendor_manifest_matches_16c_blobs():
    import hashlib
    rows = list(csv.reader((D / "vendor16c" / "MANIFEST.tsv").read_text().splitlines(), delimiter="\t"))[1:]
    assert len(rows) == 6
    for pub, commit, src, sha in rows:
        assert hashlib.sha256((D / pub).read_bytes()).hexdigest() == sha
        blob = subprocess.check_output(["git", "show", f"{commit}:{src}"], cwd=D)
        assert hashlib.sha256(blob).hexdigest() == sha


# ----------------------------------------------------------------------------- headline numbers

def test_probe2_exact_replays():
    pr = res("probe2_replay.json")["primal"]
    names = {r["name"] for r in pr}
    assert {"certificates/gate2_1.json", "certificates/gate2_16.json", "certificates/witness8x.json"} <= names
    scans = [r for r in pr if "scan_" in r["name"]]
    assert len(scans) >= 10
    ext = {(r["case"]["r"], r["case"]["ratio"]) for r in scans}
    assert {(8, 2), (8, 16), (10, 2), (10, 16)} <= ext
    assert all(r["all_exact"] for r in pr)
    g16 = next(r for r in pr if r["name"].endswith("gate2_16.json"))
    assert g16["fixed"] == {"0": "1517/20"} and g16["case"]["J"] == 192
    assert all(r["n_tail_blocks_used"] == r["n_tail_blocks"] > 0 for r in pr)
    z = res("probe2_replay.json")["gate2_zero_extension"]
    assert z["all_exact"] and z["J"] == 600


def test_bracket_anatomy():
    b = res("probe2_replay.json")["brackets"]
    picks = [p for p in b["picks"] if p["kind"] == "ray"]
    assert len(picks) == 4
    assert all(p["inside_witness_exact"] and p["outside_deficit_positive"] for p in picks)
    rays = b["all_rays_screen"]
    assert len(rays) == 24 and all(r["screen_crossing_in_bracket"] for r in rays)
    assert all(0.979 < r["inside"] / r["screen_crossing"] < 0.981 for r in rays)
    assert all(r["moment_outside"] / r["inside"] > 80 for r in rays)


def test_certificate_mutations_rejected():
    m = res("probe2_replay.json")["mutations"]
    assert m["base_all_exact"] and len(m["mutations"]) >= 3
    assert all(x["rejected"] for x in m["mutations"])


def test_spin_extension_and_refutation():
    ext = res("probe1_spin_extension.json")["support"]["extension"]
    j700 = next(r for r in ext if r["J_max"] == 700)
    assert all(not v["outside_endpoint_still_excluded"] for v in j700["rays"].values())
    j1200 = next(r for r in ext if r["J_max"] == 1200)
    assert all(v["t_star_over_16c_outside"] > 1.4 for v in j1200["rays"].values())
    ref = res("probe1_notail.json")["refute_outside"]["ray00_J1200"]
    assert ref["audit_check"] and ref["case"]["J"] == 1200
    jt = res("probe1_spin_extension.json")["jtable"]
    assert any(not r["within_J600"] for r in jt["rows"] if r["x"] == 4000.0)


def test_tail_usage_and_surrogate_free_witnesses():
    tu = res("probe1_notail.json")["tail_usage"]
    assert all(v["tail_blocks_used"] == v["tail_blocks"] for v in tu.values())
    assert min(v["tail_share_B2_max"] for v in tu.values()) > 0.7
    nt = res("probe1_notail.json")["notail"]
    assert nt["r10_8x_g0_10"]["audit_check"] and nt["r10_8x_g0_10"]["n_tail_blocks"] == 0
    extremes = [k for k in nt if k.startswith("scan_") and (k.endswith("_2") or k.endswith("_16"))]
    assert len(extremes) == 8 and all(nt[k]["audit_check"] for k in extremes)
    assert len(nt) == 13 and all(v["audit_check"] and v["n_tail_blocks"] == 0 for v in nt.values())
    g0 = res("probe1_notail.json")["g0range"]["scan_8_2.5e-05_2"]["rows"]
    for key in ("bessel_tail", "no_tail"):
        assert [r["g0"] for r in g0[key]] == ["-2", "-1", "0", "2", "5", "10"]
        assert all(r["exact_witness"] for r in g0[key])


def test_matching_independent():
    m = res("probe6_matching.json")
    v, e = m["d0_control"]["values"], m["d0_control"]["expected"]
    assert all(abs(a - b) < 1e-9 for a, b in zip(v, e))
    assert m["d6_max_abs_diff_vs_16c"] < 1e-6
    assert m["formulas"]["powers_agree"] and m["formulas"]["n8_supertrace"] == 0
    assert all(r["rel"] < 1e-12 for r in m["circle_forms"])


def test_attack1_outside_points_and_degeneracy():
    d = res("probe4_attack1.json")
    a = d["brackets"]
    assert a["f0"] == 0 and len(a["rays"]) == 6
    out = [r for r in a["rays"] if r["outside_certified"]]
    assert len(out) >= 4
    for r in out:
        assert r["outside_check"]["certified_outside"] and r["outside_check"]["b_dot_y"] < 0
        assert Fraction(r["inside_numeric"]) < Fraction(r["outside"])
    # interior certificates fail for a structural reason: near-null directions on the interior support
    for p in d["diagnose"]["points"]:
        assert p["max_margin_tau"] < 0 and not p["exact_inside_attempt"]["certified_inside"]
        assert abs(p["smallest_eigs"][0]) / p["largest_eig"] < 1e-14
    assert all(v["max_margin"]["tau"] < 0 for v in d["tree"].values())
    assert d["build"]["builder_sha256"].startswith("71261fff")


def test_type_ii_tree_point_box():
    import mpmath as mp
    t = res("probe4_tree.json")
    exact = [mp.mpf(2) * mp.zeta(3), mp.zeta(5), 2 * mp.zeta(3) ** 2, mp.zeta(7) / 2]
    centre = [Fraction(c) for c in t["rational_centre"]]
    half = Fraction(t["half_width"])
    assert half == Fraction(1, 2 ** 16)
    assert all(abs(mp.mpf(c.numerator) / c.denominator - e) < mp.mpf(2) ** -39 for c, e in zip(centre, exact))
    for key in ("bessel_tail", "no_tail"):
        m = t["models"][key]
        assert m["projection_g0_g2_g3_g4_free"]["all_corners_exact"] and len(m["projection_g0_g2_g3_g4_free"]["corners"]) == 8
        assert m["full_point_g0_g2_g3_g4"]["all_corners_exact"] and len(m["full_point_g0_g2_g3_g4"]["corners"]) == 16
    assert t["heterotic"].startswith("undecided")


def test_lean_status():
    s = res("lean_status.json")
    assert s["exit_code"] == 0 and s["warnings"] == 0 and s["errors"] == 0
    assert s["sorry"] == 0 and s["native_decide"] == 0
    assert set(s["axioms"]) <= {"propext", "Classical.choice", "Quot.sound"}
    assert "4.36.0" in s["version"]
    assert len(s["mutations"]) >= 3 and all(m["rejected"] for m in s["mutations"])
    src = (D / "lean" / "X16CAudit.lean").read_text()
    assert src.startswith("import Init\n") and not re.search(r"\bsorry\b|native_decide", src)


# ----------------------------------------------------------------------------- live replays

@pytest.fixture(scope="module")
def checker():
    import x16c_exact as X
    return X


def test_live_surrogate_free_witness(checker):
    X = checker
    rec = json.loads((D / "witnesses" / "notail_scan_8_2.5e-05_2.json").read_text())
    model = X.make_model(rec["case"], tail=False)
    out = X.check_primal(model, rec)
    assert out["all_exact"] and out["n_tail_blocks"] == 0
    bad = copy.deepcopy(rec)
    bad["weights"][-1] = str(Fraction(bad["weights"][-1]) + Fraction(1, 10 ** 12))
    assert not X.check_primal(model, bad)["equations_exact"]


def test_live_16c_witness_and_mutation(checker):
    X = checker
    rec = X.load16c("certificates/scan_10_0.0008_16.json")
    model = X.make_model(rec["case"])
    assert X.check_primal(model, rec)["all_exact"]
    bad = copy.deepcopy(rec)
    k = len(bad["ids"][0])
    bad["weights"][k] = str(-Fraction(1, 10 ** 9))  # first block diagonal made negative
    out = X.check_primal(model, bad)
    assert not out["all_exact"] and not out["block_lower_ok"]
