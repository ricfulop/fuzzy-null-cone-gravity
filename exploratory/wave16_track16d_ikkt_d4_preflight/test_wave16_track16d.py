"""Tests for Wave 16 Track 16D (run: pytest -p no:cacheprovider -W error -v test_wave16_track16d.py).

Hygiene (strict JSON, banned token, decisions.tsv, figure fonts/dpi, no mathtext, report structure),
headline numbers (P1-P4, survey, forecast), live recomputation of the cheap pieces, Lean build with
axiom check and live mutations, and Python mutation tests.
"""
from __future__ import annotations

import json
import os
import re
import struct
import subprocess
import sys
from fractions import Fraction

import pytest

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)
RES = os.path.join(HERE, "results")
LEAN = "/Users/ricfulop/.elan/toolchains/leanprover--lean4---v4.36.0/bin/lean"
EXACT = 0.43699099497108457
BANNED = chr(111) + chr(114) + chr(120)
TEXT_EXT = (".py", ".md", ".tsv", ".json", ".lean", ".log", ".flag", ".txt")


@pytest.fixture(scope="session", autouse=True)
def _cleanup_bytecode():
    yield
    for root, dirs, files in os.walk(HERE, topdown=False):
        for f in files:
            if f.endswith(".pyc"):
                os.remove(os.path.join(root, f))
        for d in dirs:
            if d == "__pycache__":
                p = os.path.join(root, d)
                if not os.listdir(p):
                    os.rmdir(p)


def load(name):
    def bad(c):
        raise ValueError(f"non-finite constant {c} in {name}")
    with open(os.path.join(RES, name)) as fh:
        return json.load(fh, parse_constant=bad)


def all_files():
    for root, dirs, files in os.walk(HERE):
        dirs[:] = [d for d in dirs if d != "__pycache__"]
        for f in files:
            yield os.path.join(root, f)


# ----------------------------------------------------------------------------------------- hygiene
def test_json_strict_and_complete():
    names = sorted(f for f in os.listdir(RES) if f.endswith(".json"))
    for need in ("p1_sign.json", "p2_anchor.json", "p3_bootstrap.json", "p4_bracket.json", "mc_su2.json",
                 "mc_su3.json", "mc_su4.json", "pikkt_n2.json", "scaling_forecast.json"):
        assert need in names
    for n in names:
        load(n)


def test_banned_token_absent():
    for p in all_files():
        assert BANNED not in os.path.relpath(p, HERE).lower()
        if p.endswith(TEXT_EXT):
            with open(p, encoding="utf-8") as fh:
                assert BANNED not in fh.read().lower(), p
        elif p.endswith((".png", ".pdf")):
            with open(p, "rb") as fh:
                assert BANNED.encode() not in fh.read().lower(), p


def test_decisions_tsv_no_duplicates():
    with open(os.path.join(HERE, "decisions.tsv"), encoding="utf-8") as fh:
        rows = [ln.rstrip("\n") for ln in fh if ln.strip()]
    assert rows[0].split("\t") == ["id", "topic", "decision", "rationale"]
    assert len(rows) == len(set(rows))
    ids = [r.split("\t")[0] for r in rows[1:]]
    assert len(ids) == len(set(ids)) and len(ids) >= 20
    assert all(len(r.split("\t")) == 4 for r in rows)


def png_dpi(path):
    with open(path, "rb") as fh:
        data = fh.read()
    assert data[:8] == b"\x89PNG\r\n\x1a\n"
    i = 8
    while i < len(data):
        n = struct.unpack(">I", data[i:i + 4])[0]
        typ = data[i + 4:i + 8]
        if typ == b"pHYs":
            x, y, unit = struct.unpack(">IIB", data[i + 8:i + 17])
            assert unit == 1
            return round(x * 0.0254), round(y * 0.0254)
        i += 12 + n
    raise AssertionError("no pHYs chunk")


def test_figures_arial_only_and_300dpi():
    figs = sorted(f[:-4] for f in os.listdir(os.path.join(HERE, "figures")) if f.endswith(".pdf"))
    assert figs == ["fig1_p1_sign", "fig2_p3_bracket", "fig3_p4_scaling"]
    for f in figs:
        out = subprocess.run(["/opt/homebrew/bin/pdffonts", os.path.join(HERE, "figures", f + ".pdf")],
                             capture_output=True, text=True, check=True).stdout.splitlines()[2:]
        fonts = {ln.split()[0].split("+")[-1] for ln in out if ln.strip()}
        assert fonts and fonts <= {"ArialMT", "Arial-BoldMT"}, fonts
        assert png_dpi(os.path.join(HERE, "figures", f + ".png")) == (300, 300)
    with open(os.path.join(HERE, "make_figures.py"), encoding="utf-8") as fh:
        assert "$" not in fh.read()


def test_report_structure():
    with open(os.path.join(HERE, "report.md"), encoding="utf-8") as fh:
        rep = fh.read()
    for lab in ("CRITICAL", "MAJOR", "MINOR", "VERIFIED_PASS", "OPEN"):
        assert lab in rep
    heads = re.findall(r"^## (.+)$", rep, flags=re.M)
    assert heads[-1].strip() == "Honest Open Limits"
    assert "Certified versus numerical" in rep
    assert rep.splitlines()[2].startswith("**Verdict: HOLD (method).**")
    for task in ("P1 sign", "| P2 |", "| P3 |", "P4 SU(3)", "Scaling forecast", "Localization survey", "Bridge note"):
        assert task in rep


def test_bridge_note():
    with open(os.path.join(HERE, "bridge_note.md"), encoding="utf-8") as fh:
        txt = fh.read()
    assert "once mass-deformed, pure SYM matrix models cannot be recovered" in txt
    assert len(txt.split()) <= 700
    assert "diamond projector" in txt and "regulator" in txt


def test_git_base_and_scope():
    r = subprocess.run(["git", "-C", HERE, "rev-parse", "--show-toplevel"], capture_output=True, text=True)
    if r.returncode != 0:
        # running from the byte-identical mirror outside the repository
        assert "scratch-db17dab4" in HERE
        return
    anc = subprocess.run(["git", "-C", HERE, "merge-base", "--is-ancestor", "c3c4dca", "HEAD"],
                         capture_output=True, text=True)
    assert anc.returncode == 1
    base = subprocess.run(["git", "-C", HERE, "merge-base", "--is-ancestor",
                           "35f67a9beda43ede9f3e26620517ffbb4a975e1b", "HEAD"], capture_output=True)
    assert base.returncode == 0
    st = subprocess.run(["git", "-C", r.stdout.strip(), "status", "--porcelain", "--untracked-files=all"],
                        capture_output=True, text=True, check=True).stdout.splitlines()
    for ln in st:
        assert ln[3:].startswith("exploratory/wave16_track16d_ikkt_d4_preflight/"), ln


# ------------------------------------------------------------------------------------- headline numbers
def test_p1_headline():
    d = load("p1_sign.json")
    assert d["pass"] is True
    assert [g["N"] for g in d["groups"]] == [2, 3, 4]
    for g in d["groups"]:
        assert g["n_configs"] >= 1000 and g["phase_spread_rad"] < 1e-9
        assert g["zero_crossings"] == 0 and g["n_negative_real_part"] == 0
        assert g["min_log_pf_over_floor"] > 0 and g["max_abs_log_pf2_over_det"] < 1e-9
    assert all(c["control_sign_changes_detected"] for c in d["controls"])
    assert all(w["match"] and w["pf_exact_imag"] == 0 for w in d["exact_su2"])


def test_p1_live_exact_witnesses_and_phase():
    import numpy as np
    import p1_sign
    w = p1_sign.exact_su2_certificate()
    assert [x["pf_exact_real"] for x in w] == [x["pf_exact_real"] for x in load("p1_sign.json")["exact_su2"]]
    g = p1_sign.run_group(3, 60, 1.0, np.random.default_rng(7))
    assert g["phase_spread_rad"] < 1e-9 and g["n_negative_real_part"] == 0


def test_p2_headline_and_live():
    d = load("p2_anchor.json")
    assert d["criterion"]["pass"] and d["abs_diff"] <= 1e-8
    assert abs(d["TrX1sq_over_N_hi"] - EXACT) < 1e-15
    import su2_reduction
    v = su2_reduction.nested_quadrature(1.0, 64, 64)["e1"] / 8.0
    assert abs(v - d["TrX1sq_over_N_lo"]) < 1e-14
    rows = d["limit_checks"]["rows"]
    assert abs(rows[0]["two_omega2_TrX1sq_res2"] - 1.0) < 1e-3
    assert abs(rows[-1]["two_omega2_TrX1sq_res2"] - 3.0) < 1e-3


def fr(s):
    n, dd = s.split("/")
    return Fraction(int(n), int(dd))


def test_p3_headline_certified():
    d = load("p3_bootstrap.json")
    h = d["headline"]
    assert h["L"] == 8 and h["n_extra"] == 1 and h["certified_valid"]
    lo, hi = fr(h["certified"]["min"]["bound_exact"]), fr(h["certified"]["max"]["bound_exact"])
    q = Fraction(EXACT)
    assert lo <= q - Fraction(1, 10 ** 8) and q + Fraction(1, 10 ** 8) <= hi
    assert (hi - lo) / q <= Fraction(1, 100)
    assert h["total_cpu_seconds"] <= 3600.0
    c = d["criterion"]
    assert c["pass_declared_convention"] is True and c["pass_strict_reading"] is False
    assert 0.0031 < c["headline_rel_width"] < 0.0032 and 0.027 < c["strict_rel_width"] < 0.028
    for r in d["omega_sensitivity"]:
        assert r["certified_valid"] and r["cert_contains_exact"]


def test_p3_live_certificate():
    from certify import certify_bound
    from su2_bootstrap import SU2Bootstrap
    bs = SU2Bootstrap(Fraction(1), L=8, n_extra=1)
    h = load("p3_bootstrap.json")["headline"]
    for sense in ("min", "max"):
        r = certify_bound(bs.lp, bs.target(), sense, eps=1e-9)
        assert r["equalities_exact"] and r["all_blocks_pd"]
        assert abs(r["bound_float"] - h["certified"][sense]["bound_float"]) < 1e-9


def test_p4_hold_measured():
    mc = load("mc_su3.json")["observables"]["TrX1sq_over_N"]
    assert mc["ess"] >= 1e5 and mc["split_rhat"] < 1.01 and mc["tau_int"] < 2
    b = load("p4_bracket.json")["best_certified_su3"]
    assert b["contains_mc"] and b["rel_width_vs_mc"] > 0.05          # HOLD: the 5% criterion is not met
    assert 2.4 < b["rel_width_vs_mc"] < 2.5
    rows = load("p4_bracket.json")["rows"]
    assert all(r["certified"]["min"]["valid"] and r["certified"]["max"]["valid"]
               for r in rows if r.get("certified_valid"))


def test_mc_su2_validates_against_p2():
    for key, tol in (("TrX1sq_over_N", 3.0), ("TrXsq_sym_over_N", 3.0)):
        o = load("mc_su2.json")["observables"][key]
        assert abs(o["mean"] - EXACT) < tol * o["std_error"]


def test_survey_and_forecast():
    pk = load("pikkt_n2.json")
    assert pk["all_within_1pct"] is True
    t = {x["id"]: x for x in pk["tests"]}
    assert t["T3"]["exact_match_total"] and t["T3"]["exact_match_trivial"]
    assert t["T2"]["rel_dev_SU2"] < 1e-4
    sc = load("scaling_forecast.json")
    assert [r["N"] for r in sc["forecast"]] == [8, 16, 32, 64]
    assert sc["gpu_job_spec"].startswith("withheld")


# ---------------------------------------------------------------------------------------- mutations
def test_mutation_wrong_pfaffian_breaks_containment(monkeypatch):
    """Doubling Omega^2 inside the Pfaffian polynomial (a wrong fermion determinant) must move the
    bracket off the exact value: the SDP is sensitive to the fermion-insertion data."""
    import su2_bootstrap as sb
    orig = sb.pf_poly
    monkeypatch.setattr(sb, "pf_poly", lambda om2: orig(2 * om2))
    r = sb.SU2Bootstrap(Fraction(1), L=8, n_extra=1).bracket()
    assert not (r["lower"] <= EXACT <= r["upper"])


def test_mutation_closed_form_coefficient():
    """The exact witnesses reject a wrong e3 coefficient in Pf = 4 (s+4)^2 + 4 det."""
    for w in load("p1_sign.json")["exact_su2"]:
        y = w["y"]
        g = [[sum(y[i][a] * y[i][b] for i in range(4)) for b in range(3)] for a in range(3)]
        det = (g[0][0] * (g[1][1] * g[2][2] - g[1][2] * g[2][1]) - g[0][1] * (g[1][0] * g[2][2] - g[1][2] * g[2][0])
               + g[0][2] * (g[1][0] * g[2][1] - g[1][1] * g[2][0]))
        s = sum(v * v for row in y for v in row)
        assert 4 * (s + 4) ** 2 + 4 * det == w["pf_exact_real"]
        if det != 0:
            assert 4 * (s + 4) ** 2 + 3 * det != w["pf_exact_real"]


# --------------------------------------------------------------------------------------------- Lean
def lean_env():
    env = dict(os.environ)
    env["ELAN_OFFLINE"] = "1"
    return env


def test_lean_file_is_generated_from_results():
    import gen_lean
    text, _ = gen_lean.render()
    with open(gen_lean.LEAN_PATH, encoding="utf-8") as fh:
        assert fh.read() == text


def test_lean_builds_clean_with_allowed_axioms():
    path = os.path.join(HERE, "lean", "D4Preflight.lean")
    with open(path, encoding="utf-8") as fh:
        src = fh.read()
    code = re.sub(r"/-.*?-/", "", src, flags=re.S)            # drop block and doc comments
    code = re.sub(r"--[^\n]*", "", code)                       # drop line comments
    assert "sorry" not in code and "native_decide" not in code and "admit" not in code
    assert not re.search(r"^\s*import\b", code, flags=re.M)    # pure Init
    assert not re.search(r"^\s*(axiom|opaque)\b", code, flags=re.M)
    r = subprocess.run([LEAN, path], capture_output=True, text=True, env=lean_env())
    assert r.returncode == 0, r.stdout + r.stderr
    out = r.stdout + r.stderr
    assert "warning" not in out and "error" not in out
    lines = [ln for ln in out.splitlines() if ln.strip()]
    n_thm = len(re.findall(r"^theorem ", src, flags=re.M))
    assert n_thm == 13 and len(lines) == n_thm
    allowed = {"propext", "Classical.choice", "Quot.sound"}
    for ln in lines:
        if "does not depend on any axioms" in ln:
            continue
        m = re.search(r"depends on axioms: \[(.*)\]", ln)
        assert m, ln
        assert {a.strip() for a in m.group(1).split(",")} <= allowed


def test_lean_mutations_are_live():
    import gen_lean
    muts = gen_lean.mutations()
    assert len(muts) >= 3
    for name, text in muts:
        r = subprocess.run([LEAN, "--stdin"], input=text, capture_output=True, text=True, env=lean_env())
        assert r.returncode != 0 and "error" in r.stdout, name
