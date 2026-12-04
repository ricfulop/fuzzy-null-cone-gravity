"""Audit X15B test suite. Run from this folder:

    PYTHONDONTWRITEBYTECODE=1 pytest -p no:cacheprovider -W error test_wave15_audit_x15b.py

Every test runs live (no skips). The Lean tests compile the audit's own certificate and four mutants
with the offline Lean 4.36.0 toolchain.
"""

from __future__ import annotations

import json
import re
import subprocess
from fractions import Fraction as F
from math import ceil
from pathlib import Path

import numpy as np
import pytest
import sympy as sp

import exact as ex
import ircore as ic
import lean_cert as lc
import pipeline as pl
import probe1_cut as p1
import probe6_perturb as p6

HERE = Path(__file__).resolve().parent
BANNED = (chr(111) + chr(114) + chr(120)).encode()
LEAN_AXIOMS = "[propext, Classical.choice, Quot.sound]"


@pytest.fixture(scope="session", autouse=True)
def remove_stray_bytecode():
    yield
    for p in HERE.rglob("*.pyc"):
        p.unlink()
    for d in sorted(HERE.rglob("__pycache__"), reverse=True):
        if d.is_dir() and not any(d.iterdir()):
            d.rmdir()


def _strict(text):
    def bad(token):
        raise ValueError(f"non-finite JSON token {token}")
    return json.loads(text, parse_constant=bad)


# ----------------------------------------------------------------------------- hygiene

def test_banned_token_absent_everywhere():
    hits = [str(p.relative_to(HERE)) for p in HERE.rglob("*") if p.is_file() and BANNED in p.read_bytes().lower()]
    assert hits == []


def test_all_json_strict():
    files = list(HERE.rglob("*.json"))
    assert len(files) >= 15
    for p in files:
        _strict(p.read_text())


def test_decisions_tsv_unique_rows():
    rows = (HERE / "decisions.tsv").read_text().strip().splitlines()
    assert len(rows) >= 10
    assert len(rows) == len(set(rows))
    assert all(len(r.split("\t")) == len(rows[0].split("\t")) for r in rows)


def test_report_sections():
    text = (HERE / "report.md").read_text()
    for needle in ("Honest Open Limits", "VALIDATED_IR_MATCHED_WITNESS", "| Probe", "General full-EFT no-go: no"):
        assert needle in text


def test_figures_arial_only():
    pdfs = sorted((HERE / "figures").glob("*.pdf"))
    assert pdfs
    for p in pdfs:
        out = subprocess.run(["/opt/homebrew/bin/pdffonts", str(p)], capture_output=True, text=True, check=True).stdout
        names = {line.split()[0].split("+")[-1] for line in out.splitlines()[2:] if line.strip()}
        assert names and names <= {"ArialMT", "Arial-BoldMT"}, names


# ----------------------------------------------------------------------------- probe 1

def test_born_eigenvalues_exact():
    res = p1.born_checks(jmax=24)
    assert res["equal_exact_J_le_40"] and res["opposite_exact_n_le_40"]
    assert res["jacobi08_normalisation"] and res["legendre_normalisation"]
    assert ic.born_equal(2) == -3 and ic.born_opposite(0) == F(-363, 140)


def test_cut_discontinuity_on_both_rims():
    res = p1.disc_checks(n=6)
    assert res["max_rel_err_s_rim"] < 1e-10 and res["max_rel_err_u_rim"] < 1e-10


def test_g0_running_direction_is_H7_s():
    s, t = sp.symbols("s t")
    h7 = sum(sp.Rational(1, k) for k in range(1, 8))
    tot = 0
    for x, other, equal in ((s, t, True), (t, s, False), (-s - t, s, False)):
        z = 1 + 2 * other / x
        for k, c in enumerate(ic.wave_coefficients("g0", equal)):
            if c:
                h = ic.born_equal(k) if equal else ic.born_opposite(k)
                poly = sp.legendre(k, z) if equal else sp.jacobi(k, 0, 8, z)
                tot += x * sp.Rational(c.numerator, c.denominator) * sp.Rational(h.numerator, h.denominator) * poly
    assert sp.simplify(tot - h7 * s) == 0


def test_scheme_consistency_recorded():
    rec = _strict((HERE / "results" / "probe1.json").read_text())["scheme"]
    assert max(v["rel"] for v in rec["equal"].values()) < 1e-5
    assert max(v["rel_abs"] for v in rec["opposite"].values()) < 1e-5
    assert all(v["sign"] == 1 for v in rec["opposite"].values())


# ----------------------------------------------------------------------------- probe 2

def test_own_witness_exact_on_fresh_rebuild():
    w = _strict((HERE / "witnesses" / "own_R8_x8_q4.json").read_text())
    B = ic.build(r=8, q0=4e-4, E=0.01, factor=8)
    R = B["rays"]
    weights = [F(float.fromhex(h)) for h in w["weights_hex"]]
    for k, v in w["rational_corrections"].items():
        weights[int(k)] += F(v)
    chk = ex.check_witness(R.nn, R.psd, R.cn, R.cp, B["source"], B["cols"]["cut_matched"], weights,
                           wave=pl.WAVE_EQ, wave_limit=0.25)
    assert chk["all_exact"] and chk["equalities_exact"]
    assert chk["wave_norm"] < 0.25


def test_15b_witness_records():
    rec = _strict((HERE / "results" / "probe2.json").read_text())
    for r in rec["15b_on_15b_assembled"]:
        assert r["sha256_matches_witness"] and r["check"]["all_exact"]
    for r in rec["rebuild_vs_15b_assembled"]:
        worst = max(v for fam in ("scalar_rays", "block_equal", "block_opposite") for v in r[fam].values())
        assert worst < 1e-12


# ----------------------------------------------------------------------------- probes 3 and 5

def test_gate2_rule_deficit_live_1x():
    B = ic.build(r=8, q0=1e-4, E=0.01, factor=1)
    _, far = pl.farkas(B, "cut_matched")
    assert far["exact_deficit_positive"] and far["robust_positive"]
    assert abs(far["exact_deficit"] - 0.044387) < 2e-5


def test_spin_completion_lifts_uncut_obstruction_1x():
    B124 = ic.build(r=8, q0=1e-4, E=0.01, factor=1, spins=ic.complete_spins(124))
    _, rec = pl.verdict(B124, "cut_matched", do_phase=False)
    assert rec["verdict"] == "INFEASIBLE_EXACT_FARKAS"
    B150 = ic.build(r=8, q0=1e-4, E=0.01, factor=1, spins=ic.complete_spins(150))
    _, rec = pl.verdict(B150, "cut_matched", do_phase=False)
    assert rec["verdict"] == "FEASIBLE_EXACT_WITNESS"


def test_j192_penalty_reproduced():
    rec = _strict((HERE / "results" / "probe5_j192.json").read_text())
    a = rec["r8q1x16Cutmatched"]
    assert a["worst_ray"][:2] == ["opp", 192]
    assert abs(a["penalty"] - 0.06238) < 1e-5 and abs(a["penalty_mpmath"] - a["penalty"]) < 1e-12
    assert abs(rec["r8q1x16None"]["penalty"] - 0.06069) < 1e-5


def test_lean_data_matches_fresh_rebuild():
    d, Y, Bv, C, rays = lc.load()
    B = ic.build(r=8, q0=d["q0"], E=d["E"], factor=d["refinement"], spins=ic.complete_spins(d["jmax"]),
                 cut=d["b_D"])
    rr, caps, _, _, b, Cm = pl.restricted_system(B, d["mode"])
    assert len(rr) == len(rays)
    assert [list(map(int, np.rint(row * d["S_ROW"]))) for row in rr] == [a for a, _ in rays]
    assert [int(ceil(c * d["S_CAP"])) for c in caps] == [c for _, c in rays]
    assert [int(round(v * d["S_ROW"])) for v in b] == Bv
    K = d["K"]
    for j in range(Cm.shape[1]):
        col = [int(ex.to_frac(Cm[i, j]) * (1 << K)) for i in range(Cm.shape[0])]
        assert col == C[j] and sum(y * c for y, c in zip(Y, col)) == 0
    e, Sc = d["ball_units"], d["S_CAP"]
    ay = sum(abs(v) for v in Y)
    assert Sc * (sum(y * v for y, v in zip(Y, Bv)) + e * ay) < lc.budget(Y, e, rays)
    # ball covers 1e-9 absolute plus rounding at the row scale
    assert e >= 1e-9 * d["S_ROW"] + 0.5


# ----------------------------------------------------------------------------- Lean

def _compile(path):
    code, out = lc.compile_file(path)
    return code, out


def test_lean_file_in_sync_with_data():
    d, Y, Bv, C, rays = lc.load()
    text, _ = lc.render(d, Y, Bv, C, rays, d["ball_units"], d["S_CAP"])
    assert text == (HERE / "lean" / "AuditX15B.lean").read_text()
    for bad in ("sorry", "native_decide", "admit"):
        assert bad not in text
    assert text.startswith("import Init\n") and text.count("import ") == 1


def test_lean_certificate_compiles_clean():
    code, out = _compile(HERE / "lean" / "AuditX15B.lean")
    assert code == 0, out[-2000:]
    assert "warning" not in out.lower() and "error" not in out.lower()
    lines = [ln for ln in out.splitlines() if "depends on axioms" in ln]
    assert len(lines) == 2 and all(ln.endswith(LEAN_AXIOMS) for ln in lines)


@pytest.mark.parametrize("kind,theorem", [("rhs_flip", "certificate_inequality"),
                                          ("ball_large", "certificate_inequality"),
                                          ("y_perturbed", "contacts_annihilated"),
                                          ("cap_claim", "partW_budget")])
def test_lean_mutants_rejected(kind, theorem, tmp_path):
    d, Y, Bv, C, rays = lc.load()
    path = tmp_path / f"Mutant_{kind}.lean"
    path.write_text(lc.render_mutant(kind, d, Y, Bv, C, rays, d["ball_units"], d["S_CAP"]))
    code, out = _compile(path)
    assert code != 0
    assert "decide" in out and "is false" in out
    # the failing declaration is the intended one
    lines = path.read_text().splitlines()
    err_line = int(re.search(r":(\d+):\d+: error", out).group(1))
    decl = next(ln for ln in reversed(lines[:err_line]) if ln.startswith("theorem "))
    assert decl.split()[1] == theorem


# ----------------------------------------------------------------------------- probes 6 and 7

def test_partial_wave_normalisation_by_quadrature():
    assert p6.normalisation()["max_rel_err_quadrature_vs_rows"] < 1e-8


def test_witness_norms_below_unitarity():
    rec = _strict((HERE / "results" / "probe6.json").read_text())
    for w in rec["witnesses"]:
        assert w["max_abs_equal"] < 0.5 and w["max_abs_opposite"] < 0.5
    het = [p for p in rec["membership"]["points"] if abs(p["g0"] - 3.4041138063191885) < 1e-12]
    assert het and het[0]["verdict"] == "FEASIBLE_EXACT_WITNESS" and het[0]["wave_ok_exact"]


def test_gauge_line_normalisation():
    ap, gs, v = sp.symbols("alpha_p g_s v", positive=True)
    k10 = (2 * sp.pi) ** 7 * ap ** 4 * gs ** 2 / 2
    g10 = 4 * k10 / ap
    V6 = (2 * sp.pi * sp.sqrt(ap)) ** 6 * v
    inv_alpha = sp.simplify(4 * sp.pi * V6 / g10)
    assert sp.simplify(inv_alpha - v / gs ** 2) == 0
    GN = (k10 / V6) / (8 * sp.pi)
    assert sp.simplify(GN / (ap / inv_alpha)) == sp.Rational(1, 8)
    rec = _strict((HERE / "results" / "probe7.json").read_text())
    assert abs(rec["window_15c_linear"]["v_max"] - 14.78858) < 1e-4 and rec["ratio_15b_over_derived"] == "4"
