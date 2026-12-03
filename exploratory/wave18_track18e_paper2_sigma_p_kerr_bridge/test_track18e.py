"""Tests for Wave 18 Track 18E (Paper II Sigma_P -> Kerr wall bridge).

Run from this folder:
    PYTHONDONTWRITEBYTECODE=1 python3 -m pytest -p no:cacheprovider -W error -v test_track18e.py

Groups: hygiene, Paper II reproduction (live), dissipative density (live), Kerr port and gain
screen, Lean (live compile and one live mutation), handoff consistency (every serialized
headline field), and mutation tests (each planted error must be caught).
"""

from __future__ import annotations

import copy
import csv
import hashlib
import json
import os
import re
import subprocess
import sys
from fractions import Fraction

import mpmath as mp
import numpy as np
import pytest

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)
sys.dont_write_bytecode = True

import go_nogo  # noqa: E402
import lean_check  # noqa: E402
import model  # noqa: E402
import paper2_reproduce  # noqa: E402
import sigma_impls as si  # noqa: E402
import wigner_exact as wx  # noqa: E402

TOKEN = (chr(111) + chr(114) + chr(120)).encode()
BASE = "35f67a9beda43ede9f3e26620517ffbb4a975e1b"
QUARANTINED = ("c3c4dca", "a0a5f68", "417c8be")
FROZEN_PAPER_DIRS = ("paper1", "paper2", "paper3_su3_kms", "paper4_4d_graviton_bootstrap")
FIGURES = ("fig1_reproduction", "fig2_dissipative_density", "fig3_convergence", "fig4_go_nogo", "fig5_gain_screen")
ALLOWED_FONTS = {"ArialMT", "Arial-BoldMT"}


# ------------------------------------------------------------------ fixtures -------
@pytest.fixture(scope="session", autouse=True)
def _remove_bytecode_at_teardown():
    yield
    for root, dirs, files in os.walk(HERE, topdown=False):
        for f in files:
            if f.endswith(".pyc"):
                os.remove(os.path.join(root, f))
        for d in dirs:
            if d == "__pycache__":
                path = os.path.join(root, d)
                for f in os.listdir(path):
                    os.remove(os.path.join(path, f))
                os.rmdir(path)


def _text(path: str) -> str:
    with open(path, encoding="utf-8") as fh:
        return fh.read()


def _bytes(path: str) -> bytes:
    with open(path, "rb") as fh:
        return fh.read()


def _load(rel: str) -> dict:
    with open(os.path.join(HERE, rel)) as fh:
        return json.load(fh)


@pytest.fixture(scope="module")
def paper_C():
    return model.build_C(32, 26, "0.08", "paper")


@pytest.fixture(scope="module")
def paper_A():
    return model.build_A(32, 26.0, 0.08, "paper")


def _all_files():
    for root, dirs, files in os.walk(HERE):
        dirs[:] = [d for d in dirs if d != "__pycache__"]
        for f in files:
            if f.endswith(".pyc"):
                continue
            yield os.path.join(root, f)


# ------------------------------------------------------------------ hygiene --------
def test_no_banned_token_in_any_file_or_name():
    hits = []
    for root, dirs, files in os.walk(HERE):
        for name in dirs + files:
            if TOKEN in name.lower().encode():
                hits.append(os.path.join(root, name))
    for p in _all_files():
        with open(p, "rb") as fh:
            if TOKEN in fh.read().lower():
                hits.append(p)
    assert hits == []


def _reject_constant(c):
    raise ValueError("non-finite JSON constant " + c)


def test_every_json_is_strict_rfc8259():
    paths = [p for p in _all_files() if p.endswith(".json")]
    assert len(paths) >= 13
    for p in paths:
        with open(p) as fh:
            json.load(fh, parse_constant=_reject_constant)


def test_own_json_reserializes_with_allow_nan_false():
    for rel in ("wave19_handoff.json", "data/paper2_reproduction.json", "data/dissipative_density.json",
                "data/kerr_port.json", "data/lean_status.json", "data/go_nogo.json"):
        json.dumps(_load(rel), allow_nan=False)


def test_decisions_tsv_no_duplicates_and_g_before_T3():
    with open(os.path.join(HERE, "decisions.tsv"), newline="") as fh:
        rows = [r for r in csv.reader(fh, delimiter="\t") if r]
    assert rows[0] == ["id", "task", "decision", "rationale_and_alternatives"]
    body = rows[1:]
    assert len(body) == len({tuple(r) for r in body})
    ids = [r[0] for r in body]
    assert len(ids) == len(set(ids))
    assert all(len(r) == 4 for r in body)
    # Task 2: the g decision is recorded before any T3 decision
    g_row = next(i for i, r in enumerate(body) if r[1] == "T2")
    first_t3 = next(i for i, r in enumerate(body) if r[1] == "T3")
    assert g_row < first_t3 and "FREE" in body[g_row][2]


def _png_dpi(path: str) -> tuple:
    with open(path, "rb") as fh:
        data = fh.read()
    i = data.index(b"pHYs")
    x = int.from_bytes(data[i + 4:i + 8], "big")
    y = int.from_bytes(data[i + 8:i + 12], "big")
    unit = data[i + 12]
    assert unit == 1
    return round(x * 0.0254), round(y * 0.0254)


@pytest.mark.parametrize("name", FIGURES)
def test_figure_png_300dpi_pdf_arial_only(name):
    png = os.path.join(HERE, "figures", name + ".png")
    pdf = os.path.join(HERE, "figures", name + ".pdf")
    assert os.path.isfile(png) and os.path.isfile(pdf)
    assert _png_dpi(png) == (300, 300)
    out = subprocess.run(["pdffonts", pdf], capture_output=True, text=True, check=True).stdout.splitlines()[2:]
    fonts = {line.split()[0].split("+", 1)[-1] for line in out if line.strip()}
    assert fonts and fonts <= ALLOWED_FONTS


def test_no_mathtext_dollar_in_figure_script():
    src = _text(os.path.join(HERE, "make_figures.py"))
    assert "$" not in src
    assert "Arial" in src and "pdf.fonttype" in src


def test_report_structure():
    text = _text(os.path.join(HERE, "report.md"))
    for t in ("T1", "T2", "T3", "T4", "T5", "T6"):
        assert re.search(r"\|\s*" + t + r"\b", text), t
    for label in ("CRITICAL", "MAJOR", "MINOR", "VERIFIED_PASS", "OPEN"):
        assert label in text, label
    heads = re.findall(r"^## (.+)$", text, flags=re.M)
    assert any(h.startswith("Certified") for h in heads)
    assert any(h.startswith("Numerical") for h in heads)
    assert heads[-1].strip() == "Honest Open Limits"
    assert "GO_DEGENERATE" in text and "KILL" in text


def _git(*args) -> subprocess.CompletedProcess:
    return subprocess.run(["git", *args], cwd=HERE, capture_output=True)


def test_provenance_paper2_copies_match_base_commit():
    pairs = {"paper2_copy/projection_and_constraint_defects.py": "paper2/verification/projection_and_constraint_defects.py",
             "paper2_copy/fuzzy_scaling_resolution.py": "paper2/verification/fuzzy_scaling_resolution.py"}
    prov = _text(os.path.join(HERE, "provenance.md"))
    for local, src in pairs.items():
        blob = _git("show", BASE + ":" + src)
        assert blob.returncode == 0
        mine = _bytes(os.path.join(HERE, local))
        assert mine == blob.stdout
        assert hashlib.sha256(mine).hexdigest() in prov
    tex = _git("show", BASE + ":paper2/paper2_einstein_gravity.tex").stdout.decode().splitlines(keepends=True)
    excerpt = "".join(tex[62:88]) + "".join(tex[165:192])
    mine = _text(os.path.join(HERE, "paper2_copy", "paper2_tex_excerpt_lines_63-88_166-192.tex"))
    assert mine == excerpt
    assert hashlib.sha256(mine.encode()).hexdigest() in prov


def test_input_copies_match_their_commits():
    table = {"inputs/bh_grid_a0p69_7ae8031.json": "7ae8031:exploratory/wave16_track16e_kerr_wall_response/data/bh_grid_a0p69.json",
             "inputs/principle_results_582dc8e.json": "582dc8e:exploratory/wave17_track17e_wall_principle/principle_results.json",
             "inputs/wave18_handoff_7ad0669.json": "7ad0669:exploratory/wave17_audit_x17e_wall_principle/wave18_handoff.json"}
    for local, spec in table.items():
        assert _bytes(os.path.join(HERE, local)) == _git("show", spec).stdout


def test_frozen_paper_folders_untouched_and_quarantine_absent():
    assert _git("diff", "--quiet", BASE, "--", *FROZEN_PAPER_DIRS).returncode == 0
    assert _git("diff", "--quiet", "--cached", BASE, "--", *FROZEN_PAPER_DIRS).returncode == 0
    for q in QUARANTINED:
        assert _git("merge-base", "--is-ancestor", q, "HEAD").returncode == 1, q


# ------------------------------------------------------------- Task 1: Paper II -----
def light_rep(g: str, budgets=("6", "14", "24")) -> dict:
    """Builder-C-only reproduction of the published rows (exact pole sums and secular roots)."""
    mC = model.build_C(32, 26, g, "paper")
    E_ex, W = mC["E_exact"], mC["V2"]
    E_exact = paper2_reproduce.secular_lowest_root(E_ex[1:], list(W[1:]))
    rows = []
    for Bs in budgets:
        B = float(Bs)
        inP = [i for i in range(1, len(E_ex)) if E_ex[i] <= Fraction(Bs)]
        inQ = [i for i in range(1, len(E_ex)) if E_ex[i] > Fraction(Bs)]
        E_php = paper2_reproduce.secular_lowest_root([E_ex[i] for i in inP], [W[i] for i in inP])
        with mp.workdps(50):
            gap = min(abs(E_ex[i] - 3) for i in inQ)
            rows.append({"B": B, "n_P": len(inP) + 1, "gap_d": float(gap),
                         "sigma_norm": float(abs(si.pole_sum_mp(mC, B, 3.0))),
                         "missed_energy_shift": float(abs(E_exact - E_php)),
                         "bound": float(mp.fsum(mp.mpf(W[i]) for i in inQ) / mp.mpf(gap.numerator) * gap.denominator),
                         "resolvent_identity_err": 0.0})
    return {"n_ext": len(E_ex), "rows": rows}


@pytest.fixture(scope="module")
def live_rep():
    return light_rep("0.08")


def test_live_reproduction_matches_published(live_rep):
    cmp = paper2_reproduce.compare(live_rep, paper2_reproduce.PUBLISHED)
    assert cmp["all_pass"], [c for c in cmp["checks"] if not c["pass"]]
    assert live_rep["n_ext"] == 2497
    r = {int(x["B"]): x for x in live_rep["rows"]}
    assert abs(r[6]["sigma_norm"] - 0.1604771169) < 1e-9
    assert abs(r[14]["sigma_norm"] - 0.1321015675) < 1e-9
    assert abs(r[24]["sigma_norm"] - 0.0252588584) < 1e-9
    assert abs(r[6]["missed_energy_shift"] - 0.1586897313) < 1e-9
    assert abs(r[14]["missed_energy_shift"] - 0.1304164396) < 1e-9


def test_stored_reproduction_headline():
    rep = _load("data/paper2_reproduction.json")
    assert rep["verdict"] == "REPRODUCED"
    assert rep["comparison_paper2_copy"]["all_pass"] and rep["comparison_independent"]["all_pass"]
    rows = rep["independent_route"]["rows"]
    assert [r["B"] for r in rows] == [6.0, 8.0, 10.0, 12.0, 14.0, 16.0, 18.0, 20.0, 22.0, 24.0]
    assert max(r["resolvent_identity_err"] for r in rows) < 1e-12
    assert max(r["resolvent_identity_err"] for r in rep["paper2_copy_route"]["rows"]) < 1e-12
    assert rep["max_route_absdiff"] < 1e-13
    assert rep["max_impl_rel_diff_A_B_vs_C"] < 1e-13
    assert rep["max_rank_one_defect_A"] == 0.0
    assert abs(rep["independent_route"]["E_exact_secular"] - rep["independent_route"]["E_exact_dense"]) < 1e-12


def test_independent_racah_matches_paper2_helpers():
    for (j1, j2), c in model.couplings_A(32, 6).items():
        cC = float(wx.vertex_coefficient(32, j1, j2))
        assert abs(cC - c) <= 1e-13 * max(1.0, abs(c))


def test_builders_A_and_C_agree_label_by_label(paper_A, paper_C):
    assert _builders_max_rel_diff(paper_A, paper_C) < 1e-13


def _builders_max_rel_diff(mA: dict, mC: dict) -> float:
    ia = {lab: i for i, lab in enumerate(mA["labels"])}
    assert set(ia) == set(mC["labels"])
    worst = 0.0
    for j, lab in enumerate(mC["labels"]):
        i = ia[lab]
        worst = max(worst, abs(mA["E"][i] - mC["E"][j]) / max(1.0, abs(mC["E"][j])))
        if mC["V2"][j] > 0:
            worst = max(worst, abs(mA["V"][i] ** 2 - mC["V2"][j]) / mC["V2"][j])
    return worst


# ------------------------------------------------- Task 3: dissipative density ------
def test_cost_gaps_and_pair_threshold_exact(paper_C):
    assert min(paper_C["E_exact"][1:]) == Fraction(13, 2)
    assert model.omega_gr(2, 1) == 3 and model.omega_sc(2, 1) == Fraction(4)
    # minimum one-particle costs over j >= 2, k >= 1 (Lean: cost_gap_graviton / cost_gap_scalar)
    assert min(model.omega_gr(j, k) for j in range(2, 40) for k in range(1, 60)) == 3
    assert min(model.omega_sc(j, k) for j in range(2, 40) for k in range(1, 60)) == Fraction(7, 2)


@pytest.mark.parametrize("B", [3.0, 6.0, 14.0, 24.0])
def test_live_support_edge_and_exact_zero_below(paper_C, B):
    dd = _load("data/dissipative_density.json")
    stored = next(r for r in dd["paper_rule"]["by_B"] if r["B"] == B)
    E, W = paper_C["E"], paper_C["V2"]
    edge = float(min(e for e in paper_C["E_exact"][1:] if e > Fraction(str(B))))
    assert edge == stored["support_edge"] and edge > B
    nu = np.arange(-4.0, edge - 0.1, 0.01)
    for w in (0.5, 0.1, 0.02):
        below = nu[nu < edge - w]
        assert np.all(si.kernel_density(E, W, B, below, w, "box") == 0.0)
    assert si.kernel_density(E, W, B, np.array([edge]), 0.1, "box")[0] > 0.0


def test_live_lorentzian_vanishes_linearly_in_eps(paper_C):
    E, W = paper_C["E"], paper_C["V2"]
    nu = np.array([-2.0, 0.0, 1.0, 3.0, 5.5, 6.4])
    a = si.neg_im_pole_sum_np(E, W, 6.0, nu, 1e-4)
    b = si.neg_im_pole_sum_np(E, W, 6.0, nu, 1e-8)
    assert np.all(a > 0) and np.max(np.abs(a / b / 1e4 - 1.0)) < 1e-6


def test_live_three_implementations_agree(paper_A, paper_C):
    for B in (6.0, 14.0):
        z = 2.0 + 1e-3j
        a = si.ResolventA(paper_A, B).sigma00(z)
        b = si.LanczosB(paper_A, B, m=120).sigma00(z)
        c = complex(si.pole_sum_mp(paper_C, B, z))
        for x in (a, b):
            assert abs(x - c) <= 1e-12 * abs(c)


def test_stored_density_headline():
    dd = _load("data/dissipative_density.json")
    for blk in [dd["paper_rule"]["by_B"]] + [row["by_B"] for row in dd["full_rule_Bext"]]:
        for r in blk:
            assert all(v == 0.0 for v in r["box_max_below_edge_minus_w"].values())
            eps_curve = r["port_max_negIm_below_edge_by_eps"]  # eps = 1e-1 ... 1e-10
            assert eps_curve[-1] < 1e-9 and abs(eps_curve[-1] / eps_curve[-2] - 0.1) < 1e-6
    for row in dd["full_rule_N"]:
        assert row["box_max_below_edge_minus_w_B6_w0.1"] == 0.0
    for row in dd["g_scan"]:
        assert row["box_max_below_edge_minus_w_B6_w0.1"] == 0.0
    ex = dd["full_rule_Bext_exponents_B6"]
    assert 1.9 < ex["re_sigma_E0"] < 2.1 and 2.9 < ex["sum_Q_V2"] < 3.1
    assert dd["box_density_Bext_stability"]["max_abs_diff_Bext60_vs_120"] < 1e-12


# ----------------------------------------------------- Task 4 / 6: Kerr port -------
def test_gain_screen_fails_all_six_and_classical_null():
    kp = _load("data/kerr_port.json")
    pairs = [(ev, ch, c) for ev, e in kp["events"].items() for ch, c in e["channels"].items()]
    assert len(pairs) == 6
    for ev, ch, c in pairs:
        assert c["derived_gamma"] == 0.0
        assert c["barrier_gain_17E"] > 1.0
        assert c["derived_abs_Rw_on_band"] == 1.0
        assert c["derived_sup_abs_L"] == c["barrier_gain_17E"] * c["derived_abs_Rw_on_band"] > 1.0
        assert c["gain_screen"] == "FAIL"
        assert c["classical_null_sup_abs_L"] == 0.0
        assert c["ohmic_window_17E"][0] > 0.0  # gamma = 0 lies outside 17E's admissible Ohmic window
    assert kp["classical_null_R"] == 0.0
    # Z = 1 gives R = (1 - Z)/(1 + Z) = 0
    assert (1 - 1) / (1 + 1) == 0.0


def test_barrier_gains_are_17E_values():
    pr = _load("inputs/principle_results_582dc8e.json")
    kp = _load("data/kerr_port.json")
    blob = json.dumps(pr)
    for e in kp["events"].values():
        for c in e["channels"].values():
            assert repr(c["barrier_gain_17E"]) in blob


def test_Q_c_values_and_margin():
    kp = _load("data/kerr_port.json")
    assert kp["max_Q_c_geometric_maps"] == pytest.approx(3.743928202364384e-80, rel=1e-12)
    assert kp["max_Q_c_all_maps"] == pytest.approx(3.1154128463014727e-40, rel=1e-12)
    for ev, e in kp["events"].items():
        s = e["s_source_frame"]
        for c in e["channels"].values():
            for w in c["windows"].values():
                for mn in ("r_plus", "areal_radius", "modular"):
                    assert w[mn]["Q_c_carrier"] == pytest.approx((3.0 + e["lambda"][mn] * w["max_abs_k"]) / s, rel=1e-12)
    assert kp["critical_spin_bracket"] == [0.748, 0.7495]
    sides = {r["side_of_critical_bracket"] for r in kp["spin_scan"]}
    assert {"below", "above"} <= sides
    assert all(r["derived_gamma_22"] == 0.0 for r in kp["spin_scan"])


def test_derived_wall_is_lossless_unit_modulus():
    demo = _load("data/kerr_port.json")["derived_wall_demo_GW150914_22"]
    assert [r["B_ext"] for r in demo["rows"]] == [26.0, 60.0, 160.0]
    for r in demo["rows"]:
        assert r["max_abs_Re_Z"] == 0.0 and r["max_abs_absRw_minus_1"] < 1e-12
        assert r["sup_abs_L"] > 1.0
    # the reactive part moves only the phase of R_w
    phases = [r["arg_Rw_at_band_mid_rad"] for r in demo["rows"]]
    assert phases[0] < phases[1] < phases[2]


# ----------------------------------------------------------------- Lean -------------
def test_lean_stored_status():
    ln = _load("data/lean_status.json")
    assert ln["compile_exit"] == 0 and ln["warnings"] == 0 and ln["errors"] == 0
    assert ln["n_theorems"] == 10 and not ln["sorry_in_source"] and not ln["native_decide_in_source"]
    assert set(ln["axioms"]) <= {"propext", "Classical.choice", "Quot.sound"} and ln["axioms_subset_ok"]
    assert ln["n_mutations_rejected"] == len(ln["mutations"]) >= 3


def test_lean_live_compile_and_one_live_mutation():
    src = _text(lean_check.SRC)
    code_only = re.sub(r"/-.*?-/", "", src, flags=re.S)
    code_only = re.sub(r"--[^\n]*", "", code_only)
    assert "sorry" not in code_only and "native_decide" not in code_only
    assert "theorem" in code_only
    assert not re.search(r"^import ", src, flags=re.M)  # pure Init: no imports at all
    code, out = lean_check.run(src)
    assert code == 0 and "warning" not in out and "error" not in out
    name, old, new = lean_check.MUTATIONS[0]
    mcode, mout = lean_check.run(src.replace(old, new))
    assert mcode != 0 and "error" in mout


# ------------------------------------------------- handoff headline consistency -----
def _derived_headline() -> dict:
    rep, dd = _load("data/paper2_reproduction.json"), _load("data/dissipative_density.json")
    kp, ln = _load("data/kerr_port.json"), _load("data/lean_status.json")
    sweep = _load("data/go_nogo.json")["toy_sweep"]
    return json.loads(json.dumps(go_nogo.derive_headline(rep, dd, kp, ln, sweep), allow_nan=False))


def headline_consistent(handoff: dict, derived: dict) -> bool:
    return handoff["headline"] == derived and go_nogo.canonical_sha(handoff["headline"]) == handoff["headline_sha256"]


def _leaves(obj, path=()):
    if isinstance(obj, dict):
        for k, v in obj.items():
            yield from _leaves(v, path + (k,))
    elif isinstance(obj, list):
        for i, v in enumerate(obj):
            yield from _leaves(v, path + (i,))
    else:
        yield path, obj


def _perturb(v):
    if isinstance(v, bool):
        return not v
    if isinstance(v, int):
        return v + 1
    if isinstance(v, float):
        return 1.0 if v == 0.0 else v * (1.0 + 1e-9)
    if isinstance(v, str):
        return v + "_altered"
    if v is None:
        return 0.0
    raise TypeError(type(v))


def _set(obj, path, value):
    for p in path[:-1]:
        obj = obj[p]
    obj[path[-1]] = value


def test_handoff_headline_matches_data_and_sha():
    h = _load("wave19_handoff.json")
    d = _derived_headline()
    assert set(h["headline"]) == set(d)
    assert headline_consistent(h, d)
    assert h["headline"]["verdict"] == "GO_DEGENERATE" and h["headline"]["recommendation"] == "KILL"
    assert h["headline"]["derived_echo_admissible"] is False
    assert all(not p["inject"] and p["gain_screen"] == "FAIL" for p in h["headline"]["ports"].values())
    for key in ("criterion_go", "criterion_no_go", "paper2_relations_used", "conditions", "template_usage",
                "decisive_wave19_bridge", "reactive_part"):
        assert h[key]


def test_every_headline_leaf_alteration_is_detected():
    h = _load("wave19_handoff.json")
    d = _derived_headline()
    leaves = list(_leaves(h["headline"]))
    assert len(leaves) > 100
    for path, v in leaves:
        hh = copy.deepcopy(h)
        _set(hh["headline"], path, _perturb(v))
        assert not headline_consistent(hh, d), path
    hh = copy.deepcopy(h)
    hh["headline_sha256"] = "0" * 64
    assert not headline_consistent(hh, d)


# ----------------------------------------------------------- mutation tests --------
def test_mutation_coupling_g_breaks_reproduction():
    rep = light_rep("0.09", budgets=("6", "14", "24"))
    cmp = paper2_reproduce.compare(rep, paper2_reproduce.PUBLISHED)
    assert not cmp["all_pass"]
    failed = {c["field"] for c in cmp["checks"] if not c["pass"]}
    assert "sigma_norm" in failed


def test_mutation_cost_formula_moves_support_edge(monkeypatch):
    good = model.build_C(32, 26, "0.08", "paper")
    monkeypatch.setattr(model, "omega_sc", lambda j, k: Fraction(k) + Fraction((j - 1) * (j + 2), 2 * k))
    bad = model.build_C(32, 26, "0.08", "paper")
    assert min(good["E_exact"][1:]) == Fraction(13, 2)
    assert min(bad["E_exact"][1:]) != Fraction(13, 2)


def test_mutation_vertex_normalization_caught_by_A_vs_C(monkeypatch, paper_A):
    orig = wx.vertex_coefficient
    monkeypatch.setattr(wx, "vertex_coefficient", lambda N, j1, j2: orig(N, j1, j2) * mp.mpf("1.01"))
    bad_C = model.build_C(32, 26, "0.08", "paper")
    assert _builders_max_rel_diff(paper_A, bad_C) > 1e-3


def test_mutation_data_field_breaks_headline():
    rep, dd = _load("data/paper2_reproduction.json"), _load("data/dissipative_density.json")
    kp, ln = _load("data/kerr_port.json"), _load("data/lean_status.json")
    sweep = _load("data/go_nogo.json")["toy_sweep"]
    kp["events"]["GW150914"]["channels"]["2,2"]["barrier_gain_17E"] = 0.99
    bad = json.loads(json.dumps(go_nogo.derive_headline(rep, dd, kp, ln, sweep)))
    assert not headline_consistent(_load("wave19_handoff.json"), bad)
