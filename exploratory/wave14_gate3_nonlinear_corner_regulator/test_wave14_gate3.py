"""Wave 14 Gate 3 tests: stored results, live recomputation, Lean certificates, figures and hygiene.

Run from this folder:
    OMP_NUM_THREADS=2 OPENBLAS_NUM_THREADS=2 MKL_NUM_THREADS=2 TORCH_NUM_THREADS=4 ELAN_OFFLINE=1 \
    PYTHONDONTWRITEBYTECODE=1 python3 -m pytest -p no:cacheprovider -v test_wave14_gate3.py
"""

from __future__ import annotations

import csv
import json
import os
import re
import subprocess
import sys
from pathlib import Path

import pytest

PKG_DIR = Path(__file__).resolve().parent
if str(PKG_DIR) not in sys.path:
    sys.path.insert(0, str(PKG_DIR))
sys.dont_write_bytecode = True

import gate3_common as gc  # noqa: E402

BANNED = chr(111) + chr(114) + chr(120)
RESULT_JSONS = ("module1_results.json", "module2_results.json", "module3_results.json", "gate6_handoff.json",
                "figures_manifest.json")
FIG_STEMS = ("gate3_fig1_projector_rigidity", "gate3_fig2_R8_diamond_scan", "gate3_fig3_corner_and_gate6")
STANDARD_AXIOMS = {"propext", "Classical.choice", "Quot.sound"}


@pytest.fixture(scope="session", autouse=True)
def _no_bytecode_left_behind():
    yield
    for root, dirs, files in os.walk(PKG_DIR):
        for f in files:
            if f.endswith(".pyc"):
                (Path(root) / f).unlink()
        for d in list(dirs):
            if d == "__pycache__":
                p = Path(root) / d
                if not any(p.iterdir()):
                    p.rmdir()


def load(name: str):
    return gc.load_json_strict(PKG_DIR / name)


# ----------------------------------------------------------------------------------------------
# Stored results
# ----------------------------------------------------------------------------------------------
@pytest.mark.parametrize("name", RESULT_JSONS)
def test_strict_json(name):
    text = (PKG_DIR / name).read_text(encoding="utf-8")

    def bad(c):
        raise ValueError(c)

    json.loads(text, parse_constant=bad)
    assert BANNED not in text.lower()


@pytest.mark.parametrize("name", ("module1_results.json", "module2_results.json", "module3_results.json"))
def test_module_checks_all_pass(name):
    d = load(name)
    assert d["all_checks_pass"] is True
    assert d["failed_checks"] == []
    assert d["n_checks"] == len(d["checks"]) >= 15
    assert d["base_commit"] == gc.BASE_COMMIT


def test_module1_nonlinear_charges():
    d = load("module1_results.json")
    names = {c["name"]: c["pass"] for c in d["checks"]}
    for key in ("eth2_annihilates_l0_l1", "naive_shear_monopole_not_invariant", "dipole_vector_operator_all_L",
                "dipole_coherent_vacuum_saturates", "Gamma_scale_free", "wave10_gamma_J_not_derived"):
        assert names[key] is True, key
    assert abs(d["F_derived_gamma_analogue"]["Gamma_inf"] - 12.850962269975126) < 1e-9
    assert d["F_derived_gamma_analogue"]["wave10_comparison"]["gamma_J_equivalent"] < 1e-3
    for r in d["G_crossed_product_modular_shift"]["rows"]:
        assert r["II1_entropy_change"] <= 1e-12
        assert abs(r["first_law_residual"]) < 1e-12
    # nu_l >= 1 untouched: every band Robertson ratio >= 1
    assert min(r["ratio"] for r in d["E_heisenberg_robertson"]["monopole_pair_band_rows"]) >= 1.0


def test_module2_same_regulator_table():
    d = load("module2_results.json")
    t = d["F_same_regulator_table"]["causal_diamond_projector"]
    assert t["all_pass"] is True
    assert t["optical_defect_max"] <= 1e-12
    assert t["W3_plus_flux_exact_zero"] is True
    assert t["krein_gram_min"] >= -1e-12
    assert t["rp_gram_min"] >= -1e-12
    assert t["kms_defect"] <= 1e-10
    assert t["R8_outcome"] == "physical sign only, a3 bounded"
    c = d["C_R8_positivity_system"]
    assert c["b_D_star"] == 45.0 and c["b_D_star_bracket"] == [40.0, 45.0]
    assert c["a3_bound_monotone_in_b_D"] and c["pole_distance_monotone_in_b_D"]
    assert abs(c["baseline"]["a3_max_schur_sq"] - 8.976) / 8.976 < 0.01
    assert all(not r["outcome"].startswith("physical sign only") for r in c["uq_sign_weights"])
    assert all(r["outcome"].startswith("infeasible") for r in c["fixed_J_projector_no_tail"])


def test_module2_projector_rigidity_rows():
    d = load("module2_results.json")
    for r in d["A_optical_rigidity"]["rows"]:
        if r["is_projector"]:
            assert r["rel_defect"] <= 1e-12
        else:
            assert r["rel_defect"] >= 1e-6
    for r in d["B_ward_rigidity"]["rows"]:
        assert (r["W3_R_plus_flux_minus_continuum"] == "0") == r["is_projector"]


def test_module3_gate6_handoff():
    h = load("gate6_handoff.json")
    assert h["regulator"]["paper"] == "Paper II"
    assert h["regulator"]["paper1_regulator_used"] is False
    assert h["data_used"].startswith("none")
    assert h["derived"]["fluctuation_amplitude_delta_w"] < 1e-55
    rows = load("module3_results.json")["D_reducibility_and_relaxation"]["fixed_rate_relaxation"]["rows"]
    assert min(r["w_min"] for r in rows) >= -1.0 - 1e-12
    assert all(r["wa_local"] >= 0.0 for r in rows)


# ----------------------------------------------------------------------------------------------
# Live recomputation (no outputs written)
# ----------------------------------------------------------------------------------------------
def test_live_module1_and_module3():
    import module1_nonlinear_corner_charges as m1
    import module3_modular_backreaction_gate6 as m3
    r1 = m1.run_module1(write_outputs=False)
    assert r1["all_checks_pass"] and r1["n_checks"] == load("module1_results.json")["n_checks"]
    r3 = m3.run_module3(write_outputs=False)
    assert r3["all_checks_pass"]


def test_live_module2_exact_and_spectral_sections():
    import module2_positive_diamond_regulator as m2
    for fn in (m2.section_optical, m2.section_ward, m2.section_krein, m2.section_rp_kms):
        res, ck = fn()
        assert ck.all_pass(), (fn.__name__, ck.failed())
    ward, _ = m2.section_ward()
    assert ward["rows"][0]["W3_R"] == load("module2_results.json")["B_ward_rigidity"]["rows"][0]["W3_R"]


def test_live_r8_diamond_threshold():
    import numpy as np
    import module2_positive_diamond_regulator as m2
    esr, ctx = m2.load_r8_context()
    b_sc = np.array([m2.meta_b(m) for m in ctx["sc_metas"]])
    b_psd = np.array([m2.meta_b(m) for m in ctx["psd_metas"]])
    out = {}
    for bD in (40.0, 45.0):
        sw, pw = (b_sc <= bD).astype(float), (b_psd <= bD).astype(float)
        out[bD] = (m2.sdp_solve(esr, ctx, sw, pw, 1.0, "distance")["rel_distance"],
                   m2.sdp_solve(esr, ctx, sw, pw, -1.0, "distance")["rel_distance"])
    assert out[45.0][0] <= m2.PHASE1_FEASIBLE
    assert out[45.0][1] >= m2.PHASE1_INFEASIBLE
    assert out[40.0][0] >= m2.PHASE1_INFEASIBLE


# ----------------------------------------------------------------------------------------------
# Lean
# ----------------------------------------------------------------------------------------------
def lean_compile(path: Path) -> subprocess.CompletedProcess:
    env = dict(os.environ, ELAN_OFFLINE="1")
    return subprocess.run([str(gc.LEAN_BIN), str(path)], capture_output=True, text=True, env=env, cwd=str(path.parent))


def test_lean_compiles_clean():
    src = gc.LEAN_FILE.read_text(encoding="utf-8")
    assert "sorry" not in src and "admit" not in src
    assert not re.search(r"^\s*axiom\s", src, re.M)
    assert "import Mathlib" not in src
    res = lean_compile(gc.LEAN_FILE)
    out = res.stdout + res.stderr
    assert res.returncode == 0, out
    assert "warning" not in out.lower() and "error" not in out.lower(), out
    theorems = re.findall(r"^theorem\s+(\S+)", src, re.M)
    printed = re.findall(r"^#print axioms Wave14Gate3\.(\S+)", src, re.M)
    assert len(theorems) >= 25 and sorted(theorems) == sorted(printed)
    lines = [ln for ln in out.splitlines() if "axioms" in ln]
    assert len(lines) == len(theorems)
    for ln in lines:
        m = re.search(r"\[(.*)\]", ln)
        used = set(x.strip() for x in m.group(1).split(",")) if m else set()
        assert used <= STANDARD_AXIOMS, ln
        assert "sorryAx" not in ln


@pytest.mark.parametrize("old,new", [
    ("(1 + 3 + 4 + 3 + 1 : Int) = 12", "(1 + 3 + 4 + 3 + 1 : Int) = 13"),
    ("theorem robertson_mode_nonneg (p q : Int) (hq : 0 < q) (h : q <= p)",
     "theorem robertson_mode_nonneg (p q : Int) (hq : 0 < q) (h : p <= q)"),
    ("2 * (2 * K * K) * (4 + K * K) := by", "2 * (2 * K * K) * (4 + 2 * K * K) := by"),
    ("(hPQ : 7 * P <= 22 * Q)", "(hPQ : 7 * P <= 23 * Q)"),
])
def test_lean_mutation_rejected(tmp_path, old, new):
    src = gc.LEAN_FILE.read_text(encoding="utf-8")
    assert src.count(old) == 1
    bad = tmp_path / "mutated.lean"
    bad.write_text(src.replace(old, new), encoding="utf-8")
    res = lean_compile(bad)
    assert res.returncode != 0 or "error" in (res.stdout + res.stderr).lower()


# ----------------------------------------------------------------------------------------------
# Figures and hygiene
# ----------------------------------------------------------------------------------------------
@pytest.mark.parametrize("stem", FIG_STEMS)
def test_figures_arial_only(stem):
    fig_dir = PKG_DIR / "figures"
    for ext in ("png", "svg", "pdf"):
        assert (fig_dir / f"{stem}.{ext}").is_file()
    fonts = gc.pdf_fonts(fig_dir / f"{stem}.pdf")
    assert fonts and set(fonts) <= {"ArialMT", "Arial-BoldMT"}
    assert "$" not in (fig_dir / f"{stem}.svg").read_text(encoding="utf-8")
    import matplotlib.image as mpimg
    img = mpimg.imread(fig_dir / f"{stem}.png")
    assert img.shape[1] >= 2400


def test_banned_token_absent_everywhere():
    files = [p for p in PKG_DIR.rglob("*") if p.is_file() and "__pycache__" not in p.parts]
    assert files
    assert gc.scan_banned(files) == []
    for p in files:
        assert BANNED not in p.name.lower()


def test_decisions_tsv():
    with gc.DECISIONS_TSV.open(newline="", encoding="utf-8") as fh:
        rows = list(csv.reader(fh, delimiter="\t"))
    assert rows[0] == ["phase", "decision", "why", "evidence", "result"]
    body = [tuple(r) for r in rows[1:]]
    assert len(body) >= 5
    assert len(set(body)) == len(body)
    keys = [(r[0], r[1]) for r in body]
    assert len(set(keys)) == len(keys)
    assert all(len(r) == 5 and all(x.strip() for x in r) for r in body)


def test_report():
    text = (PKG_DIR / "report.md").read_text(encoding="utf-8")
    assert "## Honest Open Limits" in text
    assert "Paper I" in text and "not equated" in text
    assert "full gravitational consistency" in text
    schemes = set(re.findall(r"\b([a-zA-Z][a-zA-Z0-9+.-]*)://", text))
    assert schemes == {"file"}
    assert "file://" in text
    for stem in FIG_STEMS:
        assert f"figures/{stem}.png" in text


def test_provenance_and_quarantine():
    repo = gc.REPO_ROOT
    is_anc = subprocess.run(["git", "-C", str(repo), "merge-base", "--is-ancestor", gc.BASE_COMMIT, "HEAD"])
    assert is_anc.returncode == 0
    q = subprocess.run(["git", "-C", str(repo), "merge-base", "--is-ancestor", gc.QUARANTINED_COMMIT, "HEAD"],
                       capture_output=True)
    assert q.returncode != 0
    needle = "wave" + "12" + "_"          # built here so this file does not match itself
    for p in PKG_DIR.glob("*.py"):
        text = p.read_text(encoding="utf-8")
        assert needle not in text.lower(), p.name


def test_thread_caps_and_bytecode():
    for var, val in (("OMP_NUM_THREADS", "2"), ("OPENBLAS_NUM_THREADS", "2"), ("MKL_NUM_THREADS", "2"),
                     ("ELAN_OFFLINE", "1")):
        assert os.environ.get(var) == val
    assert sys.dont_write_bytecode is True
