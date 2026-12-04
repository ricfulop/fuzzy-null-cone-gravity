"""Tests for the Wave 15 Track 15A sub-audit of Wave 14 Gates 5a and 6.

Run from this folder:  python3 -m pytest -p no:cacheprovider -W error -v test_wave15_track15a_gate56.py
Key numbers are recomputed live where that is cheap (SU(2) quadrature, phase-quenched estimator, Euler identity,
Leaver QNM, echo delay, profile interval, Delta chi2 against the audited bytes); the rest are cross-checked
between this folder's JSON outputs and the audited commit. Hygiene rules are enforced on every file here.
"""

from __future__ import annotations

import importlib.util
import json
import math
import re
import shutil
import subprocess
import sys
import tempfile
from pathlib import Path

import numpy as np
import pytest

HERE = Path(__file__).resolve().parent
REPO = HERE.parent.parent
GATE6 = "90ccf207dba76260721ac9f98326e2b9e073a5d5"
G6DIR = "exploratory/wave14_gate5_6_noncl_ikkt_and_cosmology"
LEAN = Path.home() / ".elan/toolchains/leanprover--lean4---v4.36.0/bin/lean"
PDFFONTS = "/opt/homebrew/bin/pdffonts"
MIRROR = "/Users/ricfulop/.local/share/openresearch/files/scratch-db17dab4/wave15-track15a-gate56-subaudit-2026-12-02"
SEVERITIES = {"CRITICAL", "MAJOR", "MINOR", "VERIFIED_PASS"}
AUDITED_MODULES = {"algebra", "contours", "cosmology", "dataset_loaders", "ensemble", "exact_su2", "ikkt", "kerr_track4",
                   "messengers", "runner", "samples", "make_figures", "make_euclid_forecast"}


@pytest.fixture(scope="session", autouse=True)
def _clean_bytecode():
    sys.dont_write_bytecode = True
    yield
    for p in HERE.rglob("__pycache__"):
        shutil.rmtree(p, ignore_errors=True)
    for p in HERE.rglob("*.pyc"):
        p.unlink(missing_ok=True)


def load(name):
    return json.loads((HERE / name).read_text())


def strict_load(path: Path):
    def bad(x):
        raise ValueError(x)
    return json.loads(path.read_text(), parse_constant=bad)


def module(name):
    spec = importlib.util.spec_from_file_location(name, HERE / f"{name}.py")
    mod = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(mod)
    return mod


def audited_json(name):
    return json.loads(subprocess.run(["git", "-C", str(REPO), "show", f"{GATE6}:{G6DIR}/{name}"],
                                     capture_output=True, check=True).stdout)


# ------------------------------------------------------------------ Gate 5a
def test_su2_exact_reference_live_low_order():
    p1b = module("p1b_complex_reference")
    v = p1b.quadrature(60, 4.0)
    ex = load("p1b_complex_reference.json")["exact"]
    assert abs(v.real - ex["re"]) < 1e-6 and abs(v.imag - ex["im"]) < 1e-6
    assert abs(ex["re"] - load("p1_ikkt_results.json")["su2"]["exact_x0sq"]["re"]) < 1e-11
    aud = audited_json("ikkt_results.json")["su2"]["reference"]["x0sq"]
    assert abs(aud["re"] - ex["re"]) < 2e-9 and abs(aud["im"] - ex["im"]) < 2e-9


def test_complex_reference_contour_and_sign_live():
    p1b = module("p1b_complex_reference")
    a = p1b.quadrature(60, 4.0)
    b = p1b.quadrature(60, 4.0, phs=p1b.PH_S)
    c = p1b.quadrature(60, 4.0, sgn=-1)
    assert abs(a - b) < 2e-6          # the tilted contour converges more slowly at order 60
    assert max(abs(x) for x in load("p1b_complex_reference.json")["contour_independence_tilted_spatial_minus_real"]) < 1e-11
    assert abs(c - a.conjugate()) < 1e-9
    assert a.imag < -0.04 and abs(a.imag / a.real) > 0.7


def test_phase_dropping_estimators_fail_and_audited_rule_matches_complex():
    d = load("p1b_complex_reference.json")
    p1b = module("p1b_complex_reference")
    live = p1b.quadrature(60, 4.0, mode="pq")
    assert abs(live.real - d["phase_dropping_estimators"]["pq_real_contour"]["re"]) < 1e-6
    for r in d["phase_dropping_estimators"].values():
        assert r["re_rel_err"] > 0.15
        assert not r["would_pass_audited_real_only_rule_at_hmc030_se"]
    t = d["audited_estimators_joint_test"]["tilted_17_spectral"]
    aud = audited_json("ikkt_results.json")["su2"]["independent_spectral_rules"]["tilted_17"]
    assert t["re"] == aud["re"] and t["im"] == aud["im"]
    assert abs(t["z_re"]) < 0.2 and abs(t["z_im"]) < 1.0 and t["p_value"] > 0.5
    assert d["tilted_17_complex_relative_error"] < 2e-4


def test_pole_bound_euler_identity_live():
    p1 = module("p1_ikkt_independent")
    rng = np.random.default_rng(3)
    mdl = p1.IKKT(2, rng)
    y = rng.normal(size=(10, 3))
    x = p1.TILT[:, None] * y
    g = p1.TILT[:, None] * mdl.logpf_grad(x)
    assert abs(np.sum(y * g) - mdl.P) < 1e-9
    assert mdl.P == 24
    pb = load("p1_ikkt_results.json")["pole_bound"]["per_group"]
    assert pb["SU2"]["min_norm_grad_times_r_over_P"] >= 1.0 and pb["SU3"]["min_norm_grad_times_r_over_P"] >= 1.0


def test_su4_saddles_and_thimble():
    p1 = load("p1_ikkt_results.json")
    aud = audited_json("ikkt_results.json")["su4"]
    for s in p1["su4"]["saddles"]:
        assert s["full_gradient_rms"] < 1e-13 and s["hessian_sv_below_1e-7"] == 33
    assert abs(p1["su4"]["delta_re_S_eff_second_minus_first"] - aud["difference_effective_action_second_minus_first"][0]) < 1e-8
    u = p1["su4"]["saddles"][1]["u"]
    uc = complex(*u)
    assert abs(2 * (1 - 1j) * uc * uc + uc - 2) < 1e-12
    th = p1["thimble_1d"]
    assert th["max_abs_root"] < 1.3 and th["max_change_of_gap"] < 101.4 < 60 * math.pi
    assert abs(th["line_over_thimble_minus_1"]) < 1e-4


def test_hmc_two_percent_criterion_uninformative():
    h = load("p1_ikkt_results.json")["su2"]["hmc_2pct_criterion_power"]
    assert all(v["prob_unbiased_estimator_lands_within_2pct"] < 0.15 for v in h.values())


# ------------------------------------------------------------------ Gate 6 data and fits
def test_data_fidelity():
    p2 = load("p2_data_fidelity_results.json")
    assert p2["manifest_files_matching_sha_and_size"] == p2["manifest_file_count"] == 27
    assert all(v["byte_identical"] for v in p2["loader_manifest_diff"].values())
    t = p2["tamper_detection"]["result"]
    assert t == {"desi_dr2_mean": "AssertionError", "sdss_dr12_fs_cov": "FileNotFoundError", "desi_dr1_mean": "accepted"}
    assert p2["des_sn5yr"]["cov_sys_negative_eigenvalues"] > 0 and p2["des_sn5yr"]["cov_tot_min_eig"] > 0


def test_chi2_table_against_audited_bytes():
    mine = load("p3_cosmology_results.json")
    aud = audited_json("cosmology_results.json")["groups"]
    assert len(mine["fits"]) == 12
    for r in mine["fits"]:
        assert abs(r["my_bestfit"]["chi2"] - aud[f"{r['release']} {r['sn']}"][r["model"]]["chi2"]) < 1e-5
    for g in aud.values():
        assert g["LambdaCDM"]["chi2"] > g["thawing"]["chi2"] > g["CPL"]["chi2"]
    assert mine["imports_from_audited_code"] == 0


def test_double_counting_and_profile_live():
    p3c = module("p3c_fit_analysis")
    mine = load("p3_cosmology_results.json")
    stored = load("p3c_fit_analysis.json")
    assert stored["max_abs_shift_without_fs8"] < 0.3 and stored["max_abs_shift_rho_pm0p3"] < 1.5
    for key, (rel, sn) in {"DR2 DES-SN5YR": ("DR2", "DES-SN5YR"), "DR1 Pantheon+": ("DR1", "Pantheon+")}.items():
        pts = [(r["A"], r["chi2"]) for r in mine["thawing_profile"] if r["release"] == rel and r["sn"] == sn]
        assert len(pts) == 14
        live = p3c.profile_interval([p[0] for p in pts], [p[1] for p in pts])
        s = stored["thawing_profile"][key]
        assert abs(live["A_lo_dchi2_1"] - s["A_lo_dchi2_1"]) < 1e-12 and abs(live["A_hi_dchi2_1"] - s["A_hi_dchi2_1"]) < 1e-12
        assert abs(live["A_min"] - s["audited_best_fit_A"]) < 2e-3
    d = stored["thawing_profile"]["DR2 DES-SN5YR"]
    assert abs(d["A_lo_dchi2_1"] - d["audited_posterior_68"][0]) < 3e-3 and abs(d["A_hi_dchi2_1"] - d["audited_posterior_68"][1]) < 3e-3


def test_chain_diagnostics():
    d = load("p3b_chain_diagnostics.json")
    assert d["archived_results_json_sha256_matches_committed"]
    assert abs(d["max_reimplemented_audited_rhat"] - 1.072) < 1e-3
    assert d["n_params_rank_rhat_above_1p01"] == d["n_params_total"] == 60 and d["n_params_rank_rhat_above_1p05"] == 0
    assert abs(d["min_steps_over_tau"] - 43.1) < 0.1 and d["max_ensemble_median_shift_over_sd"] < 0.15


# ------------------------------------------------------------------ GWOSC
def test_leaver_qnm_and_echo_delay_live():
    p4 = module("p4_gwosc_independent")
    mw, _ = p4.qnm(0.0, 0.7473433688 - 0.1779246314j, 4.0)
    assert abs(mw - (0.37367168 - 0.08896232j)) < 1e-6
    d = load("p4_gwosc_results.json")
    e19 = d["events"]["GW190519_153544"]
    live = p4.echo_delay_independent(100.0, 0.45, 0.82)
    assert abs(live["delay_rstar0_s"] - e19["audited_delay_s"]) < 1e-9
    f_bcw = p4.bcw_220(0.82)
    assert abs(f_bcw - d["qnm_220"]["0.82"]["bcw_re"]) < 1e-12
    assert -0.004 < e19["f220_bcw_vs_leaver_rel"] < -0.002


def test_gw_p_values_not_robust():
    ev = load("p4_gwosc_results.json")["events"]
    e19 = ev["GW190519_153544"]
    lo, hi = e19["p_range_over_grid"]
    assert hi < e19["independent_matched_filter"]["audited_p"]
    assert lo < 0.05 < hi
    for e in ev.values():
        assert min(e["independent_matched_filter"]["near_merger_control_p"]) < 0.05
        assert all(e["sha_ok"].values())
    aud = audited_json("messenger_results.json")["events"]
    assert aud["GW190519_153544"]["empirical_p_nominal"] == e19["independent_matched_filter"]["audited_p"]


# ------------------------------------------------------------------ Lean and audited tests
def test_audited_lean_and_tests_probe():
    d = load("p5_lean_tests_results.json")
    assert d["lean"]["baseline"]["returncode"] == 0 and d["lean"]["baseline"]["warnings"] == 0
    assert d["lean"]["axioms_standard_only"] and d["lean"]["mutations_all_rejected"] and d["lean"]["nonvacuity_examples_compile"]
    assert len(d["tests"]["mutations_that_still_pass"]) == 3
    assert d["tests"]["json_mutations"]["cosmology_thawing_worse_than_lcdm"]["returncode"] != 0


def test_own_lean_restatements_compile():
    with tempfile.TemporaryDirectory() as td:
        src = (HERE / "track15a_restatements.lean").read_text()
        assert "sorry" not in src and "import Init" in src
        f = Path(td) / "T.lean"
        f.write_text(src)
        r = subprocess.run([str(LEAN), str(f)], capture_output=True, text=True, cwd=td,
                           env={"ELAN_OFFLINE": "1", "PATH": "/usr/bin:/bin", "HOME": str(Path.home())})
    out = r.stdout + r.stderr
    assert r.returncode == 0 and "warning" not in out.lower() and "error" not in out.lower()
    ax = re.findall(r"depends on axioms: \[(.*?)\]", out)
    assert len(ax) == 2 and all(set(a.split(", ")) <= {"propext", "Classical.choice", "Quot.sound"} for a in ax)
    assert out.count("does not depend on any axioms") == 2


# ------------------------------------------------------------------ ledger and hygiene
def test_audit_ledger():
    d = strict_load(HERE / "audit_results.json")
    F = d["findings"]
    ids = [f["id"] for f in F]
    assert len(ids) == len(set(ids)) >= 25
    for f in F:
        assert set(f) == {"id", "probe", "severity", "claim", "audited_value", "recomputed_value", "evidence_file", "notes"}
        assert f["severity"] in SEVERITIES and (HERE / f["evidence_file"]).is_file()
    sev = {f["id"]: f["severity"] for f in F}
    assert sev["G5A-04"] == "VERIFIED_PASS" and sev["G5A-05"] == "MINOR"
    assert sev["G6G-04"] == "MAJOR" and sev["G6T-01"] == "MAJOR"
    assert d["severity_counts"] == {s: sum(1 for f in F if f["severity"] == s) for s in ("CRITICAL", "MAJOR", "MINOR", "VERIFIED_PASS")}
    assert d["remote_gpu_usd"] == 0 and len(d["release_blockers"]) == 2
    report = (HERE / "report.md").read_text()
    for i in ids:
        assert f"| {i} |" in report


def test_all_json_strict():
    files = sorted(HERE.glob("*.json"))
    assert len(files) >= 9
    for p in files:
        strict_load(p)


def test_decisions_unique():
    rows = (HERE / "decisions.tsv").read_text().splitlines()
    assert rows[0].split("\t") == ["id", "decision", "rationale", "remote_gpu_usd"]
    assert len(rows) == len(set(rows))
    assert all(r.split("\t")[-1] == "0" and len(r.split("\t")) == 4 for r in rows[1:])


def test_banned_token_absent_case_insensitive():
    tok = (chr(111) + chr(114) + chr(120)).encode()
    hits = [str(p) for p in HERE.rglob("*") if p.is_file() and "__pycache__" not in p.parts and tok in p.read_bytes().lower()]
    assert hits == []


def test_figure_fonts_and_png():
    pdf = HERE / "figures" / "track15a_gate56_audit.pdf"
    out = subprocess.run([PDFFONTS, str(pdf)], capture_output=True, text=True, check=True).stdout.splitlines()[2:]
    fonts = {ln.split()[0].split("+")[-1] for ln in out if ln.strip()}
    assert fonts == {"ArialMT", "Arial-BoldMT"}
    png = (HERE / "figures" / "track15a_gate56_audit.png").read_bytes()
    assert png[:8] == b"\x89PNG\r\n\x1a\n" and len(png) > 50_000
    src = (HERE / "make_figure.py").read_text()
    assert "$" not in src and '"font.family": "Arial"' in src and "FuncFormatter" in src


def test_report_sections_and_links():
    report = (HERE / "report.md").read_text()
    for h in ("## Verdict table", "## Release blockers", "## Honest Open Limits", "## Detailed findings",
              "## Lead's added probe"):
        assert h in report
    local = [m for m in re.findall(r"\]\(([^)\s]+)", report) if not m.startswith("https://")]
    assert local and all(m.startswith("file://" + MIRROR) for m in local)


def test_no_raw_data_and_no_audited_imports():
    for p in HERE.rglob("*"):
        if p.is_file() and "__pycache__" not in p.parts:
            assert p.suffix.lower() not in {".fits", ".fit", ".npz", ".npy", ".hdf5", ".h5", ".gwf", ".dat"}
            assert p.stat().st_size < 3_000_000
    pat = re.compile(r"^\s*(?:from|import)\s+([A-Za-z_][\w]*)", re.M)
    for py in HERE.glob("*.py"):
        mods = set(pat.findall(py.read_text()))
        assert not (mods & AUDITED_MODULES), (py.name, mods & AUDITED_MODULES)
