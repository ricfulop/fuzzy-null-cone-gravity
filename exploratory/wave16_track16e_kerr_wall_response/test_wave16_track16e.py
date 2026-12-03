"""Wave 16 Track 16E tests: hygiene, headline numbers and live mutations.

Run from this folder:  pytest -p no:cacheprovider -W error -v test_wave16_track16e.py
"""
from __future__ import annotations

import ast
import json
import math
import os
import shutil
import struct
import subprocess

import numpy as np
import pytest

HERE = os.path.dirname(os.path.abspath(__file__))
BANNED = chr(111) + chr(114) + chr(120)
PDFFONTS = "/opt/homebrew/bin/pdffonts"
FIGS = ["fig1_exterior_validation", "fig2_wall_families", "fig3_kerr_loop_gain", "fig4_echo_time_domain",
        "fig5_epsilon_scan", "fig6_nonuniqueness"]


def _purge_bytecode():
    for root, dirs, files in os.walk(HERE):
        for d in list(dirs):
            if d == "__pycache__":
                shutil.rmtree(os.path.join(root, d), ignore_errors=True)
                dirs.remove(d)
        for f in files:
            if f.endswith(".pyc"):
                os.remove(os.path.join(root, f))


@pytest.fixture(scope="session", autouse=True)
def _bytecode_teardown():
    yield
    _purge_bytecode()


@pytest.fixture(autouse=True)
def _in_folder(monkeypatch):
    monkeypatch.chdir(HERE)


def _reject(c):
    raise ValueError("non-finite JSON constant " + c)


def load(rel):
    with open(os.path.join(HERE, rel)) as fh:
        return json.loads(fh.read(), parse_constant=_reject)


def project_files():
    out = []
    for root, dirs, files in os.walk(HERE):
        dirs[:] = [d for d in dirs if d != "__pycache__"]
        out += [os.path.join(root, f) for f in files if not f.endswith(".pyc")]
    return out


# ================================================================================================
# hygiene
# ================================================================================================
def test_no_banned_token_in_any_file_or_name():
    hits = []
    for p in project_files():
        if BANNED in os.path.relpath(p, HERE).lower():
            hits.append(p)
        with open(p, "rb") as fh:
            if BANNED.encode() in fh.read().lower():
                hits.append(p)
    assert hits == []


def test_python_identifiers_free_of_banned_token():
    for p in project_files():
        if p.endswith(".py"):
            with open(p) as fh:
                tree = ast.parse(fh.read())
            names = {n.id for n in ast.walk(tree) if isinstance(n, ast.Name)}
            names |= {n.name for n in ast.walk(tree) if isinstance(n, (ast.FunctionDef, ast.ClassDef))}
            assert not [n for n in names if BANNED in n.lower()], p


def test_imports_are_local_or_standard_scientific():
    allowed = {"__future__", "ast", "json", "math", "os", "shutil", "struct", "subprocess", "sys", "time",
               "tempfile", "numpy", "scipy", "mpmath", "matplotlib", "pytest",
               "kerr_core", "teukolsky_radial", "wall_model", "echo", "run_templates", "exterior_grid",
               "validate_exterior", "run_wall_checks", "run_scans", "lean_mutations", "make_figures"}
    for p in project_files():
        if p.endswith(".py"):
            with open(p) as fh:
                tree = ast.parse(fh.read())
            for n in ast.walk(tree):
                if isinstance(n, ast.Import):
                    mods = [a.name.split(".")[0] for a in n.names]
                elif isinstance(n, ast.ImportFrom):
                    mods = [(n.module or "").split(".")[0]]
                else:
                    continue
                assert set(mods) <= allowed, (p, mods)


def test_all_json_strict():
    files = [p for p in project_files() if p.endswith(".json")]
    assert len(files) >= 15
    for p in files:
        with open(p) as fh:
            json.loads(fh.read(), parse_constant=_reject)


def test_decisions_tsv_unique_and_well_formed():
    with open(os.path.join(HERE, "decisions.tsv")) as fh:
        rows = [ln.rstrip("\n").split("\t") for ln in fh if ln.strip()]
    assert rows[0] == ["id", "phase", "decision", "why", "evidence", "result"]
    body = rows[1:]
    assert all(len(r) == 6 for r in body)
    assert len({tuple(r) for r in body}) == len(body)
    ids = [r[0] for r in body]
    assert len(set(ids)) == len(ids)
    assert ids == [f"D{i:02d}" for i in range(1, len(ids) + 1)]
    assert "phase convention" in dict((r[0], r[2]) for r in body)["D07"].lower()


@pytest.mark.parametrize("name", FIGS)
def test_figure_fonts_arial_only(name):
    assert os.path.exists(PDFFONTS)
    out = subprocess.run([PDFFONTS, os.path.join(HERE, "figures", name + ".pdf")], capture_output=True,
                         text=True, check=True).stdout.splitlines()[2:]
    fonts = {ln.split()[0].split("+")[-1] for ln in out if ln.strip()}
    assert fonts and fonts <= {"ArialMT", "Arial-BoldMT"}, fonts


@pytest.mark.parametrize("name", FIGS)
def test_figure_png_300_dpi(name):
    with open(os.path.join(HERE, "figures", name + ".png"), "rb") as fh:
        data = fh.read()
    assert data[:8] == b"\x89PNG\r\n\x1a\n"
    width = struct.unpack(">I", data[16:20])[0]
    assert width == 2100  # 7.0 in at 300 dpi
    i = data.index(b"pHYs")
    ppm_x, ppm_y, unit = struct.unpack(">IIB", data[i + 4:i + 13])
    assert unit == 1 and abs(ppm_x / 39.3701 - 300) < 1 and ppm_x == ppm_y


def test_figure_script_has_no_mathtext():
    with open(os.path.join(HERE, "make_figures.py")) as fh:
        src = fh.read()
    assert "$" not in src
    assert '"font.sans-serif": ["Arial"]' in src


def test_report_structure():
    with open(os.path.join(HERE, "report.md")) as fh:
        rep = fh.read()
    for t in ("T1", "T2", "T3", "T4", "T5"):
        assert f"| {t} " in rep
    for lab in ("CRITICAL", "MAJOR", "MINOR", "VERIFIED_PASS", "OPEN"):
        assert lab in rep
    heads = [ln for ln in rep.splitlines() if ln.startswith("## ")]
    assert heads[-1].strip() == "## Honest Open Limits"
    assert "Certified" in rep and "Numerical" in rep


# ================================================================================================
# headline numbers: exterior
# ================================================================================================
def test_qnm_validation_file():
    q = load("data/qnm_validation.json")
    assert q["all_pass"] and q["tolerance_rel"] == 1e-6
    assert len(q["rows"]) >= 3 and len({r["a"] for r in q["rows"]}) == len(q["rows"])
    assert max(r["rel_err"] for r in q["rows"]) < 1e-7
    assert all(" p. " in r["source"] and "Table" in r["source"] for r in q["rows"])


def test_qnm_live_recomputation():
    import kerr_core as kc
    q = load("data/qnm_validation.json")
    row = [r for r in q["rows"] if r["a"] == 0.68965517][0]
    pub = complex(*row["published"])
    w, info = kc.qnm_leaver(0.68965517, 2, 2, guess=pub, nterms=300, dps=25)
    assert abs(complex(w) - pub) / abs(pub) <= 1e-6


def test_greybody_low_frequency_validation():
    g = load("data/greybody_validation.json")
    assert g["all_pass"] and "p. 62" in g["source"]
    for a in (0.0, 0.69, 0.9):
        rr = sorted([r for r in g["rows"] if r["a"] == a], key=lambda r: r["omega"])
        assert len(rr) >= 3
        assert rr[0]["rel_dev"] <= 0.02
        assert all(x["rel_dev"] < y["rel_dev"] for x, y in zip(rr, rr[1:]))
        slope = [r["rel_dev_over_omega"] for r in rr]
        assert max(slope) / min(slope) < 1.2  # deviation is the O(omega) next order


def test_zmax_matches_maggio_thresholds():
    z = {r["a"]: r["Z_max"] for r in load("data/zmax_validation.json")["rows"]}
    assert 0.002 <= z[0.7] <= 0.004 and 0.04 <= z[0.9] <= 0.08
    assert z[0.69] < z[0.7] < z[0.79] < z[0.9]


@pytest.mark.parametrize("tag,tol", [("a0p69", 1e-15), ("a0p79", 1e-15), ("a0teuk", 1e-15), ("a0rw", 1e-15),
                                     ("holdout_a0p69", 1e-15), ("holdout_a0p79", 1e-15)])
def test_grid_flux_conservation(tag, tol):
    m = load(f"data/bh_grid_{tag}.json")["meta"]
    assert m["max_cons_inf"] <= tol and m["max_cons_bh"] <= tol and m["dps"] == 32


def test_teukolsky_vs_regge_wheeler_at_a0():
    t, r = load("data/bh_grid_a0teuk.json")["rows"], load("data/bh_grid_a0rw.json")["rows"]
    assert [x["omega"] for x in t] == [x["omega"] for x in r]
    dR = max(abs(abs(complex(*x["R_bh"])) - abs(complex(*y["R_bh"]))) for x, y in zip(t, r))
    dG = max(abs(x["greybody"] - y["greybody"]) / abs(y["greybody"]) for x, y in zip(t, r) if y["greybody"] != 0)
    assert dR < 2e-6 and dG < 1e-12


def test_holdout_interpolation_errors():
    h = load("data/holdout_errors.json")
    for tag in ("a0p69", "a0p79"):
        assert h[tag]["max_R_abs_err"] < 1e-6 and h[tag]["max_T_abs_err"] < 1e-6


def test_coupling_field_convention_measured():
    c = load("data/convention_check.json")
    assert c["max_abs_R_modulus_diff"] < 2e-6
    for r in c["rows"]:
        assert abs(r["rms_teuk"] - r["rms_rw"]) / r["rms_rw"] < 1e-6


# ================================================================================================
# headline numbers: wall model
# ================================================================================================
def test_wall_checks_file():
    w = load("data/wall_checks.json")
    assert w["all_families_pass"] and len(w["families"]) == 14 and all(f["pass"] for f in w["families"])
    assert w["tolerances"]["passivity"] == 0.0 and w["tolerances"]["kms"] == 1e-10
    assert w["drude_kernel"]["max_abs_t_negative"] < 1e-4
    pw = w["paley_wiener"]
    assert all(abs(r["boltzmann_numeric"] - r["boltzmann_closed_form"]) < 1e-9 for r in pw["rows"])
    vals = [r["boltzmann_closed_form"] for r in pw["rows"]]
    assert all(x < y for x, y in zip(vals, vals[1:]))
    assert 0.13 < pw["max_abs_modulus_diff_C_vs_boltzmann_on_pm3p4"] < 0.15
    assert w["discrete_bath"]["monotone_convergence"]
    assert max(r["max_abs_vs_continuum_at_w_plus_i_eta"] for r in w["discrete_bath"]["rows"]) < 1e-8


def _catalog():
    import kerr_core as kc
    import wall_model as wm
    return wm.family_catalog(kc.hawking_temperature(0.69)), kc.hawking_temperature(0.69)


def _passive(fam, w):
    import echo
    Z = fam.Z(w)
    return bool(np.min(np.real(Z)) >= 0.0 and np.max(np.abs(echo.wall_R(fam, w))) <= 1.0 + 1e-12)


def test_passivity_live_all_families():
    cat, _ = _catalog()
    w = np.concatenate([np.linspace(-1.5, 1.5, 3001), [-0.2001, -0.1999, 0.0499, 0.0501]])
    w = w[np.abs(w) > 1e-9]
    assert all(_passive(f, w) for f in cat)


def test_kms_live_all_families():
    import wall_model as wm
    cat, T = _catalog()
    w = np.linspace(-0.6, 0.6, 241)
    w = w[np.abs(w) > 1e-9]
    for f in cat:
        r = wm.kms_fdt_check(f, T, w)
        assert r["kms_ratio_max_rel_err"] < 1e-10 and r["fdt_max_rel_err"] < 1e-10
        assert r["min_G_greater"] >= 0 and r["min_G_lesser"] >= 0


# ================================================================================================
# headline numbers: echo template, scans, stability
# ================================================================================================
def test_template_validation_block():
    t = load("echo_template.json")
    v = t["validation"]
    assert v["strict_json_roundtrip"] and v["problems"] == [] and v["n_parameter_sets"] == 112
    assert v["status_counts"] == {"valid": 80, "unstable_ergoregion": 24, "no_echo": 8}
    assert all(len(p["echoes"]) == 3 for p in t["parameter_sets"])
    assert t["epsilons"] == [1e-10, 1e-20, 1e-40, 1e-80]


def _set(t, rem, label, eps):
    return [p for p in t["parameter_sets"] if p["remnant"] == rem and p["label"] == label and p["epsilon"] == eps][0]


def test_headline_first_echo_delays():
    t = load("echo_template.json")
    d1 = _set(t, "GW150914", "A_ohmic(gamma=0.1)", 1e-80)["echoes"][0]["delay_s_detector"]
    d2 = _set(t, "GW190519_153544", "A_ohmic(gamma=0.1)", 1e-80)["echoes"][0]["delay_s_detector"]
    assert abs(d1 - 0.2925) < 0.01  # Abedi et al. 2017 Eq. (6): 0.2925 s
    assert 0.69 < d2 < 0.71


def test_template_live_recomputation_one_set():
    import echo
    import kerr_core as kc
    from run_templates import QNM_GUESS
    import wall_model as wm
    t = load("echo_template.json")
    ref = _set(t, "GW150914", "B_drude(gamma=0.5, W=1)", 1e-40)
    info = echo.remnant_info("GW150914")
    bh = echo.BHInterp(info["grid"])
    w220, _ = kc.qnm_leaver(info["a"], 2, 2, guess=QNM_GUESS["GW150914"], nterms=300, dps=25)
    eng = echo.EchoEngine(bh, w220)
    ech = eng.template(wm.Drude(gamma=0.5, W=1.0), float(kc.rstar_wall(1e-40, info["a"])))
    for e, r in zip(ech, ref["echoes"]):
        assert abs(e["delay_M"] - r["delay_M"]) < 1e-9 and abs(e["amplitude"] - r["amplitude"]) < 1e-9
        assert abs(e["phase_rad"] - r["phase_rad"]) < 1e-9


def test_phase_delay_locking():
    es = load("data/eps_scan.json")
    for name in ("GW150914", "GW190519_153544"):
        for lab, lk in es[name]["locking"].items():
            assert lk["phase_minus_2mOmegaH_rstar_range_rad"] < 1e-4
            lo, hi = lk["delay_minus_2abs_rstar_range_M"]
            assert hi - lo < 1e-3 and 3.0 < lo < 10.0
            a0, a1 = lk["amplitude_range"]
            assert (a1 - a0) / a1 < 1e-10


def test_ohmic_closed_form_and_stability_window():
    fs = load("data/family_spread.json")
    for name, s_ref in (("GW150914", 1.0011746), ("GW190519_153544", 1.0053189)):
        d = fs[name]
        assert abs(d["sup_abs_R_bh"] - s_ref) < 1e-6
        s = d["sup_abs_R_bh"]
        assert abs(d["gamma_min"] - (s - 1) / (s + 1)) < 1e-15 and abs(d["gamma_max"] * d["gamma_min"] - 1) < 1e-12
        assert d["max_closed_form_rel_err"] < 1e-12


def test_stability_classes_in_template():
    t = load("echo_template.json")
    for p in t["parameter_sets"]:
        lab = p["label"]
        if lab == "A_ohmic(gamma=0)" or p["family"] == "D_gapped":
            assert p["status"] == "unstable_ergoregion", p["id"]
            assert 1e4 < p["stability"]["efold_time_M"] < 1e6
        elif lab == "A_ohmic(gamma=1)":
            assert p["status"] == "no_echo"
        else:
            assert p["status"] == "valid" and p["stability"]["sup_absL"] < 1.0, p["id"]


def test_lean_status():
    s = load("data/lean_status.json")
    b = s["baseline"]
    assert b["returncode"] == 0 and b["n_theorems"] == 21 and b["axioms_within_standard"]
    assert b["warnings"] == 0 and b["sorry"] == 0 and b["native_decide"] == 0
    assert s["live_mutations"] == len(s["mutations"]) == 8
    assert all(m["rejected"] and "error" in m["first_error"] for m in s["mutations"])



def test_dissipation_floor_matches_numerical_stability():
    """Lean stability_needs_dissipation: a stable wall needs g(wt) > gamma_min(w) wherever |R_bh| > 1.
    Every valid catalog set satisfies it on the superradiant band; every family D set violates it."""
    import echo
    import wall_model as wm
    info = echo.remnant_info("GW150914")
    bh = echo.BHInterp(info["grid"])
    w = np.linspace(bh.wmin, bh.mO - 1e-6, 4000)
    R = np.abs(bh(w)[0])
    sel = R > 1.0
    gmin = (R[sel] - 1) / (R[sel] + 1)
    assert sel.sum() > 1000
    t = load("echo_template.json")
    for f in wm.family_catalog(info["T_H"]):
        st = _set(t, "GW150914", f.label(), 1e-80)["status"]
        ok = bool(np.all(np.asarray(f.g(w[sel] - bh.mO)) > gmin))
        if st == "valid":
            assert ok, f.label()
        if f.name == "D_gapped" or f.label() == "A_ohmic(gamma=0)":
            assert not ok, f.label()


# ================================================================================================
# live mutations: each check must reject a deliberately broken input
# ================================================================================================
def test_mutation_rejected48_breaks_flux_conservation():
    import teukolsky_radial as tr
    p = tr.teukolsky_problem(0.9, 0.5, -2, 2, 2)
    amps = tr.solve_amplitudes(p)
    good, bad = tr.smatrix(p, amps, "BCP96"), tr.smatrix(p, amps, "rejected48")
    assert float(abs(good["cons_inf"])) < 1e-20 and float(abs(good["cons_bh"])) < 1e-20
    assert float(abs(bad["cons_inf"])) > 0.2 and float(abs(bad["cons_bh"])) > 0.2


def test_mutation_active_wall_fails_passivity():
    import wall_model as wm

    class ActiveDrude(wm.Drude):
        def Z(self, w):
            return -super().Z(w)

    w = np.linspace(-1.5, 1.5, 3001)
    assert _passive(wm.Drude(gamma=0.5, W=1.0), w)
    assert not _passive(ActiveDrude(gamma=0.5, W=1.0), w)


def test_mutation_wrong_temperature_breaks_kms():
    import wall_model as wm
    cat, T = _catalog()
    w = np.linspace(-0.6, 0.6, 241)
    w = w[np.abs(w) > 1e-9]
    f = [c for c in cat if c.label() == "B_drude(gamma=0.5, W=1)"][0]
    Gg, Gl = wm.wightman(f, w, 1.1 * T)
    err = np.max(np.abs(Gl / Gg - np.exp(-w / T)) / np.exp(-w / T))
    assert err > 0.1


def test_mutation_phase_locking_wrong_sign_detected():
    es = load("data/eps_scan.json")
    name = "GW150914"
    rows = [r for r in es[name]["rows"] if r["family"] == "A_ohmic(gamma=0.1)"]
    ph = np.array([r["phase_rad"] for r in rows])
    rs = np.array([r["rstar_wall_M"] for r in rows])
    mO = es[name]["m_Omega_H"]
    good = np.unwrap(np.angle(np.exp(1j * (ph - 2 * mO * rs))))
    bad = np.unwrap(np.angle(np.exp(1j * (ph + 2 * mO * rs))))
    assert np.ptp(good) < 1e-4 and np.ptp(bad) > 1.0


def test_mutation_stability_window_edges():
    import echo
    import kerr_core as kc
    import wall_model as wm
    fs = load("data/family_spread.json")
    info = echo.remnant_info("GW150914")
    bh = echo.BHInterp(info["grid"])
    rsw = float(kc.rstar_wall(1e-80, info["a"]))
    g0 = fs["GW150914"]["gamma_min"]
    assert echo.stability(bh, wm.Ohmic(gamma=0.98 * g0), rsw)["ergoregion_unstable"]
    assert not echo.stability(bh, wm.Ohmic(gamma=1.02 * g0), rsw)["ergoregion_unstable"]


def test_mutation_lean_live():
    import lean_mutations as lm
    with open(lm.SRC) as fh:
        src = fh.read()
    rc, out = lm.compile_text(src)
    assert rc == 0 and "sorry" not in out and "warning" not in out
    name, old, new = [m for m in lm.MUTATIONS if m[0] == "kms_ratio_dropped_q"][0]
    rc_m, _ = lm.compile_text(src.replace(old, new))
    assert rc_m != 0
