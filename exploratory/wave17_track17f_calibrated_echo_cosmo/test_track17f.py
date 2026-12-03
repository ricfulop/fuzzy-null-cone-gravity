"""Track 17F tests: deliverable hygiene, headline numbers, handoff consistency (every leaf), Lean, mutations.

run: python3 -s -m pytest -p no:cacheprovider -W error -v test_track17f.py
"""
import copy
import json
import math
import os
import subprocess
import sys
from fractions import Fraction
from pathlib import Path

import pytest

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE))
os.environ.setdefault("PYTHONDONTWRITEBYTECODE", "1")

import make_handoff  # noqa: E402
from common import sha256  # noqa: E402

BANNED = bytes([111, 114, 120])
DOSSIER_SHA = {
    "falsifier_dossier_v2.json": "05cc5c9910e634b27614ea06a026d4d0fb9ab4f07aa02d223e28772a7e5c374a",
    "falsifier_dossier_v2_1_addendum.json": "5294eb00da240ff8050d414cb19de12d781b1f1b1c88562a6ed1cf56c8933923",
    "falsifier_dossier_v2_2_addendum.json": "5886a4ae85a567837d551f7393d7786e6e81a1d31ad3ea6d83c7dc8edd2e3d17",
}
LEAN = "/Users/ricfulop/.elan/toolchains/leanprover--lean4---v4.36.0/bin/lean"
PDFFONTS = "/opt/homebrew/bin/pdffonts"


@pytest.fixture(scope="session", autouse=True)
def remove_bytecode():
    yield
    for p in HERE.rglob("*.pyc"):
        p.unlink()
    for d in sorted(HERE.rglob("__pycache__"), key=lambda q: len(q.parts), reverse=True):
        if d.is_dir() and not any(d.iterdir()):
            d.rmdir()


def deliverables():
    return [p for p in HERE.rglob("*") if p.is_file() and "__pycache__" not in p.parts and p.suffix != ".pyc"]


def strict(path):
    def bad(c):
        raise ValueError(f"non-RFC-8259 constant {c} in {path}")
    return json.loads(Path(path).read_text(), parse_constant=bad)


def jload(name):
    return strict(HERE / name)


# ------------------------------------------------------------------------------------------------ hygiene
def test_banned_token_absent_from_files_and_names():
    hits = [str(p.relative_to(HERE)) for p in deliverables()
            if BANNED in p.read_bytes().lower() or BANNED.decode() in p.name.lower()]
    assert hits == []


def test_json_strict_everywhere():
    files = [p for p in deliverables() if p.suffix == ".json"]
    assert len(files) >= 20
    for p in files:
        strict(p)


def test_decisions_tsv_unique_rows_and_ids():
    lines = (HERE / "decisions.tsv").read_text().splitlines()
    assert lines[0].split("\t") == ["id", "topic", "decision", "rationale"]
    assert len(lines) == len(set(lines))
    ids = [ln.split("\t")[0] for ln in lines[1:]]
    assert len(ids) == len(set(ids)) and all(len(ln.split("\t")) == 4 for ln in lines[1:])


def test_thread_caps_and_offline_env():
    text = (HERE / "common.py").read_text()
    for k, v in (("OMP_NUM_THREADS", "2"), ("OPENBLAS_NUM_THREADS", "2"), ("MKL_NUM_THREADS", "2"),
                 ("TORCH_NUM_THREADS", "4"), ("ELAN_OFFLINE", "1"), ("PYTHONDONTWRITEBYTECODE", "1")):
        assert f'("{k}", "{v}")' in text


def test_figures_png_pdf_arial_300dpi():
    pngs = sorted((HERE / "figures").glob("*.png"))
    assert len(pngs) >= 5
    for png in pngs:
        pdf = png.with_suffix(".pdf")
        assert pdf.exists()
        raw = png.read_bytes()
        i = raw.index(b"pHYs")
        ppm = int.from_bytes(raw[i + 4:i + 8], "big")
        assert abs(ppm * 0.0254 - 300) < 1
        out = subprocess.run([PDFFONTS, str(pdf)], capture_output=True, text=True, check=True).stdout.splitlines()[2:]
        fonts = {ln.split()[0].split("+")[-1] for ln in out if ln.strip()}
        assert fonts and fonts <= {"ArialMT", "Arial-BoldMT"}, (pdf.name, fonts)


def test_figure_script_has_no_mathtext():
    assert "$" not in (HERE / "make_figures.py").read_text()


def test_report_structure_and_wording():
    rep = (HERE / "report.md").read_text()
    for label in ("CRITICAL", "MAJOR", "MINOR", "VERIFIED_PASS", "OPEN"):
        assert label in rep
    heads = [ln for ln in rep.splitlines() if ln.startswith("## ")]
    assert heads[-1].strip() == "## Honest Open Limits"
    assert "removing all CMB information" in rep
    assert "dropping the compressed block" not in rep
    assert "Certified" in rep and "Numerical" in rep
    low = rep.lower()
    for phrase in ("principles rule echoes out", "principles rule out echoes", "rules echoes out"):
        assert phrase not in low
    assert "no derived nonzero echo exists within the tested hypothesis class" in low
    for task in ("Task 1", "Task 2", "Task 3", "Task 4"):
        assert task in rep


# ------------------------------------------------------------------------------------------------ pre-registration
def test_dossier_hashes_frozen_and_recorded():
    rows = (HERE / "decisions.tsv").read_text()
    for name, sha in DOSSIER_SHA.items():
        assert sha256(HERE / name) == sha
        assert sha in rows


def test_dossier_bank_and_threshold():
    d = jload("falsifier_dossier_v2.json")
    echo = next(e for e in d["entries"] if e["id"] == "echo_gate_matched_imr_referenced_v2")
    assert echo["thresholds"]["per_event_familywise_p"] == 0.0027
    wz = next(e for e in d["entries"] if e["id"] == "wz_phantom_crossing_AL_free_v2")
    assert wz["thresholds"]["A_L_robust_preference_one_sided_p"] == 0.00135
    assert "linear" in wz["calibration"]["nuisance_treatment"]


# ------------------------------------------------------------------------------------------------ handoff consistency
def leaves(obj, path=()):
    if isinstance(obj, dict):
        for k, v in obj.items():
            yield from leaves(v, path + (k,))
    elif isinstance(obj, list):
        for i, v in enumerate(obj):
            yield from leaves(v, path + (i,))
    else:
        yield path, obj


def mutate(obj, path):
    m = copy.deepcopy(obj)
    ref = m
    for k in path[:-1]:
        ref = ref[k]
    v = ref[path[-1]]
    if isinstance(v, bool):
        ref[path[-1]] = not v
    elif isinstance(v, (int, float)):
        ref[path[-1]] = v * 1.001 + 1e-3
    elif v is None:
        ref[path[-1]] = 0.0
    else:
        ref[path[-1]] = str(v) + "_altered"
    return m


def test_handoff_equals_recomputation():
    assert jload("track17f_handoff.json") == json.loads(json.dumps(make_handoff.build(), allow_nan=False))


def test_every_handoff_leaf_altered_is_detected():
    h = jload("track17f_handoff.json")
    fresh = json.loads(json.dumps(make_handoff.build(), allow_nan=False))
    paths = [p for p, _ in leaves(h)]
    assert len(paths) > 300
    missed = [p for p in paths if mutate(h, p) == fresh]
    assert missed == []


def test_mutation_of_a_result_file_changes_the_headline(monkeypatch):
    real = make_handoff.load

    def fake(name):
        d = real(name)
        if name == "cosmo_fit_results.json":
            d = copy.deepcopy(d)
            k = "C2|DES-SN5YR|AL_free=True"
            d[k]["summary"]["Q"] += 0.5
        return d
    monkeypatch.setattr(make_handoff, "load", fake)
    assert json.loads(json.dumps(make_handoff.build())) != jload("track17f_handoff.json")


# ------------------------------------------------------------------------------------------------ echo numbers
def clopper_pearson(k, n):
    from scipy.stats import beta
    lo = 0.0 if k == 0 else float(beta.ppf(0.025, k, n - k + 1))
    hi = 1.0 if k == n else float(beta.ppf(0.975, k + 1, n - k))
    return lo, hi


def floor_reaches(m, n):
    """Lean RankP: (m+1)/(N+1) <= 27/10000, exact."""
    return Fraction(m + 1, n + 1) <= Fraction(27, 10000)


def test_background_sizes_match_lean_constants():
    bg = jload("echo_background.json")
    assert bg["GW150914"]["n_windows"] == 3740
    assert bg["GW190519_153544"]["n_windows"] == 907
    for ev in bg:
        assert bg[ev]["n_windows"] >= 370 and floor_reaches(0, bg[ev]["n_windows"])
    assert not floor_reaches(0, 369)
    inj = jload("echo_injections.json")
    assert inj["GW190519_153544"]["secondary_transient_vetoed"]["calibration_windows"] == 887   # Lean: vetoed floor


def test_echo_onsource_arithmetic():
    on = jload("echo_onsource.json")
    n_checked = 0
    for ev, per in on.items():
        for an, o in per.items():
            if o.get("vetoed"):
                continue
            n = o["calibration_windows"]
            for fam, f in o["families"].items():
                assert f["n_pool"] == n + 1
                assert math.isclose(f["P"], f["count"] / f["n_pool"], rel_tol=1e-12)
                lo, hi = clopper_pearson(f["count"], f["n_pool"])
                assert math.isclose(f["P_CI95"][0], lo, abs_tol=1e-12) and math.isclose(f["P_CI95"][1], hi, rel_tol=1e-9)
                assert math.isclose(f["sidak"], 1 - (1 - f["min_row_p"]) ** f["n_rows"], rel_tol=1e-9)
                assert f["sidak"] <= f["bonferroni"] + 1e-15
                n_checked += 1
            for fam, fl in o["attainable_floor"].items():
                m = fl["distinct_row_maximizers"]
                assert math.isclose(fl["P_if_onsource_wins_one_row"], (m + 1) / (n + 1), rel_tol=1e-12)
            for r in o["rows"]:
                k = round(r["p_row"] * (n + 1)) - 1
                assert 0 <= k <= n and math.isclose(r["p_row"], (k + 1) / (n + 1), rel_tol=1e-12)
    assert n_checked >= 4


def test_echo_combined_sidak():
    res = jload("echo_results.json")
    on = jload("echo_onsource.json")
    for an, a in res["analyses"].items():
        for fam, c in a["combined"].items():
            ps = [on[ev][an]["families"][fam]["P"] for ev in on if not on[ev][an].get("vetoed")]
            assert math.isclose(c["sidak_two_event"], 1 - (1 - min(ps)) ** 2, rel_tol=1e-12)


def test_echo_floor_flags_follow_lean_rule():
    h = jload("track17f_handoff.json")
    for an, a in h["echo"]["analyses"].items():
        for ev, e in a["events"].items():
            if e["vetoed"]:
                continue
            assert e["floor_reaches_0p0027"] == floor_reaches(e["distinct_row_maximizers"], e["calibration_windows"])


def test_injection_floors_reported_for_every_searchable_row():
    inj = jload("echo_injections.json")
    bank = jload("echo_background.json")
    for ev in inj:
        searchable = {r["id"] for r in bank[ev]["rows"]}
        for an, w in inj[ev].items():
            assert {r["id"] for r in w["rows"]} == searchable
            assert w["n_per_row"] == 60 and len(w["alphas"]) == 15
            for r in w["rows"]:
                assert r["false_positive_rate_alpha0"] <= 0.05


# ------------------------------------------------------------------------------------------------ cosmology numbers
def test_cosmology_constraints_and_Q():
    fits = jload("cosmo_fit_results.json")
    n = 0
    for k, f in fits.items():
        if "summary" not in f:
            continue
        cpl = f["CPL"]["chi2"]
        assert math.isclose(f["summary"]["Q"], f["nonphantom"]["chi2"] - cpl, abs_tol=1e-9)
        for m in ("nonphantom", "freezing", "thawing", "LCDM"):
            assert f[m]["chi2"] >= cpl - 0.05, (k, m)
        w0, wa = f["nonphantom"]["w0_wa"]
        assert w0 >= -1 - 1e-9 and w0 + wa >= -1 - 1e-9
        w0, wa = f["freezing"]["w0_wa"]
        assert w0 >= -1 - 1e-9 and wa >= -1e-9
        w0, wa = f["thawing"]["w0_wa"]
        assert w0 >= -1 - 1e-9 and wa <= 1e-9 and w0 + wa >= -1 - 1e-9
        assert 0.6 <= f["LCDM"]["A_L"] <= 1.8
        n += 1
    assert n >= 15


def test_C1_lcdm_continuity_with_x16f():
    f = jload("cosmo_fit_results.json")["C1|DES-SN5YR|AL_free=True"]["LCDM"]
    assert abs(f["chi2"] - 2256.2372) < 0.05
    assert abs(f["A_L"] - 1.18559) < 0.002


def test_calibration_arithmetic():
    from scipy.stats import norm
    cal = jload("cosmo_calibration_results.json")
    assert cal["_settings"]["nsim"] == 20000
    assert "linear" in cal["_settings"]["nuisance_treatment"]
    n = 0
    for k, c in cal.items():
        if k.startswith("_"):
            continue
        assert len(c["nulls"]) >= 9
        for name, v in c["nulls"].items():
            for lab in ("Q_exact", "Q_emulator"):
                e = v[lab]
                assert math.isclose(e["p"], (e["exceed"] + 1) / 20001, rel_tol=1e-12)
                lo, hi = clopper_pearson(e["exceed"], 20000)
                assert math.isclose(e["p95"][0], lo, abs_tol=1e-12) and math.isclose(e["p95"][1], hi, rel_tol=1e-9)
                assert math.isclose(e["z_one_sided"], float(norm.isf(e["p"])), rel_tol=1e-9)
        sup = max(c["nulls"], key=lambda q: c["nulls"][q]["Q_exact"]["p"])
        assert c["sup_p"] == c["nulls"][sup]["Q_exact"]
        n += 1
    assert n >= 15


def registered_rule(ps):
    """Dossier v2 wz entry, restated independently of make_handoff.decide."""
    ps = list(ps)
    if any(p <= 0.00135 for p in ps):
        return "preference"
    if all(p > 0.0228 for p in ps):
        return "falsified"
    return "undetermined"


def label(decision):
    return ("preference" if decision.startswith("A_L-robust preference for phantom")
            else "falsified" if decision == "A_L-robust preference falsified"
            else "undetermined" if decision.startswith("undetermined") else decision)


def test_registered_decision_rule():
    h = jload("track17f_handoff.json")
    combos = h["cosmology"]["combinations"]
    assert set(h["cosmology_registered_decisions"]) == {"DES-SN5YR", "Pantheon+", "Union3"}
    for sn, d in h["cosmology_registered_decisions"].items():
        rows = {c: combos[f"{c}|{sn}"] for c in d["independent_combinations"]}
        assert "C1" not in rows and len(rows) >= 4
        assert d["sup_p"] == {c: r["sup_p"] for c, r in rows.items()}
        assert label(d["decision"]) == registered_rule(d["sup_p"].values())
        assert label(d["decision_conservative"]) == registered_rule(d["conservative_sup_p"].values())
        lo = registered_rule(r["sup_p_95"][0] for r in rows.values())
        hi = registered_rule(r["sup_p_95"][1] for r in rows.values())
        assert (label(d["decision_at_95_lower_ends"]), label(d["decision_at_95_upper_ends"])) == (lo, hi)
        assert d["resolved_by_registered_monte_carlo"] == (lo == hi)
        if "decision_supplement_200k" in d:
            sup = {c: r["supplement_200k"] for c, r in rows.items()}
            assert label(d["decision_supplement_200k"]) == registered_rule(v["sup_p"] for v in sup.values())
            lo2 = registered_rule(v["sup_p95"][0] for v in sup.values())
            hi2 = registered_rule(v["sup_p95"][1] for v in sup.values())
            assert d["resolved_by_supplement_monte_carlo"] == (lo2 == hi2)


def test_supplement_arithmetic_and_role():
    from scipy.stats import norm
    sup = jload("cosmo_calibration_supplement.json")
    cal = jload("cosmo_calibration_results.json")
    n = sup["_settings"]["nsim"]
    assert n == 200000 and sup["_settings"]["seed"] != cal["_settings"]["seed"]
    assert "supplementary" in sup["_settings"]["note"]
    k = 0
    for key, e in sup.items():
        if key.startswith("_"):
            continue
        for box in ("full_box", "inner_box"):
            for lab in ("Q_exact", "Q_emulator"):
                v = e[box][lab]
                assert math.isclose(v["p"], (v["exceed"] + 1) / (n + 1), rel_tol=1e-12)
                lo, hi = clopper_pearson(v["exceed"], n)
                assert math.isclose(v["p95"][0], lo, abs_tol=1e-12) and math.isclose(v["p95"][1], hi, rel_tol=1e-9)
                assert math.isclose(v["z_one_sided"], float(norm.isf(v["p"])), rel_tol=1e-9)
        assert e["Q_exact_fit"] == cal[key]["Q_exact_fit"]
        assert 0 <= e["exceedances_with_cpl_min_on_grid_edge"] <= e["full_box"]["Q_exact"]["exceed"]
        k += 1
    assert k >= 15


def test_robustness_shifts_recorded():
    rob = jload("cosmo_robustness_results.json")
    want = {f"{c}|{sn}" for c in ("C1", "C2", "C3", "C4", "C5") for sn in ("DES-SN5YR", "Pantheon+", "Union3")}
    assert want <= set(rob)
    assert all(set(rob[k]["variants"]) == {"accuracy_boost_2", "recfast_planck"} for k in want)
    for c, v in rob.items():
        if c.startswith("_"):
            continue
        for name, x in v["variants"].items():
            dq = (x["chi2"]["nonphantom"] - x["chi2"]["CPL"]) - (v["fit_settings"]["nonphantom"] - v["fit_settings"]["CPL"])
            assert math.isclose(dq, x["dQ_first_order"], abs_tol=1e-9), (c, name)


def test_runnable_reference_values():
    ref = jload("cosmo_reference.json")
    per = jload("cosmo_reference_period_camb.json")
    assert ref["camspec_npipe"]["CamSpec_NPIPE_TTTEEE"]["pass"]
    assert ref["pr4_lensing"]["PlanckPR4Lensing"]["pass"]
    assert ref["plik_lite"]["TTTEEE"]["pass"]
    assert all(ref["supernovae"][s]["pass"] for s in ("Union3", "DES-SN5YR", "Pantheon+"))
    assert per["camb_version"] == "1.5.9"
    assert per["act_dr6_cmbonly"]["ACT_TTTEEE_lnL"]["pass"]
    assert per["act_dr6_lensing"]["act_baseline_with_corrections"]["pass"]
    assert "HiLLiPoP/LoLLiPoP (Planck PR4)" in ref["not_attempted"]


def test_bao_entry_headline():
    b = jload("track17f_handoff.json")["bao_z0p934"]
    assert math.isclose(b["residual_sigma"], (b["desi_dr2_DM_over_rd"] - b["frozen_LCDM_DM_over_rd"])
                        / math.hypot(b["desi_dr2_sigma"], b["sigma_pred"]), rel_tol=1e-3)   # inputs rounded to 6 figures


# ------------------------------------------------------------------------------------------------ Lean
def test_lean_record():
    v = jload("lean_verification.json")
    assert v["pass"] and v["exit_code"] == 0 and v["warnings"] == 0 and v["errors"] == 0
    assert not v["sorry_in_source"] and not v["native_decide_in_source"]
    assert v["source_sha256"] == sha256(HERE / "lean" / "Track17FArithmetic.lean")
    assert all(set(a) <= {"propext", "Classical.choice", "Quot.sound"} for a in v["axioms"].values())
    assert v["mutations_killed"] == len(v["mutations"]) >= 3


def test_lean_compiles_and_a_live_mutation_fails():
    src = (HERE / "lean" / "Track17FArithmetic.lean").read_text()
    env = dict(os.environ, ELAN_OFFLINE="1")
    ok = subprocess.run([LEAN, "--stdin"], input=src, capture_output=True, text=True, env=env)
    assert ok.returncode == 0 and "warning" not in ok.stdout and "sorry" not in ok.stdout
    bad = src.replace("RankP m 907 ↔ m ≤ 1", "RankP m 907 ↔ m ≤ 2")
    assert bad != src
    r = subprocess.run([LEAN, "--stdin"], input=bad, capture_output=True, text=True, env=env)
    assert r.returncode != 0 and "error" in r.stdout


def test_python_matches_lean_thresholds():
    assert min(n for n in range(1000) if floor_reaches(0, n)) == 370
    assert max(m for m in range(20) if floor_reaches(m, 907)) == 1
    assert max(m for m in range(50) if floor_reaches(m, 3740)) == 9
    assert max(m for m in range(20) if floor_reaches(m, 887)) == 1
    assert max(k for k in range(200) if Fraction(k + 1, 20001) <= Fraction(27, 10000)) == 53
    assert max(k for k in range(100) if Fraction(k + 1, 20001) <= Fraction(135, 100000)) == 26
    assert max(k for k in range(1000) if Fraction(k + 1, 200001) <= Fraction(135, 100000)) == 269
    assert max(k for k in range(10000) if Fraction(k + 1, 200001) <= Fraction(228, 10000)) == 4559
    p = Fraction(13509, 10 ** 7)
    assert 1 - (1 - p) ** 2 <= Fraction(27, 10000) < 1 - (1 - Fraction(13510, 10 ** 7)) ** 2
