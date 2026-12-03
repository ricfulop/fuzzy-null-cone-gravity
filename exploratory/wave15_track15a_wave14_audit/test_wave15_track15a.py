"""Tests for the Wave 15 Track 15A audit of Wave 14 Gates 0-6.

Run from this folder:
    OMP_NUM_THREADS=2 OPENBLAS_NUM_THREADS=2 MKL_NUM_THREADS=2 ELAN_OFFLINE=1 PYTHONDONTWRITEBYTECODE=1 \
        python3 -m pytest -q -p no:cacheprovider -W error test_wave15_track15a.py

The physics tests recompute their numbers (independent kernels, exact
rational arithmetic, live Lean); they read the audited commits only as data,
from the byte mirrors under the scratch-db17dab4 artifacts folder.
"""

import csv
import hashlib
import json
import os
import re
import subprocess
import sys
import tempfile
from fractions import Fraction as F
from pathlib import Path

import numpy as np
import pytest

HERE = Path(__file__).resolve().parent
ART = Path("/Users/ricfulop/.local/share/openresearch/files/scratch-db17dab4")
G2_MIRROR = ART / "wave14-gate2-1loop-dispersion-2026-12-02"
G0_MIRROR = ART / "wave14-gate0-hardening-and-dispatch-2026-12-02"
LEAN = "/Users/ricfulop/.elan/toolchains/leanprover--lean4---v4.36.0/bin/lean"
BANNED = chr(111) + chr(114) + chr(120)
TAXONOMY = {"CRITICAL", "MAJOR", "MINOR", "VERIFIED_PASS", "PENDING_LIVE"}
sys.dont_write_bytecode = True
sys.path.insert(0, str(HERE / "gate2"))


def _repo():
    try:
        top = subprocess.run(["git", "-C", str(HERE), "rev-parse", "--show-toplevel"], capture_output=True,
                             text=True, check=True).stdout.strip()
        return top
    except (subprocess.CalledProcessError, FileNotFoundError):
        return "/Users/ricfulop/OpenResearch/fuzzy-null-cone-gravity"


@pytest.fixture(scope="session", autouse=True)
def _no_bytecode_left_behind():
    yield
    for p in HERE.rglob("*.pyc"):
        p.unlink()
    for d in sorted(HERE.rglob("__pycache__"), reverse=True):
        try:
            d.rmdir()
        except OSError:
            pass


@pytest.fixture(scope="module")
def y4():
    cert = json.loads((G2_MIRROR / "certificate_results.json").read_text())
    return np.array([float(F(v)) for v in cert["bounds"]["refine4"]["y"]]), cert


# ----------------------------------------------------------------------------- Gate 2
def test_gate2_independent_rows_reproduce_certified_integers(y4):
    import g2_kernels as K
    y, cert = y4
    p, w = K.p_quadrature()
    phi = K.smearing_matrix(p, w)
    x, dx = K.mass_grid(1)
    spins = K.spin_set(1)
    L = K.same_helicity_rows(x, max(spins), phi, p) @ y
    # first published rows are the J = 0 same-helicity scalars on the 1x masses
    a_pub = np.array(cert["bounds"]["refine1"]["a"][:len(x)], float) / cert["scale"]
    assert np.max(np.abs(L[0] - a_pub)) < 1e-12
    V = K.contact_rows(phi, p)
    assert np.max(np.abs(y @ V)) < 1e-15


def test_gate2_published_separator_turns_negative_beyond_grid_spin(y4):
    import g2_kernels as K
    y, _ = y4
    p, w = K.p_quadrature()
    phi = K.smearing_matrix(p, w)
    a = K.same_helicity_rows(np.array([1.0]), 200, phi, p)[:, 0, :] @ y
    assert a[96] > 5e-4 and a[110] > 1e-4          # inside the published 8x support: positive
    assert a[130] < -3e-4 and a[200] < -1e-3       # beyond it: negative, cf3-dominated
    x, dx = K.mass_grid(4)
    aL = K.same_helicity_rows(x, 150, phi, p) @ y
    aO = K.opposite_helicity_rows(x, 150, phi, p) @ y
    J = np.arange(151)
    caps = K.cap(J[:, None], dx[None, :], x[None, :])
    budget = (np.where((J % 2 == 0)[:, None], np.maximum(0, -aL) * caps, 0).sum()
              + np.where((J >= 4)[:, None], np.maximum(0, -aO) * caps, 0).sum())
    assert budget > 100 * 0.0449                     # exceeds the certified deficit by > 100x


def test_gate2_complete_spin_system_has_exact_rational_feasible_point():
    import g2_exact_feasible as X
    r = X.certify(1, 150, prule="gate2", verbose=False)
    assert r["ok"] and r["equalities_exact"] and r["scalars_in_caps"] and r["blocks_psd_and_capped"]
    assert r["max_spin"] == 150 and r["n_rows"] == 38


def test_gate2_published_spin_system_stays_infeasible_control():
    import g2_joint as G
    s = G.build(1, None, n_lin=200, prule="gate2")
    res, *_ = G.phase1(s, sum(s["src"].values()))
    assert res["phase1"] > 0.5 and s["max_spin"] == 81


def test_gate2_soft_integrand_is_box_sum_finite_part():
    import g2_soft_structure  # noqa: F401  (runs the sympy identity and writes its JSON)
    d = json.loads((HERE / "gate2" / "gate2_soft_structure.json").read_text())
    assert d["double_pole_vanishes_on_shell"] and d["single_pole_equals_2(sLs+tLt+uLu)"]
    assert d["finite_part_equals_soft_numerator"]


def test_gate2_probe_ledger_consistent():
    d = json.loads((HERE / "gate2" / "gate2_probe_results.json").read_text())
    for fac in (1, 4, 8):
        r = d["reproduction"][f"refine{fac}"]
        assert r["max_abs_a_independent_minus_published"] < 1e-12 and r["lean_kept_rows_equal_published_kept_rows"]
    assert d["best_capped_B3_separator_4x"]["all_J_le_150"]["optimum_is_y_equal_0"]
    ex = d["exact_feasible_points"]
    for key in ("1x_all_J_le_150_gate2_rule", "1x_all_J_le_150_dense_rule", "4x_published_spins_plus_97_150",
                "H2_4x_q0_4e-4_published_spins", "H1_4x_soft_dressed_g0_g4_published_spins"):
        assert ex[key]["ok"], key
    assert not ex["control_4x_published_spins_matched"]["ok"]
    f16 = json.loads((HERE / "gate2" / "gate2_exact_feasible_16x.json").read_text())
    assert f16["ok"] and f16["equalities_exact"] and f16["scalars_in_caps"] and f16["blocks_psd_and_capped"]
    assert f16["max_spin"] == 192 and f16["n_spins"] == 193 and f16["n_rows"] == 38 and f16["prule"] == "gate2"


def test_gate2_lean_live_mutation_rejected():
    text = (G2_MIRROR / "wave14_gate2_no_go.lean").read_text()
    mutated = re.sub(r"def refine4_rhs : Int := -?\d+", "def refine4_rhs : Int := -100000000", text)
    assert mutated != text
    with tempfile.TemporaryDirectory() as d:
        for name, body in (("control", text), ("mutant", mutated)):
            (Path(d) / f"{name}.lean").write_text(body)
        env = dict(os.environ, ELAN_OFFLINE="1")
        ok = subprocess.run([LEAN, str(Path(d) / "control.lean")], capture_output=True, text=True, env=env)
        bad = subprocess.run([LEAN, str(Path(d) / "mutant.lean")], capture_output=True, text=True, env=env)
    assert ok.returncode == 0 and "warning" not in ok.stdout + ok.stderr
    assert "[propext, Classical.choice, Quot.sound]" in ok.stdout
    assert bad.returncode != 0


# ----------------------------------------------------------------------------- Gate 0
def test_gate0_farkas_certificates_exact_on_raw_system():
    d = json.loads((HERE / "gate0" / "gate0_probe_results.json").read_text())
    for c in d["farkas"]["certificates"].values():
        assert c["raw_unequilibrated_b_dot_y_negative"] and c["raw_min_scalar_pairing_positive"]
        assert c["raw_psd_soc_all_strict"] and c["b_literal_matches_quantised_normalised_rhs"]
    assert d["farkas"]["max_abs_literal_minus_SA_times_equilibrated_float"] <= 1.0
    # live: one certificate re-checked here in exact arithmetic on main's raw builder output
    sys.path.insert(0, str(Path(_repo()) / "exploratory" / "nonstring_4d_graviton" / "attack1_extremal_spectrum"))
    import exact_sum_rules_4d as esr
    ctx = esr.build_context(R=6, p_max_f=0.995, mode=esr.MODE_COUPLED, n_m2=6, n_b=8, j_max_discrete=8)
    inv_c = esr.equilibrate_system(ctx)["inv_c"]
    lean = (G0_MIRROR / "wave14_farkas_certified_4d_graviton.lean").read_text()
    y = [int(v) for v in re.findall(r"x\d+ := (-?\d+)", re.search(r"def y_neg2 : Vec45 := \{ (.*?) \}", lean).group(1))]
    yraw = [F.from_float(float(c)) * v for c, v in zip(inv_c, y)]
    rhs = ctx["v_pole_f"] + 50.0 * ctx["v_g0_f"]
    dot = lambda row: sum((F.from_float(float(a)) * b for a, b in zip(row, yraw) if a != 0), F(0))
    assert dot(rhs) < 0
    assert min(dot(r) for r in ctx["M_sc_raw"][::7]) > 0


def test_gate0_dataset_hub_hashes():
    man = json.loads((G0_MIRROR / "datasets_manifest.json").read_text())
    root = Path(man["cache_root"])
    for ent in man["files"].values():
        data = (root / ent["rel_path"]).read_bytes()
        assert len(data) == ent["bytes"] and hashlib.sha256(data).hexdigest() == ent["sha256"]
    assert len(man["files"]) == 27


def test_gate0_photon_a3_statements_located():
    d = json.loads((HERE / "gate0" / "gate0_probe_results.json").read_text())
    where = {(h["file"], h["line"]) for h in d["photon_bound_a3_statements"]}
    for need in (("toe_master_roadmap.md", 58), ("toe_master_roadmap.md", 93), ("toe_master_roadmap.md", 108),
                 ("parallel_chat_briefs/brief2_phase2a_1loop_4d_graviton_dispersion_resolution.md", 24)):
        assert need in where
    road = (G0_MIRROR / "toe_master_roadmap.md").read_text().splitlines()
    assert "GRB 221009A" in road[57] and "a_3 = 0" in road[57]


def test_lean_mutation_ledger():
    d = json.loads((HERE / "lean_mutation_results.json").read_text())
    for gate in ("gate0", "gate2"):
        assert d[gate]["control"]["returncode"] == 0 and d[gate]["control"]["warnings"] == 0
        assert d[gate]["control"]["axioms_allowed"] and not d[gate]["control"]["sorry"]
        mutants = {k: v for k, v in d[gate].items() if isinstance(v, dict) and k != "control"}
        assert len(mutants) >= 5 and all(v["returncode"] != 0 for v in mutants.values())


# ----------------------------------------------------------------------------- cross-cutting
def test_ancestry_and_copied_code():
    repo = _repo()
    anc = lambda a, b: subprocess.run(["git", "-C", repo, "merge-base", "--is-ancestor", a, b]).returncode == 0
    for sha in ("285d3e7", "4d63c022", "90ccf20", "2e64ac6", "89cf71b", "08845d8"):
        assert not anc("c3c4dca", sha)
    for sha in ("a0a5f68", "417c8be", "4cea7e9"):
        assert anc("c3c4dca", sha)
    show = lambda ref: subprocess.run(["git", "-C", repo, "show", ref], capture_output=True, text=True, check=True).stdout
    g56 = [ln.strip() for ln in show("90ccf20:exploratory/wave14_gate5_6_noncl_ikkt_and_cosmology/kerr_track4.py").splitlines()
           if ln.strip() and not ln.strip().startswith("#")]
    t4 = {ln.strip() for ln in show("a0a5f68:exploratory/wave13_track4_live_observational_tests/front_a_kerr_teukolsky_gwosc.py").splitlines()}
    assert sum(ln in t4 for ln in g56) / len(g56) > 0.9


def test_audit_ledger_and_subaudits():
    d = json.loads((HERE / "audit_results.json").read_text())
    assert {f["severity"] for f in d["findings"]} <= TAXONOMY
    ids = [f["id"] for f in d["findings"]]
    assert len(ids) == len(set(ids))
    for f in d["findings"]:
        if f["severity"] in ("CRITICAL", "VERIFIED_PASS"):
            assert f["evidence_file"], f["id"]
    for sub in d["sub_audits"]:
        assert sub["status"] in ("imported", "PENDING_LIVE")
        folder = HERE / sub["folder"]
        if sub["status"] == "imported":
            assert (folder / "report.md").exists() and (folder / "audit_results.json").exists(), sub["folder"]
            assert re.fullmatch(r"[0-9a-f]{40}", sub["sha"])
        else:
            assert not folder.exists()


def test_imported_subaudits_byte_identical_to_their_commits():
    d = json.loads((HERE / "audit_results.json").read_text())
    repo = _repo()
    for sub in d["sub_audits"]:
        if sub["status"] != "imported":
            continue
        folder = (HERE / sub["folder"]).resolve()
        rel = folder.relative_to(Path(repo).resolve())
        listed = subprocess.run(["git", "-C", repo, "ls-tree", "-r", "--name-only", sub["sha"], "--", str(rel)],
                                capture_output=True, text=True, check=True).stdout.split()
        on_disk = sorted(str(p.relative_to(Path(repo).resolve())) for p in folder.rglob("*") if p.is_file())
        assert sorted(listed) == on_disk, sub["folder"]
        for path in listed:
            blob = subprocess.run(["git", "-C", repo, "show", f"{sub['sha']}:{path}"], capture_output=True,
                                  check=True).stdout
            assert blob == (Path(repo) / path).read_bytes(), path


# ----------------------------------------------------------------------------- lead spot-checks of sub-audits
def test_spotcheck_gate3_separator_live():
    sys.path.insert(0, str(HERE / "subaudit_spotchecks"))
    import spotcheck_gate3_gate1 as S
    sub = HERE.parent / "wave15_track15a_gate3_subaudit"
    far = json.loads((sub / "farkas_results.json").read_text())
    r = S.check_separator(S.build(), far["fixed_3.00625"]["rational_separator"], 1, 3.00625)
    assert r["cone_conditions_exact"] and r["separates"] and r["extends_to_all_a_ge_fixed_and_t_ge_a2"]
    assert r["n_scalar"] == 5543 and r["n_block"] == 2591


def test_spotcheck_spectrum_and_gamma_live():
    sys.path.insert(0, str(HERE / "subaudit_spotchecks"))
    import spotcheck_gate3_gate1 as S
    sp = S.spectrum_checks(lmax=2000)
    assert sp["first_l_below_floor"] == {"1.0396": 302, "1.039596": 1213}
    assert sp["strictly_decreasing_l2_to_lmax"] and sp["all_above_nu_inf"] and sp["upper_bound_1.1370578_excludes_l2"]
    g = S.gamma_and_area_rms()
    assert g["Gamma"].startswith("12.85096226997") and g["area_rms"]["H0_70"].startswith("1.2368002")


def test_spotcheck_gate4_live():
    sys.path.insert(0, str(HERE / "subaudit_spotchecks"))
    import spotcheck_gate4 as S
    A = S.sp.Matrix(S.gate4_results()["spectrum"]["toric_h2_action"])
    D, inv = S.determinantal_invariants(A - S.sp.eye(8))
    assert inv == [1, 1, 1, 1, 1, 1, 1, 0] and A ** 12 == S.sp.eye(8) and A ** 6 != S.sp.eye(8) and A ** 4 != S.sp.eye(8)
    R = S.e8_roots()
    assert len(R) == 240 and int(np.sum(np.isclose(R @ np.eye(8)[7], np.round(R @ np.eye(8)[7])))) == 112
    d = json.loads((HERE / "subaudit_spotchecks" / "spotcheck_gate4_results.json").read_text())
    assert d["twist"]["with_minus2"] == [8, 9] and d["twist"]["raw_characters_before_twist"] == [10, 11]
    assert d["twist"]["gate4_ten_sector_uses_dual_negates_rule"]


def test_spotcheck_gate56_live():
    sys.path.insert(0, str(HERE / "subaudit_spotchecks"))
    import spotcheck_gate56 as S
    ik = json.loads(S.git("show", f"{S.G56}:{S.G56_DIR}/ikkt_results.json"))
    t17 = S.find(ik, "tilted_17")
    sc = S.score(t17, S.REF_15E)
    assert abs(sc["z_re"]) < 1 and abs(sc["z_im"]) < 1 and abs(S.REF_15E.imag / S.REF_15E.real) > 0.7
    assert abs(abs(t17["re"] - S.REF_15E.real) / S.REF_15E.real - 6.16e-5) < 1e-7
    for name in ("dataset_loaders.py", "datasets_manifest.json"):
        assert S.git("rev-parse", f"{S.G56}:{S.G56_DIR}/{name}") == S.git("rev-parse", f"{S.G0}:{S.G0_DIR}/{name}")


def test_gate2_high_spin_ray_at_16x_live(y4):
    import g2_kernels as K
    y, _ = y4
    d = json.loads((HERE / "gate2" / "gate2_high_spin_16x.json").read_text())
    p, w = K.p_quadrature()
    phi = K.smearing_matrix(p, w)
    x, dx = K.mass_grid(16)
    k = int(np.argmin(np.abs(x - d["dense_rule"]["worst_mass_squared"])))
    a = (K.same_helicity_rows(x[k:k + 1], 192, phi, p) @ y)[192, 0]
    cost = max(0.0, -a) * float(K.cap(192, dx[k:k + 1], x[k:k + 1])[0])
    assert abs(a - d["dense_rule"]["a_same_at_worst"]) < 1e-12
    assert cost > d["deficit_to_beat"] and max(K.spin_set(16)) == 192


# ----------------------------------------------------------------------------- hygiene
def _roots():
    roots = [HERE]
    led = HERE / "audit_results.json"
    if led.exists():
        roots += [(HERE / s["folder"]).resolve() for s in json.loads(led.read_text())["sub_audits"]
                  if s["status"] == "imported"]
    return roots


def _files():
    return [p for r in _roots() for p in r.rglob("*")
            if p.is_file() and "__pycache__" not in p.parts and p.suffix != ".pyc"]


def test_no_banned_token_anywhere():
    for p in _files():
        assert BANNED not in p.name.lower()
        if p.suffix.lower() in (".png", ".pdf"):
            continue
        assert BANNED not in p.read_text(errors="ignore").lower(), p


def test_json_is_strict():
    def reject(c):
        raise ValueError(c)
    for p in _files():
        if p.suffix == ".json":
            json.loads(p.read_text(), parse_constant=reject)


def test_decisions_tsv_unique_rows_and_report_sections():
    for tsv in HERE.glob("decisions.tsv"):
        with tsv.open(newline="") as fh:
            rows = list(csv.reader(fh, delimiter="\t"))
        assert len(rows) == len({tuple(r) for r in rows}) and len(rows) > 3
    text = (HERE / "report.md").read_text()
    assert "## Honest Open Limits" in text and "Release blockers" in text
    assert "computer://" not in text and "file://" in text


def test_figures_arial_only():
    pdfs = list((HERE / "figures").glob("*.pdf")) + [p for r in _roots()[1:] for p in r.rglob("*.pdf")]
    assert pdfs
    for pdf in pdfs:
        out = subprocess.run(["/opt/homebrew/bin/pdffonts", str(pdf)], capture_output=True, text=True, check=True).stdout
        fonts = {ln.split()[0].split("+")[-1] for ln in out.splitlines()[2:] if ln.strip()}
        assert fonts and fonts <= {"ArialMT", "Arial-BoldMT"}, (pdf.name, fonts)
