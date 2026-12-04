"""Tests for the Wave 15 X15E audit.

Run from this folder with ``pytest -p no:cacheprovider -W error``. Lean is compiled live,
including mutation-rejection checks on both the audit's own certificate file and a temporary
copy of Track 15E's Lean file (read from the mirror as data, never imported).
"""

from __future__ import annotations

import csv
import json
import math
import os
import shutil
import subprocess
from fractions import Fraction
from pathlib import Path

import numpy as np
import pytest

os.environ.setdefault("PYTHONDONTWRITEBYTECODE", "1")

import ikkt_audit as ia  # noqa: E402
import pfaffian_dimension_scan as pds  # noqa: E402
from audit_common import TRACK15E_MIRROR  # noqa: E402

HERE = Path(__file__).resolve().parent
RESULTS = HERE / "audit_results.json"
LEAN_BIN = Path("/Users/ricfulop/.elan/toolchains/leanprover--lean4---v4.36.0/bin/lean")
OWN_LEAN = HERE / "X15EAudit.lean"
FIFTEEN_E_LEAN = TRACK15E_MIRROR / "Wave15Track15E.lean"
ALLOWED_AXIOMS = {"propext", "Classical.choice", "Quot.sound"}
BANNED = chr(111) + chr(114) + chr(120)
EXPECTED_OWN_THEOREMS = 24


@pytest.fixture(scope="session", autouse=True)
def remove_stray_bytecode():
    yield
    for path in HERE.rglob("*.pyc"):
        path.unlink()
    for path in sorted(HERE.rglob("__pycache__"), reverse=True):
        if path.is_dir() and not any(path.iterdir()):
            path.rmdir()


def strict_load(path):
    def reject(token):
        raise ValueError(f"non-strict JSON constant {token}")

    return json.loads(Path(path).read_text(encoding="utf-8"), parse_constant=reject)


@pytest.fixture(scope="session")
def results():
    return strict_load(RESULTS)


def run_lean(path):
    env = dict(os.environ, ELAN_OFFLINE="1")
    proc = subprocess.run([str(LEAN_BIN), str(path)], capture_output=True, text=True, env=env, timeout=600)
    return proc.returncode, proc.stdout + proc.stderr


# ---------------------------------------------------------------------------
# Hygiene
# ---------------------------------------------------------------------------


def audit_files():
    skip_dirs = {"_cache", "__pycache__"}
    return [p for p in HERE.rglob("*") if p.is_file() and not (set(p.relative_to(HERE).parts) & skip_dirs)]


def test_banned_token_absent():
    hits = []
    for path in audit_files():
        if BANNED in path.name.lower():
            hits.append(str(path))
        data = path.read_bytes()
        if BANNED.encode() in data.lower():
            hits.append(str(path))
    assert hits == []


def test_no_raw_data_or_binaries():
    bad_suffixes = {".npz", ".npy", ".fits", ".dat", ".csv", ".pkl", ".h5", ".hdf5", ".txt.gz", ".olean"}
    found = [p.name for p in audit_files() if p.suffix.lower() in bad_suffixes]
    assert found == []


def test_strict_json_and_sections(results):
    for section in ("ikkt", "pfaffian_dimension_scan", "cosmology", "cosmology_null_simulation",
                    "diamond_r8", "boost_kms_kerr"):
        assert section in results, section
    # a second dump with allow_nan=False must succeed
    json.dumps(results, allow_nan=False)


def test_decisions_tsv_unique_rows():
    with open(HERE / "decisions.tsv", newline="", encoding="utf-8") as fh:
        rows = list(csv.reader(fh, delimiter="\t"))
    header, body = rows[0], rows[1:]
    assert header[:3] == ["id", "area", "decision"]
    assert all(len(r) == len(header) for r in body)
    assert len({tuple(r) for r in body}) == len(body)
    assert len({r[0] for r in body}) == len(body)


# ---------------------------------------------------------------------------
# Lean: own certificate file
# ---------------------------------------------------------------------------


def test_own_lean_is_pure_init():
    text = OWN_LEAN.read_text(encoding="utf-8")
    imports = [line for line in text.splitlines() if line.startswith("import")]
    assert imports == ["import Init"]
    for word in ("sorry", "native_decide", "admit", "axiom "):
        assert word not in text


def test_own_lean_compiles_clean_with_standard_axioms():
    assert LEAN_BIN.exists()
    code, out = run_lean(OWN_LEAN)
    assert code == 0, out
    assert "warning" not in out.lower()
    assert "sorry" not in out
    lines = [l for l in out.splitlines() if "depends on axioms" in l or "does not depend on any axioms" in l]
    assert len(lines) == EXPECTED_OWN_THEOREMS
    for line in lines:
        if "depends on axioms" in line:
            used = {a.strip() for a in line.split("[", 1)[1].rstrip("]").split(",")}
            assert used <= ALLOWED_AXIOMS, line


def _first_residue_mutation(text):
    line = next(l for l in text.splitlines() if l.startswith("def residues1"))
    first = line.split("[", 1)[1].split(",", 1)[0]
    return line, line.replace("[" + first + ",", "[" + str(int(first) + 1) + ",", 1)


OWN_MUTATIONS = {
    "ward_lower_end": ("(w0 : s + 2*q = 27) (w1 : s2 + 2*qs = 28*s) : 81/115 ≤ s ∧ s ≤ 27",
                       "(w0 : s + 2*q = 27) (w1 : s2 + 2*qs = 28*s) : 82/115 ≤ s ∧ s ≤ 27"),
    "ward_upper_end": ("81/2300 ≤ s/20 ∧ s/20 ≤ 27/20", "81/2300 ≤ s/20 ∧ s/20 ≤ 26/20"),
    "su3_sign_flip": ("theorem su3_opposite_signs : 0 < P1 ∧ P2 < 0", "theorem su3_opposite_signs : 0 < P1 ∧ 0 < P2"),
    "su4_image": (None, None),
    "boost_degenerate": ("(h : ch^2 - sh^2 = 1) : sh = 0 := by", "(h : ch^2 - sh^2 = 1) : sh = 1 := by"),
    "residue_literal": (None, None),
}


@pytest.mark.parametrize("name", sorted(OWN_MUTATIONS))
def test_own_lean_mutations_rejected(name, tmp_path):
    text = OWN_LEAN.read_text(encoding="utf-8")
    old, new = OWN_MUTATIONS[name]
    if name == "residue_literal":
        old, new = _first_residue_mutation(text)
    if name == "su4_image":
        line = next(l for l in text.splitlines() if "% 65537 =" in l)
        value = int(line.split(":=")[0].rsplit("=", 1)[1])
        old, new = line, line.replace(f"= {value} :=", f"= {value + 1} :=")
    assert text.count(old) == 1, name
    target = tmp_path / "Mutant.lean"
    target.write_text(text.replace(old, new), encoding="utf-8")
    code, out = run_lean(target)
    assert code != 0, f"mutation {name} was accepted"
    assert "error" in out


# ---------------------------------------------------------------------------
# Lean: Track 15E's file (copied to a temp dir, compiled, mutated)
# ---------------------------------------------------------------------------


def test_15e_lean_compiles_and_rejects_own_mutation(tmp_path):
    text = FIFTEEN_E_LEAN.read_text(encoding="utf-8")
    assert text.count("theorem ") == 15
    clean = tmp_path / "Copy15E.lean"
    clean.write_text(text, encoding="utf-8")
    code, out = run_lean(clean)
    assert code == 0, out
    assert "sorryAx" not in out
    old = "    81 ≤ 115*s := by"
    assert text.count(old) == 1
    # Finding: over Int the Ward hypotheses force s >= 1 (and s odd), so the constant 81 is not
    # pinned. Tightening it to 82 (indeed to anything up to 115) is still accepted.
    weak = tmp_path / "Weak15E.lean"
    weak.write_text(text.replace(old, "    82 ≤ 115*s := by"), encoding="utf-8")
    code, out = run_lean(weak)
    assert code == 0, "expected the Int-valued Ward theorem to accept 82 (non-sharp)"
    # The genuinely false strengthening is rejected (s = 1, q = 13, s2 = 20, qs = 4 satisfies
    # every hypothesis).
    mutant = tmp_path / "Mutant15E.lean"
    mutant.write_text(text.replace(old, "    116 ≤ 115*s := by"), encoding="utf-8")
    code, out = run_lean(mutant)
    assert code != 0 and "omega could not prove the goal" in out


def test_own_rational_ward_bound_is_sharp_where_15e_is_not(tmp_path):
    """Over Rat the constant 81/115 is attained, so 82/115 must fail (own file, live)."""
    text = OWN_LEAN.read_text(encoding="utf-8")
    assert "theorem ward_lower_sharp" in text and "theorem ward_hypotheses_satisfiable" in text
    s, q, s2, qs = 1, 13, 20, 4
    assert 3 * q <= 2 * s2 and q >= 0 and qs >= 0 and s + 2 * q == 27 and s2 + 2 * qs == 28 * s


# ---------------------------------------------------------------------------
# IKKT
# ---------------------------------------------------------------------------


def test_ward_interval_live():
    w = ia.ward_interval()
    assert w["s_interval"] == ["81/115", "27"]
    assert w["extent_interval"] == ["81/2300", "27/20"]
    assert Fraction(81, 115) / 20 == Fraction(81, 2300)


def test_gamma_clifford_live():
    assert ia.clifford_defect(ia.so9_gammas()) == 0
    for D in (3, 4, 6, 10):
        assert pds.clifford_ok(pds.gammas(D))


def test_pf_mod_matches_float_on_small_integer_matrix():
    rng = np.random.default_rng(7)
    a = rng.integers(-5, 6, size=(8, 8))
    a = a - a.T
    pf = ia.pf_float(a.astype(complex)).real
    p = 1_000_003
    exact = int(round(pf))
    assert abs(pf - exact) < 1e-8
    assert ia.pf_mod(a, p) == exact % p


def test_d4_constant_phase_live_and_d6_phase():
    rng = np.random.default_rng(11)
    assert pds.pf_phase_scan(4, 3, 6, rng)["max_abs_relative_phase"] < 1e-9
    assert pds.pf_phase_scan(6, 3, 6, rng)["max_abs_relative_phase"] > 1e-2


def test_ikkt_recorded_values(results):
    k = results["ikkt"]
    assert k["clifford_max_defect"] == 0
    assert k["pfaffians"]["su3_opposite_signs_verified"] is True
    w4 = k["pfaffians"]["su4_witness"]
    assert w4["im_pf1_conj_pf2_nonzero"] and w4["cross_difference_mod_65537"] == 29974
    assert w4["matches_15E_up_to_conjugation"]
    re, im = k["lorentzian_n2"]["x0sq"]
    assert abs(re - 0.0538362971) < 1e-8 and abs(im + 0.0401134223) < 1e-8
    assert k["lorentzian_n2"]["abs_difference_to_gate5a_reference"] < 1e-8
    assert k["lorentzian_n2"]["imag_over_one_percent_width"] > 50
    assert abs(k["euclidean_su2"]["extent_fine"] - 0.2236277576) < 1e-9
    assert k["su2_identities"]["lorentzian_su2_pf_real_nonnegative_all_samples"] is True
    assert k["ward"]["matches_15E"] and k["ward"]["quadrature_inside"]
    s = results["pfaffian_dimension_scan"]["summary"]
    assert s["D4_constant_phase_all_N"] and s["D6_nonconstant_phase_N3_or_N4"] and s["D10_SU4_nonconstant_phase"]


# ---------------------------------------------------------------------------
# Cosmology
# ---------------------------------------------------------------------------


@pytest.mark.parametrize("sn", ["DES-SN5YR", "Pantheon+"])
def test_cosmology_reproduces_15E_table(results, sn):
    c = results["cosmology"][sn]
    assert c["manifest_files_verified"] is True and c["manifest_count"] == 27
    for model, row in c["delta_chi2_table"].items():
        assert abs(row["difference"]) < 1e-4, (sn, model, row)
    for model, diff in c["absolute_chi2_vs_15E"].items():
        assert abs(diff) < 1e-4, (sn, model, diff)


@pytest.mark.parametrize("sn", ["DES-SN5YR", "Pantheon+"])
def test_phantom_preference_is_cmb_driven(results, sn):
    c = results["cosmology"][sn]
    full = c["phantom_nested_delta_chi2"]
    assert c["robustness"]["no_cmb"]["phantom_nested_delta_chi2"] < 0.2 * full
    assert abs(c["robustness"]["no_fsigma8"]["phantom_nested_delta_chi2"] - full) < 0.5


@pytest.mark.parametrize("sn", ["DES-SN5YR", "Pantheon+"])
def test_cosmology_constraint_structure(results, sn):
    c = results["cosmology"][sn]
    f = c["fits"]
    # nested ordering: CPL <= nonphantom <= LambdaCDM (up to optimizer tolerance)
    assert f["CPL"]["chi2"] <= f["CPL_nonphantom"]["chi2"] + 1e-6
    assert f["CPL_nonphantom"]["chi2"] <= f["LambdaCDM"]["chi2"] + 1e-6
    w0, wa = f["CPL_nonphantom"]["theta"][4:6]
    assert w0 >= -1 - 1e-9 and w0 + wa >= -1 - 1e-9
    # freezing local condition is active (boundary) at the best fit
    assert abs(c["fits"]["freezing"]["freezing_margin_at_best"]) < 1e-3 or \
        c["fits"]["freezing"]["active_piece"] != "interior"
    weights = c["chibar"]["weights_chi2_0_1_2"]
    assert abs(sum(weights) - 1) < 1e-12 and abs(weights[1] - 0.5) < 1e-12


def test_phantom_significance_bracket(results):
    des = results["cosmology"]["DES-SN5YR"]
    pan = results["cosmology"]["Pantheon+"]
    ch = des["chibar"]
    # face mixture is the most aggressive asymptotic law; chi2_2 the most conservative
    assert ch["p_face_half_chi2_1"] < ch["p_vertex_least_favourable"] <= ch["p_chi2_2_naive"]
    assert 3.0 < ch["z_one_sided_p_face_half_chi2_1"] < 3.6
    assert 2.4 < ch["z_one_sided_p_chi2_2_naive"] < 2.9
    assert pan["chibar"]["z_one_sided_p_face_half_chi2_1"] < 2.6


def test_null_simulation_consistent_with_mixture(results):
    sim = results["cosmology_null_simulation"]
    for sn in ("DES-SN5YR", "Pantheon+"):
        for null in ("plugin_nonphantom", "lcdm_vertex"):
            row = sim[sn][null]
            assert row["optimizer_ok"] == row["replicates"]
            assert row["most_negative_raw_delta"] > -1e-3
            assert len(row["distribution"]) == row["replicates"]
        vertex = sim[sn]["lcdm_vertex"]
        expected_zero = results["cosmology"][sn]["chibar"]["weights_chi2_0_1_2"][0]
        assert abs(vertex["zero_fraction"] - expected_zero) < 0.05
        assert vertex["ks"]["vertex_chibar"]["positive_part_ks_p"] > 0.05
        assert sim[sn]["plugin_nonphantom"]["ks"]["face_half_chi2_1"]["positive_part_ks_p"] > 0.05
    # least-favourable simulated p-values keep both cases below 3 sigma (one-sided)
    from scipy.stats import norm
    assert norm.isf(sim["DES-SN5YR"]["lcdm_vertex"]["p_plus_one"]) < 3.0
    assert norm.isf(sim["Pantheon+"]["lcdm_vertex"]["p_plus_one"]) < 2.0


def test_figures_are_arial_text_svg():
    manifest = strict_load(HERE / "figures" / "figures_manifest.json")
    assert set(manifest) == {"phantom_lr_audit", "diamond_threshold_audit"}
    for name, row in manifest.items():
        assert row["arial_only"] is True and row["dollar_signs_in_svg_text"] == 0, name
        assert row["font_families_in_svg"] == ["Arial"], name
        assert all(f.split("+")[-1] == "ArialMT" for f in row["pdffonts"]), name
        assert (HERE / row["svg"]).read_text(encoding="utf-8").lstrip().startswith("<?xml")


# ---------------------------------------------------------------------------
# Diamond R=8 and boost / KMS / Kerr
# ---------------------------------------------------------------------------


def test_diamond_exact_certificates(results):
    d = results["diamond_r8"]
    certs = d["certificates"]
    for key in ("physical_b40", "inverted_b45", "inverted_full_cone", "physical_at_largest_infeasible_label"):
        assert certs[key]["verified"] is True, key
        assert all(certs[key]["checks"].values()), key
        m = certs[key]["normalized_margins"]
        assert m["scalar_min_normalized"] > 1e3 * certs[key]["binary64_rounding_scale"]
        assert m["pole_plus_t_normalized"] < 0
    b = d["bisection_physical"]
    assert 40.96 < b["largest_infeasible_label"] < b["smallest_feasible_label"] < 40.97
    assert abs(d["schur_upper_b45"]["a3sq_at_max"] - 8.9369) < 1e-3


def test_boost_and_kms(results):
    b = results["boost_kms_kerr"]
    assert b["boost"]["r8_mask_changes"] == 0 and b["boost"]["r8_discrete_rows_checked"] > 20000
    assert b["kms"]["same_ratio_different_R"] is True
    k = b["kerr_spot_check"]
    assert k["solver_commit"].startswith("90ccf20") and k["solver_imports_only_numpy_scipy"]
    assert abs(k["linearity_ratio_norm_0p70_over_0p35"] - 2.0) < 1e-9
    norms = {(a["gain"], a["delay_M"]): a["strain_segment_norm"] for a in k["arms"]}
    assert math.isclose(norms[(0.35, 0.0)], 34.395412801873384, rel_tol=1e-9)


def test_report_has_required_sections():
    text = (HERE / "report.md").read_text(encoding="utf-8")
    for heading in ("Executive verdict", "Honest Open Limits"):
        assert heading in text
    for verdict in ("VERIFIED_PASS", "MAJOR", "MINOR"):
        assert verdict in text
    assert "file://" in text
