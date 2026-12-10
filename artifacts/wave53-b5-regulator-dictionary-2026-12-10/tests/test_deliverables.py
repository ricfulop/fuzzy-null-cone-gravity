"""Deliverable verification tests for Wave 53 Track 3 (W53-B5-REGULATOR-DICTIONARY)."""
from __future__ import annotations

from copy import deepcopy
from fractions import Fraction
from importlib.util import module_from_spec, spec_from_file_location
from pathlib import Path
import re
import subprocess
import sys

import pytest

HERE = Path(__file__).resolve().parents[1]
REPO = HERE.parents[1]
RESULTS = HERE / "results"


def _load(name: str, path: Path):
    added = str(HERE) not in sys.path
    if added:
        sys.path.insert(0, str(HERE))
    try:
        spec = spec_from_file_location(name, path)
        mod = module_from_spec(spec)
        spec.loader.exec_module(mod)
        return mod
    finally:
        if added and str(HERE) in sys.path:
            sys.path.remove(str(HERE))


VERDICT = _load("w53_b5_verdict_deliv", HERE / "verdict.py")
GL_MOD = _load("w53_b5_gl_deliv", HERE / "gigalean_crossref.py")
FIG_MOD = _load("w53_b5_fig_deliv", HERE / "make_figures.py")


def test_production_packet_passes_frozen_gate():
    packet = VERDICT.parse((RESULTS / "regulator_dictionary_packet.json").read_bytes())
    assert VERDICT.evaluate(packet) == {"verdict": VERDICT.PASS}
    saved_verdict = VERDICT.parse((RESULTS / "verdict.json").read_bytes())
    assert saved_verdict["verdict"] == VERDICT.PASS
    assert saved_verdict["packet_sha256"] == VERDICT.digest(VERDICT.canonical(packet))


def test_pinned_repository_inputs_match_baseline():
    blobs = VERDICT.verify_pinned_inputs(REPO)
    assert len(blobs) == 5


def test_b5a_canonical_exact_rational_identities():
    b5a = VERDICT.parse((RESULTS / "pillar_b5a.json").read_bytes())
    ce = b5a["counterexamples"]
    assert Fraction(ce["L2_quartic_P2"]["full"]) == Fraction(3, 35)
    assert Fraction(ce["L2_quartic_P2"]["projected"]) == Fraction(69, 1225)
    assert Fraction(ce["L2_quartic_P2"]["missing"]) == Fraction(36, 1225)
    assert Fraction(ce["L2_quartic_P2"]["relative_missing_sq"]) == Fraction(12, 35)
    assert Fraction(ce["L4_sextic_P2"]["full"]) == Fraction(53, 1001)
    assert Fraction(ce["L4_sextic_P2"]["projected"]) == Fraction(289, 5929)
    assert Fraction(ce["L4_sextic_P2"]["missing"]) == Fraction(324, 77077)
    assert Fraction(ce["L4_sextic_P2"]["relative_missing_sq"]) == Fraction(324, 4081)
    assert Fraction(ce["L6_octic_P2"]["full"]) == Fraction(95, 2431)
    assert Fraction(ce["L6_octic_P2"]["missing"]) == Fraction(5184, 8690825)


def test_b5a_spin2_crossing_and_band_edge_saturation():
    b5a = VERDICT.parse((RESULTS / "pillar_b5a.json").read_bytes())
    rows = {r["L"]: r for r in b5a["spin2_tensor_residuals"]}
    assert set(rows) == {2, 3, 4, 6, 8, 12, 16}
    assert Fraction(rows[2]["quartic_s0_channel"]["relative_missing_sq"]) == Fraction(1, 70)
    assert Fraction(rows[2]["quartic_s4_channel"]["relative_missing_sq"]) == Fraction(1, 1)
    assert Fraction(rows[3]["quartic_s0_channel"]["relative_missing_sq"]) == Fraction(67, 210)
    assert Fraction(rows[3]["quartic_s4_channel"]["relative_missing_sq"]) == Fraction(1, 1)
    for L, r in rows.items():
        assert r["wigner3j_verified"] is True
        assert Fraction(r["quartic_s0_channel"]["full"]) == Fraction(r["quartic_s4_channel"]["full"])
        assert Fraction(r["quartic_s4_channel"]["relative_missing_sq"]) > Fraction(r["quartic_s0_channel"]["relative_missing_sq"])
        if L <= 6:
            assert Fraction(r["octic_s8_channel"]["relative_missing_sq"]) == Fraction(1, 1)
    # Band-edge scalar residual does not vanish at L = 16
    l16_scalar = b5a["scalar_boundary_residuals"][-1]
    assert l16_scalar["L"] == 16
    assert l16_scalar["quartic"]["relative_missing_norm"] > 0.62


def test_b5a_einstein_angular_density_stieltjes_bounds():
    b5a = VERDICT.parse((RESULTS / "pillar_b5a.json").read_bytes())
    ein = b5a["einstein_angular_density"]
    for row in ein["eps_scan"]:
        assert row["pade_rel_bracket_width"] < 1e-9
        assert row["R2_rel_errors_by_L"]["2"] > row["R2_rel_errors_by_L"]["16"] > 0


def test_b5b_scale_separation_and_counterexamples():
    b5b = VERDICT.parse((RESULTS / "pillar_b5b.json").read_bytes())
    assert len(b5b["r3_thresholds"]) == 11
    assert len(b5b["r4_horizon_rungs"]) == 15
    assert b5b["area_floors"]["sub_species_rungs_count"] == 11
    assert b5b["area_floors"]["admitted_rungs_count"] == 4
    cx = b5b["counterexamples"]
    assert cx["C2_opposite_flow_sign"]["sign_product"] == -2.0
    assert cx["C3_gauge_unification_failure"]["MU_over_k_Amax_GeV_naive"] > 4e9
    assert cx["C3_gauge_unification_failure"]["naive_gauge_spread_at_k_Amax"] > 31.0
    assert cx["C4_commutator_decay_inversion"]["discrepancy_factor_at_MZ"] > 3e65
    assert cx["C4_commutator_decay_inversion"]["discrepancy_factor_at_MU"] > 1e20
    assert cx["C4_commutator_decay_inversion"]["total_swing_orders_of_magnitude_MZ_to_MU"] > 85.0


def test_b5c_lean_zero_axioms_and_full_mutation_kill():
    lean_rec = VERDICT.parse((RESULTS / "lean_audit.json").read_bytes())
    lean_src = (HERE / "lean/Wave53B5RegulatorDict.lean").read_text()
    assert lean_rec["version"] == "4.36.0"
    assert lean_rec["external_imports"] == 0
    assert lean_rec["sorry"] == 0
    assert lean_rec["warnings"] == 0
    assert lean_rec["axioms"] == []
    assert lean_rec["theorems"] >= 24
    assert lean_rec["universal_symbolic_theorems"] >= 6
    assert lean_rec["semantic_mutations_killed"] == lean_rec["theorems"]
    assert VERDICT.digest(lean_src.encode()) == lean_rec["source_sha256"]
    assert len(re.findall(r"(?m)^theorem\s+\w+\b", lean_src)) == lean_rec["theorems"]


def test_b5c_gigalean_offline_and_g02_tamper_closed():
    gl = VERDICT.parse((RESULTS / "gigalean_crossref.json").read_bytes())
    GL_MOD.verify_offline(gl, REPO)
    assert gl["mode"] == "read_only_get_only"
    assert gl["vbm_writes_performed"] == 0
    assert gl["total_records"] == 8
    assert gl["total_declarations"] == 321

    # G02 regression test: fabricated declaration + recomputed declarations_sha256 must STILL be rejected!
    forged = deepcopy(gl)
    fake_decls = [{"name": "forged_thm", "kind": "theorem", "signature_sha256": "a" * 64}]
    forged["records"][0]["declarations"] = fake_decls
    forged["records"][0]["declaration_count"] = 1
    forged["records"][0]["theorem_names"] = ["forged_thm"]
    forged["records"][0]["declarations_sha256"] = VERDICT.digest(VERDICT.canonical(fake_decls))
    forged["total_declarations"] = sum(r["declaration_count"] for r in forged["records"])
    with pytest.raises(ValueError, match="G02 guard"):
        GL_MOD.verify_offline(forged, REPO)


def test_figures_arial_only_dpi_and_clean_pdftotext():
    FIG_MOD.verify_figures(list(FIG_MOD.DRAWERS))
    assert len(FIG_MOD.DRAWERS) >= 3
    for name in FIG_MOD.DRAWERS:
        pdf = HERE / "figures" / f"{name}.pdf"
        out = subprocess.check_output(["pdffonts", str(pdf)], text=True).splitlines()[2:]
        assert out and all("Arial" in line for line in out)


def test_lane_hygiene_and_zero_pycache():
    VERDICT.hygiene(HERE)
    pycache_dirs = [p for p in HERE.rglob("__pycache__") if p.is_dir()]
    pyc_files = list(HERE.rglob("*.pyc"))
    assert pycache_dirs == []
    assert pyc_files == []
