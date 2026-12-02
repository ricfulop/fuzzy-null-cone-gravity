"""
Verification Suite for Wave 10 Pillar 1: Multi-Spin 6-Pt Uniqueness & EFT Bounds.

Runs offline CPU checks on Prong 1, Prong 2, Lean 4.36.0 theorems + concrete integer
witness enclosures, Arial-only PDF font compliance, relative-link hygiene, zero banned
token presence, and SHA-256 parity with the scratch mirror directory.
"""

from __future__ import annotations

import hashlib
import json
import os
import re
import shutil
import subprocess
from typing import Any, Dict, List

import mpmath as mp
import pytest

_THIS_DIR = os.path.dirname(os.path.abspath(__file__))
_FIG_DIR = os.path.join(_THIS_DIR, "figures")
_SCRATCH_DIR = os.path.expanduser(
    "~/.local/share/openresearch/files/scratch-db17dab4/wave10-pillar1-6pt-multispin-uniqueness-2026-12-01"
)
_PINNED_LEAN = os.path.expanduser("~/.elan/toolchains/leanprover--lean4---v4.36.0/bin/lean")
_LEAN_CMD = [_PINNED_LEAN] if os.path.exists(_PINNED_LEAN) else [shutil.which("lean") or "lean", "+leanprover/lean4:v4.36.0"]
_PDFFONTS_BIN = shutil.which("pdffonts") or "/opt/homebrew/bin/pdffonts"
_BANNED_TOKEN = "".join(["o", "r", "x"])


def _load_json_strict(path: str) -> Any:
    def _reject_nan(val: str) -> None:
        raise ValueError(f"Invalid non-finite JSON token {val!r} in {path}")
    with open(path, "r") as f:
        return json.load(f, parse_constant=_reject_nan)


def _sha256(path: str) -> str:
    h = hashlib.sha256()
    with open(path, "rb") as f:
        for chunk in iter(lambda: f.read(65536), b""):
            h.update(chunk)
    return h.hexdigest()


@pytest.fixture(scope="module")
def prong1_data() -> Dict[str, Any]:
    return _load_json_strict(os.path.join(_THIS_DIR, "prong1_multispin_results.json"))


@pytest.fixture(scope="module")
def prong2_data() -> Dict[str, Any]:
    return _load_json_strict(os.path.join(_THIS_DIR, "prong2_nonlinear_eft_results.json"))


def test_prong1_gate0_positive_control(prong1_data: Dict[str, Any]) -> None:
    g0 = prong1_data["gate0_positive_control"]
    assert g0["all_gate0_passed"] is True
    assert g0["quadrature_convergence_max_rel_err"] < 1e-100
    assert g0["chebyshev_oos_5pt_max_rel_err"] < 1e-95
    assert g0["chebyshev_oos_6pt_max_rel_err"] < 1e-95
    assert g0["swap_residue_max_rel_diff"] < 1e-98
    assert g0["gram_symmetry_max_rel_err"] < 1e-95
    assert g0["gram_psd_min_eig_all_tiers"] >= -1e-90
    assert prong1_data["max_lp_vs_clarabel_diff"] < 1e-8


def test_prong1_progressive_collapse_and_minimal_witnesses(prong1_data: Dict[str, Any]) -> None:
    bt = prong1_data["bounds_by_tier"]

    # Wave 9 baseline match & gamma audit reconciliation
    w9_s24 = bt["wave9_4x4_scalar__Jge0"]["S24"]["exact_schur"]
    w9_h2 = bt["wave9_4x4_scalar__Jge0"]["H2_m2"]["exact_schur"]
    w9_h3 = bt["wave9_4x4_scalar__Jge0"]["H3_m2"]["exact_schur"]
    assert w9_s24["c_min"] == 0.0 and abs(w9_s24["c_max"] - 0.3770788480303119) < 1e-12
    assert w9_h2["c_min"] == 0.0 and abs(w9_h2["c_max"] - 1.8830521355054086) < 1e-12
    assert w9_h3["c_min"] == 0.0 and abs(w9_h3["c_max"] - 11.187509162879342) < 1e-10

    # Adding |h sigma_2^(2, -2)> closes S24, H1, H2 to exact [0, 0]
    for fam in ("S24", "H1_m2", "H2_m2"):
        es = bt["lam0_plus_s2m2__Jge0"][fam]["exact_schur"]
        assert es["c_min"] == 0.0 and es["c_max"] == 0.0

    # Full even-lambda multi-spin closes ALL 4 1D families AND both 2D polygons to exact [0, 0]
    for jtag in ("Jge0", "Jge2"):
        tier = bt[f"full_even_lam_multispin__{jtag}"]
        for fam in ("S24", "H1_m2", "H2_m2", "H3_m2"):
            assert tier[fam]["exact_schur"]["c_min"] == 0.0
            assert tier[fam]["exact_schur"]["c_max"] == 0.0
            assert abs(tier[fam]["lp"][0]) < 1e-12 and abs(tier[fam]["lp"][1]) < 1e-12
            assert abs(tier[fam]["clarabel"][0]) < 1e-10 and abs(tier[fam]["clarabel"][1]) < 1e-10
        for poly in ("2D_S24_H3_gamma3", "2D_S24_H2_gamma2"):
            for dlbl, dval in tier[poly]["lp"].items():
                assert abs(dval["obj"]) < 1e-12, f"{poly} {dlbl} nonzero LP obj={dval}"
            for dlbl, dval in tier[poly]["clarabel"].items():
                assert abs(dval["obj"]) < 1e-9, f"{poly} {dlbl} nonzero Clarabel obj={dval}"

    # Verify minimal null witnesses independently at 50-digit mpmath precision
    with mp.workdps(50):
        for k, exp_dim, exp_rank in [("n4_J2_minimal", 7, 6), ("n5_J2_minimal", 15, 12)]:
            w = prong1_data["minimal_null_witnesses_110dps"][k]
            assert w["dim"] == exp_dim and w["rank"] == exp_rank and w["null_locked"] is True
            G = mp.matrix([[mp.mpf(s) for s in r] for r in w["G_mp_str"]])
            v = mp.matrix([[mp.mpf(s)] for s in w["null_vec_v0_1_str"]])
            Gv = G * v
            res_inf = max(abs(Gv[i, 0]) for i in range(exp_dim))
            assert res_inf < mp.mpf("1e-42")
            assert w["Mv_max_residual"] < 1e-100

    # Standalone odd-|lambda|=1 and 3-cluster checks
    st = prong1_data["standalone_odd_lam_and_3cluster"]
    assert st["odd_lam_n3_J4_sym_err"] < 1e-55
    assert min(st["odd_lam_n3_J4_eigs"]) > -1e-55
    for pw in st["three_cluster_s1s1_to_hh"]["4"]["G_hh_s1s1_partial_waves"].values():
        assert abs(pw["re"]) < 1e-100


def test_prong2_regimes_eft_and_scorecard(prong2_data: Dict[str, Any]) -> None:
    assert prong2_data["max_clarabel_vs_analytic_rel_diff"] < 1e-6

    rs = prong2_data["regime_sensitivity_and_nonlinear_rigidity"]
    for k in ("S24_at_n4_J2_min7x7", "S24_at_n4_J2_full11x11", "H3_at_n5_J2_min15x15", "H3_at_n5_J2_full20x20"):
        blk = rs[k]
        assert blk["regime_IA_exact"] == 0.0
        assert blk["regime_IIC_rank_r_rigidity"]["rank_equality_holds"] is True
        for row in blk["regime_IIC_rank_r_rigidity"]["rank_r_tests"]:
            assert row["exact_zero_within_float_tol"] is True
            assert row["perturbed_rank_full"] == row["perturbed_rank_sub"]
        if blk["has_sub_null_mode"]:
            for hrow in blk["regime_IIC_hidden_sector_r_plus_1"]:
                assert abs(hrow["c_orth_ker_analytic"]) < 1e-9
                assert abs(hrow["c_orth_ker_clarabel"]) < 1e-7

    # Exact 120-digit EFT Wilson cross-checks
    eft = prong2_data["eft_wilson_coefficients_120dps"]["exact_110dps_basis"]
    with mp.workdps(100):
        vs = eft["TypeII_VS"]
        assert abs(mp.mpf(vs["g_0_mp_str"]) - 2 * mp.zeta(3)) < mp.mpf("1e-48")
        assert abs(mp.mpf(vs["g_2_mp_str"]) - mp.zeta(5)) < mp.mpf("1e-48")
        assert abs(mp.mpf(vs["g_3_mp_str"]) - 2 * (mp.zeta(3) ** 2)) < mp.mpf("1e-48")
        assert abs(mp.mpf(vs["g_4_mp_str"]) - mp.mpf("0.5") * mp.zeta(7)) < mp.mpf("1e-48")
        assert vs["dft_cross_err"] < 1e-95 and vs["analytic_zeta_err"] < 1e-95
        assert eft["Basis_S24"]["dft_cross_err"] < 1e-95
        assert abs(mp.mpf(eft["Basis_S24"]["g_0_mp_str"]) - mp.mpf(1) / 1728000) < mp.mpf("1e-48")
        assert eft["Basis_H3_m2"]["dft_cross_err"] < 1e-95
        assert eft["Heterotic_KLT"]["c_dil"] == -1.0
        assert eft["Heterotic_KLT"]["g_0_exact_vs_plus_1_err"] < 1e-95

    # Updated 18-candidate scorecard
    sc = prong2_data["unified_6gate_scorecard"]
    assert sc["n_candidates"] == 18
    assert sc["explicit_6gate_completions"] == ["Pure_EH", "TypeII_VS", "Heterotic_KLT"]
    assert sc["n_killed"] == 15
    assert sc["n_unconstructed_slices"] == 0
    assert sc["unconstructed_positive_slices"] == []
    assert sc["nonstring_survivors_all_6_gates"] == []
    assert sc["any_nonstring_passes_all_6"] is False
    for nm in ("Unconstructed_Slice_VS_plus_c_S24_in_0_to_0p377", "Unconstructed_Slice_VS_plus_c_H3_in_0_to_1p883"):
        c_entry = next(c for c in sc["candidates"] if c["candidate"] == nm)
        assert c_entry["status_verdict"] == "KILLED"
        assert c_entry["gate5_6pt_3pt_ds_sdp"] is False
        assert c_entry["passes_all_6_gates"] is False


def test_lean4_theorems_and_integer_enclosures(prong1_data: Dict[str, Any]) -> None:
    lean_path = os.path.join(_THIS_DIR, "wave10_pillar1_uniqueness_theorems.lean")
    with open(lean_path, "r") as f:
        lean_src = f.read()
    assert "sorry" not in lean_src
    assert "admit" not in lean_src
    assert re.search(r"^\s*axiom\s+", lean_src, flags=re.MULTILINE) is None

    # Verify Lean integer matrices, null vectors, d-floors, and 2D rays against prong1_results
    def _parse_int_matrix(name: str) -> List[List[int]]:
        m = re.search(rf"def\s+{name}\s*:.*?\[(.*?)\n\]", lean_src, flags=re.DOTALL)
        assert m is not None, f"Missing {name} in Lean file"
        rows = []
        for row_s in re.findall(r"\[([^\[\]]+)\]", m.group(1)):
            rows.append([int(x.strip()) for x in row_s.split(",")])
        return rows

    def _parse_int_vec(name: str) -> List[int]:
        m = re.search(rf"def\s+{name}\s*:=\s*\[([^\]]+)\]", lean_src)
        if m is None:
            m = re.search(rf"def\s+{name}\s*:\s*List Int\s*:=\s*\[([^\]]+)\]", lean_src)
        assert m is not None, f"Missing {name} in Lean file"
        return [int(x.strip()) for x in m.group(1).split(",")]

    with mp.workdps(50):
        DG = mp.mpf(10**14)
        Dv = mp.mpf(10**10)
        DD = mp.mpf(10**12)
        for g_name, v_name, src_dict in [
            ("w3_J2_G", "w3_J2_v", prong1_data["witness_matrices_110dps"]["n3_J2"]),
            ("w4_J2_min_G", "w4_J2_min_v", prong1_data["minimal_null_witnesses_110dps"]["n4_J2_minimal"]),
            ("w5_J2_min_G", "w5_J2_min_v", prong1_data["minimal_null_witnesses_110dps"]["n5_J2_minimal"]),
        ]:
            G_int = _parse_int_matrix(g_name)
            G_mp = [[mp.mpf(s) for s in r] for r in src_dict["G_mp_str"]]
            assert len(G_int) == len(G_mp)
            for i in range(len(G_mp)):
                for j in range(len(G_mp)):
                    assert abs(G_mp[i][j] * DG - G_int[i][j]) <= mp.mpf("1")

            v_int = _parse_int_vec(v_name)
            v_mp = [mp.mpf(s) for s in src_dict["null_vec_v0_1_str"]]
            if v_mp[0] < 0:
                v_mp = [-x for x in v_mp]
            assert len(v_int) == len(v_mp)
            assert v_int[0] == 10**10
            for i in range(len(v_mp)):
                assert abs(v_mp[i] * Dv - v_int[i]) <= mp.mpf("1")

        # Verify Lean d-floors and 2D (S24, H3_m2) rays strictly bound prong1 d4s values
        d_s = prong1_data["d4s_basis_samples_n3_to_5"]
        assert 168750000000 <= mp.mpf(str(d_s["n3_J2"]["S24"])) * DD
        assert 648223733938 <= abs(mp.mpf(str(d_s["n4_J2"]["S24"]))) * DD
        assert 129805996472 <= abs(mp.mpf(str(d_s["n4_J2"]["H2_m2"]))) * DD
        assert 58268519950 <= abs(mp.mpf(str(d_s["n5_J2"]["H3_m2"]))) * DD
        assert 96428571428 <= mp.mpf(str(d_s["n3_J2"]["H3_m2"])) * DD
        assert 23381204333 <= mp.mpf(str(d_s["n4_J2"]["H3_m2"])) * DD
        assert 375991325349 <= mp.mpf(str(d_s["n5_J2"]["S24"])) * DD

    env = {**os.environ, "ELAN_OFFLINE": "1"}
    proc = subprocess.run([*_LEAN_CMD, lean_path], capture_output=True, text=True, env=env, timeout=60)
    assert proc.returncode == 0, f"Lean stderr: {proc.stderr}\nstdout: {proc.stdout}"
    assert proc.stdout.strip() == "" and proc.stderr.strip() == "", f"Unexpected Lean output/warnings: {proc.stdout} {proc.stderr}"

    # Axiom purity check including composed enclosure bridge theorems
    ax_cmds = "\n".join([
        "",
        "#print axioms Wave10Pillar1.rank_surjectivity_zero_schur",
        "#print axioms Wave10Pillar1.box_enclosure_quad_upper",
        "#print axioms Wave10Pillar1.certified_interval_upper_bound",
        "#print axioms Wave10Pillar1.certified_interval_lower_bound",
        "#print axioms Wave10Pillar1.witness_n3_J2_S24_enclosure_cert",
        "#print axioms Wave10Pillar1.witness_n4_J2_min_S24_enclosure_cert",
        "#print axioms Wave10Pillar1.witness_n4_J2_min_H2_enclosure_cert",
        "#print axioms Wave10Pillar1.witness_n5_J2_min_H3_enclosure_cert",
        "#print axioms Wave10Pillar1.concrete_2d_three_ray_cone_collapse_S24_H3",
    ])
    ax_proc = subprocess.run(
        [*_LEAN_CMD, "--stdin"], input=lean_src + ax_cmds, capture_output=True, text=True, env=env, timeout=60
    )
    assert ax_proc.returncode == 0
    assert "sorryAx" not in ax_proc.stdout
    for line in ax_proc.stdout.splitlines():
        if "depends on axioms:" in line:
            axioms_str = line.split("[", 1)[1].split("]", 1)[0]
            used = {a.strip() for a in axioms_str.split(",") if a.strip()}
            assert used <= {"propext", "Classical.choice", "Quot.sound"}, f"Disallowed axioms: {used}"


def test_figures_pdf_fonts_report_mirror_and_hygiene() -> None:
    stems = [
        "fig1_multispin_6pt_collapse",
        "fig2_nonlinear_regimes_and_eft_wilsons",
        "fig3_18_candidate_6gate_scorecard",
    ]
    for st in stems:
        for ext in ("png", "pdf", "svg"):
            assert os.path.exists(os.path.join(_FIG_DIR, f"{st}.{ext}")), f"Missing {st}.{ext}"
        pdf_p = os.path.join(_FIG_DIR, f"{st}.pdf")
        out = subprocess.run([_PDFFONTS_BIN, pdf_p], capture_output=True, text=True, check=True).stdout
        font_lines = out.splitlines()[2:]
        assert len(font_lines) >= 1
        fonts = set()
        for ln in font_lines:
            if not ln.strip():
                continue
            fname = ln.split()[0]
            base = fname.split("+", 1)[-1]
            fonts.add(base)
        assert fonts <= {"ArialMT", "Arial-BoldMT"}, f"Disallowed PDF fonts in {st}.pdf: {fonts}"

    # Check report links strictly relative and zero banned token
    report_path = os.path.join(_THIS_DIR, "report.md")
    assert os.path.exists(report_path), "Missing report.md"
    with open(report_path, "r") as f:
        rep = f.read()
    assert "file://" not in rep
    assert "worktrees/" not in rep
    assert "/Users/" not in rep
    for m in re.finditer(r"\[[^\]]+\]\(([^)]+)\)", rep):
        target = m.group(1)
        if not target.startswith("http"):
            resolved = os.path.normpath(os.path.join(_THIS_DIR, target.split("#")[0]))
            assert os.path.exists(resolved), f"Broken relative link in report.md: {target}"

    # Banned token scan across all text/code/JSON/SVG/TSV deliverables
    for root, _, files in os.walk(_THIS_DIR):
        if "__pycache__" in root:
            continue
        for fn in files:
            fp = os.path.join(root, fn)
            if fn.endswith((".py", ".json", ".lean", ".md", ".tsv", ".svg")):
                with open(fp, "r", encoding="utf-8", errors="ignore") as fh:
                    txt = fh.read().lower()
                assert _BANNED_TOKEN not in txt, f"Banned token found in {fp}"

    # Scratch mirror parity (SHA-256 identity)
    mirror_files = [
        "prong1_multispin_6pt_gram.py",
        "prong1_multispin_results.json",
        "cache_vs_6pt_multispin_115dps.json",
        "prong2_nonlinear_eft_uniqueness.py",
        "prong2_nonlinear_eft_results.json",
        "wave10_pillar1_uniqueness_theorems.lean",
        "make_pillar1_figures.py",
        "test_wave10_pillar1.py",
        "report.md",
        "decisions.tsv",
    ] + [f"figures/{st}.{ext}" for st in stems for ext in ("png", "pdf", "svg")]

    for rel in mirror_files:
        src = os.path.join(_THIS_DIR, rel)
        dst = os.path.join(_SCRATCH_DIR, rel)
        assert os.path.exists(src), f"Missing repo file {src}"
        assert os.path.exists(dst), f"Missing scratch mirror file {dst}"
        assert _sha256(src) == _sha256(dst), f"SHA-256 mismatch on {rel}"
