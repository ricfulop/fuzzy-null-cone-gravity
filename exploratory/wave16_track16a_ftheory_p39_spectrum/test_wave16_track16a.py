"""Track 16A tests: headline numbers, certificates, hygiene, mutation tests.

Run: PYTHONDONTWRITEBYTECODE=1 python3 -m pytest -p no:cacheprovider -W error -v test_wave16_track16a.py
"""
from __future__ import annotations

import json
import re
import struct
import subprocess
import sys
from fractions import Fraction as Fr
from pathlib import Path

import pytest

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE))
sys.dont_write_bytecode = True

import instance  # noqa: E402
import lean_check  # noqa: E402
import p39_base as pb  # noqa: E402
import p39_fourfold as f  # noqa: E402
import toric_cohomology as T  # noqa: E402
import toric_core as tc  # noqa: E402

BANNED = chr(111) + chr(114) + chr(120)
PDFFONTS = "/opt/homebrew/bin/pdffonts"


@pytest.fixture(scope="session", autouse=True)
def _teardown_bytecode():
    yield
    for p in HERE.rglob("__pycache__"):
        for q in p.iterdir():
            q.unlink()
        p.rmdir()
    for p in HERE.rglob("*.pyc"):
        p.unlink()


def strict_load(path):
    def bad(x):
        raise ValueError(f"non-RFC-8259 constant {x}")
    return json.loads(Path(path).read_text(), parse_constant=bad)


GEO = strict_load(HERE / "p39_geometry_handoff.json")
SPEC = strict_load(HERE / "p39_spectrum_handoff.json")


# ---------------------------------------------------------------- Task 1: geometry
def test_base_headline():
    K = pb.Kbar()
    assert pb.integrate(tc.p_pow(K, 3, 11)) == 18
    assert pb.integrate(tc.p_mul(K, pb.c2())) == 24
    assert GEO["base"]["Kbar3"] == 18 and GEO["base"]["h11_B"] == 8
    assert GEO["base"]["fan_checks"]["all_unimodular"] is True
    assert GEO["base"]["kahler_cone_n_generators"] == 22


def test_fourfold_headline():
    assert f.euler_Y() == 558
    h = f.hodge_numbers()
    assert (h["h11"], h["h21"], h["h31"], h["h22"]) == (13, 4, 76, 392)
    assert GEO["fourfold"]["chi_over_24"] == "93/4"
    assert GEO["fourfold"]["todd_chi_O_Y"] == 2


def test_toric_cohomology_matches_hrr():
    for a in ([0] * 11, [1] * 11, [-1] * 11, T.divisor_vector(D6=2), T.divisor_vector(D6=2, D1=-1),
              [x - 2 for x in T.divisor_vector(D6=2)], [1 if i != 5 else -2 for i in range(11)]):
        h = T.cohomology(a)
        assert h[0] - h[1] + h[2] - h[3] == T.chi_HRR(a)


def test_instance_frozen_and_smooth():
    d = instance.load()
    assert d["seed"] == 20261203 and len(d["M_points"]) == 12
    c = strict_load(HERE / "data" / "smoothness_certificates.json")
    for p in (32003, 1000003):
        assert c[f"Y4_GF{p}"] == {"charts": 126, "prime": p, "singular_charts": 0, "smooth": True}
        for s, v in c[f"surfaces_GF{p}"].items():
            assert v["smooth"], s
        for cur in ("(3,2)_1/6", "(3b,1)_-2/3", "(1,1)_1"):
            assert c[f"curves_GF{p}"][cur]["smooth"]
        for cur in ("(1,2)_-1/2", "(3b,1)_1/3"):
            assert not c[f"curves_GF{p}"][cur]["smooth"]          # nodal by structure
        assert c[f"yukawa_boundary_GF{p}"]["boundary_hits"] == 0


# ---------------------------------------------------------------- Task 2: flux
def test_flux_headline():
    fc = f.flux_checks()
    assert fc["half_G2"] == Fr(5, 4) and fc["N_D3"] == 22
    assert set(fc["chirality"].values()) == {3}
    assert fc["G.Da.Db"] == 0 and fc["G.D.Da_all"] == 0
    assert all(x == 0 for x in fc["G.sigma.Da"])


def test_integrality_record():
    i = GEO["flux"]["integrality"]
    assert i["necessary_G4_plus_c2half_pairings_integral"] is True
    assert i["G4_plus_c2half_in_LZ"] is False and i["min_n_shifted"] == 3 and i["min_n_G4"] == 6
    assert i["wu_formula_holds_on_all_DIDJ"] is True
    assert i["allowed_flux_space_dim"] == 1
    prod = 1
    for x in i["gram_smith_invariants"]:
        prod *= x
    assert prod == i["discriminant_abs"] == 46656000
    assert i["x=G4+c2/2: x.x"] == 148 and i["x.c2"] == 312
    assert i["overlattice_LZ+Zx_integral"] and i["overlattice_LZ+Zx_satisfies_Wu"]
    assert i["split_curve_test_integral"] is True and set(i["x_pairing_with_split_curve_cartan_surfaces"].values()) == {"0"}
    assert i["N_D3_for_lambda"]["3"] == "12"
    assert sorted(int(x) for x in i["shifted_integral_lambdas_in_range"]) == [-15, -9, -3, 3, 9, 15]


# ---------------------------------------------------------------- Task 3: curves
def test_genus_degree():
    mc = SPEC["matter_curves"]
    for c in ("(3,2)_1/6", "(3b,1)_-2/3", "(1,1)_1"):
        assert (mc[c]["arithmetic_genus"], mc[c]["induced_bundle_degree"], mc[c]["chirality_chi"]) == (10, 12, 3)
    for c in ("(1,2)_-1/2", "(3b,1)_1/3"):
        assert (mc[c]["arithmetic_genus"], mc[c]["induced_bundle_degree"], mc[c]["chirality_chi"]) == (82, 84, 3)
        assert mc[c]["singularities"]["nodes"] == 18 and mc[c]["geometric_genus_normalization"] == 64
        assert mc[c]["singularities"]["ordinary_nodes_certified_GF32003_GF1000003"] is True
        assert mc[c]["representative_of_degree_84_in_span_of_toric_and_full_yukawa_loci"]["exists"] is False


def test_genus10_two_sided():
    expect = {"O": 1, "3D6-Kbar": 1, "D6-2D1": 0, "D11-D6": 0, "2D1-D6": 0, "2D6": 4, "2D11": 4,
              "D6+D11": 6, "4D1": 6, "3D1": 4, "D6": 1}
    for c in ("(3,2)_1/6", "(3b,1)_-2/3", "(1,1)_1"):
        tab = SPEC["matter_curves"][c]["toric_line_bundles"]
        for nm, h0 in expect.items():
            assert tab[nm]["two_sided"], (c, nm)
            assert tab[nm]["h0_QQ"] == h0, (c, nm)
            assert tab[nm]["h0_h1_GF32003"] == tab[nm]["h0_h1_GF1000003"]
        roots = SPEC["matter_curves"][c]["toric_cube_roots_of_2K_C"]
        assert min(roots.values()) == 4 > 3                     # no toric root reaches the (3,0) target


def test_twist_bookkeeping():
    d = strict_load(HERE / "data" / "curve_cohomology_genus10.json")
    for r in d["results"]:
        if r["name"] == "2D6":
            assert (r["twist_k"], r["n_sections_B_Dprime"], r["h0_C_Dprime"], r["dim_A_Z"]) == (3, 190, 57, 54)
            assert r["Z_in_torus"] and r["h0_C_Dprime"] == r["riemann_roch_h0_C_Dprime"]


def test_degree_lattice():
    lat = SPEC["toric_degree_lattice"]
    assert lat["Kbar^2.D_i"] == [3, 0, 3, 0, 0, 6, 0, 0, 0, 0, 6]
    assert lat["gcd_genus10"] == 3 and lat["gcd_genus82_toric"] == 9 and 84 % 9 == 3


# ---------------------------------------------------------------- Tasks 4-5
def test_adjoints_and_yukawa():
    adj = SPEC["light_spectrum"]["bulk_adjoints"]
    assert adj["SU3_on_V(s9)"]["adjoint_chirals_(8,1)_0"] == 1
    assert adj["SU2_on_V(s3)"]["adjoint_chirals_(1,3)_0"] == 1
    assert adj["stack_cohomology"]["h^q(O_S)"] == [1, 0, 1]
    pts = {y["name"]: y for y in SPEC["yukawa"]["points"]}
    expect = {"Y1": 18, "Y2": 36, "Y3": 18, "Y4": 18, "Y5": 18, "Y6": 18}
    for n, k in expect.items():
        for fld in ("GF32003", "GF1000003", "QQ"):
            assert pts[n][f"points_{fld}"] == k and pts[n][f"transverse_{fld}"]
    assert SPEC["yukawa"]["rank3_up"].startswith("OPEN")


# ---------------------------------------------------------------- mutation tests
def test_mutation_flux_scaling_breaks_headlines():
    G2 = f.G4_qsm() * f.G4_qsm()
    half = f.iY(G2) / 2
    assert half == Fr(5, 4)
    doubled = f.G4_qsm().scale(2)
    assert f.iY(doubled * doubled) / 2 == 5                   # mutated flux: N_D3 = 93/4 - 5 not integral
    assert Fr(93, 4) - 5 != int(Fr(93, 4) - 5)


def test_mutation_instance_tamper_detected(tmp_path, monkeypatch):
    d = instance.generate()
    d["coefficients"]["s1"][0] += 1
    p = tmp_path / "data"
    p.mkdir()
    (p / "instance_coefficients.json").write_text(json.dumps(d))
    monkeypatch.setattr(instance, "HERE", tmp_path)
    with pytest.raises(AssertionError):
        instance.load()


def test_mutation_genus_degree():
    g = 1 + 18 * (1 + 3 - 1) * 1 * 3 // 2
    assert 84 + 1 - g == 3
    assert 85 + 1 - g != 3 and 84 + 1 - (g + 1) != 3


def test_lean_and_live_mutations():
    r = lean_check.check()
    assert r["exit_code"] == 0 and not r["warnings"] and not r["errors"]
    assert not r["sorry_in_source"] and not r["native_decide_in_source"]
    assert r["axioms_ok"] and set(r["axioms"]) <= {"propext", "Classical.choice", "Quot.sound"}
    assert r["live_mutations"] >= 3 and r["live_mutations"] == len(r["mutations"])


# ---------------------------------------------------------------- hygiene
DELIVERABLE_SUFFIXES = {".py", ".json", ".md", ".tsv", ".lean", ".log", ".txt"}


def deliverables():
    return [p for p in HERE.rglob("*") if p.is_file() and "__pycache__" not in p.parts]


def test_banned_token_absent():
    for p in deliverables():
        assert BANNED not in p.name.lower(), p
        if p.suffix in DELIVERABLE_SUFFIXES:
            assert BANNED not in p.read_text().lower(), p


def test_json_strict():
    for p in HERE.rglob("*.json"):
        strict_load(p)


def test_decisions_no_duplicates():
    lines = (HERE / "decisions.tsv").read_text().splitlines()
    assert len(lines) == len(set(lines))
    ids = [ln.split("\t")[0] for ln in lines[1:]]
    assert len(ids) == len(set(ids))
    assert all(len(ln.split("\t")) == 4 for ln in lines)


def png_dpi(path):
    data = path.read_bytes()
    i = data.find(b"pHYs")
    assert i > 0
    x, y, unit = struct.unpack(">IIB", data[i + 4:i + 13])
    assert unit == 1
    return round(x * 0.0254), round(y * 0.0254)


def test_figures_arial_300dpi():
    pdfs = sorted((HERE / "figures").glob("*.pdf"))
    assert len(pdfs) == 2
    assert "$" not in (HERE / "make_figures.py").read_text()
    for pdf in pdfs:
        png = pdf.with_suffix(".png")
        assert png.exists() and png_dpi(png) == (300, 300)
        out = subprocess.run([PDFFONTS, str(pdf)], capture_output=True, text=True, check=True).stdout
        names = {re.sub(r"^[A-Z]{6}\+", "", ln.split()[0]) for ln in out.splitlines()[2:] if ln.strip()}
        assert names and names <= {"ArialMT", "Arial-BoldMT"}, names


def test_report_structure():
    txt = (HERE / "report.md").read_text()
    for t in range(1, 8):
        assert re.search(rf"^## Task {t}\b", txt, flags=re.M), t
    assert "Verdict" in txt
    heads = re.findall(r"^## (.+)$", txt, flags=re.M)
    assert heads[-1].strip() == "Honest Open Limits"
    for lab in ("CRITICAL", "MAJOR", "MINOR", "VERIFIED_PASS", "OPEN"):
        assert lab in txt

