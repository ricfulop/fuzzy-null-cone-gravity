"""Track 18B tests: hygiene contract, headline numbers recomputed from raw data, mutations,
and handoff consistency.  Run from this folder:

    pytest -p no:cacheprovider -W error -v test_track18b.py

Standard library plus pytest; the Lean test calls the pinned Lean 4.36.0 binary.
"""
import copy
import json
import re
import subprocess
from fractions import Fraction as Fr
from itertools import product
from pathlib import Path

import pytest

import handoff43
from analysis43 import DiscriminantGroup

HERE = Path(__file__).resolve().parent
TOKEN = (chr(111) + chr(114) + chr(120)).encode()
LEAN = "/Users/ricfulop/.elan/toolchains/leanprover--lean4---v4.36.0/bin/lean"
PDFFONTS = "/opt/homebrew/bin/pdffonts"
ALLOWED_FONTS = {"ArialMT", "Arial-BoldMT"}
ALLOWED_AXIOMS = {"propext", "Classical.choice", "Quot.sound"}


@pytest.fixture(scope="session", autouse=True)
def remove_bytecode():
    """Session teardown: delete this folder's .pyc files and __pycache__ directories."""
    yield
    for pyc in HERE.rglob("*.pyc"):
        pyc.unlink()
    for cache in sorted(HERE.rglob("__pycache__"), key=lambda p: -len(p.parts)):
        if cache.is_dir() and not any(cache.iterdir()):
            cache.rmdir()


def load(name):
    return json.loads((HERE / name).read_text())


def strict_load(path):
    def bad_constant(c):
        raise ValueError(f"non-RFC-8259 constant {c} in {path.name}")
    return json.loads(path.read_text(), parse_constant=bad_constant)


def project_files():
    return [p for p in HERE.rglob("*") if p.is_file() and "__pycache__" not in p.parts and p.suffix != ".pyc"]


# ---------------------------------------------------------------- hygiene

def test_json_strict_rfc8259():
    files = sorted(HERE.glob("*.json"))
    assert len(files) >= 18
    for p in files:
        obj = strict_load(p)
        json.dumps(obj, allow_nan=False)


def test_banned_token_absent_everywhere():
    hits = [str(p.relative_to(HERE)) for p in project_files() if TOKEN in p.read_bytes().lower()]
    hits += [str(p.relative_to(HERE)) for p in project_files() if TOKEN.decode() in p.name.lower()]
    assert hits == []


def test_figure_fonts_arial_only():
    pdfs = sorted(HERE.glob("*.pdf"))
    assert pdfs
    for pdf in pdfs:
        out = subprocess.run([PDFFONTS, str(pdf)], capture_output=True, text=True, check=True).stdout
        names = {line.split()[0].split("+")[-1] for line in out.splitlines()[2:] if line.strip()}
        assert names and names <= ALLOWED_FONTS, (pdf.name, names)


def test_png_is_300_dpi_and_has_pdf_twin():
    pngs = sorted(HERE.glob("*.png"))
    assert pngs
    for png in pngs:
        data = png.read_bytes()
        i = data.index(b"pHYs")
        ppm_x = int.from_bytes(data[i + 4:i + 8], "big")
        ppm_y = int.from_bytes(data[i + 8:i + 12], "big")
        assert round(ppm_x * 0.0254) == round(ppm_y * 0.0254) == 300
        assert png.with_suffix(".pdf").exists()


def test_no_mathtext_in_figure_code():
    assert "$" not in (HERE / "fig43.py").read_text()


def test_decisions_tsv_unique_rows():
    rows = (HERE / "decisions.tsv").read_text().rstrip("\n").split("\n")
    header = rows[0].split("\t")
    assert header[:3] == ["id", "stage", "decision"]
    body = rows[1:]
    assert len(body) >= 15
    assert len(set(body)) == len(body)
    assert len({r.split("\t")[0] for r in body}) == len(body)
    assert len({r.split("\t")[2] for r in body}) == len(body)
    assert all(len(r.split("\t")) == len(header) for r in body)


def test_report_structure():
    text = (HERE / "report.md").read_text()
    for task in ("Task 1", "Task 2", "Task 3", "Task 4", "Task 5"):
        assert re.search(rf"^## {task}\b.*Verdict", text, flags=re.M), task
    for label in ("CRITICAL", "MAJOR", "MINOR", "VERIFIED_PASS", "OPEN"):
        assert label in text
    assert "## Certified versus numerical" in text
    headings = re.findall(r"^## (.+)$", text, flags=re.M)
    assert headings[-1] == "Honest Open Limits"


# ---------------------------------------------------------------- certificates

def test_smoothness_certificates_two_primes():
    for m in ("gen", "tun", "e1s", "e0y"):
        for p in (32003, 1000003):
            d = load(f"smooth_{m}_{p}.json")
            assert d["member"] == m and d["prime"] == p
            assert d["n_z_free_charts"] == len(d["charts"]) == 39
            assert d["all_unit"] is True and d["complete"] is True
            assert all(c["unit"] for c in d["charts"])


def test_surfaces_certified_and_splits():
    s = load("surfaces43.json")
    assert len(s["surfaces"]) == 16
    assert all(v["certified"] for v in s["surfaces"].values())
    assert len(s["splits"]) == 7 and all(v["identity_holds"] for v in s["splits"].values())
    m = load("members43.json")
    assert m["e1s"]["vanish_on_line"] == [1, 5]
    assert all(m["e1s"]["checks"].values())


# ---------------------------------------------------------------- headline numbers, recomputed

def dot(a, b):
    return sum(Fr(x) * Fr(y) for x, y in zip(a, b))


def g_squared(geo):
    G = [Fr(v) for v in geo["G_coefficients"]]
    return sum(G[i] * geo["gram"][i][j] * G[j] for i in range(21) for j in range(21))


def test_row43_invariants():
    geo, hod = load("geometry43.json"), load("hodge43.json")
    assert geo["row"] == [3, 1, 5, 1]
    assert geo["chi"] == 1056 and geo["c2_squared"] == 832 and geo["todd_check"] == 1440
    h11, h21, h31, h22 = hod["h11"], hod["h21"], hod["h31"], hod["h22"]
    assert (h11, h21, h31, h22) == (6, 0, 162, 716)
    assert 6 * (8 + h11 + h31 - h21) == geo["chi"]
    assert 44 + 4 * h11 - 2 * h21 + 4 * h31 == h22
    assert geo["rank_L_sage"] == 10 and geo["smith_sage"] == [1] * 6 + [3, 3, 144, 144]


def test_row43_lattice_recomputed_from_gram():
    geo = load("geometry43.json")
    dg = DiscriminantGroup(geo["gram"])
    assert dg.rank == 10
    assert dg.d == [1] * 6 + [3, 3, 144, 144]
    assert dg.moduli == [3, 3, 144, 144]
    cx = dg.coords(geo["x_pairings"])
    assert dg.order(cx) == 12


def test_unique_flux_and_tadpole():
    geo = load("geometry43.json")
    assert geo["flux_conditions_rank"] == 10 and geo["flux_kernel_beyond_L"] == 0
    assert geo["corrected_flux_3_19"] == ["1/24", "1/3", "-1/24", "-2/3", "1/24", "0"]
    assert geo["corrected_flux_reproduces_G"] is True and geo["printed_flux_reproduces_G"] is False
    G2 = g_squared(geo)
    assert G2 == 2 == Fr(geo["G_squared"])
    assert Fr(geo["chi"], 24) - G2 / 2 == 43 == Fr(geo["N_D3"])
    assert all(v == geo["indices"][k] for k, v in
               {"2_1": "-3", "3_1": "3", "3_3": "3", "32": "-3", "1m": "3",
                "2_2": "0", "3_2": "0", "3_4": "0", "1p": "0"}.items())


def test_obstruction_pairing_recomputed():
    geo = load("geometry43.json")
    S = geo["surfaces"]["E1s_section"]
    GS = dot(geo["G_coefficients"], S["pairings"])
    assert GS == Fr(2, 3) == Fr(S["G_S"])
    assert Fr(S["c2_S"]) == 6
    xS = GS + Fr(S["c2_S"]) / 2
    assert xS == Fr(11, 3) and xS.denominator == 3
    dg = DiscriminantGroup(geo["gram"])
    assert dg.pair_pv(geo["x_pairings"], S["pairings"]) == Fr(11, 3)
    # Bl-style invariants of S: chi = 4, K^2 = 8, S.S = 10; adjunction c2.S = chi - K^2 + S.S
    assert (int(S["chi_top"]), int(S["K_S_squared"]), int(S["S_S"])) == (4, 8, 10)
    assert 4 - 8 + 10 == 6
    R = geo["surfaces"]["E1s_residual"]
    assert Fr(R["x_S"]) == Fr(34, 3)


def test_obstruction_only_on_certified_section_surfaces():
    a = load("analysis43.json")["row43_six_dim"]
    assert a["obstructing_certified"] == ["E1s_residual", "E1s_section"]
    assert a["x_in_K_perp"] is False and a["x_order"] == 12
    assert a["x_primary"]["3"]["order"] == 3
    assert a["surfaces"]["C_x"]["c2_S"] == "-4" and a["surfaces"]["C_x"]["S_S"] == "0"


def test_family_line_integral_only_when_nine_divides_n():
    fam = load("analysis43.json")["row43_six_dim"]["family_line"]
    for n in range(19):
        rec = fam[str(n)]
        assert rec["pairs_integrally_with_all_surfaces"] == (n % 9 == 0)
    assert fam["18"]["order"] == 1 and fam["18"]["N_D3"] == "8"
    assert fam["3"]["N_D3"] == "43" and fam["3"]["order"] == 12


def test_row33_class_level():
    r7, a = load("rows7.json")["1,3,7,3"], load("analysis43.json")["row33_seven_dim"]
    assert r7["chi"] == 864 and r7["G_squared"] == "6" and r7["N_D3"] == "33"
    dg = DiscriminantGroup(r7["gram"])
    assert dg.order(dg.coords(r7["x_pairings"])) == 4
    for name, rec in r7["surfaces"].items():
        assert dg.pair_pv(r7["x_pairings"], rec["pairings"]).denominator == 1, name
    six = r7["family_line"]["6"]
    assert dg.order(dg.coords(six["pairings"])) == 1 and six["N_D3"] == "24"
    assert a["x_in_K_perp"] is True and a["K_perp_order"] == 16 and a["certified_surfaces"] == []


def test_phase_transport():
    pg = load("phase_geometry43.json")
    assert set(pg) == {"e1+f1->e0+f2", "f0+t->f2+s"}
    for rec in pg.values():
        assert rec["consistent"] and rec["G_pinned"] and rec["chi"] == 1056
        assert rec["G_squared"] == "2" and rec["N_D3"] == "43"
        assert Fr(rec["x_S"]).denominator == 3
    assert "E1s_section" in pg["e1+f1->e0+f2"]["surfaces_avoiding_locus"]
    assert pg["e1+f1->e0+f2"]["x_S"] == "11/3"


def test_parity_formula_on_C_x_all_residues():
    rec = load("parity43.json")["surfaces"]["C_x"]
    assert rec["c2_S"] == "n3*s7 + s7*s9 - 4*n3 - 10"
    for n3, s7, s9 in product(range(-6, 7), repeat=3):
        c2C = n3 * s7 + s7 * s9 - 4 * n3 - 10
        assert (c2C - s7 * (s9 + n3)) % 2 == 0
    other = load("parity43.json")["surfaces"]["sec_e1|s"]
    assert other["equals_s7_s9_plus_n3_mod2"] is False


def test_nl_escape_unique_survivor_recomputed():
    nl = load("nl_escape43.json")
    perp2, xS, gS, G2, chi = Fr(88, 9), Fr(11, 3), Fr(2, 3), Fr(2), 1056
    found = []
    for n in range(-400, 401):
        a = (n - xS) / perp2
        nd3 = Fr(chi, 24) - (G2 + a * a * perp2) / 2
        if nd3 >= 0 and nd3.denominator == 1:
            found.append((a, nd3, gS + a * perp2))
    assert found == [(Fr(-3, 2), Fr(32), Fr(-14))]
    assert nl["survivors"] == [{"a": "-3/2", "x_S": "-11", "N_D3": "32", "G_S": "-14"}]
    assert nl["exact_mssm_escape_along_S_perp"] is False


# ---------------------------------------------------------------- Lean

def test_lean_compiles_clean_with_allowed_axioms():
    src = (HERE / "Track18B.lean").read_text()
    code = re.sub(r"--[^\n]*", "", re.sub(r"/-.*?-/", "", src, flags=re.S))
    assert "sorry" not in code and "native_decide" not in code
    assert re.search(r"^import", code, flags=re.M) is None
    r = subprocess.run([LEAN, str(HERE / "Track18B.lean")], capture_output=True, text=True)
    out = r.stdout + r.stderr
    assert r.returncode == 0, out
    assert not re.search(r"warning|error", out)
    theorems = re.findall(r"^theorem (\w+)", code, flags=re.M)
    assert len(theorems) >= 20
    printed = re.findall(r"'(\w+)' (?:depends on axioms|does not depend)", out)
    assert sorted(printed) == sorted(theorems)
    axioms = set()
    for m in re.finditer(r"depends on axioms: \[([^\]]*)\]", out):
        axioms |= {a.strip() for a in m.group(1).split(",")}
    assert axioms <= ALLOWED_AXIOMS


def test_lean_mutation_is_killed(tmp_path):
    """Mutation test: corrupt one pairing of the obstruction surface; Lean must reject it."""
    src = (HERE / "Track18B.lean").read_text()
    old = "def vS : List Int := ["
    assert src.count(old) == 1
    mut = tmp_path / "Mut.lean"
    mut.write_text(src.replace(old, old + "1 + "))
    r = subprocess.run([LEAN, str(mut)], capture_output=True, text=True)
    assert r.returncode != 0
    rec = load("lean_mutations.json")
    assert rec["main_exit"] == 0 and len(rec["mutations"]) >= 3
    assert all(m["killed"] for m in rec["mutations"])


# ---------------------------------------------------------------- mutations of key inputs

def test_mutation_gram_entry_breaks_tadpole():
    geo = copy.deepcopy(load("geometry43.json"))
    assert Fr(geo["chi"], 24) - g_squared(geo) / 2 == 43
    geo["gram"][0][0] += 1
    assert Fr(geo["chi"], 24) - g_squared(geo) / 2 != 43


def test_mutation_surface_pairing_breaks_obstruction_value():
    geo = copy.deepcopy(load("geometry43.json"))
    S = geo["surfaces"]["E1s_section"]
    j = next(i for i, v in enumerate(geo["G_coefficients"]) if Fr(v) != 0)
    S["pairings"][j] = str(Fr(S["pairings"][j]) + 1)
    assert dot(geo["G_coefficients"], S["pairings"]) + 3 != Fr(11, 3)


def test_mutation_flux_vector_changes_G():
    geo = copy.deepcopy(load("geometry43.json"))
    geo["G_coefficients"][1] = str(Fr(geo["G_coefficients"][1]) + Fr(1, 24))
    assert g_squared(geo) != 2


# ---------------------------------------------------------------- handoff consistency

def test_handoff_matches_fresh_build():
    rec = strict_load(HERE / "track18b_handoff.json")
    assert handoff43.check(rec) == []
    assert rec == handoff43.build()
    v = rec["verdicts"]
    assert v["task2_row43_integrality"] == "OBSTRUCTED" and v["task3_row33"] == "OPEN"
    assert v["p3_rows_hot_backup"] == "HOLD"
    assert rec["row43"]["obstruction"]["x_S"] == "11/3"


def mutate(value):
    if isinstance(value, bool):
        return not value
    if isinstance(value, int):
        return value + 1
    if isinstance(value, float):
        return value + 1.0
    if isinstance(value, str):
        return value + "x"
    if isinstance(value, list):
        return value + [0] if value else [0]
    if value is None:
        return 0
    raise TypeError(type(value))


def set_path(obj, path, value):
    for k in path[:-1]:
        obj = obj[k]
    obj[path[-1]] = value


def test_altering_any_handoff_field_fails_consistency():
    rec = strict_load(HERE / "track18b_handoff.json")
    paths = [p for p, _ in handoff43.leaves(rec)]
    assert len(paths) >= 100
    fresh = dict(handoff43.leaves(handoff43.build()))
    escaped = []
    for path in paths:
        bad = copy.deepcopy(rec)
        set_path(bad, path, mutate(fresh[path]))
        if not handoff43.check(bad):
            escaped.append(path)
    assert escaped == []


def test_type_change_in_handoff_is_detected():
    rec = strict_load(HERE / "track18b_handoff.json")
    bad = copy.deepcopy(rec)
    bad["row43"]["chi"] = "1056"
    assert ("row43", "chi") in handoff43.check(bad)
    bad = copy.deepcopy(rec)
    bad["row43"]["extra_field"] = 1
    assert handoff43.check(bad) != []
