"""Track 17C tests: hygiene, exact re-checks of the certificates, headline numbers, handoff consistency,
mutations. Run from this folder:  pytest -p no:cacheprovider -W error -v test_track17c.py
"""
from __future__ import annotations

import hashlib
import json
import re
import shutil
import subprocess
from fractions import Fraction as F
from pathlib import Path

import numpy as np
import pytest

import certify as cf
import csmodel as cs
import separator as sep
import vbasis as vb

HERE = Path(__file__).resolve().parent
BANNED = (chr(111) + chr(114) + chr(120)).encode()
TAG = "b300_j1000"
RAYS = list(range(24))
LABELS = ("CRITICAL", "MAJOR", "MINOR", "VERIFIED_PASS", "OPEN")


@pytest.fixture(scope="session", autouse=True)
def _clean_bytecode():
    yield
    for p in HERE.rglob("*.pyc"):
        p.unlink()
    for d in sorted(HERE.rglob("__pycache__"), reverse=True):
        shutil.rmtree(d, ignore_errors=True)


def load(p):
    return json.loads(Path(p).read_text())


def _strict(c):
    raise ValueError(f"non-finite JSON constant {c}")


@pytest.fixture(scope="session")
def src_C():
    return sep.source_and_contacts()


_SRC_BY_FACTOR = {}


def _src_C_for(factor, default):
    """Source and contacts of the certificate's own mass grid (the source depends on the grid factor)."""
    if factor == sep.CASE["factor"]:
        return default
    if factor not in _SRC_BY_FACTOR:
        _SRC_BY_FACTOR[factor] = sep.source_and_contacts(dict(sep.CASE, factor=factor))
    return _SRC_BY_FACTOR[factor]


@pytest.fixture(scope="session")
def island():
    return load(HERE / "island_v2.json")


@pytest.fixture(scope="session")
def matching():
    return load(HERE / "matching_v2.json")


@pytest.fixture(scope="session")
def nodes():
    return load(HERE / "results" / f"nodes_{TAG}.json")


def files():
    return [p for p in HERE.rglob("*") if p.is_file() and "__pycache__" not in p.parts and p.suffix != ".pyc"]


# ----------------------------------------------------------------------------- hygiene

def test_no_banned_token_in_files_names_and_pdf_bytes():
    hits = []
    for p in files():
        if BANNED in str(p.relative_to(HERE)).lower().encode():  # file and every directory name
            hits.append(("name", str(p)))
        if BANNED in p.read_bytes().lower():
            hits.append(("bytes", str(p)))
    assert not hits, hits


def test_all_json_strict():
    for p in HERE.rglob("*.json"):
        json.loads(p.read_text(), parse_constant=_strict)


def test_decisions_tsv_unique_rows():
    rows = [r for r in (HERE / "decisions.tsv").read_text().splitlines() if r.strip()]
    assert len(rows) >= 10
    assert len(rows) == len(set(rows))
    assert all(len(r.split("\t")) == len(rows[0].split("\t")) for r in rows)


def test_report_structure():
    txt = (HERE / "report.md").read_text()
    heads = [ln for ln in txt.splitlines() if ln.startswith("## ")]
    assert heads[-1].strip() == "## Honest Open Limits"
    for lab in LABELS:
        assert lab in txt
    for t in range(1, 8):
        assert f"Task {t}" in txt
    assert "Verdict" in txt


def test_figures_arial_only_and_300dpi():
    from PIL import Image
    pdfs = sorted((HERE / "figures").glob("*.pdf"))
    assert len(pdfs) >= 3
    for pdf in pdfs:
        out = subprocess.run(["/opt/homebrew/bin/pdffonts", str(pdf)], capture_output=True, text=True, check=True).stdout
        names = {ln.split()[0].split("+")[-1] for ln in out.splitlines()[2:] if ln.strip()}
        assert names and names <= {"ArialMT", "Arial-BoldMT"}, (pdf.name, names)
        png = pdf.with_suffix(".png")
        with Image.open(png) as im:
            dpi = im.info.get("dpi")
        assert dpi is not None and abs(dpi[0] - 300) < 1


def test_vendor_manifests():
    for d in ("vendor16c", "vendor_x16c"):
        for ln in (HERE / d / "MANIFEST.tsv").read_text().splitlines()[1:]:
            if not ln.strip():
                continue
            parts = ln.split("\t")
            name, digest = parts[0], parts[3]
            assert hashlib.sha256((HERE / d / name).read_bytes()).hexdigest() == digest, (d, name)
        listed = {ln.split("\t")[0] for ln in (HERE / d / "MANIFEST.tsv").read_text().splitlines()[1:] if ln.strip()}
        present = {p.name for p in (HERE / d).iterdir() if p.is_file() and p.name != "MANIFEST.tsv"}
        assert present == listed, (d, present ^ listed)


# ----------------------------------------------------------------------------- exact algebra

def test_separator_class_dimension_and_membership():
    cols, labels = vb.basis()
    assert len(cols) == 15 and len(labels) == 15
    for c in cols:
        assert vb.in_V(c)


def test_tail_telescoping_exact():
    for A in (0, 5, 999, 18974):
        for n in (1, 7, 200):
            s = sum((F(2 * J + 1, J * J * (J + 1) ** 2) for J in range(A + 1, A + n + 1)), F(0))
            assert s == F(1, (A + 1) ** 2) - F(1, (A + n + 1) ** 2)
            assert s <= F(1, (A + 1) ** 2)


def test_pi_low_below_pi():
    from math import pi
    assert cf.PI_LOW < F(pi) and cf.PI_LOW == F(3141592653589793, 10 ** 15)
    # 3.141592653589793 < pi: the 16th digit of pi is 2... (3.14159265358979323...)
    assert F(314159265358979323, 10 ** 17) > cf.PI_LOW


OUTSIDE = sorted(p.name for p in (HERE / "certs").glob("outside_*.json"))


def _nodes(factor, beta, j0):
    x, dx = cs.ic.mass_nodes(factor)
    return [dict(x=float(a), dx=float(b), J_A=int(sep.j_cut(a, beta, j0))) for a, b in zip(x, dx)]


def test_outside_certificate_set_complete():
    names = set(OUTSIDE)
    assert {f"outside_{TAG}_ray{k:02d}.json" for k in RAYS} <= names
    assert {f"outside_{TAG}_p3_ray{k:02d}.json" for k in RAYS} <= names
    assert sum(n.startswith(f"outside_{TAG}_b3d_") for n in names) == 14
    assert {n for n in names if n.startswith(f"outside_{TAG}_f8_")} == {f"outside_{TAG}_f8_ray{k:02d}.json" for k in (0, 6, 12, 18)}


def test_nodes_file_matches_grid(nodes):
    assert [(n["x"], n["dx"], n["J_A"]) for n in nodes] == [(n["x"], n["dx"], n["J_A"]) for n in _nodes(4, 300.0, 1000)]


@pytest.mark.parametrize("name", OUTSIDE)
def test_outside_certificate_exact(name, src_C):
    c = load(HERE / "certs" / name)
    assert c["verdict"] == "CERTIFIED_OUTSIDE"
    m = c["model"]
    src, C = _src_C_for(m["factor"], src_C)
    power = m.get("cap_power", 4)
    y = [F(v) for v in c["y"]]
    assert vb.in_V(y)
    d = c["direction"]
    if "_ray" in name:
        k = int(name[-7:-5])
        d2, d3 = sep.DIRECTIONS[k]
        assert d == [0, d2, d3, 0]
    yC = [cf.dot_exact(y, C[:, i]) for i in range(4)]
    yb = cf.dot_exact(y, src) + sum((g * v for g, v in zip(sep.CENTER, yC)), F(0))
    yCd = sum((di * v for di, v in zip(d, yC)), F(0))
    assert yb == F(c["y_dot_b_center"]) and yCd == F(c["y_dot_Cd"]) and yCd > 0
    nodes = _nodes(m["factor"], m["beta"], m["j0"])
    tc = load(HERE / "certs" / name.replace("outside_", "tailcert_", 1))
    assert [F(n["x"]) for n in tc["nodes"]] == [F(n["x"]) for n in nodes]
    tail, _ = cf.tail_upper(nodes, tc, cs.LAM, power)
    assert tail == F(c["tail_upper"])
    sig, t = F(c["sigma_explicit_upper"]), F(c["t_out_certified"])
    assert yb + t * yCd >= sig + tail
    assert yb + (t - F(1, 2 ** 20)) * yCd < sig + tail  # tight on the 2^-20 grid
    assert F(c["sigma_explicit_robust_upper"]) >= sig and F(c["t_out_robust"]) >= t
    assert yb + F(c["t_out_robust"]) * yCd >= F(c["sigma_explicit_robust_upper"]) + tail
    # the robust tolerance exceeds the measured float floor of the rows (three quadrature rules)
    assert c["robust_rel"] >= load(HERE / "results" / "quadconv.json")["rho_max"]


def test_recheck_covers_every_certificate():
    """recheck.py recomputed every outside sigma and re-ran the exact checker on every inside witness
    from the state cache; the record must cover the current files exactly."""
    rc = load(HERE / "results" / "recheck.json")
    names = {str(p.relative_to(HERE)) for pat in ("certs/outside_*.json", "certs/inside_*.json") for p in HERE.glob(pat)}
    assert set(rc["files"]) == names
    for n, r in rc["files"].items():
        assert r["ok"] and r["sha256"] == hashlib.sha256((HERE / n).read_bytes()).hexdigest(), n
        if r["kind"] == "outside":
            assert n.startswith("certs/outside_") and r["sigma_match"] and r["robust_match"], n
        else:
            assert n.startswith("certs/inside_") and r["exact_check"] and r["meta_match"] and r["wilson_match"], n
    assert rc["summary"] == dict(files=len(names), ok=len(names))
    assert set(rc["states_sha256"]) == {"b300_j1000", "b300_j3000", "b300_j1000_f8"}


def test_outside_mutations_are_rejected(src_C, nodes):
    src, C = src_C
    c = load(HERE / "certs" / f"outside_{TAG}_ray00.json")
    y = [F(v) for v in c["y"]]
    # (1) a cf3 component leaves the tail-summable class V
    y1 = list(y); y1[36] += F(1, 2 ** 40)
    assert not vb.in_V(y1)
    # (2) breaking the tie Phi_b3 = -p^4 Phi_b2 leaves V
    y2 = list(y); y2[18] += F(1, 2 ** 40)
    assert not vb.in_V(y2)
    # (3) a larger explicit support (one more unit) breaks the Farkas inequality at t_cert
    yb, yCd = F(c["y_dot_b_center"]), F(c["y_dot_Cd"])
    sig, tail, t = F(c["sigma_explicit_upper"]), F(c["tail_upper"]), F(c["t_out_certified"])
    assert not (yb + t * yCd >= sig + 1 + tail)
    # (4) a tampered Arb tail value changes the recomputed tail
    tc = load(HERE / "certs" / f"tailcert_{TAG}_ray00.json")
    tc["nodes"][0]["eq"]["sqrt2N_upper"] = str(F(tc["nodes"][0]["eq"]["sqrt2N_upper"]) * 2)
    assert cf.tail_upper(nodes, tc, cs.LAM)[0] != tail


def _mini_model(rows, src, C):
    R = cs.ic.Rays(np.array(rows["nn"]), np.array(rows["psd"]), np.array(rows["cn"]), np.array(rows["cp"]),
                   np.zeros(len(rows["nn"])), np.zeros(len(rows["psd"])), rows["meta_n"], rows["meta_b"])
    return dict(rays=R, source=src, C=C, config=dict(sep.CASE))


def _local_record(rec):
    out = dict(rec)
    out["ids"] = [list(range(len(rec["ids"][0]))), list(range(len(rec["ids"][1])))]
    return out


def test_center_witness_exact_and_mutation(src_C):
    import reproduce as rp16
    src, C = src_C
    rec = load(HERE / "certs" / f"inside_{TAG}_center.json")
    rows = load(HERE / "certs" / f"rows_{TAG}_center.json")
    assert rows["ids"] == rec["ids"] and rec["verdict"] == "EXACT_WITNESS"
    assert [F(v) for v in rec["fixed"].values()] == list(sep.CENTER)
    model = _mini_model(rows, src, C)
    assert rp16.check(model, _local_record(rec))
    bad = _local_record(rec)
    w = list(bad["weights"]); w[0] = str(F(w[0]) + F(1, 10 ** 30)); bad["weights"] = w
    with pytest.raises(AssertionError):
        rp16.check(model, bad)
    bad2 = _local_record(rec)
    bad2["fixed"] = dict(rec["fixed"]); bad2["fixed"]["0"] = str(F(rec["fixed"]["0"]) + 1)
    with pytest.raises(AssertionError):
        rp16.check(model, bad2)


# ----------------------------------------------------------------------------- handoff consistency

def test_island_rays_match_certificates(island):
    assert len(island["rays"]) == 24
    for r in island["rays"]:
        p = HERE / r["outside_file"]
        c = load(p)
        assert r["outside_certified"] == c["t_out_certified"]
        assert r["outside_certified_float"] == c["t_out_certified_float"] == float(F(c["t_out_certified"]))
        assert r["outside_robust_float"] == c["t_out_robust_float"]
        assert r["outside_verdict"] == c["verdict"] and r["direction"] == c["direction"]
        assert r["outside_sha256"] == hashlib.sha256(p.read_bytes()).hexdigest()
        if r.get("inside_certified") is not None:
            i = load(HERE / r["inside_file"])
            assert i["verdict"] == "EXACT_WITNESS" and r["inside_certified"] == i["t_in"]
            assert r["inside_sha256"] == hashlib.sha256((HERE / r["inside_file"]).read_bytes()).hexdigest()
            assert r["bracket_certified"] == (F(i["t_in"]) < F(r["outside_certified"]))


def check_headline(island):
    """Every headline field re-derived from the per-ray records and the certificate files."""
    h = island["headline"]
    rays = island["rays"]
    outs = [r["outside_certified_float"] for r in rays]
    assert h["rays_outside_certified"] == 24 == sum(r["outside_verdict"] == "CERTIFIED_OUTSIDE" for r in rays)
    assert h["rays_bracket_certified"] == sum(r["bracket_certified"] for r in rays)
    assert h["max_outside"] == max(outs) and h["min_outside"] == min(outs)
    assert h["ray0_outside_certified"] == outs[0]
    assert h["ray0_inside_certified"] == rays[0].get("inside_certified_float")
    bb = rays[0]["best_bracket"]
    assert h["ray0_best_bracket"] == [bb["inside_float"], bb["outside_float"]]
    assert bb["inside"] == load(HERE / bb["inside_file"])["t_in"] and bb["outside"] == load(HERE / bb["outside_file"])["t_out_certified"]
    assert h["unbounded_rays"] == 0
    assert set(h) == {"rays_outside_certified", "rays_bracket_certified", "ray0_outside_certified", "ray0_inside_certified",
                      "ray0_best_bracket", "max_outside", "min_outside", "unbounded_rays"}


def test_island_headline(island):
    check_headline(island)
    h = island["headline"]
    assert abs(h["ray0_outside_certified"] - 475.97) < 0.01
    assert h["ray0_best_bracket"] == [385.34375, float(F("62023297/131072"))]
    assert h["rays_bracket_certified"] == 24
    c = island["center_witness"]
    assert c["verdict"] == "EXACT_WITNESS"
    assert c["sha256"] == hashlib.sha256((HERE / c["file"]).read_bytes()).hexdigest()


@pytest.mark.parametrize("key", ["rays_outside_certified", "rays_bracket_certified", "ray0_outside_certified",
                                 "ray0_inside_certified", "ray0_best_bracket", "max_outside", "min_outside", "unbounded_rays"])
def test_headline_mutation_detected(island, key):
    bad = json.loads(json.dumps(island))
    v = bad["headline"][key]
    bad["headline"][key] = [x + 1 for x in v] if isinstance(v, list) else v + 1
    with pytest.raises(AssertionError):
        check_headline(bad)


def test_island_best_brackets_and_x3(island):
    for r in island["rays"]:
        o3 = load(HERE / r["outside_x3_caps_file"])
        assert r["outside_x3_caps_certified"] == o3["t_out_certified"] and o3["model"]["cap_power"] == 3
        assert r["outside_x3_caps_sha256"] == hashlib.sha256((HERE / r["outside_x3_caps_file"]).read_bytes()).hexdigest()
        if "best_bracket" in r:
            b = r["best_bracket"]
            assert F(b["inside"]) >= F(r["inside_certified"]) and F(b["outside"]) <= F(r["outside_certified"])
            assert F(b["inside"]) < F(b["outside"])


def test_island_bracket3d(island):
    b = island["bracket3d"]
    assert len(b["directions"]) == 14 and b["directions_bracket_certified"] == 14
    for r in b["directions"]:
        c = load(HERE / r["outside_file"])
        assert r["outside_verdict"] == c["verdict"] == "CERTIFIED_OUTSIDE" and r["direction"] == c["direction"]
        assert r["outside_sha256"] == hashlib.sha256((HERE / r["outside_file"]).read_bytes()).hexdigest()
        assert r["outside_certified"] == c["t_out_certified"]
        i = load(HERE / r["inside_file"])
        assert i["verdict"] == "EXACT_WITNESS" and r["inside_certified"] == i["t_in"]
        assert r["inside_sha256"] == hashlib.sha256((HERE / r["inside_file"]).read_bytes()).hexdigest()
        assert r["bracket_certified"] and F(i["t_in"]) < F(c["t_out_certified"])


def test_island_linkage_and_mass_extension(island):
    lk = island["linkage"]
    d = load(HERE / "results" / "linkage.json")
    assert lk["sha256"] == hashlib.sha256((HERE / "results" / "linkage.json").read_bytes()).hexdigest()
    assert len(lk["witnesses"]) == len(d["evaluations"]) == 5
    for w, e in zip(lk["witnesses"], d["evaluations"]):
        assert w["all_rows_ok"] and all(abs(r["re_dispersive"]) <= 0.5 for r in e["rows"])
        assert w["max_abs_re_a"] == max(abs(r["re_dispersive"]) for r in e["rows"]) < 0.31
    for r in lk["linked_island"]["rays"]:
        assert abs(r["ratio"] - 1) < 1e-7 and r["linked"]["t_max"] <= r["unlinked"]["t_max"] * (1 + 1e-9)
    mx = island["mass_extension"]
    assert mx["sha256"] == hashlib.sha256((HERE / "results" / "massext.json").read_bytes()).hexdigest()
    for r in mx["rays"]:
        assert r["verdict"] == "CERTIFIED_OUTSIDE_HX" and F(r["t_out_HX"]) >= F(load(HERE / "certs" / f"outside_{TAG}_ray{r['ray']:02d}.json")["t_out_certified"])
        assert r["shift"] < 1e-3 and r["beyond_X_numerical_t_shift"] < 1e-6
    assert mx["X"] > 60000
    rf = island["mass_refinement_factor8"]
    assert rf["rays_certified"] == len(rf["rays"]) == 4 and [r["ray"] for r in rf["rays"]] == [0, 6, 12, 18]
    for r in rf["rays"]:
        p = HERE / r["file"]
        c, c4 = load(p), load(HERE / "certs" / f"outside_{TAG}_ray{r['ray']:02d}.json")
        assert r["sha256"] == hashlib.sha256(p.read_bytes()).hexdigest() and c["model"]["factor"] == 8
        assert r["t_out_certified"] == c["t_out_certified"]
        assert r["relative_change"] == float(F(c["t_out_certified"]) / F(c4["t_out_certified"]) - 1)
    assert rf["max_abs_relative_change"] < 0.01


def test_matching_values(matching):
    g1 = load(HERE / "results" / "t6genus1.json")
    assert matching["total_at_gap"] == g1["total_modular_at_gap"]
    assert matching["genus1"]["modular_finite_parts"] == g1["modular_finite_parts"]
    assert matching["gap"]["powers"] == dict(g0=6, g2=10, g3=12, g4=14)
    for k, p in matching["gap"]["powers"].items():
        assert abs(g1["tree_at_gap"][k] - g1["tree_at_Ms"][k] * 0.5 ** p) <= 1e-15 * abs(g1["tree_at_Ms"][k])
    assert matching["g4"]["at_gap"] == g1["total_modular_at_gap"]["g4"]
    assert abs(matching["g4"]["at_gap"] - (matching["g4"]["tree_at_gap"] + matching["g4"]["genus1_at_gap"])) < 1e-18
    for k in ("E00", "E10", "E01", "E20"):
        assert matching["genus1"]["refinement_abs_change"][k] < 1e-9
    assert matching["scheme_map"]["conversion"]["g0"]["c_log_at_gap"] == 0.0
    assert all(v["shift_bound"] < 3e-4 for v in matching["scheme_map"]["conversion"].values())
    m = matching["membership"]
    mem = load(HERE / "results" / "t6_membership.json")
    assert m["sha256"] == hashlib.sha256((HERE / "results" / "t6_membership.json").read_bytes()).hexdigest()
    for name, v in m["models"].items():
        assert v["box_inside"] == mem["models"][name]["box_inside"]
        assert v["membership_half_width"] == mem["models"][name]["membership_half_width"]


def test_t6_genus1_recompute():
    import t6genus1 as t6
    g1 = load(HERE / "results" / "t6genus1.json")
    new = t6.compute()
    for k in ("E00", "E10", "E01", "E20"):
        assert abs(new["modular_finite_parts"][k] - g1["modular_finite_parts"][k]) < 1e-12
    assert abs(t6.A4 - (2 / 14175 - 1 / 9450 + 1 / 4050)) < 1e-18


def test_t6_box_covers_scheme_shifts(matching):
    mem = load(HERE / "results" / "t6_membership.json")
    for name, v in mem["models"].items():
        if v["box_inside"]:
            h = F(v["membership_half_width"])
            assert all(F(s["shift_bound"]) < h for s in matching["scheme_map"]["conversion"].values())
            tr = next(t for t in v["tries"] if t["half_width"] == v["membership_half_width"])
            assert len(tr["vertices"]) == 5 and all(x["verdict"] == "EXACT_WITNESS" for x in tr["vertices"])


def test_quadrature_convergence_record():
    q = load(HERE / "results" / "quadconv.json")
    assert q["covered_by_robust_variant"] == (q["rho_max"] <= q["robust_rel"])
    assert max(n["J_A"] for n in q["nodes"]) >= 18000
    assert q["rho_max"] == max(n["rho_max_over_certificates"] for n in q["nodes"])


def test_lean_status():
    st = load(HERE / "results" / "lean_status.json")
    assert st["exit_code"] == 0 and st["warnings"] == 0 and st["sorry"] == 0 and st["native_decide"] == 0
    assert set(st["axioms"]) <= {"propext", "Classical.choice", "Quot.sound"}
    assert len(st["mutations"]) >= 3 and all(m["rejected"] for m in st["mutations"])
    # each mutation ran on a reduced file whose unmutated control compiles cleanly
    assert all(m["control_exit_code"] == 0 and m["control_errors"] == 0 and m["control_warnings"] == 0
               for m in st["mutations"])
    assert st["lean_sha256"] == hashlib.sha256((HERE / "lean" / "T17C.lean").read_bytes()).hexdigest()
    code = (HERE / "lean" / "T17C.lean").read_text()
    # T5 uses one weight vector: wAll is the concatenation of the box/PSD chunks, not a separate literal
    assert re.search(r"^def wAll : List Int := ws0 \+\+ ", code, re.M)
    # T3/T4 links: node-0 total from the proved chunk values; y.b and y.Cd recomputed from the separator
    assert re.search(r"^def node0Total : Int := scV0 \+ ", code, re.M)
    assert "theorem yb_link" in code and "theorem ycd_link" in code


@pytest.fixture(scope="session")
def attack1():
    import attack1_facial as af
    return af, *af.system_in_memory()


def test_attack1_exposing_certificate_exact(attack1):
    af, S, X = attack1
    cert = load(HERE / "certs" / "attack1_exposing_16_1.json")
    y = [F(v) for v in cert["y"]]
    rec = af.exact_exposing(S, X, y)
    assert rec["certified"] and cert["certified"]
    assert rec["T"] == cert["T"] and rec["rhs_coefficients"] == cert["rhs_coefficients"]
    assert [p["b_dot_y"] for p in rec["points"]] == [p["b_dot_y"] for p in cert["points"]]
    assert rec["island_box"]["max_b_dot_y"] == cert["island_box"]["max_b_dot_y"]
    # headline: uniform margin at (16, 1) is certified below 1e-5 everywhere on the island box
    assert 0 < F(cert["points"][0]["tau_upper"]) < F(1, 10 ** 5)
    assert F(cert["island_box"]["max_b_dot_y"]) / F(cert["T"]) < F(1, 10 ** 5)
    assert set(cert["y_row_support"]) <= set(range(45, 57))


def test_attack1_exposing_mutations_rejected(attack1):
    af, S, X = attack1
    y = [F(v) for v in load(HERE / "certs" / "attack1_exposing_16_1.json")["y"]]
    k = max(range(len(y)), key=lambda i: abs(y[i]))
    flipped = list(y)
    flipped[k] = -flipped[k]
    assert not af.exact_exposing(S, X, flipped)["certified"]
    assert not af.exact_exposing(S, X, [-v for v in y])["certified"]


def _t6_model(rows):
    R = cs.ic.Rays(np.array(rows["nn"]), np.array(rows["psd"]), np.array(rows["cn"]), np.array(rows["cp"]),
                   np.zeros(len(rows["nn"])), np.zeros(len(rows["psd"])), rows["meta_n"], rows["meta_b"])
    return dict(rays=R, source=np.array(rows["source"]), C=np.array(rows["C"]), config=dict(sep.CASE))


@pytest.mark.parametrize("name", ["island16C", "islandT6"])
def test_t6_membership_witnesses_exact(name):
    import reproduce as rp16
    import t6member as tm
    mem = load(HERE / "results" / "t6_membership.json")
    g1 = load(HERE / "results" / "t6genus1.json")
    c = [F(v) for v in mem["center_dyadic"]]
    assert c == [tm.dyadic(g1["total_modular_at_gap"][k]) for k in ("g0", "g2", "g3", "g4")]
    info = mem["models"][name]
    assert info["box_inside"] and info["membership_half_width"] == "1/4"
    verts = tm.vertices(c, F(info["membership_half_width"]))
    rows = load(HERE / "certs" / f"t6rows_{name}.json")
    model = _t6_model(rows)
    p0 = {i: k for k, i in enumerate(rows["ids"][0])}
    p1 = {i: k for k, i in enumerate(rows["ids"][1])}
    assert len(rows["witnesses"]) == 5
    for iv, f in enumerate(rows["witnesses"]):
        rec = load(HERE / f)
        assert [F(rec["fixed"][str(i)]) for i in range(4)] == verts[iv] and rec["free"] == []
        loc = dict(rec, ids=[[p0[i] for i in rec["ids"][0]], [p1[i] for i in rec["ids"][1]]])
        assert rp16.check(model, loc)
        if iv == 0:
            bad = dict(loc, fixed=dict(loc["fixed"], **{"0": str(F(loc["fixed"]["0"]) + F(1, 1024))}))
            with pytest.raises(AssertionError):
                rp16.check(model, bad)
