"""Tests for Wave 20 Track 20A (G05 Enriques quotient).

Run from the track folder:
    pytest -p no:cacheprovider -W error -v tests
"""
import copy
import hashlib
import json
import os
import re
import subprocess
import sys

import pytest

HERE = os.path.dirname(os.path.abspath(__file__))
ROOT = os.path.dirname(HERE)
SRC = os.path.join(ROOT, "src")
sys.dont_write_bytecode = True
if SRC not in sys.path:
    sys.path.insert(0, SRC)

import common  # noqa: E402
import euler  # noqa: E402
import flux  # noqa: E402
import handoff  # noqa: E402
import tau_window  # noqa: E402

LEAN = "/Users/ricfulop/.elan/toolchains/leanprover--lean4---v4.36.0/bin/lean"
LEAN_FILE = os.path.join(ROOT, "lean", "G05Fold.lean")
PDFFONTS = "/opt/homebrew/bin/pdffonts"
BANNED = chr(111) + chr(114) + chr(120)
ENV = dict(os.environ, ELAN_OFFLINE="1", PYTHONDONTWRITEBYTECODE="1")


@pytest.fixture(scope="session", autouse=True)
def cleanup_bytecode():
    yield
    for dirpath, dirnames, filenames in os.walk(ROOT, topdown=False):
        for f in filenames:
            if f.endswith(".pyc"):
                os.remove(os.path.join(dirpath, f))
        if os.path.basename(dirpath) == "__pycache__":
            try:
                os.rmdir(dirpath)
            except OSError:
                pass


def read_text(path):
    with open(path, "r", encoding="utf-8") as fh:
        return fh.read()


def read_bytes(path):
    with open(path, "rb") as fh:
        return fh.read()


def all_files():
    out = []
    for dirpath, dirnames, filenames in os.walk(ROOT):
        dirnames[:] = [d for d in dirnames if d != "__pycache__"]
        for f in filenames:
            if not f.endswith(".pyc"):
                out.append(os.path.join(dirpath, f))
    return out


def res(name):
    return common.read_json(name)


# ------------------------------------------------------------------ hygiene
def test_banned_token_absent_everywhere():
    tok = BANNED.encode()
    hits = []
    for p in all_files():
        rel = os.path.relpath(p, ROOT)
        if BANNED in rel.lower() or tok in read_bytes(p).lower():
            hits.append(rel)
    assert hits == []


def test_json_strict():
    def bad(x):
        raise ValueError("non-finite constant " + x)
    n = 0
    for p in all_files():
        if p.endswith(".json"):
            json.loads(read_text(p), parse_constant=bad)
            n += 1
    assert n >= 14


def test_decisions_tsv():
    lines = read_text(os.path.join(ROOT, "decisions.tsv")).splitlines()
    assert lines[0].split("\t") == ["id", "task", "decision", "rationale", "alternatives_considered", "label"]
    assert len(lines) == len(set(lines))
    assert all(len(line.split("\t")) == 6 for line in lines)
    ids = [line.split("\t")[0] for line in lines[1:]]
    assert len(ids) == len(set(ids)) and ids[0] == "D00"


def test_report_structure():
    rep = read_text(os.path.join(ROOT, "report.md"))
    for lab in ("CRITICAL", "MAJOR", "MINOR", "VERIFIED_PASS", "OPEN"):
        assert lab in rep
    for task in ("Task 0", "Task 1", "Task 2", "Task 3", "Task 4"):
        assert re.search(r"%s.*Verdict" % task, rep) or re.search(r"Verdict.*%s" % task, rep) or \
            ("### " + task) in rep
    assert rep.count("**Verdict") >= 5
    heads = re.findall(r"^## (.+)$", rep, flags=re.M)
    assert heads[-1].strip() == "Honest Open Limits"
    assert "Certified" in rep and "Numerical" in rep


def test_figures_fonts_and_dpi():
    stem = os.path.join(ROOT, "figures", "g05_folding_and_window")
    assert os.path.exists(stem + ".png") and os.path.exists(stem + ".pdf")
    out = subprocess.run([PDFFONTS, stem + ".pdf"], capture_output=True, text=True, check=True).stdout
    fonts = {line.split()[0].split("+")[-1] for line in out.splitlines()[2:] if line.strip()}
    assert fonts and fonts <= {"ArialMT", "Arial-BoldMT"}
    png = read_bytes(stem + ".png")
    i = png.index(b"pHYs")
    ppm = int.from_bytes(png[i + 4:i + 8], "big")
    assert ppm == 11811  # 300 dpi
    assert "$" not in read_text(os.path.join(SRC, "figures.py"))


def test_no_bytecode_written_by_sources():
    for p in ("common.py", "reproduce.py"):
        path = os.path.join(SRC, p) if p != "reproduce.py" else os.path.join(ROOT, p)
        assert "dont_write_bytecode = True" in read_text(path)


# ------------------------------------------------------- headline numbers
def test_involution_headlines():
    inv = res("t1_involution.json")
    assert inv["components"]["k_tau"] == 3
    assert inv["components"]["beta4_permutation_k_to"] == [3, 2, 1, 0, 4]
    assert inv["components"]["fixed_nodes"] == [4]
    assert inv["components"]["invariant_cartan_rank"] == 2
    g = inv["group_law_Q"]
    assert g["beta4_is_involution_on_tests"] and g["beta4_zeta_to_tau"] and g["beta4_tau_to_zeta"]
    assert g["beta4_upsilon_equals_2tau"] and not g["beta4_upsilon_equals_upsilon"]
    assert not g["paper_literal_is_involution"]
    s = inv["symbolic"]
    assert (s["jacobian_det_phi0"], s["jacobian_det_phi1"]) == ("-1", "1")
    assert s["phi1_pulls_u_to_v"] and s["phi1_pulls_v_to_u"]


def test_geometry_headlines():
    geo = res("t1_geometry.json")
    for m in ("generic", "paper_special"):
        fp = geo["members"][m]["fixed_points"]
        assert fp["n_fixed_points_B3"] == 8 and fp["free_on_S"] and fp["d_beta3_is_minus_identity"]
        bp = geo["members"][m]["base_points"]
        assert bp["non_minimal"] and bp["n_points_on_cover"] == 4 and bp["n_points_on_quotient"] == 2
        for pt in bp["points"].values():
            assert (pt["ord_f"], pt["ord_g"], pt["ord_Delta"]) == (4, 6, 12)
        assert all(v["ordinary_node"] for v in geo["members"][m]["higgs_nodes"].values())
    assert geo["B3_numbers"]["c1^3"] == 12 and geo["B3_numbers"]["c1c2"] == 24
    assert geo["lefschetz_h11"]["h11_cover"] == 15 and geo["lefschetz_h11"]["h11_quotient"] == 9
    mc = geo["matter_curves"]
    assert mc["Higgs 5bar(44) {h=z=0}"]["arithmetic_genus"] == 25
    assert mc["Higgs geometric genus (4 nodes, cover)"] == 21
    assert mc["Higgs geometric genus on quotient (2 nodes)"] == 11


def test_two_prime_smoothness():
    sm = res("t1_smoothness_raw.json")
    for m in ("generic", "paper_special"):
        for p in ("32003", "32009"):
            rows = sm[m][p]
            charts = [k for k in rows if k.startswith(handoff.CHART_PREFIXES)]
            assert len(charts) >= 10 and all(rows[k]["unit"] for k in charts)
            hig = {k: v for k, v in rows.items() if k.startswith("Higgs")}
            assert len(hig) == 6 and all(v["support_contained"] for v in hig.values())
            assert hig["Higgs_singular_u0_n"]["n_points"] == 4
            assert rows["skew_base_locus_u0_n"]["n_points"] == 4
    rs = res("t1_resolution_smooth_raw.json")["u1_restricted_local_model"]
    assert set(rs) == {"32003", "32009", "0"}
    assert all(v["unit"] for f in rs.values() for v in f.values()) and len(rs["0"]) == 10


def test_nonminimal_fibres():
    raw = res("t2_nonminimal_fibre_raw.json")
    for key, by_f in raw.items():
        assert set(by_f) == {"32003", "32009", "0"}
        for rows in by_f.values():
            assert max(v["fibre_dim"] for v in rows.values()) == 2
            assert all(v["unit"] for v in rows.values())


def test_euler_recomputed():
    chiU, _ = euler.euler(euler.SEQ_SU5_U1)
    chiU = euler.subs_L_c1(chiU)
    assert int(euler.evaluate(chiU)) == 432
    chiW, _ = euler.euler([])
    assert int(euler.evaluate(euler.subs_L_c1(chiW), S_equals_c1=False)) == 12 * 24 + 360 * 12
    eu = res("t1_euler.json")
    assert eu["su5_u1_restricted"]["matches_1206.6132_eq_5.19"]
    assert eu["orbifold_chi_quotient"]["value"] == "264"


def test_flux_lemmas_recomputed():
    perm = (3, 2, 1, 0, 4)
    assert flux.involutive_section_exchange(3) == [perm]
    assert len(flux.cycle_automorphisms()) == 10
    wc = flux.weight_checks(perm)
    assert wc["delta_maps_10_onto_10bar"] and wc["delta_maps_5_onto_5bar"]
    assert not wc["delta_in_weyl_group"] and wc["invariant_cartan_dimension"] == 2
    assert flux.zero_chirality(perm)["three_family_candidates_descending"] == 0
    fl = res("t2_flux.json")
    assert fl["tau_node"]["fibre_singular_at_tau"] and fl["tau_node"]["fibre_smooth_at_zeta"]
    ff = fl["fixed_fibre"]
    assert ff["phi0_induced_fibre_map_is_identity"] and ff["phi1_induced_fibre_map_is_negation"]
    assert fl["integrality_tadpole"]["N_D3_if_G4_zero_and_formula_valid"] == "11"


def test_spectrum_headlines():
    sp_ = res("t3_spectrum.json")
    o, i = sp_["outer_twist"], sp_["inner_twist"]
    assert (o["ad_plus"], o["ad_minus"], o["fixed_algebra_rank"]) == (10, 14, 2)
    assert (i["ad_plus"], i["ad_minus"], i["fixed_algebra_rank"]) == (12, 12, 4)
    assert o["bulk"] == {"vectors": 10, "chirals": 14}
    assert i["bulk"] == {"vectors": 12, "chirals": 12}
    assert i["odd_generator_hypercharges"] == {"-5/6": 6, "5/6": 6}
    assert sp_["two_section_translation_removes_exotics"] is False


def test_tau_window():
    from fractions import Fraction as Fr
    assert tau_window.tau_Sv(Fr(21, 2), Fr(2)) == 25
    assert tau_window.tau_Sv(Fr(2), Fr(2)) == 8
    tw = res("t4_tau_window.json")
    assert tw["window_reachable_inside_invariant_kahler_cone"]
    assert [tw["window_points"][k]["a"] for k in ("24", "25", "26")] == ["10", "21/2", "11"]


# ------------------------------------------------------------- mutations
def test_mutation_rotation_keeps_weights_and_allows_chirality():
    rot = (3, 4, 0, 1, 2)  # j -> j + 3: the papers' literal map on components
    wc = flux.weight_checks(rot)
    assert wc["delta_in_weyl_group"] and not wc["delta_maps_10_onto_10bar"]
    assert flux.zero_chirality(rot)["three_family_candidates_descending"] is None


def test_mutation_k_tau_zero_admits_identity():
    assert (0, 1, 2, 3, 4) in flux.involutive_section_exchange(0)
    assert (0, 1, 2, 3, 4) not in flux.involutive_section_exchange(3)


def test_mutation_euler_sequence_changes_chi():
    chi5, _ = euler.euler(euler.SEQ_SU5)
    assert int(euler.evaluate(euler.subs_L_c1(chi5))) == 468  # without the U(1) blow-up
    bad = [(("x", "y", "e0"), 1)] + euler.SEQ_SU5[1:] + [(("x", "y"), 1)]
    chib, _ = euler.euler(bad)
    assert int(euler.evaluate(euler.subs_L_c1(chib))) != 432


# ----------------------------------------------- handoff consistency
def test_handoff_matches_results_exactly():
    stored = json.loads(read_text(os.path.join(ROOT, "handoff.json")))
    assert stored == handoff.build_headline()


def test_handoff_every_field_mutation_detected():
    fresh = handoff.build_headline()
    for key in fresh:
        mutated = copy.deepcopy(fresh)
        v = mutated[key]
        mutated[key] = (not v) if isinstance(v, bool) else ([v, 0] if isinstance(v, list) else str(v) + "x")
        assert mutated != fresh, key


def test_handoff_headline_values():
    h = json.loads(read_text(os.path.join(ROOT, "handoff.json")))
    assert h["verdict_G05"] == "OBSTRUCTED" and h["recommendation"] == "KILL"
    assert h["folded_rank"] == 2 and h["k_tau"] == 3 and h["three_family_descending_fluxes"] == 0
    assert h["chi_cover_pushforward"] == 432 and h["N_D3_conditional_G4_zero"] == "11"
    assert h["bulk_outer_vectors_chirals"] == [10, 14] and h["bulk_inner_vectors_chirals"] == [12, 12]
    assert h["nonminimal_orders_f_g_Delta"] == [4, 6, 12] and h["higgs_curve_nodes_cover"] == 4
    assert h["remote_spend_usd"] == 0 and h["pushed_or_pr"] is False


def test_evidence_hashes():
    ev = json.loads(read_text(os.path.join(ROOT, "evidence.json")))
    text = read_text(os.path.join(ROOT, "handoff.json"))
    assert ev["handoff_sha256"] == hashlib.sha256(text.encode()).hexdigest()
    for rel, digest in ev["files_sha256"].items():
        assert hashlib.sha256(read_bytes(os.path.join(ROOT, rel))).hexdigest() == digest, rel


# ------------------------------------------------------------------ Lean
def lean_run(source=None):
    if source is None:
        return subprocess.run([LEAN, LEAN_FILE], capture_output=True, text=True, env=ENV, cwd=ROOT)
    return subprocess.run([LEAN, "--stdin"], input=source, capture_output=True, text=True, env=ENV, cwd=ROOT)


def strip_comments(src):
    src = re.sub(r"/-.*?-/", "", src, flags=re.S)
    return re.sub(r"--[^\n]*", "", src)


def test_lean_compiles_clean():
    r = lean_run()
    assert r.returncode == 0, r.stdout + r.stderr
    assert "warning" not in (r.stdout + r.stderr).lower()
    assert "error" not in (r.stdout + r.stderr).lower()
    allowed = {"propext", "Classical.choice", "Quot.sound"}
    lines = [ln for ln in r.stdout.splitlines() if "depends on axioms" in ln]
    assert len(lines) == 7
    for ln in lines:
        axs = set(a.strip() for a in ln.split("[")[1].rstrip("]").split(","))
        assert axs <= allowed, ln
    body = strip_comments(read_text(LEAN_FILE))
    assert "sorry" not in body and "native_decide" not in body and "import" not in body
    assert len(re.findall(r"^theorem ", body, flags=re.M)) == 23


def test_lean_weight_lists_match_python():
    src = read_text(LEAN_FILE)

    def grab(name):
        m = re.search(r"def %s : List W4 :=\s*\[(.*?)\]\n" % name, src, flags=re.S)
        return {tuple(int(a) for a in t.split(",")) for t in re.findall(r"\(([-\d, ]+)\)", m.group(1))}
    assert grab("w10") == flux.weyl_orbit((0, 1, 0, 0))
    assert grab("w5") == flux.weyl_orbit((1, 0, 0, 0))
    assert "def beta4 : Fin 5 → Fin 5 := mk 3 2 1 0 4" in src


LEAN_MUTATIONS = [
    ("!(preservesAdj f && isInvol f && a == 3)", "!(preservesAdj f && isInvol f && a == 0)"),
    ("fixedCount beta4 = 1 ∧ orbitCount beta4 = 3", "fixedCount beta4 = 2 ∧ orbitCount beta4 = 3"),
    ("(l2, l1, -(l1 + l2 + l3 + l4), l4)", "(l1, l2, l3, l4)"),
    ("30 * 12 : Int) = 432", "30 * 12 : Int) = 431"),
    ("theorem zero_chirality (chi : Int) (h : chi = -chi)", "theorem zero_chirality (chi : Int) (h : chi = chi)"),
]


@pytest.mark.parametrize("old,new", LEAN_MUTATIONS)
def test_lean_mutation_breaks(old, new):
    src = read_text(LEAN_FILE)
    assert src.count(old) == 1, old
    r = lean_run(src.replace(old, new))
    assert r.returncode != 0 and "error" in r.stdout.lower()
