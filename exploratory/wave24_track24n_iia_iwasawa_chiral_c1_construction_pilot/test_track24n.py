"""Track 24N tests: frozen files, verdict from grades with grade flips, every handoff field with one
mutation each, exact rechecks, ledger and records, strict JSON, hygiene scans, figures and Lean."""
import copy
import json
import os
import re
import struct
import subprocess
import sys

import pytest

sys.dont_write_bytecode = True
import common  # noqa: E402
import handoff  # noqa: E402
import iwasawa as iw  # noqa: E402
import verdict  # noqa: E402

HERE = common.HERE
FROZEN_SHA = {"design_gate.json": "2e6afd569ab5e3f092449c533875202dbb21cd320bb597c991a4766acfc36b2b",
              "verdict.py": "0febc8a854277df4c8b6adc1759c87b54282f072a3beb501b1435eebae8380fc"}
TOKEN = chr(111) + chr(114) + chr(120)
LEAN = "/Users/ricfulop/.elan/toolchains/leanprover--lean4---v4.36.0/bin/lean"
LEAN_FILE = os.path.join(HERE, "lean", "Iwasawa24N.lean")
PDFFONTS = "/opt/homebrew/bin/pdffonts"
TEXT_EXT = {".py", ".json", ".tsv", ".md", ".lean", ".txt", ".cfg", ".toml"}
ALLOWED_AXIOMS = {"propext", "Classical.choice", "Quot.sound"}


def _read(name, mode="r"):
    with open(os.path.join(HERE, name), mode, **({} if "b" in mode else {"encoding": "utf-8"})) as f:
        return f.read()


def _files():
    out = []
    for root, dirs, files in os.walk(HERE):
        dirs[:] = [d for d in dirs if d != "__pycache__"]
        for f in files:
            if f.endswith(".pyc"):
                continue
            out.append(os.path.relpath(os.path.join(root, f), HERE))
    return sorted(out)


RESULTS = common.load_json("results.json")
HANDOFF = common.load_json("wave24_handoff.json")
D6 = common.load_json("d6_sector.json")
SPEC = common.load_json("spectrum.json")
CTL = common.load_json("control.json")


# ------------------------------------------------------------------ frozen files
@pytest.mark.parametrize("name", sorted(FROZEN_SHA))
def test_frozen_file_unchanged(name):
    assert common.sha256_file(name) == FROZEN_SHA[name]


# ------------------------------------------------------------------ verdict computed from grades
def test_verdict_recomputed_from_measured():
    assert verdict.evaluate(RESULTS["measured"]) == RESULTS["evaluation"]


def test_measured_verdict_and_recommendation():
    ev = RESULTS["evaluation"]
    assert (ev["verdict"], ev["reason"]) == ("SEED-PARTIAL", "I3:massless_zero")
    assert ev["recommendation"].startswith("HOLD")
    assert ev["grades"]["I4"]["gate"] == verdict.NOT_RUN


def test_grade_flip_open_zero_gives_incomplete_I3():
    m = copy.deepcopy(RESULTS["measured"])
    m["I3"]["open_certified_flat_real"] = 0
    ev = verdict.evaluate(m)
    assert (ev["verdict"], ev["reason"]) == ("INCOMPLETE", "I3:massless_zero")


def test_grade_flip_open_and_twisted_zero_gives_incomplete_I4():
    m = copy.deepcopy(RESULTS["measured"])
    m["I3"]["open_certified_flat_real"] = 0
    m["I3"]["twisted_moduli_uncomputed"] = 0
    ev = verdict.evaluate(m)
    assert (ev["verdict"], ev["reason"]) == ("INCOMPLETE", "I4:kk_lower_bound")
    assert ev["grades"]["I4"]["items"]["kk_lower_bound"] == verdict.OPEN


def test_grade_flip_control_gives_prereq_fail():
    m = copy.deepcopy(RESULTS["measured"])
    m["I1"]["N3_cfi_spin2_below_4"]["m2L2_spin2"] = 4.5
    ev = verdict.evaluate(m)
    assert ev["verdict"] == "PREREQ-FAIL" and ev["reason"] == "I1:data:N3_cfi_spin2_below_4"


def test_grade_flip_tadpole_gives_incomplete_I2():
    m = copy.deepcopy(RESULTS["measured"])
    m["I2"]["P1"]["tadpole"]["f1"] = 13
    ev = verdict.evaluate(m)
    assert ev["grades"]["I2"]["pairs"]["P1"]["gate"] == verdict.FAIL
    assert (ev["verdict"], ev["reason"]) == ("INCOMPLETE", "I2")


def test_grade_flip_bf_gives_two_failures():
    m = copy.deepcopy(RESULTS["measured"])
    m["I3"]["min_physical_m2L2"] = -2.5
    ev = verdict.evaluate(m)
    assert ev["reason"] == "I3:massless_zero,bf_stable"


def test_synthetic_pass_reaches_seed_found():
    assert verdict.evaluate(verdict.synthetic_pass())["verdict"] == "IWASAWA-SEED-FOUND"


def test_control_grades_all_pass():
    g = verdict.grade_I1(CTL["items"])
    assert g == CTL["grades"] and set(g.values()) == {verdict.PASS}


# ------------------------------------------------------------------ handoff: every field, one mutation each
def _mutate(v):
    if isinstance(v, bool):
        return not v
    if v is None:
        return "mutated"
    if isinstance(v, int):
        return v + 1
    if isinstance(v, float):
        return v * 1.5 + 1.0
    if isinstance(v, str):
        return v + "_m"
    if isinstance(v, list):
        return ([_mutate(v[0])] + v[1:]) if v else ["m"]
    if isinstance(v, dict):
        k0 = sorted(v)[0]
        w = dict(v)
        w[k0] = _mutate(v[k0])
        return w
    raise TypeError(type(v))


def test_handoff_all_fields_check():
    chk = handoff.check(HANDOFF)
    assert all(chk.values()), [k for k, v in chk.items() if not v]


@pytest.mark.parametrize("field", sorted(HANDOFF))
def test_handoff_field_mutation_detected(field):
    h = copy.deepcopy(HANDOFF)
    h[field] = _mutate(h[field])
    chk = handoff.check(h)
    assert chk[field] is False
    assert all(v for k, v in chk.items() if k != field)


def test_handoff_extra_field_detected():
    h = dict(HANDOFF, unexpected=1)
    assert handoff.check(h)["no_extra_fields"] is False


# ------------------------------------------------------------------ exact rechecks (independent of the run)
def test_p1_exact_numbers():
    spec = common.load_json("design_gate.json")["pairs_in_test_order"][0]
    st = spec["stacks"]
    Q = [sum(s["N"] * iw.q_charges(s["w"])[K] for s in st.values()) for K in range(4)]
    m = D6["pairs"]["P1"]["measured"]
    assert Q == m["tadpole"]["Q"] == [4, 4, 4, 4]
    assert iw.torus_index(st["a"]["w"], st["b"]["w"]) == m["chiral_index"]["I_ab"] == 1
    assert iw.torus_index(st["a"]["w"], iw.sigma_image(st["b"]["w"])) == m["chiral_index"]["I_ab_prime"] == -1
    assert m["tadpole"]["n_O6"] == [8, 8, 8, 8] and m["tadpole"]["f1"] == 12
    assert D6["pairs"]["P1"]["extra"]["eater_rank"] == 3
    ex = D6["pairs"]["P1"]["extra"]
    assert len(ex["intersection_matrix_cohomological"]) == 45 and ex["intersection_matrices_agree"] is True
    assert ex["orientation_sign_torus_product_vs_dvol6"] == iw.torus_orientation_sign() == -1
    assert ex["reorder_sign_ab_frame_vs_interleaved"] == iw.torus_reorder_sign() == -1
    assert ex["pairing_dvol6_orientation"] == {"I_ab": 1, "I_ab_prime": -1}
    assert D6["pairs"]["P1"]["extra"]["open_certified_flat_real_total"] == 15
    assert D6["pairs"]["P2"]["measured"] is None and D6["pairs"]["P3"]["measured"] is None


def test_fixed_locus_counts():
    sc = D6["sector_counts"]
    for K in range(4):
        assert iw.o6_count(2, K) == 8 and iw.o6_count(1, K) == 6
        o = sc["o6"]["k2_species%d" % K]
        assert o["points_generic_1"] == o["points_generic_2"] == o["components_generic_1"] == 8
    for g in ("theta", "thetap", "theta_thetap"):
        t = sc["twisted"]["k2_" + g]
        assert t["points_generic_1"] == t["components_generic_1"] == t["points_generic_2"] == 16
    assert sc["twisted_fixed_tori_k2"] == 48


def test_automorphisms_and_pullbacks():
    sc = D6["sector_counts"]
    assert all(v["lattice_action"] and v["lie_algebra"] for v in sc["automorphisms"].values())
    assert all(all(v.values()) for v in sc["pullbacks"].values())
    assert iw.involution_is_automorphism(2, iw.SIGMA) and not iw.involution_is_automorphism(2, (1, 1, 1, 1, 1, -1))


def test_stage_b_consistency():
    i3 = SPEC["I3_measured"]
    assert i3["closed_massless_after_eating"] == 0 and i3["eater_rank"] == i3["n_W_flat_axions"] == 3
    assert SPEC["goldstones"]["eater_rank_numerical"] == 3
    assert SPEC["multiplet_relation_ms2_eq_mV2_minus_2_max_dev"] <= 1e-20
    assert SPEC["D_term"]["hessian_fd_check_max_dev"] <= 1e-20
    assert i3["min_physical_m2L2"] >= -2.25
    assert all(SPEC["I4_measured"]["exponent_match"].values())


# ------------------------------------------------------------------ ledger and records
def test_cpu_ledger():
    rows = [ln.split("\t") for ln in _read("cpu_ledger.tsv").splitlines()]
    assert rows[0] == common.LEDGER_HEADER.rstrip("\n").split("\t")
    assert rows[1][0] == "dev_check_iwasawa" and rows[1][7] == "130.0"
    assert rows[2][0] == "dev_check_iwasawa" and rows[2][7] == "0.192"
    a = sum(float(r[7]) for r in rows[1:] if r[1].startswith("A"))
    b = sum(float(r[7]) for r in rows[1:] if r[1].startswith("B"))
    assert a <= 2700 and b <= 2700 and a + b <= 5400
    assert abs(a - RESULTS["cpu_core_s"]["stage_A_incl_debug"]) < 1e-6
    assert abs(b - RESULTS["cpu_core_s"]["stage_B"]) < 1e-6
    assert all(float(r[7]) <= 1800 for r in rows[1:])


def test_decisions_rows_unique_and_continuation_logged():
    rows = _read("decisions.tsv").splitlines()
    assert len(rows) == len(set(rows))
    assert any("chat_54ffd9e7-1050-035e-1c1d-0cc5d7a08d8e" in r and "b2688c5" in r for r in rows)


def test_report_has_required_sections():
    rep = _read("report.md")
    for s in ("Honest Open Limits", "CRITICAL", "MAJOR", "MINOR", "VERIFIED_PASS", "OPEN"):
        assert s in rep


# ------------------------------------------------------------------ strict JSON
def _no_const(x):
    raise ValueError("non-RFC-8259 constant " + x)


@pytest.mark.parametrize("name", [f for f in _files() if f.endswith(".json")])
def test_json_strict(name):
    obj = json.loads(_read(name), parse_constant=_no_const)
    json.dumps(obj, allow_nan=False)


# ------------------------------------------------------------------ hygiene
def test_banned_token_absent_from_paths_and_bytes():
    rel = os.path.relpath(HERE, os.path.dirname(os.path.dirname(HERE)))
    assert TOKEN not in rel.lower()
    for f in _files():
        assert TOKEN not in f.lower(), f
        assert TOKEN.encode() not in _read(f, "rb").lower(), f


def test_no_control_bytes_in_text_files():
    bad = set(range(0, 32)) - {9, 10} | {127}
    for f in _files():
        if os.path.splitext(f)[1] in TEXT_EXT:
            data = _read(f, "rb")
            assert not any(b in bad for b in data), f


def test_figures_arial_only_and_300dpi():
    pdfs = [f for f in _files() if f.endswith(".pdf")]
    pngs = [f for f in _files() if f.endswith(".png")]
    assert len(pdfs) >= 2 and len(pngs) == len(pdfs)
    for f in pdfs:
        out = subprocess.run([PDFFONTS, os.path.join(HERE, f)], capture_output=True, text=True, check=True).stdout
        fonts = {ln.split()[0].split("+")[-1] for ln in out.splitlines()[2:] if ln.strip()}
        assert fonts and fonts <= {"ArialMT", "Arial-BoldMT"}, (f, fonts)
    for f in pngs:
        data = _read(f, "rb")
        i = data.index(b"pHYs")
        x, y, unit = struct.unpack(">IIB", data[i + 4:i + 13])
        assert unit == 1 and abs(x - 11811) <= 1 and abs(y - 11811) <= 1


def test_figure_code_has_no_mathtext():
    assert "$" not in _read("make_figures.py")


# ------------------------------------------------------------------ Lean
def _lean(src=None):
    env = dict(os.environ, ELAN_OFFLINE="1")
    if src is None:
        return subprocess.run([LEAN, LEAN_FILE], capture_output=True, text=True, env=env)
    return subprocess.run([LEAN, "--stdin"], input=src, capture_output=True, text=True, env=env)


def _strip_lean_comments(s):
    s = re.sub(r"/-.*?-/", "", s, flags=re.S)
    return re.sub(r"--[^\n]*", "", s)


def test_lean_clean_build_and_axioms():
    r = _lean()
    out = r.stdout + r.stderr
    assert r.returncode == 0, out
    assert "warning" not in out and "error" not in out
    body = _strip_lean_comments(_read(os.path.join("lean", "Iwasawa24N.lean")))
    assert "sorry" not in body and "native_decide" not in body and "admit" not in body
    axioms = re.findall(r"depends on axioms: \[([^\]]*)\]", out)
    n_thm = len(re.findall(r"^theorem ", _read(os.path.join("lean", "Iwasawa24N.lean")), flags=re.M))
    assert n_thm == 25 and len(axioms) + out.count("does not depend on any axioms") == n_thm
    for a in axioms:
        assert {x.strip() for x in a.split(",")} <= ALLOWED_AXIOMS


MUTATIONS = [
    ("theorem Q_P1 : Qsum 2 stacks = [4, 4, 4, 4]", "theorem Q_P1 : Qsum 2 stacks = [4, 4, 4, 5]"),
    ("theorem I_ab_P1 : Iab stA stB = 1 ", "theorem I_ab_P1 : Iab stA stB = 2 "),
    ("theorem fw_N1 : fw 2 planeN1 = [0, 2, 0, 0]", "theorem fw_N1 : fw 2 planeN1 = [0, 0, 0, 0]"),
    ("theorem o6_k2 : o6pts 2 = 8", "theorem o6_k2 : o6pts 2 = 7"),
    ("theorem jacobi_bad_rejected : jacobiB bad = false", "theorem jacobi_bad_rejected : jacobiB bad = true"),
    ("def stD : Int × Int × Int × Int × Int × Int := (1, 1, 1, 1, 0, 1)",
     "def stD : Int × Int × Int × Int × Int × Int := (1, 1, 1, 1, 1, 1)"),
    ("def reorder : Int := permSign [0, 3, 1, 4, 2, 5]", "def reorder : Int := permSign [0, 1, 2, 3, 4, 5]"),
]


@pytest.mark.parametrize("old,new", MUTATIONS)
def test_lean_mutation_is_live(old, new):
    src = _read(os.path.join("lean", "Iwasawa24N.lean"))
    assert src.count(old) == 1
    r = _lean(src.replace(old, new))
    assert r.returncode != 0 and "error" in (r.stdout + r.stderr)
