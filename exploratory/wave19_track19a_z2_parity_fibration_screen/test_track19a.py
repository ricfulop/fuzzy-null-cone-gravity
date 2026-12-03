"""Wave 19 Track 19A tests: hygiene contract, headline numbers (recomputed live where cheap),
mutation tests and handoff-JSON consistency.

Run from this folder:
  OMP_NUM_THREADS=2 OPENBLAS_NUM_THREADS=2 MKL_NUM_THREADS=2 TORCH_NUM_THREADS=4 ELAN_OFFLINE=1 \
  PYTHONDONTWRITEBYTECODE=1 python3 -m pytest -p no:cacheprovider -W error -v test_track19a.py
"""
import copy
import json
import os
import re
import struct
import subprocess
import sys
from fractions import Fraction as Fr
from pathlib import Path

import pytest

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE))

import chow  # noqa: E402
import f2_engine  # noqa: E402
import gut_screen  # noqa: E402
import screen_s1  # noqa: E402
import screen_s2  # noqa: E402
import tops  # noqa: E402

FOLDER = "exploratory/wave19_track19a_z2_parity_fibration_screen"
BASE_SHA = "35f67a9beda43ede9f3e26620517ffbb4a975e1b"
BANNED = bytes([111, 114, 120])
LEAN = "/Users/ricfulop/.elan/toolchains/leanprover--lean4---v4.36.0/bin/lean"
PDFFONTS = "/opt/homebrew/bin/pdffonts"


def load(name):
    return json.loads((HERE / name).read_text())


def repo_root():
    out = subprocess.run(["git", "rev-parse", "--show-toplevel"], cwd=HERE, capture_output=True, text=True, check=True)
    return Path(out.stdout.strip())


@pytest.fixture(scope="session", autouse=True)
def _cleanup_bytecode():
    yield
    for root, dirs, files in os.walk(HERE, topdown=False):
        for f in files:
            if f.endswith(".pyc"):
                os.remove(os.path.join(root, f))
        for d in dirs:
            if d == "__pycache__":
                p = os.path.join(root, d)
                for f in os.listdir(p):
                    os.remove(os.path.join(p, f))
                os.rmdir(p)


# --------------------------------------------------------------------------- hygiene
def all_files():
    return [p for p in HERE.rglob("*") if p.is_file() and "__pycache__" not in p.parts and p.suffix != ".pyc"]


def test_banned_token_absent_from_contents_and_names():
    hits = [str(p) for p in all_files() if BANNED in p.read_bytes().lower() or BANNED in p.name.lower().encode()]
    assert hits == []
    assert BANNED not in str(HERE).lower().encode()


def test_banned_token_absent_from_head_commit_message():
    msg = subprocess.run(["git", "log", "-1", "--format=%B"], cwd=HERE, capture_output=True, check=True).stdout
    assert BANNED not in msg.lower()


def test_changes_confined_to_one_folder():
    root = repo_root()
    st = subprocess.run(["git", "status", "--porcelain", "--untracked-files=all"], cwd=root,
                        capture_output=True, text=True, check=True).stdout.splitlines()
    paths = [line[3:] for line in st if line.strip()]
    assert all(p.startswith(FOLDER + "/") for p in paths), paths
    diff = subprocess.run(["git", "diff", "--name-only", BASE_SHA, "HEAD"], cwd=root,
                          capture_output=True, text=True, check=True).stdout.split()
    assert all(p.startswith(FOLDER + "/") for p in diff), diff


def test_quarantined_commit_not_an_ancestor():
    r = subprocess.run(["git", "merge-base", "--is-ancestor", "c3c4dca", "HEAD"], cwd=HERE, capture_output=True)
    assert r.returncode == 1


def _reject(c):
    raise ValueError("non-finite constant " + c)


def test_json_files_are_strict_rfc8259():
    files = [p for p in all_files() if p.suffix == ".json"]
    names = {str(p.relative_to(HERE)) for p in files}
    assert names >= {"handoff.json", "inputs/hit_bases_17b.json", "results/catalog.json", "results/engine_checks.json",
                     "results/f5_canonical_point.json", "results/lean_mutations.json", "results/matter_spectra.json",
                     "results/s1_unification_lp.json", "results/s2_selection_rules.json", "results/s3_gut_screen.json",
                     "results/y31_matter_loci.json"}
    for p in files:
        obj = json.loads(p.read_text(), parse_constant=_reject)
        json.dumps(obj, allow_nan=False)


def _png_dpi(path):
    data = path.read_bytes()
    assert data[:8] == b"\x89PNG\r\n\x1a\n"
    i = 8
    while i < len(data):
        n = struct.unpack(">I", data[i:i + 4])[0]
        typ = data[i + 4:i + 8]
        if typ == b"pHYs":
            x, y, unit = struct.unpack(">IIB", data[i + 8:i + 17])
            return x, y, unit
        i += 12 + n
    return None


def test_figure_png_300_dpi_and_pdf_arial_only():
    png, pdf = HERE / "figures/s1_tree_ratio.png", HERE / "figures/s1_tree_ratio.pdf"
    assert png.exists() and pdf.exists()
    x, y, unit = _png_dpi(png)
    assert unit == 1 and round(x * 0.0254) == 300 and round(y * 0.0254) == 300
    out = subprocess.run([PDFFONTS, str(pdf)], capture_output=True, text=True, check=True).stdout.splitlines()[2:]
    fonts = {line.split()[0].split("+", 1)[-1] for line in out if line.strip()}
    assert fonts and fonts <= {"ArialMT", "Arial-BoldMT"}, fonts


def test_figure_script_has_no_mathtext():
    src = (HERE / "make_figure.py").read_text()
    assert "$" not in src
    assert '"font.family": "Arial"' in src


def test_decisions_tsv_unique_rows_and_ids():
    lines = (HERE / "decisions.tsv").read_text().splitlines()
    assert lines[0].split("\t") == ["id", "decision", "rationale", "where"]
    rows = lines[1:]
    assert len(rows) >= 15 and len(rows) == len(set(rows))
    ids = [r.split("\t")[0] for r in rows]
    assert len(ids) == len(set(ids))
    assert all(len(r.split("\t")) == 4 for r in rows)
    decisions = [r.split("\t")[1] for r in rows]
    assert len(decisions) == len(set(decisions))


def test_input_manifests_present_and_consistent():
    import hashlib
    prov = (HERE / "inputs/provenance.tsv").read_text().splitlines()[1:]
    for row in prov:
        local, action, commit, src, sha = row.split("\t")[:5]
        if action == "copied byte-identical":
            assert hashlib.sha256((HERE / local).read_bytes()).hexdigest() == sha
    man = (HERE / "inputs/downloads_manifest.tsv").read_text().splitlines()[1:]
    assert sum(1 for r in man if r.split("\t")[1].startswith("https://arxiv.org/e-print/")) == 2
    log = (HERE / "inputs/literature_log.tsv").read_text().splitlines()[1:]
    assert sum(1 for r in log if r.startswith("query\t")) == 9
    assert sum(1 for r in log if r.startswith("pdf_query\t")) == 10
    ids = (HERE / "inputs/literature_ids.tsv").read_text().splitlines()[1:]
    assert len(ids) == len(set(ids)) >= 75


def test_report_structure_and_severity_tally():
    rep = (HERE / "report.md").read_text()
    h2 = re.findall(r"(?m)^## (.+)$", rep)
    assert h2[-1].strip() == "Honest Open Limits"
    for task in ("| 1 Catalog |", "| 2 S1", "| 3 S2", "| 4 S3", "| 5 Certification |", "| 6 Negative"):
        assert task in rep
    counts = {}
    for label in ("CRITICAL", "MAJOR", "MINOR", "VERIFIED_PASS", "OPEN"):
        m = re.search(r"(?ms)^### %s\n(.*?)(?=^### |^## )" % label, rep)
        assert m, label
        counts[label] = len(re.findall(r"(?m)^(?:- )?\*\*[FVO]\d+\.", m.group(1)))
    tally = re.search(r"Severity tally: CRITICAL (\d+), MAJOR (\d+), MINOR (\d+), VERIFIED_PASS (\d+), OPEN (\d+)", rep)
    assert tally
    assert [int(x) for x in tally.groups()] == [counts[k] for k in ("CRITICAL", "MAJOR", "MINOR", "VERIFIED_PASS", "OPEN")]
    assert "Certified" in rep and "Exact, not formalised" in rep and "Scan-limited" in rep


# --------------------------------------------------------------------------- Lean
def test_lean_compiles_clean_with_allowed_axioms():
    env = dict(os.environ, ELAN_OFFLINE="1")
    p = subprocess.run([LEAN, "Unification.lean"], cwd=HERE, capture_output=True, text=True, env=env)
    out = p.stdout + p.stderr
    assert p.returncode == 0, out
    assert "warning" not in out and "error" not in out
    src = (HERE / "Unification.lean").read_text()
    assert "sorry" not in src and "native_decide" not in src and "import" not in src
    lines = [x for x in out.splitlines() if "depends on axioms" in x]
    thms = re.findall(r"(?m)^theorem (\w+)", src)
    assert len(lines) == len(thms) == 15
    used = set()
    for x in lines:
        used |= {a.strip() for a in x.split("[", 1)[1].rsplit("]", 1)[0].split(",")}
    assert used <= {"propext", "Classical.choice", "Quot.sound"}


def test_lean_live_mutations_recorded():
    m = load("results/lean_mutations.json")
    assert m["baseline"]["returncode"] == 0 and m["baseline"]["warnings"] == 0
    assert m["baseline"]["axioms_within_allowed"] is True
    assert m["n_live_mutations_breaking"] >= 3
    assert all(r["broke_compilation"] for r in m["mutations"])


# --------------------------------------------------------------------------- headline numbers
def test_blowup_selftests_and_plain_b():
    for name, (got, exp) in chow.selftest_blowups().items():
        assert got == exp, name
    A = chow.Ambient()
    assert [Fr(x) for x in chow.coeffs(-A.push((A.cls["y"] - A.cls["x"]) ** 2 * A.Y))] == [2, 0, 0, 0, 0]


def test_y31_height_pairing_recomputed():
    r = f2_engine.analyze(tops.Y31["Q2"], tops.Y31["Q3"])
    assert tuple(Fr(x) for x in r["b"]) == (2, 0, 0, Fr(-1, 2), Fr(-2, 3))


@pytest.fixture(scope="module")
def s1():
    return screen_s1.run()


def test_s1_class_i_bound_and_sharpness(s1):
    ci = [c for c in s1["combos"] if c["class"] == "i"]
    assert len(ci) == 8 and len(s1["combos"]) == 16
    assert all(c["ratio_min"] == Fr(11, 5) and c["vK_min"] == Fr(3, 2) and c["vK_star"] == 1 for c in ci)
    assert all(c["pair_bound_sharp"] for c in ci)
    y31 = s1["paper"]["Y31"]
    assert y31["vertex"] == (Fr(3, 2), Fr(5, 2), Fr(1)) and y31["ratio_min"] == Fr(11, 5)
    assert s1["y31_slice"]["ratio_min"] == Fr(29, 5)
    assert all(c["qsm_formal_sin2"] == Fr(3, 8) for c in ci)


def test_s1_classes_ii_iii_have_no_sm_hypercharge(s1):
    for cls, vmin in (("ii", Fr(2)), ("iii", Fr(3, 2))):
        cc = [c for c in s1["combos"] if c["class"] == cls]
        assert len(cc) == 4
        assert all(c["sm_lambdas"] == [] and c["vK_min"] == vmin for c in cc)


def test_s1_escapes(s1):
    assert s1["escapes"]["d3_off"]["formal_ratio_min_same_b"] == Fr(8, 5)
    assert s1["escapes"]["d8_off"]["formal_ratio_min_same_b"] == 1
    assert s1["escapes"]["d8_off"]["vertex"] == (1, 2, 0)


def test_f5_canonical_point_and_empty_uc_curve():
    f5 = load("results/f5_canonical_point.json")
    assert f5["unique_point"] is True and f5["d8_class"] == "-Kbar"
    assert f5["class_solution"] == {"S7": "2*Kbar", "S9": "0", "W2": "Kbar", "W3": "Kbar"}
    # [d1] at the point, recomputed: 3 Kbar - S7 - S9 - W2 = 0
    c = tops.d_class((1, 1), tops.Y31["Q2"], tops.Y31["Q3"])
    assert sum(Fr(a) * b for a, b in zip(c, (1, 2, 0, 1, 1))) == 0
    lc = load("results/y31_matter_loci.json")
    assert lc["empty_at_F5_canonical"] == ["f f0 (d1)"]
    assert all(lc["paper_polys_matched"].values())


def test_s2_selection_rules():
    r = screen_s2.run()
    assert sorted(k for k, v in r.items() if v["S2_pass"]) == ["SU5xZ2_tau41", "Y31_M2", "Y32_M1"]
    assert r["QSM_plain"]["S2_pass"] is False                     # erratum 13 not regressed


def test_s3_toric_lemma_on_hit_bases_recomputed():
    tot = 0
    for idx in (356, 410, 420):
        B = gut_screen.Base(idx)
        assert B.tri(B.Kbar, B.Kbar, B.Kbar) == 30 and B.n - 3 == 6     # erratum 19
        lem = B.toric_lemma()
        assert all(t["ker_iota_star_zero"] for t in lem)
        assert B.kbar_nef()[0] == 0
        tot += len(lem)
    assert tot == 27
    g = load("results/s3_gut_screen.json")
    assert min(b["min_K2S_nef"] for b in g["bases"]) == 5
    assert all(b["flat_compatible_all_fibres_onto"] for b in g["bases"])
    assert min(r["nonflat_points"] for r in gut_screen.p3_table()) == 4


# --------------------------------------------------------------------------- mutation tests
def _class_i_ratio(classes):
    vmin = screen_s1.lp_min_vK(screen_s1.constraints(classes))[0]
    return screen_s1.ratio(vmin, Fr(1), Fr(1, 2), Fr(2, 3))


def test_mutation_coefficient_class_changes_the_headline_bound():
    classes = {tops.LABEL[m]: tops.d_class(m, tops.Y31["Q2"], tops.Y31["Q3"]) for m in tops.MS}
    assert _class_i_ratio(classes) == Fr(11, 5)
    mutated = dict(classes)
    c = mutated[8]
    mutated[8] = (c[0], c[1], c[2], c[3], c[4] - 1)        # [d8] -> [d8] - W3
    assert _class_i_ratio(mutated) != Fr(11, 5)


def test_mutation_parity_flip_fails_s2():
    e = copy.deepcopy(screen_s2.ENTRIES["Y31_M2"])
    e["parity"]["L"] = 0
    assert screen_s2.check(e)["S2_pass"] is False


# --------------------------------------------------------------------------- handoff consistency
EXPECTED_KEYS = {
    "track", "verdict_best_candidate", "best_candidate", "sm_direct_status", "recommendation", "wave20_decisive",
    "none_in_catalog_option", "none_in_catalog_option_detail", "n_top_combinations", "d4_orbit_sizes",
    "class_i_min_ratio", "class_i_vK_min", "class_i_vK_star", "y31_slice_min_ratio", "class_ii_vK_min",
    "class_iii_vK_min", "class_ii_iii_sm_lambdas", "class_ii_formal_half_min_ratio", "class_iii_formal_half_min_ratio",
    "qsm_formal_sin2_class_i", "b_class_i", "b_class_ii_iii", "d8_off_min_ratio", "d3_off_min_ratio",
    "f5_canonical_point", "threshold_needed_class_i", "toric_gut_divisors_checked", "toric_gut_divisors_with_flux",
    "hit_bases_kbar_nef", "min_K2S_over_nef_classes", "p3_nonflat_min_points", "s2_pass", "s2_fail",
    "y31_loci_match_paper", "f5_canonical_empty_matter_loci", "f5_canonical_nonempty_loci", "hit_bases_Kbar3",
    "hit_bases_h11", "catalog_size", "spend_usd", "pushed",
}


def expected_handoff():
    s1 = load("results/s1_unification_lp.json")
    eng = load("results/engine_checks.json")
    f5 = load("results/f5_canonical_point.json")
    lc = load("results/y31_matter_loci.json")
    s2 = load("results/s2_selection_rules.json")
    g = load("results/s3_gut_screen.json")
    cat = load("results/catalog.json")
    rep = (HERE / "report.md").read_text()
    ci = [c for c in s1["combos"] if c["class"] == "i"]
    cii = [c for c in s1["combos"] if c["class"] == "ii"]
    ciii = [c for c in s1["combos"] if c["class"] == "iii"]
    fmin = lambda xs: str(min(Fr(x) for x in xs))  # noqa: E731
    sm_direct_pass = [e for e in cat if e["label"] == "SM-direct" and e["S1"].startswith("PASS") and e["S2"] == "PASS"]
    g01 = [e for e in cat if e["id"] == "G01"][0]
    loci = {str(r["locus"]) for r in lc["rows"]}
    nonempty = {str(r["locus"]) for r in lc["rows"] if Fr(r["class_at_F5_canonical_in_Kbar"]) > 0}
    exp = {
        "track": "wave19-track19a-z2-parity-fibration-screen",
        "verdict_best_candidate": "OBSTRUCTED" if g01["S3"].startswith("OBSTRUCTED") else "?",
        "best_candidate": "G01 SU(5) x Z2 tau_{4,1} (R-parity), GUT-derived",
        "sm_direct_status": "NONE-IN-CATALOG passes S1 with an exact Z2" if not sm_direct_pass else "?",
        "recommendation": "HOLD (scoped); KILL recommended for generic-Z2 F2 SM-direct matter parity",
        "wave20_decisive": "F5-type d8 == 0 parent of Y31 at (W2,W3,S7,S9) = (Kbar,Kbar,2Kbar,0): full U(1)_Y x U(1)' "
                           "matter spectrum and charge table (the Y31 u^c curve 3bar_1 = {w3}.{d1} is empty there), then a "
                           "quantised three-family G4 on one tau_* hit base giving U(1)' a Stueckelberg mass with a Z2 remnant",
        "none_in_catalog_option": "(ii)",
        "none_in_catalog_option_detail": "QSM-like W2 = W3 = Kbar with an extra U(1)' (F5 parent of Y31) against dimension-4 "
                                         "operators; (i) rejected: class (i) needs 6/5 against <= 5 percent cited thresholds; "
                                         "(iii) applies to the strict Z2 line if Wave 20 fails",
        "n_top_combinations": len(s1["combos"]),
        "d4_orbit_sizes": sorted(o[0] for o in eng["d4_orbits"]),
        "class_i_min_ratio": fmin(c["ratio_min"] for c in ci),
        "class_i_vK_min": fmin(c["vK_min"] for c in ci),
        "class_i_vK_star": ci[0]["vK_star"],
        "y31_slice_min_ratio": s1["y31_slice"]["ratio_min"],
        "class_ii_vK_min": fmin(c["vK_min"] for c in cii),
        "class_iii_vK_min": fmin(c["vK_min"] for c in ciii),
        "class_ii_iii_sm_lambdas": sorted({x for c in cii + ciii for x in c["sm_lambdas"]}),
        "class_ii_formal_half_min_ratio": fmin(c["formal_ratio_min_lam1_2"] for c in cii),
        "class_iii_formal_half_min_ratio": fmin(c["formal_ratio_min_lam1_2"] for c in ciii),
        "qsm_formal_sin2_class_i": ci[0]["qsm_formal_sin2"],
        "b_class_i": ci[0]["b"],
        "b_class_ii_iii": cii[0]["b"],
        "d8_off_min_ratio": s1["escapes"]["d8_off"]["formal_ratio_min_same_b"],
        "d3_off_min_ratio": s1["escapes"]["d3_off"]["formal_ratio_min_same_b"],
        "f5_canonical_point": {"S7": "2Kbar", "S9": "0", "W2": "Kbar", "W3": "Kbar", "d8_class": f5["d8_class"],
                               "unique": f5["unique_point"], "ratio": f5["ratio"], "sin2": f5["sin2"]},
        "threshold_needed_class_i": s1["threshold_needed_class_i"],
        "toric_gut_divisors_checked": sum(len(b["toric_lemma"]) for b in g["bases"]),
        "toric_gut_divisors_with_flux": sum(1 for b in g["bases"] for t in b["toric_lemma"] if not t["ker_iota_star_zero"]),
        "hit_bases_kbar_nef": all(b["Kbar_min_curve_degree"] >= 0 for b in g["bases"]),
        "min_K2S_over_nef_classes": min(b["min_K2S_nef"] for b in g["bases"]),
        "p3_nonflat_min_points": min(r["nonflat_points"] for r in g["p3"]),
        "s2_pass": sorted(k for k, v in s2.items() if v["S2_pass"]),
        "s2_fail": sorted(k for k, v in s2.items() if not v["S2_pass"]),
        "y31_loci_match_paper": all(lc["paper_polys_matched"].values()),
        "f5_canonical_empty_matter_loci": lc["empty_at_F5_canonical"],
        "f5_canonical_nonempty_loci": "%d/%d" % (len(nonempty), len(loci)),
        "hit_bases_Kbar3": [b["Kbar3"] for b in g["bases"]],
        "hit_bases_h11": [len(b["toric_lemma"]) - 3 for b in g["bases"]],
        "catalog_size": len(cat),
        "spend_usd": 0,
        "pushed": False,
    }
    # anchor the literal headline statements in the report as well
    assert "Best candidate: G01" in rep and "OBSTRUCTED" in rep and "NONE-IN-CATALOG" in rep
    assert "HOLD (scoped)" in rep and "choose **(ii)**" in rep
    return exp


def handoff_mismatches(h):
    exp = expected_handoff()
    bad = sorted(set(h) ^ set(exp))
    bad += [k for k in exp if k in h and h[k] != exp[k]]
    return bad


def test_handoff_matches_results_and_key_set():
    h = load("handoff.json")
    assert set(h) == EXPECTED_KEYS
    assert handoff_mismatches(h) == []
    # spot-check literal headline values against the brief-level claims
    assert h["class_i_min_ratio"] == "11/5" and h["y31_slice_min_ratio"] == "29/5"
    assert h["d3_off_min_ratio"] == "8/5" and h["d8_off_min_ratio"] == "1"
    assert h["threshold_needed_class_i"] == "6/5" and h["qsm_formal_sin2_class_i"] == "3/8"
    assert h["hit_bases_Kbar3"] == [30, 30, 30] and h["hit_bases_h11"] == [6, 6, 6]
    assert h["toric_gut_divisors_checked"] == 27 and h["toric_gut_divisors_with_flux"] == 0


def _mutate(v):
    if isinstance(v, bool):
        return not v
    if isinstance(v, int):
        return v + 1
    if isinstance(v, str):
        return v + "x"
    if isinstance(v, list):
        return v + ["x"]
    if isinstance(v, dict):
        return dict(v, extra="x")
    raise TypeError(type(v))


def test_every_handoff_field_alteration_is_detected():
    h = load("handoff.json")
    for k in sorted(h):
        m = dict(h)
        m[k] = _mutate(h[k])
        assert k in handoff_mismatches(m), k
    # nested headline fields inside the F5 record as well
    for k in sorted(h["f5_canonical_point"]):
        m = copy.deepcopy(h)
        m["f5_canonical_point"][k] = _mutate(m["f5_canonical_point"][k])
        assert "f5_canonical_point" in handoff_mismatches(m), k
    # removing a field is detected
    m = dict(h)
    m.pop("class_i_min_ratio")
    assert "class_i_min_ratio" in handoff_mismatches(m)
