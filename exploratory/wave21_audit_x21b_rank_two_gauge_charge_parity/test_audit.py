"""Audit X21B test suite: hygiene contract, headline numbers, Lean data against Python, every
handoff field, and mutation tests.  Run from this folder:
    pytest -p no:cacheprovider -W error -v test_audit.py
"""
import pathlib
import copy
import json
import os
import re
import shutil
import subprocess
from fractions import Fraction as Fr

import pytest

HERE = os.path.dirname(os.path.abspath(__file__))
BANNED = chr(111) + chr(114) + chr(120)
LEAN = "/Users/ricfulop/.elan/toolchains/leanprover--lean4---v4.36.0/bin/lean"
LABELS = ("CRITICAL", "MAJOR", "MINOR", "VERIFIED_PASS", "OPEN")


@pytest.fixture(scope="session", autouse=True)
def cleanup_bytecode():
    yield
    for root, dirs, files in os.walk(HERE, topdown=False):
        for f in files:
            if f.endswith(".pyc"):
                os.remove(os.path.join(root, f))
        for d in dirs:
            if d == "__pycache__":
                shutil.rmtree(os.path.join(root, d), ignore_errors=True)


def load(name):
    with open(os.path.join(HERE, name), encoding="utf-8") as fh:
        return json.load(fh, parse_constant=lambda c: (_ for _ in ()).throw(ValueError(c)))


def text_files():
    out = []
    for root, _, files in os.walk(HERE):
        if "__pycache__" in root:
            continue
        for f in files:
            if f.endswith((".py", ".json", ".md", ".tsv", ".lean")):
                out.append(os.path.join(root, f))
    return out


@pytest.fixture(scope="session")
def evidence():
    return load("evidence.json")


@pytest.fixture(scope="session")
def handoff():
    return load("handoff.json")


@pytest.fixture(scope="session")
def report():
    return pathlib.Path(os.path.join(HERE, "report.md")).read_text(encoding="utf-8")


# ------------------------------------------------------------------------------- hygiene
def test_no_banned_token_in_contents_or_names():
    for p in text_files():
        assert BANNED not in os.path.relpath(p, HERE).lower(), p
        assert BANNED not in pathlib.Path(p).read_text(encoding="utf-8").lower(), p


def test_all_json_strict():
    for p in text_files():
        if p.endswith(".json"):
            with open(p, encoding="utf-8") as fh:
                json.load(fh, parse_constant=lambda c: (_ for _ in ()).throw(ValueError(c)))


def test_tsv_files_well_formed_without_duplicates():
    for name in ("decisions.tsv", "provenance.tsv", "literature.tsv", "downloads.tsv"):
        lines = [l for l in pathlib.Path(os.path.join(HERE, name)).read_text(encoding="utf-8").splitlines() if l]
        assert len(lines) == len(set(lines)), name
        ncol = len(lines[0].split("\t"))
        assert all(len(l.split("\t")) == ncol for l in lines), name
    ids = [l.split("\t")[0] for l in pathlib.Path(os.path.join(HERE, "decisions.tsv")).read_text(encoding="utf-8").splitlines()[1:] if l]
    assert len(ids) == len(set(ids)) and ids == [f"X{i:02d}" for i in range(1, len(ids) + 1)]


def test_no_control_characters_in_text_files():
    for p in text_files():
        data = pathlib.Path(p).read_bytes()
        bad = [b for b in data if (b < 0x20 and b not in (0x09, 0x0A)) or b == 0x7F]
        assert not bad, (p, bad[:5])


def test_report_structure(report):
    heads = [l for l in report.splitlines() if l.startswith("## ")]
    assert heads[-1] == "## Honest Open Limits"
    for tag in ("(a) Design gate", "(b) Candidate class", "(c) Charges and C04", "(d) Survivors and anomalies",
                "(e) Probe 6", "(f) Overall"):
        assert tag in report
    assert "**certified**" in report and "**numerical**" in report
    assert "PENDING" not in report
    for lab in LABELS:
        assert lab in report


def finding_labels(report):
    return re.findall(r"^#### \d+\. (CRITICAL|MAJOR|MINOR|VERIFIED_PASS|OPEN)\b", report, flags=re.M)


def test_severity_tally_matches_findings(report, handoff):
    labs = finding_labels(report)
    tally = {k: labs.count(k) for k in LABELS}
    m = re.search(r"\*\*Severity tally of this audit\.\*\* (\d+) CRITICAL, (\d+) MAJOR, (\d+) MINOR, "
                  r"(\d+) VERIFIED_PASS, (\d+) OPEN, across the (\d+) numbered findings", report)
    assert m
    assert [int(x) for x in m.groups()[:5]] == [tally[k] for k in LABELS]
    assert int(m.group(6)) == len(labs)
    assert handoff["severity_tally"] == tally


# ------------------------------------------------------------------------------- headline numbers
@pytest.fixture(scope="session")
def light():
    import reproduce
    return json.loads(json.dumps(reproduce.light(), default=str))


def test_light_evidence_is_current(light, evidence):
    assert light == evidence["light"]


def test_equality_lp_headlines(light):
    assert light["embeddings"] == 17
    assert len(light["equality_faces"]) == 7
    mv = light["min_vYY"]
    assert mv["IA (1,0)"] == "5/6" and mv["IC (-1,0)"] == "4/3"
    assert Fr(6, 5) * Fr(mv["IC (-1,0)"]) == Fr(8, 5)
    c04 = [f for f in light["equality_faces"] if f["model"] == "IA" and f["Y"] == ["1", "0"]][0]
    assert c04["vertices"] == [["1", "1", "0"]] and c04["rays"] == []
    assert c04["forced_zero"] == ["b0", "b2", "c1", "c2", "d0", "d2"]


def test_scan_headlines(light):
    sc = light["scan"]
    assert sc["assignments"] == 2180 and sc["stueckelberg_cases"] == 13080
    assert len(sc["survivors"]) == 4 and sc["survivors_with_distinct_Higgs_loci"] == 0
    c04 = [f for f in sc["faces"] if f["model"] == "IA" and f["Y"] == ["1", "0"]][0]
    assert c04["assignments"] == 900 and c04["survivors"] == 0
    assert all(g == [1] or 1 in g for g in (f["VEV_gcds"] for f in sc["faces"]))
    orders = {(s["model"], tuple(s["Y"])): s["orders"] for s in sc["survivors"]}
    assert orders == {("IA", ("0", "-1/2")): [0, 2], ("IIIA", ("0", "-1/2")): [0, 2],
                      ("IIIB", ("-1/2", "1/2")): [0, 3], ("IIIB", ("0", "-1/2")): [0, 3]}
    assert all(s["ops"]["QQQL"] == [0] and s["ops"]["uude"] == [0] for s in sc["survivors"] if s["model"] != "IIIB")
    assert [x[0] for x in light["scan_dim5"]["survivors"]] == ["IIIB", "IIIB"]


def test_anomaly_and_discrete_headlines(light):
    an = {(a["model"], tuple(a["Y"])): a for a in light["anomalies"]}
    ia = an[("IA", ("0", "-1/2"))]
    assert ia["values"]["grav q"] == "3" and ia["values"]["q^3"] == "3" and ia["BL_fit"] == ["-1", "1"]
    assert an[("IIIA", ("0", "-1/2"))]["BL_fit"] == ["1", "0"]
    assert an[("IIIB", ("-1/2", "1/2"))]["discrete_n_mixed"] == [3]
    assert an[("IIIB", ("0", "-1/2"))]["discrete_n_mixed"] == [3]
    z = light["z3"]
    assert z["IIIBb"]["dlt_mp"] == [1, 2] and z["IIIBa"]["dlt_mp"] == [2, 1]
    for k in ("IIIBa", "IIIBb"):
        assert z[k]["same_group_as_R3L3^2"] and not z[k]["same_group_as_B3"]
        al = z[k]["allowed"]
        assert not any(al[o] for o in ("LQD", "LLE", "UDD", "LHu", "QQQL", "uude", "LHuLHu"))
        assert al["LQD^3"] and all(al[o] for o in ("up", "down", "lepton", "mu"))
    assert z["B3"]["allowed"]["LQD"] and z["B3"]["allowed"]["LHu"]
    assert not z["P6"]["allowed"]["LQD^3"]


def test_geometry_headlines(light):
    c = light["c04_splitting"]
    assert c["D3_splits"] and c["T5_splits_into_two_distinct"] and c["D3_determinant"] == "0"
    assert all(h["irreducible_generic_and_at_every_vertex"] for h in light["survivor_higgs"])
    nm = light["nonminimal"]
    assert nm["IIIB"]["nonminimal"] == ["W2.W3.b1"] and nm["IIIB"]["W2.W3.b1"] == [4, 6, 12]
    assert all(nm[m]["nonminimal"] == [] and nm[m]["W2.W3.b1"] == [2, 3, 7] for m in ("IA", "IB", "IC", "IIIA"))
    p3 = light["P3_SQ"]
    assert p3["gcd"] == 9 and p3["SQ_self"] == -18 and not p3["S_Q_in_9M"] and not p3["S_Q_in_3M"]
    assert p3["wu_on_generators"] and p3["chi"] == 792 and p3["gram_rank"] == 10
    assert light["theta_dims"]["P3"] == 0 and light["theta_dims"]["product_rows_with_theta"] == [2, 5, 21]


def test_heavy_headlines(evidence):
    h = evidence["heavy"]
    assert h["P3"]["lambda0_sq"] == "389/2" and h["P3"]["vertical_candidate"] is False
    assert h["P3"]["c2_sq"] == "744" and h["P3"]["massive_theta_dim"] == 0
    k = h["KS410_row0"]
    assert k["rank_M"] == 44 and k["chi"] == "552" and k["c2_squared"] == "664" and k["massive_theta_dim"] == 3
    assert k["massless_lambda0_sq"] == "1179407/6608" and k["massless_failing_primes"] == [2, 7, 59]
    assert k["massive_p2"]["residues"] == 32768 and k["massive_p2"]["passing"] == 0
    assert k["vertical_candidates"] == [False, False]
    assert k["curve_degrees"]["D2_Higgs"] == "130" and k["certificate"]["sign_change"]
    assert h["rows_with_D2_Higgs_degree_positive"] == h["rows_with_survivor_loci"] == 34
    sw = h["sweep"]
    assert sw["rows"] == 27 and sw["rational_consistent"] == 27 and sw["phi_in_M_dual"] == 27
    assert sw["lambda_in_M"] == 0 and sw["vertical_candidates"] == 0 and sw["fail_at_2"] == 24
    assert sw["massive_rows"] == [2, 5, 21] and sw["massive_vertical_candidates"] == 0
    ks = h["ks410_all"]
    assert ks["rows_tested"] == 34 and ks["undecided"] == 0
    assert ks["massless_vertical_candidates"] == 0 and ks["massive_vertical_candidates"] == 12
    assert ks["rationally_inconsistent"] == 0 and ks["lambda_in_M"] == 0 and ks["theta_dims"] == [3, 4]
    assert h["ks410_massless_candidate_rows"] == []
    assert h["ks410_massive_candidate_rows"] == [3, 6, 10, 11, 12, 13, 14, 15, 23, 25, 30, 31]
    cd = h["candidates"]
    assert cd["rows_with_massive_candidates"] == h["ks410_massive_candidate_rows"]
    assert [r["index"] for r in cd["per_row"]] == cd["rows_with_massive_candidates"]
    for r in cd["per_row"]:
        assert r["theta_nonzero_at_sample"] and r["family_form_positive_definite_exact"], r["index"]
        assert r["search_mode"] == "ellipsoid (exact, Fincke-Pohst)", r["index"]
        assert 0 < Fr(r["min_G4_squared_over_reals"]) < Fr(r["tadpole_bound_G4_squared"]), r["index"]
        assert r["glue_window_points"] > 0 and r["tadpole_compatible_integral_points"] == 0, r["index"]
        assert r["points_scanned"] == r["glue_window_points"], r["index"]
        assert 0.9 < r["window_count_over_volume"] < 1.1, r["index"]          # completeness cross-check
        assert min(r["reduced_form_eigenvalues_numerical"]) > 0, r["index"]
    assert cd["rows_not_exhaustive"] == [] and cd["rows_with_tadpole_compatible_points"] == []
    assert cd["rows_passing_tadpole_and_remnant"] == []
    ip = h["iiib_points"]
    assert ip["pairs_tested"] == 2704 and ip["pairs_with_empty_4612_set"] == 285 and ip["pairs_with_both_nef"] == 0


def test_controls(evidence):
    c = evidence["heavy"]["controls"]
    assert c["P3"]["wu"]["violations"] == 0 and c["KS410"]["wu"]["violations"] == 0
    assert c["KS410"]["wu"]["basis_size"] == 44
    for p in (c["P3"]["planted_massless"], c["KS410"]["planted_massless"], c["KS410"]["planted_massive"]):
        assert p["vertical_integral_candidate_exists"] is True and p["lifting_agreement"]["agree"]
    for a in (c["P3"]["lifting_agreement_massless"], c["KS410"]["lifting_agreement_massless"],
              c["KS410"]["lifting_agreement_massive"]):
        assert a["agree"] and a["overall"] == [False, False]


def test_replay_and_ancestry(evidence):
    r = evidence["heavy"]["replay"]
    assert r["baseline"] == "14 passed" and r["after_restore"] == "14 passed"
    assert (r["handoff_mutations_caught"], r["handoff_mutations"]) == (5, 5)
    assert (r["sweep_mutations_caught"], r["sweep_mutations"]) == (2, 3)
    a = evidence["heavy"]["ancestry"]
    assert a["base_is_ancestor_of_HEAD"] and a["gate_is_ancestor_of_results"] and a["base_is_ancestor_of_gate"]
    assert not any(a["quarantined_ancestor_of_HEAD"].values()) and not any(a["quarantined_ancestor_of_results"].values())
    assert a["decisions_rows_added_by_results"] == ["A01", "A02", "A03", "A04", "A05"]
    assert a["decisions_rows_removed_by_results"] == 0 and a["results_files_outside_folder"] == []


def test_fp_quadratic_root_test_matches_brute_force():
    import itertools
    import random
    from probe6 import quadratic_has_root_mod_p
    rng = random.Random(7)
    for _ in range(1500):
        p = rng.choice([3, 5, 7, 11])
        k = rng.choice([1, 2, 3])
        a0 = rng.randrange(-40, 40)
        a1 = [rng.randrange(-40, 40) * (rng.random() < 0.6) for _ in range(k)]
        a2 = [[rng.randrange(-40, 40) * (rng.random() < 0.5) for _ in range(k)] for _ in range(k)]
        if rng.random() < 0.3:
            a2 = [[p * x for x in row] for row in a2]
        brute = any((a0 + sum(a1[i] * t[i] for i in range(k))
                     + sum(a2[i][j] * t[i] * t[j] for i in range(k) for j in range(k))) % p == 0
                    for t in itertools.product(range(p), repeat=k))
        assert brute == quadratic_has_root_mod_p(p, a0, a1, a2)


def test_fincke_pohst_matches_brute_force():
    import itertools
    import random
    import sympy as sp
    from candidates import fincke_pohst
    rng = random.Random(11)
    for _ in range(25):
        k = rng.choice([2, 3])
        B = [[rng.randrange(-3, 4) for _ in range(k)] for _ in range(k)]
        a = Fr(rng.randrange(1, 5), rng.randrange(1, 4))
        H = [[sum(B[m][i] * B[m][j] for m in range(k)) + (a if i == j else 0) for j in range(k)] for i in range(k)]
        c = [Fr(rng.randrange(-20, 20), rng.randrange(1, 7)) for _ in range(k)]
        R = Fr(rng.randrange(1, 30), rng.randrange(1, 5))

        def inside(t):
            y = [t[i] - c[i] for i in range(k)]
            return sum(y[i] * H[i][j] * y[j] for i in range(k) for j in range(k)) <= R
        pts, capped = fincke_pohst(sp.Matrix(H), sp.Matrix(c), sp.Rational(R.numerator, R.denominator), 10 ** 6)
        assert not capped
        lo = [int(x) - 12 for x in c]
        brute = {t for t in itertools.product(*[range(l, l + 25) for l in lo]) if inside(t)}
        assert {tuple(p) for p in pts if inside(p)} == brute


def test_fincke_pohst_on_ill_conditioned_forms():
    """Forms skewed by unimodular maps with entries up to 1e9 (Gram entries of 60+ digits, as on
    Sage 410 T2 rows 30 and 31) and centres up to 1e25 away from the origin: the LLL step and the
    exact centre shift must recover exactly the brute-force point set."""
    import itertools
    import random
    import sympy as sp
    from candidates import fincke_pohst, lll_gram
    rng = random.Random(5)
    for _ in range(12):
        k = rng.choice([2, 3])
        B = [[rng.randrange(-3, 4) for _ in range(k)] for _ in range(k)]
        a = Fr(rng.randrange(1, 5), rng.randrange(1, 4))
        H0 = [[sum(B[m][i] * B[m][j] for m in range(k)) + (a if i == j else 0) for j in range(k)] for i in range(k)]
        V = sp.eye(k)
        for _ in range(10):
            i, j = rng.sample(range(k), 2)
            E = sp.eye(k)
            E[i, j] = rng.choice([-1, 1]) * rng.randrange(10 ** 6, 10 ** 9)
            V = E * V
        H = V.T * sp.Matrix(H0) * V
        assert max(len(str(abs(x.p))) for x in H) > 40
        s0 = [Fr(rng.randrange(-20, 20), rng.randrange(1, 7)) + rng.choice([0, rng.randrange(-10 ** 25, 10 ** 25)])
              for _ in range(k)]
        c = V.inv() * sp.Matrix([sp.Rational(x.numerator, x.denominator) for x in s0])
        R = Fr(rng.randrange(1, 30), rng.randrange(1, 5))

        def inside0(t):
            y = [t[i] - s0[i] for i in range(k)]
            return sum(y[i] * H0[i][j] * y[j] for i in range(k) for j in range(k)) <= R
        lo = [int(x) - 12 for x in s0]
        Vi = V.inv()
        brute = {tuple(int(x) for x in Vi * sp.Matrix(t))
                 for t in itertools.product(*[range(l, l + 25) for l in lo]) if inside0(t)}
        pts, capped = fincke_pohst(H, c, sp.Rational(R.numerator, R.denominator), 10 ** 6)
        assert not capped
        Hq = [[Fr(int(H[i, j].p), int(H[i, j].q)) for j in range(k)] for i in range(k)]
        cq = [Fr(int(sp.Rational(x).p), int(sp.Rational(x).q)) for x in c]
        got = {tuple(p) for p in pts
               if sum((p[i] - cq[i]) * Hq[i][j] * (p[j] - cq[j]) for i in range(k) for j in range(k)) <= R}
        assert got == brute
        Bm, G = lll_gram(Hq)
        assert abs(sp.Matrix(Bm).det()) == 1
        assert G == [[sum(Bm[i][x] * Hq[x][y] * Bm[j][y] for x in range(k) for y in range(k)) for j in range(k)]
                     for i in range(k)]


# ------------------------------------------------------------------------------- Lean
def lean_src():
    return pathlib.Path(os.path.join(HERE, "lean", "X21B.lean")).read_text(encoding="utf-8")


def lean_list(src, name):
    m = re.search(r"def " + name + r" : List Int :=\s*\[([^\]]*)\]", src)
    return [int(x) for x in m.group(1).split(",")]


def lean_int(src, name):
    return int(re.search(r"def " + name + r" : Int := (-?\d+)", src).group(1))


def lean_python_mismatches(src, light):
    from scan import pools
    errs = []
    py = {("IA", ("0", "-1/2")): "IA", ("IIIA", ("0", "-1/2")): "IIIA",
          ("IIIB", ("-1/2", "1/2")): "IIIBa", ("IIIB", ("0", "-1/2")): "IIIBb"}
    order = ("Q", "u", "d", "L", "e", "Hu", "Hd")
    for s in light["scan"]["survivors"]:
        name = py[(s["model"], tuple(s["Y"]))]
        m = re.search(r"def " + name + r" : Ch := ⟨([^⟩]*)⟩", src)
        if [int(x) for x in m.group(1).split(",")] != [s["charges_sixths"][k] for k in order]:
            errs.append(name)
    p = pools("IA", (Fr(1), Fr(0)))
    if lean_int(src, "qQ") != int(p["Q"][0][2]) or lean_int(src, "qu") != int(p["u"][0][2]):
        errs.append("C04 Q/u")
    for lname, key in (("dPool", "d"), ("huPool", "Hu"), ("hdPool", "Hd")):
        if lean_list(src, lname) != [int(x[2]) for x in p[key]]:
            errs.append(lname)
    if lean_list(src, "pairings") != light["P3_SQ"]["pairings"]:
        errs.append("pairings")
    if lean_int(src, "selfInt") != light["P3_SQ"]["SQ_self"] or lean_int(src, "c2SQ") != light["P3_SQ"]["c2_SQ"]:
        errs.append("P3 self/c2")
    return errs


def test_lean_data_matches_python(light):
    assert lean_python_mismatches(lean_src(), light) == []


def test_lean_data_mutation_is_caught(light):
    src = lean_src().replace("def IA : Ch := ⟨-1, -2, 4, 3, 0, 3, -3⟩", "def IA : Ch := ⟨-1, -2, 4, 3, 0, 3, 3⟩")
    assert lean_python_mismatches(src, light) == ["IA"]
    src2 = lean_src().replace("def hdPool : List Int := [6, 0, 0]", "def hdPool : List Int := [6, 0, 6]")
    assert lean_python_mismatches(src2, light) == ["hdPool"]


def test_lean_file_and_mutations(evidence):
    src = lean_src()
    body = re.sub(r"/-.*?-/", "", src, flags=re.S)
    assert "sorry" not in body and "native_decide" not in body and "import" not in body
    assert len(re.findall(r"^theorem ", src, flags=re.M)) == 17
    lm = load(os.path.join("lean", "mutations.json"))
    assert lm["baseline"]["exit"] == 0 and lm["baseline"]["output"] == ""
    assert len(lm["mutations"]) >= 3 and all(m["caught"] for m in lm["mutations"])
    allowed = {"propext", "Classical.choice", "Quot.sound"}
    for line in lm["axiom_lines"]:
        if "depends on axioms" in line:
            assert set(re.search(r"\[(.*)\]", line).group(1).split(", ")) <= allowed
    if os.path.exists(LEAN):
        env = dict(os.environ, ELAN_OFFLINE="1")
        p = subprocess.run([LEAN, "--stdin"], input=src.encode(), capture_output=True, env=env)
        assert p.returncode == 0 and p.stdout.decode().strip() == "" and p.stderr.decode().strip() == ""


# ------------------------------------------------------------------------------- handoff
def expected_handoff(ev):
    L, H = ev["light"], ev["heavy"]
    sc = L["scan"]
    c04 = [f for f in sc["faces"] if f["model"] == "IA" and f["Y"] == ["1", "0"]][0]
    ks = H["ks410_all"]
    cd = H["candidates"]
    rep = pathlib.Path(os.path.join(HERE, "report.md")).read_text(encoding="utf-8")
    labs = finding_labels(rep)
    return {
        "audit": "X21B",
        "audited_commits": {"gate": "1679075bf13883a527907ecbb4b5e9efc3f14763",
                            "results": "254adb9c40d5b262368a6105639ab538f79dc149"},
        "binding_reading": "brief kill criterion 5 (both Higgs curves); D08 is a weakening",
        "verdicts": {
            "a_gate": "COMPROMISED (D08 only)",
            "b_class": "COMPLETE for F5/F6 alternative; INCOMPLETE for every-rank-two-top alternative",
            "c_charges_C04": "CONFIRMED",
            "d_survivors_anomalies": "CONFIRMED with corrections",
            "e_probe6": ("EXCLUDED for vertical flux on every tested row: EXCLUDED-ON-LATTICE on P3, the 27 product "
                         "rows and 34 massless + 22 massive Sage 410 T2 systems; lattice plus D3 tadpole on the 12 other massive "
                         "410 T2 rows; OPEN for non-vertical glue"),
            "f_tier_A": "STOP (scoped)", "f_tier_B": "NOT ASSESSED", "recommendation": "KILL (scoped)"},
        "severity_tally": {k: labs.count(k) for k in LABELS},
        "embeddings": L["embeddings"], "equality_faces": len(L["equality_faces"]),
        "C04_min_vYY": L["min_vYY"]["IA (1,0)"], "C05_ratio_bound": str(Fr(6, 5) * Fr(L["min_vYY"]["IC (-1,0)"])),
        "assignments": sc["assignments"], "stueckelberg_cases": sc["stueckelberg_cases"],
        "C04_assignments": c04["assignments"], "C04_survivors": c04["survivors"],
        "charge_survivors": len(sc["survivors"]),
        "survivors_with_distinct_Higgs_curves": sc["survivors_with_distinct_Higgs_loci"],
        "dim5_safe_survivors": len(L["scan_dim5"]["survivors"]),
        "z3_group_IIIxB": "R3 L3^2" if all(L["z3"][k]["same_group_as_R3L3^2"] for k in ("IIIBa", "IIIBb")) else "other",
        "theta_dim": {"P3": L["theta_dims"]["P3"], "product_rows_with_theta": L["theta_dims"]["product_rows_with_theta"],
                      "KS410_row0": H["KS410_row0"]["massive_theta_dim"]},
        "P3_SQ_gcd": L["P3_SQ"]["gcd"], "P3_SQ_self": L["P3_SQ"]["SQ_self"],
        "P3_lambda0_sq": H["P3"]["lambda0_sq"],
        "KS410_rank_M": H["KS410_row0"]["rank_M"], "KS410_row0_lambda0_sq": H["KS410_row0"]["massless_lambda0_sq"],
        "sweep_rows": H["sweep"]["rows"], "sweep_vertical_candidates": H["sweep"]["vertical_candidates"]
        + H["sweep"]["massive_vertical_candidates"],
        "ks410_rows_tested": ks["rows_tested"],
        "ks410_lattice_candidates": {"massless": ks["massless_vertical_candidates"],
                                     "massive": ks["massive_vertical_candidates"]},
        "ks410_massive_lattice_candidate_rows": H["ks410_massive_candidate_rows"],
        "ks410_undecided": ks["undecided"],
        "ks410_tadpole_filter": {"rows_with_tadpole_compatible_points": cd["rows_with_tadpole_compatible_points"],
                                 "rows_not_exhaustive": cd["rows_not_exhaustive"],
                                 "all_family_forms_positive_definite": all(
                                     r["family_form_positive_definite_exact"] for r in cd["per_row"]),
                                 "min_glue_window_points": min(r["glue_window_points"] for r in cd["per_row"])},
        "vertical_flux_rows_surviving_all_filters": len(cd["rows_with_tadpole_compatible_points"])
        + ks["massless_vertical_candidates"] + H["sweep"]["vertical_candidates"] + H["sweep"]["massive_vertical_candidates"],
        "iiib_kbar_trivial_pairs": H["iiib_points"]["pairs_with_empty_4612_set"],
        "replay_21b": {"passed": int(H["replay"]["baseline"].split()[0]),
                       "handoff_mutations_caught": f'{H["replay"]["handoff_mutations_caught"]}/{H["replay"]["handoff_mutations"]}',
                       "sweep_mutations_caught": f'{H["replay"]["sweep_mutations_caught"]}/{H["replay"]["sweep_mutations"]}'},
        "lean": {"theorems": len(re.findall(r"^theorem ", lean_src(), flags=re.M)),
                 "mutations_caught": f'{H["lean"]["caught"]}/{H["lean"]["mutations"]}'},
        "probe6_cpu_core_hours_upper_bound": 5,
        "scope": "Generic minimal F5 rank-two tops at tree equality (21B's F5/F6 branch); flux tests on I x A rows only.",
        "next_gap": ("Under D08 only: G4 with non-vertical glue (H^4(Y,Z) or non-product algebraic cycles), "
                     "III x A flux, III x B rows with Kbar.W2.W3 = 0; new classes F9+SU(3) and non-minimal F5 tops."),
    }


def handoff_errors(h, ev):
    exp = expected_handoff(ev)
    errs = sorted(set(h) ^ set(exp))
    errs += [k for k in exp if k in h and h[k] != exp[k]]
    ks = ev["heavy"]["ks410_all"]
    if not (ks["seconds"] / 3600 < h.get("probe6_cpu_core_hours_upper_bound", 0) <= 12):
        errs.append("cpu")
    return errs


def test_every_handoff_field_is_checked(handoff, evidence):
    assert handoff_errors(handoff, evidence) == []


def leaf_paths(d, prefix=()):
    if isinstance(d, dict):
        for k, v in d.items():
            yield from leaf_paths(v, prefix + (k,))
    else:
        yield prefix


def mutate(v):
    if isinstance(v, bool):
        return not v
    if isinstance(v, int):
        return v + 1
    if isinstance(v, list):
        return v + [0]
    return str(v) + "x"


def test_every_handoff_leaf_mutation_is_caught(handoff, evidence):
    paths = list(leaf_paths(handoff))
    assert len(paths) >= 30
    for path in paths:
        h = copy.deepcopy(handoff)
        d = h
        for k in path[:-1]:
            d = d[k]
        d[path[-1]] = mutate(d[path[-1]])
        assert handoff_errors(h, evidence), path


def test_evidence_input_mutation_changes_expectation(handoff, evidence):
    ev = copy.deepcopy(evidence)
    ev["heavy"]["ks410_all"]["massive_vertical_candidates"] = 11
    assert "ks410_lattice_candidates" in handoff_errors(handoff, ev)
    ev3 = copy.deepcopy(evidence)
    ev3["heavy"]["candidates"]["rows_with_tadpole_compatible_points"] = [30]
    errs = handoff_errors(handoff, ev3)
    assert "ks410_tadpole_filter" in errs and "vertical_flux_rows_surviving_all_filters" in errs
    ev2 = copy.deepcopy(evidence)
    ev2["light"]["scan"]["survivors_with_distinct_Higgs_loci"] = 1
    assert "survivors_with_distinct_Higgs_curves" in handoff_errors(handoff, ev2)


def test_report_quotes_handoff_numbers(report, handoff):
    for v in (handoff["P3_lambda0_sq"], handoff["KS410_row0_lambda0_sq"], "2,180", "13,080", "285"):
        assert v in report
    for v in handoff["verdicts"].values():
        for word in v.replace("(", " ").replace(")", " ").replace(";", " ").split():
            if word.isupper() and len(word) > 3:
                assert word in report, word
