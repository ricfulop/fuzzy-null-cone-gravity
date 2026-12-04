"""Audit X23F test suite: pytest -p no:cacheprovider -W error -v (from this folder)."""
import copy
import csv
import json
import os
import re
import subprocess
import sys

import pytest

sys.dont_write_bytecode = True
HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)

import couplings as C  # noqa: E402
import d1_check as D  # noqa: E402
import handoff as H  # noqa: E402
import lean_export as LE  # noqa: E402
import s1_phases as P  # noqa: E402
import search as Q  # noqa: E402
import spectrum as S  # noqa: E402
import verdict as V  # noqa: E402

BANNED = bytes([111, 114, 120])
FOLDER = "exploratory/wave23_audit_x23f_heterotic_z4r_revacuum"


@pytest.fixture(scope="session", autouse=True)
def _clean_bytecode():
    yield
    for root, dirs, files in os.walk(HERE):
        for f in files:
            if f.endswith(".pyc"):
                os.remove(os.path.join(root, f))
        for d in list(dirs):
            if d == "__pycache__":
                p = os.path.join(root, d)
                for f in os.listdir(p):
                    os.remove(os.path.join(p, f))
                os.rmdir(p)


def read_json(rel):
    def bad(x):
        raise ValueError("non-finite JSON constant %s" % x)
    with open(os.path.join(HERE, rel), encoding="utf-8") as fh:
        return json.load(fh, parse_constant=bad)


def folder_files():
    out = []
    for root, dirs, files in os.walk(HERE):
        dirs[:] = [d for d in dirs if d != "__pycache__"]
        for f in files:
            if not f.endswith(".pyc"):
                out.append(os.path.relpath(os.path.join(root, f), HERE))
    return sorted(out)


# ---------------------------------------------------------------- hygiene

def test_banned_token_absent_in_bytes_and_paths():
    for rel in folder_files():
        assert BANNED not in rel.lower().encode(), rel
        with open(os.path.join(HERE, rel), "rb") as fh:
            assert BANNED not in fh.read().lower(), rel


def test_json_files_strict():
    files = [r for r in folder_files() if r.endswith(".json")]
    assert len(files) >= 9
    for rel in files:
        read_json(rel)


def test_no_pdf_or_publisher_material():
    for rel in folder_files():
        assert not rel.lower().endswith((".pdf", ".ps", ".djvu")), rel
        with open(os.path.join(HERE, rel), "rb") as fh:
            assert not fh.read(5).startswith(b"%PDF"), rel
        assert os.path.getsize(os.path.join(HERE, rel)) < 2_000_000, rel


def test_git_scope_only_this_folder():
    top = subprocess.run(["git", "rev-parse", "--show-toplevel"], cwd=HERE, capture_output=True,
                         text=True, check=True).stdout.strip()
    st = subprocess.run(["git", "status", "--porcelain", "--untracked-files=all"], cwd=top,
                        capture_output=True, text=True, check=True).stdout.splitlines()
    for line in st:
        path = line[3:]
        assert path.startswith(FOLDER + "/"), line
    diff = subprocess.run(["git", "diff", "--name-only", H.BASE, "HEAD"], cwd=top, capture_output=True,
                          text=True, check=True).stdout.split()
    assert all(p.startswith(FOLDER + "/") for p in diff), diff


def test_quarantined_commits_not_ancestors():
    for c in ("c3c4dca", "a0a5f68", "417c8be"):
        r = subprocess.run(["git", "merge-base", "--is-ancestor", c, "HEAD"], cwd=HERE, capture_output=True)
        assert r.returncode == 1, c


def test_no_import_of_audited_code():
    for rel in folder_files():
        if rel.endswith(".py"):
            with open(os.path.join(HERE, rel), encoding="utf-8") as fh:
                src = fh.read()
            bad = re.findall(r"^\s*(?:from|import)\s+(marked_model|mass_shell|polynomial|singlets|model|controls|"
                             r"remnant|invariants)\b", src, flags=re.M)
            assert not bad, (rel, bad)


def test_tsv_tables():
    for name, ncol in (("findings.tsv", 6), ("decisions.tsv", 3)):
        with open(os.path.join(HERE, name), encoding="utf-8") as fh:
            rows = list(csv.reader(fh, delimiter="\t"))
        assert all(len(r) == ncol for r in rows), name
        body = ["\t".join(r) for r in rows[1:]]
        assert len(body) == len(set(body)), name
        ids = [r[0] for r in rows[1:]]
        assert len(ids) == len(set(ids)), name
    with open(os.path.join(HERE, "findings.tsv"), encoding="utf-8") as fh:
        rows = list(csv.reader(fh, delimiter="\t"))[1:]
    t23 = {r[0]: r[2] for r in rows if r[1] == "23F"}
    assert t23 == {k: v[0] for k, v in V.GRADES.items()}


def test_report_sections():
    with open(os.path.join(HERE, "report.md"), encoding="utf-8") as fh:
        rep = fh.read()
    assert "## Honest Open Limits" in rep
    ver = V.compute()
    for key in ("S1", "X23D_A01", "model"):
        assert ver[key] in rep


# ---------------------------------------------------------------- spectrum and S1

@pytest.fixture(scope="module")
def data():
    return S.build()


def test_spectrum_counts(data):
    assert data["n_irreps"] == 92 and data["n_states"] == 178
    assert len(data["fields"]) == 92


EXPECTED_CONTRASTS = {
    "z4r-8": {"x2": "1/4", "x3": "3/4", "x4": "0", "x5": "0"},
    "z4r-15": {"x2": "1/4", "x3": "3/4", "x4": "0", "x5": "0"},
    "z4r-19": {"x2": "1/4", "x3": "3/4", "x4": "0", "x5": "0"},
    "z4r-10": {"x2": "3/4", "x3": "1/4", "x4": "1/2", "x5": "1/2"},
}


def test_s1_contrasts_all_15_runs():
    r = P.analyse(full_scan=False)
    assert r["rep_check"] == {"x_all_same_triplet_weights": True, "xb_all_conjugate": True,
                              "n_hidden_weights_x1": 3}
    assert len(r["runs"]) == 15
    for wid, run in r["runs"].items():
        exp = EXPECTED_CONTRASTS.get(wid, {"x2": "1/2", "x3": "1/2", "x4": "0", "x5": "0"})
        assert run["contrasts_rel_x1"] == exp, wid
        assert run["both_baryons_listed"] and run["solvable"] and run["theta_ok"]
        assert run["S1_elementary"] == "FAIL"
        assert run["recorded_pair_solvable"] == [False, False]
        assert all(v != "0" for v in run["cross_baryon_phase"].values())


def test_full_group_scan_output_and_one_recompute(data):
    s1 = read_json("outputs/s1_phases.json")
    fg = s1["full_group_scan"]
    assert fg["distinct_strata"] == 3
    assert sorted(len(v) for v in fg["members"].values()) == [1, 3, 11]
    for rep, by in fg["scan"].items():
        for kind, sc in by.items():
            assert sc["solvable_with_a_cross_pair"] == 0
    assert fg["scan"]["z4r-8"]["z4r"]["solvable_listed"] == 128
    fz = P.load_frozen()
    sup = [w for w in fz["witnesses"] if w["id"] == "z4r-10"][0]["support"]
    sc = P.scan_stratum(data["fields"], sup, "z4r")
    assert sc == fg["scan"]["z4r-10"]["z4r"]


# ---------------------------------------------------------------- D1 and controls

def test_d1_certificates_all_15():
    r = D.check_all()
    assert r["all_pass"] and len(r["runs"]) == 15
    assert r["source_sha256"] == "15e66e13df9be9c2ee17ad81cc880e39664141e1b45d87939ea8cc3bca45d374"
    assert {v["multiple"] for v in r["runs"].values()} == {"-1", "-2"}


def test_f05_deletion_control():
    r = read_json("outputs/d1_check.json")["f05_deletion_control_z4r8_minus_n1"]
    assert r["exact_positive_certificate"] and r["rank"] == 8


def test_published_controls_and_f04():
    r = C.control_report(5)
    assert r["abelian"]["abelian_rank"] == 7 and r["abelian"]["weight_rank"] == 10
    rk = r["ranks_by_dressing_degree"]
    assert rk[5]["higgs_p1"] == rk[5]["higgs_p2"] == rk[5]["higgs_struct"] == 5
    assert rk[4]["triplet_p1"] == rk[4]["triplet_p2"] == 2
    assert rk[5]["triplet_p1"] == rk[5]["triplet_p2"] == rk[5]["triplet_struct"] == 3
    assert r["min_dressing_degree"]["deltab1-delta1"] == 5   # total degree 7 (F04)


# ---------------------------------------------------------------- component search

@pytest.mark.parametrize("kind", ["z4r", "parity", "z4r_T1", "z4r_T2"])
def test_component_search_summary(kind):
    d = read_json("outputs/component_search_%s.json" % kind)
    s = d["summary"]
    assert s["n_runs"] == len(d["runs"]) and s["seeds"][0] == 0
    assert s["n_witness_runs"] == sum(r["witness"] for r in d["runs"])
    assert s["n_distinct_witnesses"] == len(d["witnesses"])
    assert s["n_c2_open"] == sum(w["c2_open"] for w in d["witnesses"])
    assert sum(s["c2_status_histogram"].values()) == len(d["witnesses"])
    for w in d["witnesses"]:
        assert w["all_phases_exact"] and w["dflat_exact"] and w["unbroken_u1"] == 1
        if w["c2_status"] == "FAIL_ALL_ORDERS":
            assert w["higgs_rank_bound"] < 5 or w["triplet_rank_bound"] < 3
        if w["c2_status"] == "FAIL_GENERIC":
            r = w["numeric_ranks_deg6"]
            assert w["higgs_rank_bound"] == 6 and r["higgs_p1"] == r["higgs_p2"] == 6


def test_z4r_witness_reverified_and_bounds():
    d = read_json("outputs/component_search_z4r.json")
    w = d["witnesses"][0]
    s = Q.Searcher("z4r")
    r = s.run(w["seeds"][0])
    assert r["witness"]
    v = Q.verify_witness(s, s.last_sub, s.last_sol)
    assert v["all_phases_exact"] and v["dflat_exact"] and v["unbroken_u1"] == 1 and v["theta_ok"]
    b = C.stabilizer_rank_bound(s.fields, s.last_sub)
    assert (b["higgs_rank_bound"], b["triplet_rank_bound"], b["hb1_h1_allowed"]) == (4, 2, False)
    pub = C.published_components(s.fields, s.data)
    bp = C.stabilizer_rank_bound(s.fields, pub)
    assert (bp["higgs_rank_bound"], bp["triplet_rank_bound"], bp["hb1_h1_allowed"]) == (5, 3, False)


# ---------------------------------------------------------------- Lean

def test_lean_source_matches_export():
    src, thms, info = LE.build()
    with open(LE.LEAN_FILE, encoding="utf-8") as fh:
        assert fh.read() == src
    assert len(thms) >= 20


def test_lean_status():
    st = read_json("outputs/lean_status.json")
    assert st["exit_code"] == 0 and st["errors"] == 0 and st["warnings"] == 0
    assert st["sorry"] == 0 and st["native_decide"] == 0 and st["axioms_ok"]
    assert len(st["mutations"]) >= 3 and all(m["rejected"] for m in st["mutations"].values())


# ---------------------------------------------------------------- verdict (erratum 51)

@pytest.fixture(scope="module")
def summaries():
    return {k: V.load_search(k) for k in V.SEARCH_FILES}


def test_verdict_file_is_computed(summaries):
    assert read_json("outputs/verdict.json") == V.compute(summaries)


def test_flip_f01_grade_flips_s1_a01_model(summaries):
    base = V.compute(summaries)
    g = dict(V.GRADES)
    g["F01"] = ("CRITICAL", "REFUTED")
    flipped = V.compute(summaries, grades=g)
    assert base["S1"] == "CONFIRMED" and flipped["S1"] == "REFUTED"
    assert flipped["X23D_A01"] == "UPHELD" and flipped["model"] == "HOLD"
    assert flipped["track_23F"] == "OVERTURNED" != base["track_23F"]


def test_flip_check_flips_s1(summaries):
    c = dict(V.CHECKS)
    c["eigenvector_step_sound"] = False
    assert V.compute(summaries, checks=c)["S1"] == "REFUTED"


def test_flip_component_counts(summaries):
    base = V.compute(summaries)
    s2 = copy.deepcopy(summaries)
    s2["parity"]["n_c2_open"] = base["component_c2_open"] + 1 - summaries["z4r"]["n_c2_open"]
    alt = V.compute(s2)
    assert alt["model"] == "HOLD"
    s3 = copy.deepcopy(summaries)
    for k in s3:
        s3[k]["n_distinct_witnesses"] = 0
        s3[k]["n_c2_open"] = 0
    assert V.compute(s3)["X23D_A01"] == "WITHDRAWN"
    assert base["X23D_A01"] == ("AMENDED" if base["component_witnesses"] else "WITHDRAWN")


def test_flip_grade_status_changes_track_verdict(summaries):
    g = dict(V.GRADES)
    g["F04"] = ("MAJOR", "CONFIRMED")
    g2 = dict(V.GRADES)
    g2["F03"] = ("VERIFIED_PASS", "REFUTED")
    assert V.compute(summaries, grades=g)["track_23F"] != V.compute(summaries, grades=g2)["track_23F"]
    t = V.tally(g)
    assert t["MAJOR"] == V.tally()["MAJOR"] + 1


# ---------------------------------------------------------------- handoff

@pytest.fixture(scope="module")
def expected_handoff():
    return H.expected()


def test_handoff_file_matches_recomputation(expected_handoff):
    doc = read_json("wave24_handoff.json")
    assert H.validate(doc, expected_handoff)
    assert doc["remote_spend_USD"] == 0 and doc["publication"] == {"push": False, "pull_request": False}
    assert doc["verdicts"] == {k: V.compute()[k] for k in ("S1", "X23D_A01", "model")} | \
        {"track_23F": V.compute()["track_23F"]}


def _mutate(v):
    if isinstance(v, bool):
        return not v
    if isinstance(v, int):
        return v + 1
    if isinstance(v, float):
        return v + 0.5
    if isinstance(v, str):
        return v + "_mutated"
    return "mutated"


def _set(doc, path, val):
    cur = doc
    for k in path[:-1]:
        cur = cur[k]
    cur[path[-1]] = val


LEAF_PATHS = [p for p, _ in H.leaves(read_json("wave24_handoff.json"))]


@pytest.mark.parametrize("path", LEAF_PATHS, ids=["/".join(map(str, p)) for p in LEAF_PATHS])
def test_handoff_field_mutation_rejected(path, expected_handoff):
    doc = read_json("wave24_handoff.json")
    leaf = dict(H.leaves(doc))[path]
    _set(doc, path, _mutate(leaf))
    assert not H.validate(doc, expected_handoff)


def test_handoff_key_deletion_rejected(expected_handoff):
    for key in list(read_json("wave24_handoff.json")):
        doc = read_json("wave24_handoff.json")
        del doc[key]
        assert not H.validate(doc, expected_handoff), key


def test_frozen_extract_provenance():
    fz = read_json("frozen_witnesses.json")
    assert fz["source_commit"].startswith("6030ce7") and len(fz["witnesses"]) == 15
    assert re.fullmatch(r"[0-9a-f]{40}", fz["design_gate_commit"])
    assert fz["sources"] == {"parity_search.json": fz["sources"]["parity_search.json"],
                             "z4r_search.json": fz["sources"]["z4r_search.json"]}
