"""X23B tests: live physics replay, handoff binding with one mutation per leaf,
Lean binding and live mutations, and the Wave 23 hygiene contract.

Run: pytest -p no:cacheprovider -W error -v  (from this folder)
"""
import copy
import json
import os
import re
import subprocess
import sys

import pytest

sys.dont_write_bytecode = True
HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)

import mpmath as mp  # noqa: E402

from inputs_x23b import TABLE14, TABLE15, EXAMPLE_11_3, BASIS_11_5, BASIS_ORDER  # noqa: E402
from analysis_x23b import analyse, build, display_truncated, curved_cell_gauss  # noqa: E402
from partition_x23b import q_expansion, integral_terms, PREFACTOR_2408_03928  # noqa: E402
from structure_x23b import scan, sector_zero_mode_rank  # noqa: E402
from ffcore import Model  # noqa: E402
import c4_x23b  # noqa: E402
import lean_x23b  # noqa: E402
from handoff_x23b import build_handoff  # noqa: E402

BANNED = chr(111) + chr(114) + chr(120)


def _load(name):
    def bad_const(c):
        raise ValueError("non-RFC-8259 constant %s" % c)
    with open(os.path.join(HERE, name)) as f:
        return json.load(f, parse_constant=bad_const)


def _read(name):
    with open(os.path.join(HERE, name)) as f:
        return f.read()


@pytest.fixture(scope="session", autouse=True)
def cleanup_bytecode():
    yield
    for root, dirs, files in os.walk(HERE, topdown=False):
        for fn in files:
            if fn.endswith(".pyc"):
                os.remove(os.path.join(root, fn))
        if os.path.basename(root) == "__pycache__":
            os.rmdir(root)


@pytest.fixture(scope="session")
def results():
    return _load("x23b_results.json")


@pytest.fixture(scope="session")
def handoff():
    return _load("wave24_handoff.json")


@pytest.fixture(scope="session")
def live():
    """Live analysis of the three matrices named by the orchestrator."""
    rows = {"T14-1": TABLE14[0], "T14-2": TABLE14[1], "T15-1": TABLE15[0]}
    out = {}
    for lab, row in rows.items():
        M, sp, co, rep = analyse(row["C"], lab, row.get("Z"), lam_cuts=(1, 6),
                                 with_b0=lab in ("T14-1", "T15-1"))
        out[lab] = (M, sp, co, rep)
    return out


def _stored(results, label):
    return next(m for m in results["matrices"] if m["label"] == label)


# ---------------------------------------------------------------- physics ---

def test_transcription_and_consistency(live):
    assert EXAMPLE_11_3 == TABLE14[1]["C"]
    for lab, (M, sp, co, rep) in live.items():
        assert rep["basis_rule_failures"] == {}
        assert rep["n_fourfold_checked"] == 495
        g = rep["group_rules"]
        assert g["reciprocity_violations"] == g["diagonal_violations"] == g["linearity_violations"] == 0
        assert g["distinct_elements"] == 512


@pytest.mark.parametrize("label", ["T14-1", "T14-2", "T15-1"])
def test_six_families_no_tachyon(live, label):
    rep = live[label][3]
    assert rep["families"] == [6, 6]
    assert rep["tachyon_sectors"] == []
    assert rep["physical_tachyon_terms"] == 0
    for s in ("b1", "b2", "b3"):
        assert rep["family_per_sector"][s] == {"(4,2,1)": 2, "(4b,1,2)": 2}


def test_gauge_groups(live):
    assert live["T14-1"][3]["n_vectors"] == 51
    assert sorted(live["T14-1"][3]["nonabelian"]) == sorted(["SU(4)"] + ["SU(2)"] * 10)
    assert live["T14-2"][3]["n_vectors"] == 83
    assert sorted(live["T14-2"][3]["nonabelian"]) == sorted(["SO(8)", "SO(8)", "SU(4)", "SU(2)", "SU(2)"])
    assert live["T14-2"][3]["vectors_by_sector"]["1+b1+b2+b3+alpha+beta+gamma+delta"] == 32
    assert live["T15-1"][3]["n_vectors"] == 51


@pytest.mark.parametrize("label", ["T14-1", "T14-2", "T15-1"])
def test_live_equals_stored(live, results, label):
    rep = live[label][3]
    st = _stored(results, label)
    for key in ("NB", "NF", "families", "n_vectors", "nonabelian", "n_abelian", "V_states", "V_triplet_states",
                "heavy_higgs_states", "neutral_scalars", "u1_traces", "Z_low", "family_per_sector"):
        assert json.loads(json.dumps(rep[key], default=str)) == st[key], key
    for cut in ("1", "6"):
        assert abs(rep["Lambda_by_cut"][cut]["Lambda"] - st["Lambda_by_cut"][cut]["Lambda"]) < 1e-14


def test_stored_all_eight(results):
    labs = [m["label"] for m in results["matrices"]]
    assert labs == ["T14-1", "T14-2", "T14-3", "T14-4", "T14-5", "T15-1", "T15-2", "T15-3"]
    for m in results["matrices"]:
        assert m["families"] == [6, 6] and m["tachyon_sectors"] == [] and m["basis_rule_failures"] == {}
        assert m["NB"] - m["NF"] == m["Z_low"]["0,0"]
        assert all(v == "0" for v in m["u1_traces"].values())
        assert sum(1 for x in m["neutral_scalars"] if "chi" in x) == 6
        assert m["physical_tachyon_terms"] == 0 and m["level_matching_violations"] == 0
        g = m["group_rules"]
        assert g["reciprocity_violations"] == g["diagonal_violations"] == g["linearity_violations"] == 0
    for m in results["matrices"]:
        assert m["Z_printed_match"] is True and m["Z_extra_terms_at_level_le_1"] == []
    # Table 15 prints, term for term, the expansions of Table 14 rows 1-3
    assert [r["Z"] for r in TABLE15] == [r["Z"] for r in TABLE14[:3]]
    for t in results["transposed_reading"]:
        assert t["basis_rule_failures"] == {} and t["Z_printed_match"] is False and t["families"] == [6, 6]


def test_triplets(results):
    trip = {m["label"]: m["V_triplet_states"] for m in results["matrices"]}
    for lab in ("T14-1", "T15-1", "T15-2", "T15-3"):
        assert not any(trip[lab].values()), lab
    for lab in ("T14-2", "T14-3", "T14-4", "T14-5"):
        assert sorted(trip[lab].values()) == [0, 0, 24], lab


def test_neutral_scalars_and_b0(live, results):
    rep = live["T14-1"][3]
    chi = sorted(s for s in rep["neutral_scalars"] if "chi" in s)
    assert len(chi) == 6
    # labels such as "NS:chi12++wb3+wb6:1": left chi pair with sign, then the right bilinear
    assert {s.split(":")[1][7:] for s in chi} == {"wb3+wb6", "yb5+wb1", "yb2+yb4"}
    assert {s.split(":")[1][:6] for s in chi} == {"chi12+", "chi12-", "chi34+", "chi34-", "chi56+", "chi56-"}
    assert set(rep["hidden_su2_b0"].values()) == {"-4"}
    assert results["ns_phase_independence"]["distinct_ns_signatures"] == 1


def test_zero_mode_ranks():
    M = build(TABLE14[0]["C"])
    assert [sector_zero_mode_rank(M, k) for k in (2, 3, 4)] == [(24, 6)] * 3
    from inputs_x23b import BASIS_11_1, BASIS_11_1_ORDER
    M1 = Model(BASIS_11_1, BASIS_11_1_ORDER, [[1] * 10 for _ in range(10)])
    assert [sector_zero_mode_rank(M1, k) for k in (5, 6, 7)] == [(24, 7)] * 3


def test_even_multiplicity_lemma_inputs():
    """Inputs of the report's even-multiplicity lemma: PS reals enter every
    generator in complex pairs, and the internal restricted rank is 5 (Eq. 11.5)
    against 6 (Eq. 11.1)."""
    from inputs_x23b import BASIS_11_1, BASIS_11_1_ORDER
    M = build(TABLE14[0]["C"])
    M1 = Model(BASIS_11_1, BASIS_11_1_ORDER, [[1] * 10 for _ in range(10)])
    assert lean_x23b.ps_pairs_complex(M) and lean_x23b.ps_pairs_complex(M1)
    f2 = lambda rows: len(lean_x23b.f2_independent_and_deps(rows)[0])
    for k in (2, 3, 4):
        rows, n = lean_x23b.restricted_rows(M, k, internal=True)
        assert (n, f2(rows)) == (12, 5)
    for nm in ("b1", "b2", "b3"):
        rows, n = lean_x23b.restricted_rows(M1, BASIS_11_1_ORDER.index(nm), internal=True)
        assert (n, f2(rows)) == (12, 6)
    # PS spinors (psi^mu and psib^{1..5} periodic, fermionic) arise only in b1, b2, b3
    assert sorted(results_ps_sectors()) == ["b1", "b2", "b3"]


def results_ps_sectors():
    st = _stored(_load("x23b_results.json"), "T14-1")
    return [s for s in st["ps_spinor_sectors"]]


def test_small_scan_even_only():
    ok, hist, per = scan(BASIS_11_5, BASIS_ORDER, TABLE14[0]["C"], 150, 99)
    assert ok == 150
    assert all(k % 2 == 0 for k in hist)
    assert set(per) <= {(0, 0, 0, 0), (2, 2, 0, 0), (0, 0, 2, 2)}


def test_stored_scans(results):
    h = results["scan"]["net_histogram"]
    assert sum(v for _, v in h) == 5000 and all(k % 2 == 0 for k, _ in h)
    assert {tuple(k) for k, _ in results["scan"]["per_sector_content"]} <= {(0, 0, 0, 0), (2, 2, 0, 0), (0, 0, 2, 2)}
    a = results["a00_scan"]
    assert a["any_odd_net"] is False and a["n_N1"] + a["n_N0"] == a["consistent"]


def test_lambda_converged(results):
    M = build(TABLE14[0]["C"])
    co = q_expansion(M, mmax=10)
    s, c, _ = integral_terms(co, mmax_cut=10)
    lam = PREFACTOR_2408_03928 * (s + c)
    assert abs(lam - mp.mpf("-0.0315589839892")) < 1e-12
    assert abs(lam - mp.mpf(results["Lambda_T14_1"]["Lambda_cut10"])) < 1e-13
    assert abs(lam - mp.mpf("-0.03155898398921025")) < 1e-12      # 23B handoff value
    # 23B report: off-shell (all m != n) terms give -50.0372391079694 of the raw total
    assert abs(mp.mpf(results["Lambda_T14_1"]["m_ne_n_raw_contribution"]) - mp.mpf("-50.0372391079694")) < 1e-10
    assert abs(curved_cell_gauss(co, 200, cut=10) - float(c)) < 1e-9
    assert lam < 0


def test_lambda_printed_convention(results):
    P = float(PREFACTOR_2408_03928)
    got, res = {}, {}
    for row in TABLE14 + TABLE15:
        co = q_expansion(build(row["C"]), mmax=1)
        tr = display_truncated(co, row["Z"])
        got[row["label"]] = round(tr["Lambda"], 4) == row["Lambda"]
        assert tr["Lambda"] * row["Lambda"] > 0          # sign agrees
        res[row["label"]] = abs(tr["Lambda"] - row["Lambda"])
    assert got == {"T14-1": False, "T14-2": True, "T14-3": True, "T14-4": True, "T14-5": False,
                   "T15-1": False, "T15-2": True, "T15-3": True}
    others = [v for k, v in res.items() if k not in ("T14-1", "T15-1")]
    assert max(others) < 8.3e-5                      # T14-5: -0.057918 printed -0.0580
    assert min(res["T14-1"], res["T15-1"]) > 1.7e-3   # row 1: -0.029800 printed -0.0280
    assert min(res["T14-1"], res["T15-1"]) > 20 * max(others)
    assert results["Lambda_T14_1"]["printed_row1_subset_hits"] == []
    assert results["Lambda_T14_1"]["printed_row1_signflip_hits"] == []
    assert P < 0


def test_c4_live_equals_stored(results):
    live_c4 = json.loads(json.dumps(c4_x23b.run(), default=str))
    assert live_c4 == results["c4"]
    assert live_c4["vev_rank"] == 7 and live_c4["smith_in_23B_lattice"] == [1] * 7
    assert live_c4["remaining_cartan_rank"] == 12 and live_c4["vev_set_equal_23B"] is True
    assert all(w["sum_is_zero"] for w in live_c4["witnesses"].values())
    assert live_c4["yukawa_block_rank_all_bidoublets"] == {"b1": 2, "b2": 2, "b3": 2}


def test_mutated_input_is_caught():
    C = copy.deepcopy(TABLE14[0]["C"])
    C[1][5] = -C[1][5]                     # flip one GGSO sign: reciprocity must fail
    assert Model(BASIS_11_5, BASIS_ORDER, C).check_basis_rules()
    Z = dict(TABLE14[0]["Z"])
    Z[("0", "0")] = 295
    M, sp, co, rep = analyse(TABLE14[0]["C"], "mut", Z, lam_cuts=(1,), with_b0=False)
    assert rep["Z_printed_match"] is False
    spec = dict(BASIS_11_5)
    spec["alpha"] = spec["alpha"].replace(" phib4", "")
    assert Model(spec, BASIS_ORDER, TABLE14[0]["C"]).check_basis_rules()


# ---------------------------------------------------------------- handoff ---

def _leaves(node, path=()):
    if isinstance(node, dict):
        for k, v in node.items():
            yield from _leaves(v, path + (k,))
    elif isinstance(node, list) and node and not all(isinstance(x, (int, float, str, bool)) for x in node):
        for i, v in enumerate(node):
            yield from _leaves(v, path + (i,))
    else:
        yield path


HANDOFF_LEAVES = list(_leaves(_load("wave24_handoff.json")))


def test_handoff_rebuilds(results, handoff):
    assert build_handoff(results) == handoff
    assert handoff["families"]["T14-1"] == [6, 6] and handoff["families"]["T14-2"] == [6, 6]
    assert handoff["families"]["T15-1"] == [6, 6]
    assert handoff["three_family_matrix_found"] is False
    assert handoff["verdicts"]["route"] == "KILL"


@pytest.mark.parametrize("path", HANDOFF_LEAVES, ids=lambda p: ".".join(map(str, p)))
def test_handoff_leaf_mutation(results, handoff, path):
    bad = copy.deepcopy(handoff)
    cur = bad
    for k in path[:-1]:
        cur = cur[k]
    v = cur[path[-1]]
    if isinstance(v, bool):
        new = not v
    elif isinstance(v, (int, float)):
        new = v + 1
    elif isinstance(v, str):
        new = v + " x"
    elif isinstance(v, list):
        new = v + [0]
    elif v is None:
        new = 0
    else:
        new = {"mutated": True}
    cur[path[-1]] = new
    assert build_handoff(results) != bad


def test_handoff_headlines_against_live(live, handoff):
    for lab in ("T14-1", "T14-2", "T15-1"):
        rep = live[lab][3]
        assert handoff["families"][lab] == rep["families"]
        assert handoff["massless_NB_NF"][lab] == [rep["NB"], rep["NF"]]
        assert handoff["gauge"][lab]["n_vectors"] == rep["n_vectors"]
    assert handoff["zero_mode_rank_eq11_5"] == [6, 6, 6] and handoff["zero_mode_rank_eq11_1"] == [7, 7, 7]
    assert handoff["hidden_enhanced_rows"] == ["T14-2", "T14-3", "T14-4", "T14-5"]
    assert handoff["vacuum_energy"]["sign_negative_all_evaluations"] is True
    assert handoff["vacuum_energy"]["row1_printed_value_explained"] is False
    assert handoff["triplet_free_rows"] == ["T14-1", "T15-1", "T15-2", "T15-3"]


def test_severity_tally_matches_findings(handoff):
    rows = [r.split("\t") for r in _read("findings.tsv").splitlines()[1:]]
    tally = {}
    for r in rows:
        tally[r[1]] = tally.get(r[1], 0) + 1
    assert tally == handoff["severity_tally"]
    ids = {r[0]: r[1] for r in rows}
    for k, v in handoff["per_23B_finding"].items():
        if "A-" + k in ids:
            assert ids["A-" + k] == v, k
    for k, v in handoff["new_findings"].items():
        assert ids[k] == v, k


def test_23b_replay_crosscheck(results):
    d = _load("data/track23b_replay_crosscheck.json")
    assert "a1c112b0ba2416b094043be42872e62e97914bc6" in d["provenance"]["what"]
    r2 = d["row2_section_11_3"]
    assert r2["families"] == [6, 6] and r2["tachyon_survivors"] == 0
    assert r2["fixed_family_traces"] == {"b1": [2, 2], "b2": [2, 2], "b3": [2, 2]}
    mine = _stored(results, "T14-2")
    assert [r2["massless_bosons"], r2["massless_fermions"]] == [mine["NB"], mine["NF"]]
    assert r2["gauge_vectors_per_helicity"] == 51 and mine["n_vectors"] == 83
    for lab, per in d["helicity_one_states_per_sector_all_rows"].items():
        assert sum(per.values()) == _stored(results, lab)["n_vectors"], lab
    assert abs(float(mine["Lambda_by_cut"]["6"]["Lambda"]) - r2["Lambda_over_M4"]) < 1e-8


# ------------------------------------------------------------------- Lean ---

def test_lean_block_bound(results):
    assert lean_x23b.file_block() == lean_x23b.inputs_block(results)


def test_lean_compiles():
    code, out = lean_x23b.run_lean()
    assert code == 0, out
    assert "warning" not in out and "error" not in out
    ax = [ln for ln in out.splitlines() if ln.startswith("'X23B.") and "axioms" in ln]
    assert len(ax) == 11
    for ln in ax:
        m = re.search(r"\[(.*)\]", ln)
        used = set(m[1].split(", ")) if m else set()
        assert m or "does not depend on any axioms" in ln
        assert used <= {"propext", "Classical.choice", "Quot.sound"}
    src = re.sub(r"/-.*?-/", "", _read("X23B.lean"), flags=re.S)
    src = re.sub(r"--[^\n]*", "", src)
    assert not re.search(r"\b(sorry|native_decide|admit)\b", src)


def test_lean_mutations_live():
    res = lean_x23b.run_mutations()
    assert len(res) >= 3
    for label, code, has_err in res:
        assert code != 0 and has_err, label


# ---------------------------------------------------------------- hygiene ---

def _files():
    out = []
    for root, dirs, files in os.walk(HERE):
        dirs[:] = [d for d in dirs if d != "__pycache__"]
        for fn in files:
            if fn.endswith(".pyc"):
                continue
            out.append(os.path.relpath(os.path.join(root, fn), HERE))
    return sorted(out)


def test_banned_token_and_control_bytes():
    for rel in _files():
        assert BANNED not in rel.lower(), rel
        with open(os.path.join(HERE, rel), "rb") as f:
            raw = f.read()
        assert BANNED.encode() not in raw.lower(), rel
        assert not re.search(rb"[\x00-\x08\x0b-\x1f\x7f]", raw), rel
    try:
        log = subprocess.run(["git", "log", "--format=%B", "35f67a9beda43ede9f3e26620517ffbb4a975e1b..HEAD"],
                             cwd=HERE, capture_output=True, text=True, check=True).stdout
        assert BANNED not in log.lower()
    except (subprocess.CalledProcessError, FileNotFoundError):
        pass


def test_json_strict():
    for rel in _files():
        if rel.endswith(".json"):
            _load(rel)


def test_tsv_records():
    dec = _read("decisions.tsv").splitlines()
    assert dec[0] == "id\tmethodological_decision\tbasis_or_limit"
    assert len(dec) == len(set(dec)) and all(len(r.split("\t")) == 3 for r in dec)
    assert len({r.split("\t")[0] for r in dec}) == len(dec)
    fnd = _read("findings.tsv").splitlines()
    assert fnd[0] == "id\tseverity\tsubject\tstatement\tevidence"
    sev = {"CRITICAL", "MAJOR", "MINOR", "VERIFIED_PASS", "OPEN"}
    assert all(len(r.split("\t")) == 5 and r.split("\t")[1] in sev for r in fnd[1:])
    assert len(fnd) == len(set(fnd))


def test_report_structure(handoff):
    rep = _read("report.md")
    heads = re.findall(r"^## (.+)$", rep, flags=re.M)
    assert heads[-1] == "Honest Open Limits"
    for t in range(1, 8):
        assert re.search(r"^### Task %d\b.*$" % t, rep, flags=re.M), t
        assert re.search(r"\*\*Verdict \(Task %d\)" % t, rep), t
    assert "## Certified results" in rep and "## Numerical results" in rep
    labels = re.findall(r"^\*\*(CRITICAL|MAJOR|MINOR|VERIFIED_PASS|OPEN) ", rep, flags=re.M)
    fnd = _read("findings.tsv").splitlines()[1:]
    assert len(labels) == len(fnd)
    assert "Core Link 3" in rep
    assert "$" not in rep


def test_git_scope_and_quarantine():
    top = subprocess.run(["git", "rev-parse", "--show-toplevel"], cwd=HERE, capture_output=True, text=True)
    if top.returncode != 0:
        pytest.fail("not in a git checkout")
    anc = subprocess.run(["git", "merge-base", "--is-ancestor", "c3c4dca", "HEAD"], cwd=HERE,
                         capture_output=True, text=True)
    assert anc.returncode == 1
    changed = subprocess.run(["git", "diff", "--name-only", "35f67a9beda43ede9f3e26620517ffbb4a975e1b", "HEAD"],
                             cwd=HERE, capture_output=True, text=True, check=True).stdout.split()
    folder = "exploratory/wave23_audit_x23b_asymmetric_heterotic_preflight/"
    assert all(p.startswith(folder) for p in changed), changed
