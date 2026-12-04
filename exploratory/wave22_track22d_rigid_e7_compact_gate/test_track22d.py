"""Track 22D tests: hygiene, headline numbers, mutations, Lean, handoff consistency.

Run from this folder:
    OMP_NUM_THREADS=2 OPENBLAS_NUM_THREADS=2 MKL_NUM_THREADS=2 TORCH_NUM_THREADS=4 \
    ELAN_OFFLINE=1 PYTHONDONTWRITEBYTECODE=1 python3 -m pytest -p no:cacheprovider -W error -v
Pure-Python tests only (no Singular, no python-flint); the heavy computations are recorded in
the JSON outputs and their headline values are checked here, with exact recomputation where it
is cheap (Sigma lattice, verdict rules, simplex, Lean).
"""
from __future__ import annotations

import hashlib
import json
import math
import os
import re
import subprocess
import sys
from fractions import Fraction as Fr
from pathlib import Path

import pytest

sys.dont_write_bytecode = True
HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE))

LEAN = "/Users/ricfulop/.elan/toolchains/leanprover--lean4---v4.36.0/bin/lean"
LEAN_FILE = HERE / "lean" / "Track22D.lean"
BANNED = "".join(map(chr, (111, 114, 120)))
TEXT_SUFFIXES = {".py", ".json", ".tsv", ".md", ".lean", ".txt"}


def load(name):
    with open(HERE / name, encoding="utf-8") as fh:
        return json.load(fh)


@pytest.fixture(scope="session", autouse=True)
def _no_bytecode():
    yield
    for p in HERE.rglob("*.pyc"):
        p.unlink()
    for d in sorted(HERE.rglob("__pycache__"), reverse=True):
        if d.is_dir() and not any(d.iterdir()):
            d.rmdir()


def all_files():
    return sorted(p for p in HERE.rglob("*") if p.is_file() and "__pycache__" not in p.parts and p.suffix != ".pyc")


# ---------------------------------------------------------------------------- hygiene
def test_banned_token_absent_everywhere():
    for p in all_files():
        rel = str(p.relative_to(HERE)).lower()
        assert BANNED not in rel, rel
        with open(p, "rb") as fh:
            data = fh.read()
        assert BANNED.encode() not in data.lower(), rel


def test_no_control_bytes_in_text_files():
    allowed = {9, 10}
    for p in all_files():
        if p.suffix in TEXT_SUFFIXES:
            with open(p, "rb") as fh:
                data = fh.read()
            bad = [b for b in data if b < 32 and b not in allowed]
            assert not bad, (p.name, bad[:5])
            data.decode("utf-8")


def test_json_strict_rfc8259():
    def no_const(x):
        raise ValueError(f"non-finite constant {x}")
    for p in all_files():
        if p.suffix == ".json":
            with open(p, encoding="utf-8") as fh:
                json.load(fh, parse_constant=no_const)


def test_no_log_files_committed():
    assert not [p for p in all_files() if p.suffix == ".log"]


def test_decisions_tsv_unique_and_well_formed():
    with open(HERE / "decisions.tsv", encoding="utf-8") as fh:
        lines = fh.read().splitlines()
    rows = [ln.split("\t") for ln in lines]
    assert all(len(r) == 6 for r in rows)
    ids = [r[0] for r in rows[1:]]
    assert len(ids) == len(set(ids))
    assert len(lines) == len(set(lines))
    for amd in ("AMD001", "AMD002", "AMD003", "AMD004"):
        assert amd in ids


def test_regulator_rule_not_violated():
    """AGENTS.md: never equate Paper II's occupation-budget projector with Paper I's regulator."""
    with open(HERE / "report.md", encoding="utf-8") as fh:
        txt = fh.read().lower()
    assert "occupation-budget projector" not in txt or "not equated" in txt


# ---------------------------------------------------------------------------- Task 1, 2
def test_task2_smoothness_headlines():
    t2 = load("task2_smooth.json")
    assert t2["frozen_lifts_node_count"] == {"L1": 4, "L2": 4, "L3": 4}
    assert t2["frozen_lifts_all_singular_points_ODP"] is True
    for L in ("L1", "L2", "L3"):
        assert t2["C01_base_lift_smooth"][L] is False
    for L in ("L1+", "L2+", "L3+"):
        assert t2["C01_base_lift_smooth"][L] is True
        assert t2["C04_Y4_smooth"][L] is True
        assert t2["Y4"][L]["non_unit"] == []
    assert all(t2["C02_crepant"].values())
    assert t2["Y4"]["L1+"]["n_jobs"]["J3"] == 150


# ---------------------------------------------------------------------------- Task 3
def test_task3_headlines():
    t3 = load("task3.json")
    assert {v["chi"] for v in t3["chi_E1"].values()} == {1176}
    assert {v["chi"] for v in t3["chi_E2"].values()} == {1176}
    assert t3["C06_euler_two_routes"] is True
    assert t3["N_D3"] == {"P0": "13", "B45": "0", "C45": "0"}
    assert t3["half_squares_match_frozen"] is True
    assert all(t3["C07_ND3_nonneg_integer"].values())
    assert all(t3["C10_point_fibre_screen"].values())
    assert t3["point_fibre"]["routes_agree"] is True
    assert all(t3["C11_vertical_transversal"].values())
    assert t3["C13_hypercharge_massless"] is True
    assert t3["cartan_labels"]["affine_check_all_ab"] is True
    assert t3["C05_exceptional_fibres"]["ord_E_f_g_Delta"] == [0, 0, 0]


def test_task3_quantization_and_mutations():
    """C08: every pairing of x with the ambient lattice is integral but x is not a member
    (x in L* minus L), so C08 is OPEN, not PASS or FAIL; both mutations fail as they must."""
    t3 = load("task3.json")
    m = t3["membership"]
    for c in ("P0", "B45", "C45"):
        assert m[c]["pairings_integral"] is True and m[c]["member"] is False
        assert t3["C08_shifted_quantization"][c] is False
    assert m["MUT_half_cartan_B45"]["pairings_integral"] is False
    assert m["MUT_no_c2_shift_B45"]["member"] is False
    assert t3["C08_mutations_fail"] is True


def test_j2e_control_nonvacuous():
    j = load("task2_j2e_control.json")
    assert j["n_J2E_charts"] == 80 and j["all_nonvacuous"] is True
    assert j["dimension_pattern"] == {"3,2": 80}


def test_c09_parity_reduction():
    c = load("c09.json")
    assert c["lattice_rank"] == 49 and c["c2_class_mod_2Lambda_nonzero"] is True
    assert c["F001_span_rank_mod2"] == 12 and c["full_phi_span_rank_mod2"] == 28
    assert c["F001_can_pass_C08"] is True and c["F001_parity_compatible_with_F003"] is True
    assert [c[f"{x}_passes_mod2"] for x in ("P0", "B45", "C45")] == [False, False, False]
    par = c["F001_required_parity"]
    assert [par[a]["2n"] for a in ("sigma", "E1", "E2", "F")] == [1, 0, 1, 1]
    assert [par[a]["2phi5"] for a in ("sigma", "E1", "E2", "F")] == [0, 0, 0, 0]
    assert [par[a]["2phi6"] for a in ("sigma", "E1", "E2", "F")] == [1, 0, 1, 1]
    assert c["control_c2_dropped_reachable"] is True


def test_c09_scan_no_z4_correction():
    s = load("c09_scan.json")
    ctl = s["control_paper_parity"]
    assert ctl["n_cosets"] == ctl["expected_21C_box8"] == 339 and ctl["contains_B45"] is True
    assert ctl["n_keep_Z4"] >= 1                   # the control does see Z4 cosets
    assert s["parity"]["2n"] == [1, 0, 1, 1]
    assert s["n_meeting_F003_F004_tadpole"] == 194
    assert s["n_corrections_keep_Z4"] == 0 and s["C09_correction_exists"] is False
    assert "[1, 1, 4]" not in s["groups"]


def test_sigma_parity_recomputed():
    import nonambient as NA
    M = NA.MARK
    nS = [-4 * a - 3 * b for a, b in zip(M["u6"], M["u4"])]
    lS = [sum(t) for t in zip(nS, M["u6"], M["u4"], M["u5"], M["u3"])]
    kb = [-x for x in lS]
    assert [(a + b) for a, b in zip(kb, nS)] == [-3, 1, 1, 1, 1, 1, 1]
    s = [(a + b + c) % 2 for a, b, c in zip(kb, M["u4"], M["u3"])]
    assert s == [0, 0, 0, 1, 1, 1, 1]
    assert NA.remainder_half_square() == 4


# ---------------------------------------------------------------------------- Task 4, 5
def test_z4_headlines():
    t = load("task45.json")
    assert t["G003"]["G003_lift"] is True
    assert t["G003"]["euler_defect"] == 0 and t["G003"]["h11_Btilde"] == 10
    for c, sm, y in (("P0", [1, 1, 6], [0, 2, 1]), ("B45", [1, 1, 4], [2, 1, 3]), ("C45", [1, 1, 4], [2, 1, 2])):
        e = t["cosets"][f"{c}@L1+"]
        assert e["z4"]["smith"] == sm and e["z4"]["character"] == y
        assert e["z4"]["new_divisor_charges_zero"] is True
        assert e["matches_21C_generators"] is True and e["smith_matches_21C"] is True
        assert e["z4_verdict"] == "CONDITIONAL"
    for c in ("B45", "C45"):
        e = t["cosets"][f"{c}@L1+"]
        cl = e["z4"]["classes"]
        assert [cl[k] for k in ("QLd", "LLe", "udd", "LHu")] == [2, 2, 2, 2]
        assert cl["mu_HuHd"] == 0 and cl["QQQL"] == 0 and cl["uude"] == 0
        assert e["class2_charge_would_allow_RPV"] is True
        assert set(e["triplet_classes"].values()) == {0}
        assert e["exotics"]["certified_massless_exotics_total"] == 40
        assert e["exotics"]["protected_content_complete_su5"] is True
        assert e["exotics"]["delta_b_protected"] == ["16", "16", "16"]
    assert t["cosets"]["P0@L1+"]["z4"]["classes"]["mu_HuHd"] == 2


def test_class2_correction_logic():
    """Brief correction: an extra instanton charge v of Z4 class 2 leaves the characters k y with
    2k = 0 mod 4, i.e. the Z2 generated by 2y, under which every class-2 operator (all four RPV
    operators) is neutral. So a class-2 enlargement breaks the RPV protection."""
    import verdict as V
    t = load("task45.json")
    for c in ("B45", "C45"):
        e = t["cosets"][f"{c}@L1+"]
        y, ch = e["z4"]["character"], e["z4"]["charges"]
        cls = lambda q: sum(a * b for a, b in zip(y, q)) % 4          # noqa: E731
        surviving = [k for k in range(4) if (k * 2) % 4 == 0]
        assert surviving == [0, 2]
        for op in ("QLd", "LLe", "udd", "LHu"):
            assert cls(ch[op]) == 2 and (2 * cls(ch[op])) % 4 == 0
        assert cls(ch["Y_LHunu"]) == 1 and (2 * cls(ch["Y_LHunu"])) % 4 == 2
    assert V.z4_verdict(True, True, [2], False) == "BROKEN"
    assert V.z4_verdict(True, True, [], False) == "CONDITIONAL"


def test_mu_headlines():
    mu = load("mu.json")
    assert mu["tau_Sigma_lift_equals_X"] is True
    for c in ("B45", "C45"):
        r = mu["cosets"][c]
        assert r["ruled_surface_volumes_vanish_at_w0"] is True
        assert r["LB_frozen"]["S"] <= r["UB_frozen"]["S"]
        assert r["LB_region"]["S"] <= r["UB_region"]["S"]
        assert abs(r["X21C_5class_relaxation_S"]["w0"] - 5.15) < 0.01
        assert r["verdict_frozen"] == "BRACKET-OVERLAPS-WINDOW"
        assert r["LB_frozen"]["tau"] == "469/192" and r["UB_frozen"]["tau"] == "671/6"
        assert r["UB_frozen"]["divisor"] == {"D_u3": 11, "D_u5": 9, "Pi6": 1, "Pi4": 4}
        assert r["UB_region"]["tau"] == "185/6" and r["UB_region"]["w"] == "0"
        assert r["UB_frozen"]["exhaustive_over_generators"] is True
        assert r["UB_region"]["exhaustive_over_generators"] is True
        assert r["UB_in_window_at_w"] == []
        assert len(r["profile"]) == 33
        for e in r["profile"]:
            assert e["LB_S"] <= e["UB_S"] + 1e-9 and e["UB_exhaustive"] is True
            assert e["UB_S"] > mu["window"][1]                # every explicit divisor lies above the window
        # the certified lift bound at the frozen point is below X21C's 5-class relaxation
        assert r["LB_frozen"]["S"] < r["X21C_5class_relaxation_S"]["frozen"]


def test_mu_upper_bound_charge_and_volume():
    """Recompute the frozen upper-bound divisor's charge and volume from the generator data."""
    mu = load("mu.json")
    for c in ("B45", "C45"):
        r = mu["cosets"][c]
        ch, d = r["generator_charges"], r["UB_frozen"]["divisor"]
        q = [sum(n * ch[k][i] for k, n in d.items()) for i in range(3)]
        assert q in (r["target_charge"], [-x for x in r["target_charge"]])
        s = sum(n * r["generator_S_frozen"][k] for k, n in d.items())
        assert abs(s - r["UB_frozen"]["S"]) < 1e-9 * s


def test_simplex_exact_small_lp_and_mutation():
    import mu
    # min x + 2y s.t. x + y = 3, x - y - s = 1 (x - y >= 1), x, y, s >= 0 -> x = 3, y = 0, value 3
    val, x = mu.simplex_min([1, 2, 0], [[1, 1, 0], [1, -1, -1]], [3, 1])
    assert val == 3 and x[:2] == [3, 0]
    val2, _ = mu.simplex_min([1, 2, 0], [[1, 1, 0], [1, -1, -1]], [3, 4])
    assert val2 is None                      # mutated right-hand side: infeasible


def test_sigma_nef_cone_rays():
    import mu
    mj = load("mu.json")
    rays = [list(r) for r in mj["nef_rays_Sigma"]]
    assert len(rays) == 78
    eff = mu.sigma_negative_curves()
    import g003
    for n in rays:
        assert all(g003.dot(n, e) >= 0 for e in eff)
    assert [1, 0, 0, 0, 0, 0, 0] in rays            # the pullback of a line is nef and extremal


# ---------------------------------------------------------------------------- verdicts
def test_verdicts_and_handoff_consistent():
    v = load("verdicts.json")
    h = load("handoff_22d.json")
    for c in ("P0", "B45", "C45"):
        assert v["per_coset"][c]["tier_A_literal"] == "STOP"
        assert h["verdict_amended"][c] == v["per_coset"][c]["tier_A_amended"]
        assert h["C2"][c] == v["per_coset"][c]["C2"]
    assert v["per_coset"]["P0"]["tier_A_amended"] == "STOP"
    for c in ("B45", "C45"):
        assert v["per_coset"][c]["C2"] == "FAIL"
        assert v["per_coset"][c]["tier_A_amended"] == "TIER-A-CONDITIONAL"
    assert h["second_strike"] == {"literal": True, "amended": False}
    assert h["recommendation"] == {"literal": "KILL", "amended": "HOLD"}
    for f, sha in h["file_sha256"].items():
        with open(HERE / f, "rb") as fh:
            assert hashlib.sha256(fh.read()).hexdigest() == sha, f


def test_report_structure():
    with open(HERE / "report.md", encoding="utf-8") as fh:
        txt = fh.read()
    for t in ("Task 1", "Task 2", "Task 3", "Task 4", "Task 5", "Task 6"):
        assert re.search(rf"^##+ .*{t}", txt, re.M), t
    for lab in ("CRITICAL", "MAJOR", "MINOR", "VERIFIED_PASS", "OPEN"):
        assert lab in txt
    heads = re.findall(r"^## (.+)$", txt, re.M)
    assert heads[-1].strip() == "Honest Open Limits"


# ---------------------------------------------------------------------------- Lean
def _lean(src):
    env = dict(os.environ, ELAN_OFFLINE="1")
    return subprocess.run([LEAN, "--stdin"], input=src, capture_output=True, text=True, env=env, cwd=HERE / "lean")


def _src():
    with open(LEAN_FILE, encoding="utf-8") as fh:
        return fh.read()


def test_lean_generator_in_sync():
    import leangen
    assert leangen.lean_source(leangen.data()) == _src()


def test_lean_compiles_clean_no_sorry_axioms():
    src = _src()
    code = re.sub(r"/-.*?-/", "", src, flags=re.S)
    code = re.sub(r"--.*", "", code)
    assert "sorry" not in code and "native_decide" not in code and "admit" not in code
    thms = re.findall(r"^theorem (\w+)", src, re.M)
    assert len(thms) >= 30
    extra = "\n" + "\n".join(f"#print axioms Track22D.{t}" for t in thms) + "\n"
    r = _lean(src + extra)
    assert r.returncode == 0, r.stdout + r.stderr
    assert "warning" not in r.stdout.lower() and "error" not in r.stdout.lower()
    for line in r.stdout.splitlines():
        if "depends on axioms" in line:
            ax = set(re.findall(r"\[(.*)\]", line)[0].replace(" ", "").split(","))
            assert ax <= {"propext", "Classical.choice", "Quot.sound"}, line
        else:
            assert "does not depend on any axioms" in line, line


def _mutate(src, defname, transform):
    lines = src.splitlines()
    for i, ln in enumerate(lines):
        if ln.startswith(f"def {defname} "):
            new = transform(ln)
            assert new != ln
            lines[i] = new
            return "\n".join(lines) + "\n"
    raise AssertionError(defname)


def _bump_first_int(ln, after=":="):
    head, tail = ln.split(after, 1)
    m = re.search(r"\(?-?\d+\)?", tail)
    tok = m.group(0)
    val = int(tok.strip("()")) + 1
    rep = f"({val})" if val < 0 else str(val)
    return head + after + tail[:m.start()] + rep + tail[m.end():]


MUTATIONS = {
    "euler_number": ("baseNums", lambda ln: ln.replace("([0, 0, 1, 1, 0], 24)", "([0, 0, 1, 1, 0], 25)")),
    "half_square_B45": ("phi2B45", _bump_first_int),
    "z4_rows_B45": ("rowsB45", lambda ln: ln.replace("[[(-13), 13, 19]", "[[(-13), 13, 20]")),
    "character_C45": ("charC45", lambda ln: ln.replace("[2, 1, 2]", "[2, 1, 3]")),
    "exotic_blocks_B45": ("blocksB45", _bump_first_int),
    "degree_matrix": ("unimodRows", lambda ln: re.sub(r"\[(\d+)", lambda m: "[" + str((int(m.group(1)) + 1) % 10), ln, count=1)),
}


@pytest.mark.parametrize("name", sorted(MUTATIONS))
def test_lean_mutation_is_live(name):
    defname, tr = MUTATIONS[name]
    r = _lean(_mutate(_src(), defname, tr))
    assert r.returncode != 0 and "error" in r.stdout.lower(), name
