"""Tests for Wave 17 Track 17B: hygiene contract, headline numbers, handoff consistency, mutations.

Run from this folder:
  uv run --isolated --no-project --with pytest --with numpy==2.5.5 --with scipy==1.18.1 \
      --with python-flint==0.9.0 python -m pytest -p no:cacheprovider -W error -v test_track17b.py
"""
from __future__ import annotations

import copy
import csv
import json
import os
import re
import subprocess
from fractions import Fraction as Fr
from pathlib import Path

import pytest

HERE = Path(__file__).resolve().parent
BANNED = chr(111) + chr(114) + chr(120)
LEAN = "/Users/ricfulop/.elan/toolchains/leanprover--lean4---v4.36.0/bin/lean"
PDFFONTS = "/opt/homebrew/bin/pdffonts"
ALLOWED_FONTS = {"ArialMT", "Arial-BoldMT"}
SKIP_DIRS = {"__pycache__", ".pytest_cache"}


@pytest.fixture(scope="session", autouse=True)
def _clean_bytecode():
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


def files():
    for root, dirs, fs in os.walk(HERE):
        dirs[:] = [d for d in dirs if d not in SKIP_DIRS]
        for f in fs:
            if not f.endswith(".pyc"):
                yield Path(root) / f


def load(rel):
    with open(HERE / rel) as fh:
        return json.load(fh)


def raw_rows():
    with open(HERE / "results" / "tau_scan_raw.jsonl") as fh:
        return [json.loads(line) for line in fh]


def strict_json(text):
    def bad(c):
        raise ValueError(f"non-RFC-8259 constant {c}")
    return json.loads(text, parse_constant=bad)


# ---------------------------------------------------------------- hygiene

def test_banned_token_absent_in_contents_and_names():
    hits = []
    for p in files():
        if BANNED in p.relative_to(HERE).as_posix().lower():
            hits.append(str(p))
        if BANNED.encode() in p.read_bytes().lower():
            hits.append(str(p))
    assert hits == []


def test_banned_token_absent_in_commit_messages_touching_folder():
    r = subprocess.run(["git", "log", "--format=%B", "--", "."], cwd=HERE, capture_output=True, text=True)
    assert r.returncode == 0
    assert BANNED not in r.stdout.lower()


def test_json_files_are_strict():
    n = 0
    for p in files():
        if p.suffix == ".json":
            strict_json(p.read_text())
            n += 1
        elif p.suffix == ".jsonl":
            for line in p.read_text().splitlines():
                strict_json(line)
            n += 1
    assert n >= 8


def test_figure_fonts_are_arial_only():
    pdf = HERE / "figures" / "tau_star_distribution.pdf"
    out = subprocess.run([PDFFONTS, str(pdf)], capture_output=True, text=True, check=True).stdout
    names = {line.split()[0].split("+", 1)[-1] for line in out.splitlines()[2:] if line.strip()}
    assert names and names <= ALLOWED_FONTS, names


def test_figure_png_is_300_dpi():
    data = (HERE / "figures" / "tau_star_distribution.png").read_bytes()
    i = data.index(b"pHYs")
    ppm_x = int.from_bytes(data[i + 4:i + 8], "big")
    assert abs(ppm_x * 0.0254 - 300) < 0.5


def test_figure_script_uses_no_mathtext():
    src = (HERE / "make_figure.py").read_text()
    assert "$" not in src
    assert '"axes.formatter.use_mathtext": False' in src


def test_decisions_tsv_has_no_duplicates():
    with open(HERE / "decisions.tsv", newline="") as fh:
        rows = list(csv.reader(fh, delimiter="\t"))
    header, body = rows[0], rows[1:]
    assert all(len(r) == len(header) for r in body)
    assert len({tuple(r) for r in body}) == len(body)
    assert len({r[0] for r in body}) == len(body)
    assert len({r[1] for r in body}) == len(body)


def test_report_structure():
    text = (HERE / "report.md").read_text()
    for task in ("Task 1", "Task 2", "Task 3", "Task 4"):
        assert re.search(rf"\|\s*{task}\b[^\n]*\|\s*\**(GO|STOP|OPEN|PASS|HOLD|KILL|COMPLETE|NOT TRIGGERED)", text), task
    for label in ("CRITICAL", "MAJOR", "MINOR", "VERIFIED_PASS", "OPEN"):
        assert label in text
    assert re.search(r"^## Certified", text, re.M) and re.search(r"^## Numerical", text, re.M)
    heads = re.findall(r"^## (.+)$", text, re.M)
    assert heads[-1].strip() == "Honest Open Limits"


def test_no_forbidden_paths_or_sources_imported():
    for p in files():
        if p.suffix == ".py" and p.name != "test_track17b.py":
            src = p.read_text()
            for sha in ("c3c4dca", "a0a5f68", "417c8be"):
                assert sha not in src, (p, sha)


# ---------------------------------------------------------------- Task 2: P39 FRSTs

def test_p39_polytope_has_exactly_one_frst_and_it_is_the_pinned_fan():
    import frst
    import p39_data as P
    import p39_frst
    poly = frst.Polytope3(P.P39_RAYS)
    per = [F.triangulations() for F in poly.F]
    assert [len(x) for x in per] == [1, 1, 1, 1]
    assert [sorted(p39_frst.brute_force_facet(F)) for F in poly.F] == [sorted(x) for x in per]
    cones = tuple(sorted({c for x in per for c in x[0]}))
    assert list(cones) == sorted(tuple(sorted(c)) for c in P.p39_cones())
    stored = load("results/p39_frst.json")
    assert stored["n_frst"] == 1 and stored["frsts"][0]["is_pinned_16A_fan"]


def test_facet_enumerator_on_3x3_grid_gives_64():
    import frst
    pts = [(x, y, 1) for x in range(3) for y in range(3)]
    F = frst.Facet(pts, range(9))
    assert len(F.triangulations()) == 64


def test_p39_tau_star_is_84_exact():
    import p39_data as P
    import taustar as ts
    from toric3d import SmoothFan
    fan = SmoothFan(P.P39_RAYS, P.p39_cones())
    assert (fan.kbar3(), fan.c1c2(), fan.n - 3) == (18, 24, 8)
    pr = ts.problem_from_fan(fan)
    assert len(pr["mori"]) == 10
    r = ts.solve_tau(pr["Q"], [list(c) for c in pr["mori"]], exact_vertices=True)
    assert r["tau_ub"] == r["tau_lb"] == 84 and r["certified_exact"]
    assert len(r["binding"]) == 10
    # 16A's J = (1,1,3,1,3,3,4,6) on D1,D5,...,D11 (D1 ~ D3) has volume 84
    J = [0] * 11
    for b, v in zip(P.P39_16A_BASIS, P.P39_16A_J):
        J[b - 1] = v
    assert Fr(fan.integrate_cubic([fan.kbar_vec(), J, J]), 2) == 84


def test_p39_scan_row_reproduces_84_independently():
    rows = raw_rows()
    r = next(r for r in rows if r["index"] == 744)
    assert r["kbar3"] == 18 and r["mode"] == "exhaustive"
    taus = [f["tau_mori"] for f in r["frsts"] if f["projective"]]
    assert taus == ["84"]


# ---------------------------------------------------------------- Task 3: hits

def test_family_sizes():
    import tau_scan
    _, fam = tau_scan.families()
    assert {k: len(v) for k, v in fam.items()} == {30: 274, 18: 373, 10: 54, 6: 7}


def test_scan_visited_every_polytope_once():
    import tau_scan
    _, fam = tau_scan.families()
    rows = raw_rows()
    idx = [r["index"] for r in rows]
    assert len(idx) == len(set(idx)) == 708
    for k3, members in fam.items():
        assert sorted(r["index"] for r in rows if r["kbar3"] == k3) == sorted(members)


def test_hits_recertified_from_stored_fans():
    import taustar as ts
    import tau_certify
    from fourfold import Fourfold
    hits = load("results/hit_bases.json")
    assert len(hits) >= 1
    for h in hits:
        fresh = tau_certify.certify(h["name"], [tuple(p) for p in h["points"]], [tuple(c) for c in h["cones"]])
        for k in ("tau_star", "tau_lb", "J_basis", "binding", "divisor_volumes", "stack_volume_SU3_SU2",
                  "Kbar3", "h11", "n_mori", "mu", "p"):
            assert fresh[k] == h[k], (h["name"], k)
        assert Fr(h["tau_star"]) <= 24 and h["tau_star"] == h["tau_lb"]
        mu = [Fr(x) for x in h["mu"]]
        p = {(i, j): Fr(v) for i, j, v in h["p"]}
        assert ts.verify_handelman(h["Q"], h["mori"], mu, p, 2 * Fr(h["tau_star"]))
        ff = Fourfold(h["points"], [tuple(c) for c in h["cones"]]).qsm_necessary()
        assert ff == h["flux_necessary_conditions"]
        assert ff["three_families"] and ff["transversality"] and ff["wu_parity_ok"] and ff["x_in_Ldual"]


def test_headline_hits():
    S = load("tau_star_scan.json")
    hd = S["headline"]
    assert S["verdict"] == "PASS"
    assert hd["p39_n_frst"] == 1 and hd["p39_tau_star"] == "84"
    got = {h["name"]: (h["tau_star"], h["Kbar3"], h["h11"], h["n_mori"]) for h in S["hits_le_24"]}
    assert got == {"KS410_T2": ("21", 30, 6, 11), "KS356_T0": ("24", 30, 6, 8), "KS420_T2": ("24", 30, 6, 9)}
    assert hd["global_min_tau_star"] == "21"
    for h in S["hits_le_24"]:
        f = h["flux_necessary_conditions"]
        assert (f["N_D3"], f["lambda_three_family"], f["chi_Y"], f["order_x_mod_L"]) == ("30", "3/5", "738", 5)
        assert h["lean_certified"] and h["stack_volume_SU3_SU2"] == h["tau_star"]
    assert hd["global_min_is_certified"] and not hd["all_rows_certified_exact"]


def test_recovered_rows_are_certified_and_documented():
    rows = raw_rows()
    rec = {(r["index"], k): f for r in rows for k, f in enumerate(r["frsts"]) if "recovery" in f}
    assert (1832, 6) in rec
    assert (rec[(1832, 6)]["recovery"]["first_tau_ub"], rec[(1832, 6)]["tau_mori"]) == ("132", "124")
    closed = {key: f for key, f in rec.items() if f["recovery"]["closed"]}
    assert len(closed) >= 15
    for f in closed.values():
        assert f["certified"] and f["tau_mori"] == f["tau_mori_lb"]
        assert Fr(f["recovery"]["first_tau_ub"]) > Fr(f["tau_mori"])
    # rows left as exact brackets: exactly the documented one, far from every threshold
    open_rows = {(r["index"], k): f for r in rows for k, f in enumerate(r["frsts"])
                 if f["projective"] and not f["certified"]}
    assert set(open_rows) == {(4294, 2)}
    f = open_rows[(4294, 2)]
    assert (f["tau_mori_lb"], f["tau_mori"]) == ("7636/3", "2548") and Fr(f["tau_mori_lb"]) > 84
    hd = load("tau_star_scan.json")["headline"]
    assert hd["n_rows_bracketed_only"] == 1 and hd["global_min_is_certified"]


def test_hits_are_exactly_the_scan_rows_below_24():
    rows = raw_rows()
    below = sorted(f"KS{r['index']}_T{k}" for r in rows for k, f in enumerate(r["frsts"])
                   if f["projective"] and Fr(f["tau_mori"]) <= 24)
    assert below == sorted(h["name"] for h in load("results/hit_bases.json"))
    assert below == sorted(load("tau_star_scan.json")["headline"]["hit_names"])


# ---------------------------------------------------------------- Task 1: stop/go

def test_stopgo_lattice_headline_recomputed():
    import p39_stopgo as S
    r = S.run()
    assert r["rank_L"] == 33 and r["disc_L"] == 46656000
    assert r["smith_nonunit"] == [2, 2, 2, 2, 6, 6, 30, 30, 90]
    assert r["x_in_Ldual"] is True and r["x_in_L"] is False and r["order_x_mod_L"] == 3
    assert (str(r["x_dot_x"]), str(r["x_dot_c2"])) == ("148", "312")
    assert S.handoff(r)["verdict"] == "OPEN"


def test_p39_fourfold_matches_wave16():
    import p39_stopgo as S
    f = S.FF.qsm_necessary()
    assert (f["chi_Y"], f["N_D3"], f["lambda_three_family"]) == ("558", "22", "1")
    assert f["three_families"] and f["transversality"] and f["x_minus_SQ_over_3_in_L"]


# ---------------------------------------------------------------- handoff consistency (every field)

def test_stopgo_handoff_equals_fresh_recomputation():
    import p39_stopgo as S
    r = S.run()
    assert S.handoff(r) == load("p39_stopgo.json")
    assert json.loads(json.dumps(r, default=str)) == load("results/p39_stopgo_raw.json")


def test_tau_handoff_equals_rebuild():
    import tau_summary
    assert tau_summary.build() == load("tau_star_scan.json")


def test_tau_handoff_headline_matches_raw_independently():
    S = load("tau_star_scan.json")
    rows = raw_rows()
    taus = [Fr(f["tau_mori"]) for r in rows for f in r["frsts"] if f["projective"]]
    hd = S["headline"]
    assert hd["n_polytopes_scanned"] == len(rows)
    assert hd["n_frst_analysed"] == sum(len(r["frsts"]) for r in rows)
    assert hd["n_frst_projective"] == len(taus)
    assert Fr(hd["global_min_tau_star"]) == min(taus)
    assert hd["n_certified_hits_le_24"] == sum(1 for t in taus if t <= 24)
    assert len(S["per_frst"]) == hd["n_frst_analysed"]
    for k3, fs in S["families"].items():
        t = [Fr(f["tau_mori"]) for r in rows if r["kbar3"] == int(k3) for f in r["frsts"] if f["projective"]]
        assert fs["n_projective"] == len(t) and Fr(fs["min_tau_star"]) == min(t)


def test_lean_status_and_mutations():
    L = load("results/lean_check.json")
    b = L["base"]
    assert b["exit"] == 0 and b["errors"] == 0 and b["warnings"] == 0
    assert b["sorry"] == 0 and b["native_decide"] == 0 and b["imports"] == []
    assert b["axioms_ok"] and b["printed_axioms_for_all"]
    assert set(b["axioms_union"]) <= {"propext", "Classical.choice", "Quot.sound"}
    assert L["live_mutations"] == L["total_mutations"] >= 3
    names = set(b["theorems"])
    for h in load("results/hit_bases.json"):
        assert f"{h['name']}_tau_lower" in names
    assert "P39_tau_lower" in names and "x_square" in names


def test_lean_file_compiles():
    src = (HERE / "lean" / "Track17B.lean").read_text()
    r = subprocess.run([LEAN, "-DwarningAsError=true", str(HERE / "lean" / "Track17B.lean")],
                       capture_output=True, text=True, env=dict(os.environ, ELAN_OFFLINE="1"))
    assert r.returncode == 0, r.stdout[-2000:]
    assert "sorry" not in src and "native_decide" not in src
    assert "(84 : Rat) / 1 ≤ q_P39" in src


# ---------------------------------------------------------------- mutation tests

def test_mutation_altered_handoff_field_is_detected():
    import tau_summary
    good = tau_summary.build()
    for path in (("headline", "p39_tau_star"), ("headline", "global_min_tau_star"), ("verdict",),
                 ("families", "18", "min_tau_star")):
        bad = copy.deepcopy(load("tau_star_scan.json"))
        node = bad
        for k in path[:-1]:
            node = node[k]
        node[path[-1]] = "999"
        assert bad != good, path
    bad = copy.deepcopy(load("tau_star_scan.json"))
    bad["per_frst"][0]["Kbar3"] += 1
    assert bad != good


def test_mutation_altered_stopgo_field_is_detected():
    import p39_stopgo as S
    good = S.handoff(S.run())
    for k, v in (("x_dot_x", "149"), ("order_x_mod_L", 9), ("disc_L", 46656001)):
        bad = copy.deepcopy(load("p39_stopgo.json"))
        bad["lattice"][k] = v
        assert bad != good, k
    bad = copy.deepcopy(load("p39_stopgo.json"))
    bad["verdict"] = "GO"
    assert bad != good


def test_mutation_certificate_perturbation_fails_verification():
    import taustar as ts
    c = next(c for c in load("results/tau_certificates.json") if c["name"] == "P39_pinned")
    mu = [Fr(x) for x in c["mu"]]
    p = {(i, j): Fr(v) for i, j, v in c["p"]}
    assert ts.verify_handelman(c["Q"], c["mori"], mu, p, 2 * Fr(84))
    assert not ts.verify_handelman(c["Q"], c["mori"], mu, p, 2 * Fr(85))
    k = next(i for i, m in enumerate(mu) if m)
    mu2 = list(mu)
    mu2[k] += 1
    assert not ts.verify_handelman(c["Q"], c["mori"], mu2, p, 2 * Fr(84))


def test_mutation_input_change_moves_tau():
    import p39_data as P
    from toric3d import SmoothFan
    fan = SmoothFan(P.P39_RAYS, P.p39_cones())
    J = [0] * 11
    for b, v in zip(P.P39_16A_BASIS, P.P39_16A_J):
        J[b - 1] = v
    J[10] += 1  # D11 coefficient 6 -> 7
    assert Fr(fan.integrate_cubic([fan.kbar_vec(), J, J]), 2) != 84


def test_mutation_threshold_changes_hit_set():
    rows = raw_rows()
    taus = [Fr(f["tau_mori"]) for r in rows for f in r["frsts"] if f["projective"]]
    assert sum(t <= 24 for t in taus) != sum(t <= 20 for t in taus)
