"""Track 21E tests: freeze order, hygiene, Lean, live emulator checks with a mutation, headline and handoff
consistency. Run: pytest -p no:cacheprovider -W error -v test_21e.py (pinned numpy/scipy/matplotlib env)."""
import hashlib
import json
import re
import subprocess
import sys
from pathlib import Path

import pytest

HERE = Path(__file__).resolve().parent
sys.dont_write_bytecode = True
sys.path.insert(0, str(HERE))

FREEZE = "366e2db1e02376aaad0ffcec3e2d5c3bc359c03d"
PREREG_SHA = "cdf29a1935787e1dbafd8b67a45d6c7797f1120bbb78f73e0d3953e33251408a"
QUARANTINED = ("c3c4dca", "a0a5f68", "417c8be")
BANNED = bytes([111, 114, 120])
PDFFONTS = "/opt/homebrew/bin/pdffonts"
FIGS = ("fig1_power", "fig2_cells_modeC", "fig3_calibration", "fig4_Q_distributions")
LABELS = ("CRITICAL", "MAJOR", "MINOR", "VERIFIED_PASS", "OPEN")


@pytest.fixture(scope="session", autouse=True)
def remove_bytecode():
    yield
    for p in HERE.rglob("*.pyc"):
        p.unlink()
    for d in sorted(HERE.rglob("__pycache__"), key=lambda q: len(q.parts), reverse=True):
        if not any(d.iterdir()):
            d.rmdir()


def read_text(name):
    with (HERE / name).open(encoding="utf-8") as handle:
        return handle.read()


def read_bytes(path):
    with Path(path).open("rb") as handle:
        return handle.read()


def strict_load(name):
    def bad(token):
        raise ValueError(f"non-finite JSON constant {token} in {name}")
    return json.loads(read_text(name), parse_constant=bad)


def sha(path):
    return hashlib.sha256(read_bytes(path)).hexdigest()


def git(*args):
    return subprocess.run(["git", *args], cwd=HERE, capture_output=True, text=True)


def deliverables():
    return sorted(p for p in HERE.rglob("*") if p.is_file() and "__pycache__" not in p.parts)


# ---- freeze order and branch hygiene ---------------------------------------------------------------
def test_prereg_hash_and_freeze_commit():
    assert sha(HERE / "prereg_21e.json") == PREREG_SHA
    rel = git("rev-parse", "--show-prefix").stdout.strip()
    frozen = subprocess.run(["git", "show", f"{FREEZE}:{rel}prereg_21e.json"], cwd=HERE, capture_output=True)
    assert frozen.returncode == 0 and frozen.stdout == read_bytes(HERE / "prereg_21e.json")
    assert git("merge-base", "--is-ancestor", FREEZE, "HEAD").returncode == 0
    names = git("show", "--name-only", "--format=", FREEZE).stdout.split()
    assert sorted(Path(n).name for n in names) == ["Prereg21E.lean", "prereg_21e.json"]


def test_prereg_lean_unchanged_since_freeze():
    rel = git("rev-parse", "--show-prefix").stdout.strip()
    frozen = subprocess.run(["git", "show", f"{FREEZE}:{rel}Prereg21E.lean"], cwd=HERE, capture_output=True)
    assert frozen.stdout == read_bytes(HERE / "Prereg21E.lean")


def test_quarantined_commits_not_ancestors():
    for c in QUARANTINED:
        assert git("merge-base", "--is-ancestor", c, "HEAD").returncode != 0, c


def test_label_conditional_everywhere():
    p = strict_load("prereg_21e.json")
    assert p["label"]["status"] == "CONDITIONAL" and p["label"]["derived_gate5_credit"] is False
    r = strict_load("power_results.json")
    assert r["label"]["status"] == "CONDITIONAL" and r["label"]["derived_gate5_credit"] is False
    h = strict_load("handoff_21e.json")
    assert h["label"]["status"] == "CONDITIONAL" and h["label"]["derived_gate5_credit"] is False
    rep = read_text("report.md")
    assert "CONDITIONAL" in rep and "no derived Gate 5 credit" in rep


def test_dr3_not_unblinded():
    p = strict_load("prereg_21e.json")
    assert p["dr3_release_check"]["result"].startswith("DR3 BAO NOT PUBLIC")
    assert strict_load("handoff_21e.json")["falsifier_status"] == "DORMANT"
    assert not any(p.is_dir() for p in HERE.iterdir() if p.name != "__pycache__")
    suffixes = {p.suffix for p in deliverables()}
    assert suffixes <= {".py", ".json", ".md", ".lean", ".tsv", ".png", ".pdf"}


# ---- file hygiene ------------------------------------------------------------------------------------
def test_json_strict_everywhere():
    for path in HERE.glob("*.json"):
        strict_load(path.name)


def test_banned_token_absent():
    assert BANNED not in str(HERE).lower().encode()
    for path in deliverables():
        assert BANNED not in str(path.relative_to(HERE)).lower().encode()
        assert BANNED not in read_bytes(path).lower(), path.name


def test_report_bytes_and_structure():
    raw = read_bytes(HERE / "report.md")
    bad = [b for b in raw if (b < 0x20 and b not in (0x09, 0x0A)) or b == 0x7F]
    assert not bad
    rep = raw.decode("utf-8")
    heads = re.findall(r"^#+ (.+)$", rep, flags=re.M)
    assert heads[-1].strip() == "Honest Open Limits"
    for lab in LABELS:
        assert f"**{lab}**" in rep, lab
    for task in ("Task 0", "Task 1", "Task 2", "Task 3", "Task 4"):
        assert re.search(rf"{task}.*verdict", rep, flags=re.I), task
    assert "Certified" in rep and "Numerical" in rep
    assert "not a test" in rep.lower()


def test_decisions_tsv():
    rows = [ln for ln in read_text("decisions.tsv").splitlines() if ln]
    assert rows[0].split("\t")[:3] == ["id", "topic", "choice"]
    assert len(rows) == len(set(rows))
    ids = [r.split("\t")[0] for r in rows[1:]]
    assert len(ids) == len(set(ids)) and all(len(r.split("\t")) == 5 for r in rows)


def test_budget_ledger():
    led = strict_load("budget_ledger.json")
    tot = sum(e["cpu_s"] for e in led["entries"]) / 3600
    assert abs(tot - led["total_cpu_core_hours"]) < 1e-3
    assert tot <= 8.0


# ---- Lean ------------------------------------------------------------------------------------------------
def test_lean_files_and_mutations_live():
    import lean_check
    for name in lean_check.FILES:
        f = lean_check.check_file(name)
        assert f["exit_code"] == 0 and f["warnings"] == 0 and f["errors"] == 0, name
        assert f["axioms_ok"] and f["printed_axioms_for"] == f["n_public_theorems"], name
        assert not f["sorry"] and not f["native_decide"] and f["imports"] == ["Init"], name
    rows = lean_check.check_mutations()
    assert len(rows) >= 3 and all(r["live"] for r in rows)
    rec = strict_load("lean_check.json")
    assert rec["all_ok"] and rec["n_live_mutations"] == len(rows)


def test_bridge_premises_named_in_report():
    rep = read_text("report.md")
    for name in ("bridgeNonPhantom", "bridgeNonPhantomEverywhere", "measuredEqualsDark", "cplNonPhantomIff",
                 "lambdaImpliesBridge", "hTmpl"):
        assert name in rep, name


# ---- live numerics with a mutation ------------------------------------------------------------------
def test_live_dr2_reproduction_and_dr3_map_mutation():
    import numpy as np
    from scipy.linalg import cholesky, solve_triangular
    import emu21e as E
    import crosscheck21e as X
    cell = E.Cell("C4", "Union3", f=1.0)
    q, ql, _ = E.minima(cell.nodes_dr2()[:, None])
    assert abs(float(q[0]) - 12.122113769954353) < 1e-6
    d2, c2 = X.dr2_files()
    f = 0.6
    cell = E.Cell("C4", "Union3", f=f)
    b = cell.bao
    rng = np.random.default_rng(7)
    z = rng.standard_normal(13)
    L2, L3 = cholesky(c2, lower=True), cholesky(f * c2, lower=True)
    model = d2 + L2 @ cell.r0[E.K0, b]
    d3 = d2 + L2 @ z
    explicit = solve_triangular(L3, model - d3, lower=True)
    production = (cell.r0[E.K0, b] - z) * cell.sc[b]
    mutated = (cell.r0[E.K0, b] - z) / f
    assert np.max(np.abs(explicit - production)) < 1e-9
    assert np.max(np.abs(explicit - mutated)) > 1e-2


def test_dr2_check_file_matches_17f():
    d = strict_load("dr2_check.json")["cells"]
    assert len(d) == 18
    for v in d.values():
        assert abs(v["Q_emulator_21e"] - v["Q_emulator_17f"]) < 1e-6
        assert abs(v["Q_Lambda_emulator_21e"] - v["LCDM_minus_CPL_exact_17f"]) < 0.25


# ---- results consistency ---------------------------------------------------------------------------
def test_seeds_and_sizes_match_prereg():
    p = strict_load("prereg_21e.json")["power_plan"]
    s = strict_load("cells_results.json")["settings"]
    assert s["seeds"]["U"] == p["simulations"]["seeds"]["U"] and s["seeds"]["C"] == p["simulations"]["seeds"]["C"]
    assert s["seeds"]["cal"] == 2026120421 and s["seeds"]["size"] == 2026120422 and s["seeds"]["other"] == 2026120423
    cells = strict_load("cells_results.json")["cells"]
    assert len(cells) == 18 and all(c["calibration"]["n"] == 1_000_000 for c in cells.values())
    j = strict_load("joint_results.json")["settings"]
    assert j["N_C"] == p["simulations"]["C_per_truth"] and j["N_F"] == p["simulations"]["F_per_truth"]


def test_headline_recomputed():
    r = strict_load("power_results.json")
    j = strict_load("joint_results.json")["C"]
    h = r["headline"]
    cpl = ("T_Union3", "T_DES", "T_PantheonPlus")
    nulls = ("N_Lambda", "N_face_sum", "N_face_w0", "N_constrained_Union3", "N_constrained_DES",
             "N_constrained_PantheonPlus")
    kb = {t: j[t]["K8"]["program"]["KILL_BRIDGE"]["rate"] for t in cpl + nulls}
    assert h["max_mode_C_K8_KILL_BRIDGE_at_CPL_truths"] == max(kb[t] for t in cpl)
    assert h["max_mode_C_K8_false_kill_at_nulls"] == max(kb[t] for t in nulls)
    assert h["underpowered"] == (max(kb[t] for t in cpl) < 0.5)
    for t in cpl + nulls:
        prog = j[t]["K8"]["program"]
        assert prog["KILL_BRIDGE"]["k"] <= min(prog["Q"]["k"], prog["Q_Lambda"]["k"])
        assert prog["KILL_BRIDGE"]["k"] + prog["KILL_LAMBDA_ONLY"]["k"] == prog["Q_Lambda"]["k"]


def test_cache_record_covers_and_matches():
    r = strict_load("power_results.json")
    j = strict_load("joint_results.json")
    rec = r["cache_record"]["files"]
    truths = list(j["settings"]["truths"])
    assert set(rec) == {f"{m}|{t}" for m in ("C", "F") for t in truths}
    for key, v in rec.items():
        mode, name = key.split("|")
        prog = j[mode][name]["K8"]["program"]
        assert v["n"] == prog["Q"]["n"]
        assert abs(v["program_Q_k"] - prog["Q"]["k"]) <= 1 and abs(v["KILL_BRIDGE_k"] - prog["KILL_BRIDGE"]["k"]) <= 1
        cache = Path(r["cache_record"]["cache_dir"]) / v["file"]
        if cache.exists():
            assert sha(cache) == v["sha256"]


def test_size_near_nominal():
    cal = strict_load("power_results.json")["calibration"]
    for k, v in cal.items():
        s = v["size_corner_independent_stream"]["K8"]
        assert s["cp95"][0] <= 2.25e-5 * 3 and s["cp95"][1] >= 2.25e-5 / 3, k
        assert v["edge_fraction_corner"] <= 0.01, k


def test_crosscheck_agreement():
    x = strict_load("crosscheck_results.json")
    assert x["map_check"]["max_abs_residual_difference"] < 1e-9
    assert x["map_check"]["conditional_cov_rel_error_vs_f(1-f)C2"] < 0.03
    assert x["map_check"]["marginal_cov_rel_error_vs_fC2"] < 0.03
    for k, v in x["draw_by_draw"].items():
        assert v["max_abs_node_chi2_difference_after_common_offset"] < 1e-4, k
        assert v["Q_fine_grid_independent_minus_production_max_abs"] < 1e-4, k
        assert v["Q_continuous_minus_production"]["max_abs"] < 0.15, k
    for v in x["dr2_reproduction"]:
        for a, b in zip(v["Q_quantiles_90_95_99_999_21e"][:3], v["Q_quantiles_90_95_99_999_17f"][:3]):
            assert abs(a - b) < 0.15 * max(1.0, b)


def test_figures_arial_300dpi():
    for stem in FIGS:
        png, pdf = HERE / f"{stem}.png", HERE / f"{stem}.pdf"
        data = read_bytes(png)
        i = data.find(b"pHYs")
        assert i > 0 and int.from_bytes(data[i + 4:i + 8], "big") == 11811
        out = subprocess.run([PDFFONTS, str(pdf)], capture_output=True, text=True).stdout.splitlines()[2:]
        fonts = {ln.split()[0].split("+")[-1] for ln in out if ln.strip()}
        assert fonts and fonts <= {"ArialMT", "Arial-BoldMT"}, (stem, fonts)


def test_handoff_consistency():
    h = strict_load("handoff_21e.json")
    r = strict_load("power_results.json")
    lc = strict_load("lean_check.json")
    assert h["prereg"]["sha256"] == PREREG_SHA and h["prereg"]["freeze_commit"] == FREEZE
    assert h["headline"] == r["headline"]
    assert h["lean"]["n_live_mutations"] == lc["n_live_mutations"]
    assert h["lean"]["theorems"] == {f["file"]: f["n_theorems"] for f in lc["files"]}
    assert h["budget_cpu_core_hours"] == strict_load("budget_ledger.json")["total_cpu_core_hours"]
    assert h["recommendation"] in ("PASS", "HOLD", "KILL")
    for name, digest in h["files_sha256"].items():
        assert sha(HERE / name) == digest, name
    rep = read_text("report.md")
    assert h["recommendation"] in rep
