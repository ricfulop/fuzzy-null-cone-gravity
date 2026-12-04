"""Audit X20E test suite. Run: python3 -m pytest -p no:cacheprovider -W error -v"""

import copy
import json
import os
import re
import subprocess
import sys
import tempfile
from fractions import Fraction
from pathlib import Path

import pytest

sys.dont_write_bytecode = True
HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE))

import common  # noqa: E402
import cubic_own  # noqa: E402
import port_scan_own  # noqa: E402
import provenance_20e  # noqa: E402
import reproduce  # noqa: E402

LEAN = "/Users/ricfulop/.elan/toolchains/leanprover--lean4---v4.36.0/bin/lean"
BANNED = (chr(111) + chr(114) + chr(120)).encode()
JSON_FILES = ("audit_results.json", "wave21_audit_handoff.json", "hygiene_20e.json")


@pytest.fixture(scope="session", autouse=True)
def remove_bytecode():
    yield
    for cache in HERE.rglob("__pycache__"):
        for f in cache.iterdir():
            f.unlink()
        cache.rmdir()
    for f in HERE.rglob("*.pyc"):
        f.unlink()


@pytest.fixture(scope="module")
def results():
    return common.read_json("audit_results.json")


@pytest.fixture(scope="module")
def handoff():
    return common.read_json("wave21_audit_handoff.json")


def leaves(obj, path=()):
    if isinstance(obj, dict):
        for k, v in obj.items():
            yield from leaves(v, path + (k,))
    elif isinstance(obj, list):
        for i, v in enumerate(obj):
            yield from leaves(v, path + (i,))
    else:
        yield path, obj


def mutate(obj, path):
    out = copy.deepcopy(obj)
    node = out
    for key in path[:-1]:
        node = node[key]
    value = node[path[-1]]
    if isinstance(value, bool):
        node[path[-1]] = not value
    elif isinstance(value, (int, float)):
        node[path[-1]] = value * 1.001 + 1
    elif value is None:
        node[path[-1]] = 0
    else:
        node[path[-1]] = str(value) + "x"
    return out


# Regeneration and handoff consistency

def test_reproduce_regenerates_byte_identical():
    with tempfile.TemporaryDirectory() as tmp:
        env = dict(os.environ, X20E_OUT_DIR=tmp, PYTHONWARNINGS="error", PYTHONDONTWRITEBYTECODE="1")
        out = subprocess.run([sys.executable, "-B", "reproduce.py"], cwd=HERE, env=env,
                             capture_output=True, text=True)
        assert out.returncode == 0, out.stderr[-2000:]
        for name in ("audit_results.json", "wave21_audit_handoff.json"):
            assert (Path(tmp) / name).read_bytes() == (HERE / name).read_bytes(), name


def test_handoff_matches_results(results, handoff):
    assert reproduce.handoff(results) == handoff


def test_every_handoff_leaf_mutation_is_detected(results, handoff):
    expected = reproduce.handoff(results)
    paths = [p for p, _ in leaves(handoff)]
    assert len(paths) > 60
    for path in paths:
        assert mutate(handoff, path) != expected, path


def test_results_leaf_mutation_changes_handoff(results, handoff):
    for path in (("port_scan", "counts", "UNRESOLVED"), ("gain_disk", "largest_band", "D"),
                 ("cubic", "benchmark_B6", "sigma_norm"), ("provenance", "literal_outcome", "outcome")):
        assert reproduce.handoff(mutate(results, path)) != handoff, path


# Headline numbers

def test_gain_disk_and_dneed(results, handoff):
    gd = results["gain_disk"]
    assert all(gd["symbolic"].values()) and len(gd["symbolic"]) == 9
    assert gd["frozen_rows_compared"] == 84
    assert max(gd["max_relative_difference_vs_20E_rows"].values()) < 3e-11
    assert gd["max_abs_witness_gain_difference_vs_19E_ode"] < 3e-10
    assert gd["weakest_witness"]["key"] == "GW250114_spin_lo|2,1"
    assert abs(gd["weakest_witness"]["D"] - 9.991054975e-7) < 1e-15
    assert gd["largest_band"]["key"] == "GW190519_153544|2,2"
    assert abs(gd["largest_band"]["D"] - 2.652368271342e-3) < 1e-15
    assert len(gd["nine_medians"]) == 9
    assert abs(gd["contact_0.003_abs_R"] - 0.9940179461615155) < 1e-15
    assert abs(gd["weak_absorber_proxy_top"] - 0.01497315321905909) < 1e-15
    assert abs(gd["triangle_hilbert"]["max"] - 1.762747174039086) < 1e-12
    assert handoff["headline"]["D_need_largest_band"] == gd["largest_band"]["D"]


def test_port_scan_counts(results):
    ps = results["port_scan"]
    assert ps["counts"] == {"FAIL_GUARDED_WITNESS": 64479, "CLEARS_EMPIRICAL_BAND_PEAK": 147456,
                            "UNRESOLVED": 5793}
    assert ps["comparisons"] == 217728 and ps["rows"] == 8064 and ps["lead_rows"] == 6048
    t = ps["table_comparison"]
    assert t["table_rows"] == 9072 and t["status_mismatches"] == 0 and t["cells_covered"] == 144
    assert max(t["max_relative_differences"].values()) == 0
    assert t["min_comparisons_per_contact_lambda_slot"] >= 500
    assert ps["stress_rechecked_fail"] == 2016
    assert abs(ps["min_guarded_mirror_margin_unit_lambda"] - 1.997712991474998e-06) < 1e-18
    assert ps["witness_and_peak_vs_19E"]["peak_rel"] < 1e-13
    assert all(v for k, v in ps["all_line_bound_checks"].items() if k != "max_A_mine_over_A19E")


def test_lambda_clause_moot(results, handoff):
    ps = results["port_scan"]
    assert ps["all_rows_fail_every_lambda_at_samples"] is True
    assert ps["lead_rows_failing_every_lambda"] == 6048 and ps["lead_rows_with_band_hole"] == 6048
    bf = ps["brute_force_lambda_grid"]
    assert bf["all_rows_fail_on_grid"] and bf["rows"] == 8064 and bf["grid_log10"] == [-320.0, 300.0]
    assert bf["min_over_rows_of_min_over_grid_of_max_loop_minus_one"] > 1e-6
    assert handoff["headline"]["lead_rows_failing_by_sampled_hole"] == 5985
    assert handoff["headline"]["lead_rows_failing_by_phase_only"] == 63
    need = handoff["lambda_need_per_slot"]
    assert round(need["(R_A/l_P)/kappa_H"]["min_log10_Lambda_need_band_peak"], 2) == 110.69
    assert round(need["1/kappa_H"]["min_log10_Lambda_need_band_peak"], 2) == 78.48
    assert round(need["R_A"]["min_log10_Lambda_need_band_peak"], 2) == 91.94
    assert round(need["r_plus"]["min_log10_Lambda_need_band_peak"], 2) == 93.62
    assert need["1/kappa_H"]["min_log10_need_peak_minus_log10_s"] < 0
    assert all(need[s]["min_log10_need_peak_minus_log10_s"] > 10 for s in ("R_A", "r_plus", "(R_A/l_P)/kappa_H"))
    assert results["x19e_per_slot_check"]["max_abs_diff"] < 1e-9


def test_ray_window_logic():
    # Purely reactive and nearly reactive impedances never enter the disk; a real one does.
    assert port_scan_own.ray_window(0.0, 1.0, 1.001)[0] is None
    assert port_scan_own.ray_window(1e-6, 1.0, 1.001)[0] is None
    win, test = port_scan_own.ray_window(1.0, 0.0, 1.001)
    assert win is not None and test > 1


def test_brown_york(results, handoff):
    by = results["brown_york"]
    assert len(by) == 7
    for key, v in by.items():
        assert v["lorentzian_every_latitude"] and v["common_timelike_every_latitude"] and v["mixed_eigs_real"], key
        assert v["points"] == 101
        assert v["max_rel_diff_vs_20E_ratio"] < 1e-12, key
        assert abs(v["ratio_over_e2_mass_x1000_equator"] / v["ratio_over_e2_equator"] - 1) < 1e-12, key
        assert abs(v["proper_distance_over_e_minus_1"]) < 1e-30, key
        assert 0.2 < v["ratio_over_e2_range"][0] <= v["ratio_over_e2_range"][1] < 0.4, key
    lo, hi = handoff["headline"]["brown_york_ratio_range"]
    assert abs(lo - 2.7672377750321616e-81) < 1e-95 and abs(hi - 1.0551224320860385e-80) < 1e-94
    med = by["GW250114_082203/median"]["equator"]
    assert 0.3 < med["dragging_v"] < 0.32


def test_cubic(results):
    cu = results["cubic"]
    assert all(cu["racah_spot_checks"].values())
    assert cu["benchmark_B6"]["states"] == 2497 and cu["natural_caps"]["states"] == 3277
    assert cu["benchmark_abs_diff"] < 1e-15 and cu["natural_abs_diff"] < 1e-15
    assert cu["benchmark_B6"]["edge"] == "13/2" and cu["kinematics"]["pair_min"] == "13/2"
    assert cu["kinematics"]["shear_argmins"] == [[2, 1], [2, 2]]


def test_cost_floor_direct():
    for j in range(2, 60):
        for k in range(1, 60):
            assert cubic_own.scalar_cost(j, k) >= Fraction(7, 2)
            assert cubic_own.shear_cost(j, k) >= 3
    assert cubic_own.scalar_cost(2, 2) + cubic_own.shear_cost(2, 1) == Fraction(13, 2)


def test_literature_checks(results):
    b = results["literature"]["boltzmann"]
    assert b["rows"] == 120 and b["all_pass_screen"] and b["max_loop"] < 1
    assert b["min_ReZ_equiv_over_D_need"] > 40
    mpf = results["literature"]["maggio_pani_ferrari"]
    assert abs(mpf["largest_band_gain"] - 1.005318844075952) < 1e-15


def test_provenance_and_literal_outcome(results):
    pv = results["provenance"]
    pre = pv["prereg"]
    assert pre["prereg_parent_is_base"] and pre["results_parent_is_prereg"]
    assert all(pre["frozen_files_unchanged"].values())
    assert pre["results_commit_files_all_in_folder"] and pre["results_commit_file_count"] == 8
    assert pre["brief_sha256_matches_prereg"] and pre["mirror_clause_in_brief"] and pre["three_regimes_in_brief"]
    assert pre["scan_has_0.003"] and pre["scan_has_Lambda_1_and_1e66"] and pre["D_need_rows"] == 84
    assert pv["literal_outcome"]["outcome"] == "UNDERDETERMINED"
    assert pv["their_mirror"] == {"files_in_commit": 11, "files_in_mirror": 11, "same_names": True,
                                  "byte_identical": True}
    kinds = [(f["line"], f["kind"]) for f in pv["report_scan"]["findings"]]
    assert kinds == [(177, "code span closed by $"), (177, "unbalanced backtick")]
    assert pv["report_scan"]["control_bytes"] == []


def test_ancestry_live():
    a = provenance_20e.ancestry("HEAD")
    assert a["base_ancestor_of_prereg"] and a["base_ancestor_of_results"] and a["prereg_ancestor_of_results"]
    assert all(a["quarantine_not_ancestor_of_results"].values())
    assert a["base_ancestor_of_audit_head"] and all(a["quarantine_not_ancestor_of_audit_head"].values())
    assert a["results_not_ancestor_of_audit_head"]


def test_track20e_hygiene_record(results, handoff):
    hy = results["hygiene_20e"]
    assert hy["pytest_clean"]["counts"] == {"passed": 13}
    assert hy["lean"]["theorems"] == 4 and hy["lean"]["no_axioms_lines"] == 4 and not hy["lean"]["warning"]
    assert hy["reproduce"]["returncode"] == 0 and hy["reproduce"]["tracked_changes_after"] == []
    caught = {m["mutation"]: m["caught"] for m in hy["mutations"]}
    assert caught == {"D_need_value": True, "mirror_Lambda_bound": True, "handoff_outcome": True,
                      "handoff_D_need_band": True, "report_headline_outcome": False,
                      "report_D_need_value": False}
    assert hy["clean_after"]
    assert handoff["track20e_hygiene"]["mutations_missed"] == ["report_headline_outcome", "report_D_need_value"]


def test_pinned_input_mutation_is_rejected(monkeypatch):
    path = common.F20E + "prereg_20e.json"
    monkeypatch.setitem(common.PINS, (common.PRE_20E, path), "0" * 64)
    with pytest.raises(ValueError):
        common.blob(common.PRE_20E, path)


# Lean

def run_lean(source=None):
    env = dict(os.environ, ELAN_OFFLINE="1")
    if source is None:
        return subprocess.run([LEAN, "AuditX20E.lean"], cwd=HERE, env=env, capture_output=True, text=True)
    return subprocess.run([LEAN, "--stdin"], cwd=HERE, env=env, input=source, capture_output=True, text=True)


def test_lean_compiles_clean():
    src = (HERE / "AuditX20E.lean").read_text()
    out = run_lean()
    assert out.returncode == 0, out.stdout + out.stderr
    assert "warning" not in out.stdout.lower() and "error" not in out.stdout.lower()
    assert "sorry" not in src and "native_decide" not in src and "import" not in src
    names = re.findall(r"^theorem (\w+)", src, re.MULTILINE)
    assert len(names) == 18
    printed = re.findall(r"'AuditX20E\.(\w+)' (?:depends on axioms: \[([^\]]*)\]|does not depend on any axioms)",
                         out.stdout)
    assert sorted(n for n, _ in printed) == sorted(names)
    allowed = {"propext", "Classical.choice", "Quot.sound"}
    for _, axioms in printed:
        assert {a.strip() for a in axioms.split(",") if a.strip()} <= allowed


LEAN_MUTATIONS = [
    ("7 * k ≤ 2 * (k * k) + j * (j + 1) := by", "8 * k ≤ 2 * (k * k) + j * (j + 1) := by"),
    ("13 * (2 * 1) = 1 *", "14 * (2 * 1) = 1 *"),
    ("< 3 / 1000 := by", "< 2 / 1000 := by"),
    ("classify false false false false true true = .underdetermined", "classify false false false false true true = .mirror"),
    ("- 4 * (G * G) := by", "- 3 * (G * G) := by"),
    ("(hdisc : C * C * (a * a) < a * a + b * b)", "(hdisc : C * C * (a * a) ≤ a * a + b * b)"),
]


@pytest.mark.parametrize("old,new", LEAN_MUTATIONS)
def test_lean_mutation_breaks(old, new):
    src = (HERE / "AuditX20E.lean").read_text()
    assert src.count(old) == 1, old
    out = run_lean(src.replace(old, new))
    assert out.returncode != 0 and "error" in out.stdout


# Hygiene

def deliverables():
    return sorted(p for p in HERE.rglob("*") if p.is_file() and "__pycache__" not in p.parts and p.suffix != ".pyc")


def test_banned_token_absent():
    for p in deliverables():
        assert BANNED not in p.read_bytes().lower(), p.name
        assert BANNED not in p.name.lower().encode(), p.name


def test_strict_json():
    def reject(token):
        raise ValueError(token)

    def unique(pairs):
        keys = [k for k, _ in pairs]
        assert len(keys) == len(set(keys))
        return dict(pairs)
    for name in JSON_FILES:
        json.loads((HERE / name).read_text(), parse_constant=reject, object_pairs_hook=unique)


def test_no_control_bytes():
    for p in deliverables():
        if p.suffix in (".py", ".md", ".json", ".tsv", ".lean"):
            data = p.read_bytes()
            bad = [b for b in data if (b < 32 and b not in (9, 10)) or b == 127]
            assert not bad, p.name
            if p.suffix == ".md":
                assert 9 not in data, p.name


def test_decisions_tsv():
    lines = (HERE / "decisions.tsv").read_text().splitlines()
    assert len(lines) == len(set(lines))
    rows = [ln.split("\t") for ln in lines]
    assert all(len(r) == 4 for r in rows)
    ids = [r[0] for r in rows[1:]]
    assert len(ids) == len(set(ids)) and "D07" in ids


def test_report_structure(handoff):
    text = (HERE / "report.md").read_text()
    for label in ("CRITICAL", "MAJOR", "MINOR", "VERIFIED_PASS", "OPEN"):
        assert label in text
    for task in ("(a)", "(b)", "(c)", "(d)", "(e)", "(f)"):
        assert f"## {task}" in text, task
    headings = re.findall(r"^## (.+)$", text, re.MULTILINE)
    assert headings[-1].strip() == "Honest Open Limits"
    assert "Certified" in text and "Numerical" in text
    assert "\\Lambda" in text and "\\kappa" in text
    scan = provenance_20e.scan_report(text)
    assert scan["findings"] == [] and scan["control_bytes"] == [] and scan["double_dollar_blocks_balanced"]
    tally = handoff["severity_tally"]
    for label, n in tally.items():
        assert f"{label} {n}" in text, label


def test_report_headline_numbers_match(results, handoff):
    text = (HERE / "report.md").read_text()
    for literal in ("64,479", "147,456", "5,793", "217,728", "2.652368271342e-3", "9.991054975e-7",
                    "0.16047711694015", "2,497", "13/2", "110.69", "78.48", "91.94", "93.62",
                    "2.77\\times10^{-81}", "1.06\\times10^{-80}", "UNDERDETERMINED", "HOLD", "NOT-SELECTED",
                    "SCOPE-CHANGED", "CLEAN", "CONFIRMED", "5,985", "46.6"):
        assert literal in text, literal
    assert handoff["verdicts"]["e_outcome_class"] == "UNDERDETERMINED"


def test_only_this_folder_touched():
    status = common.git("status", "--porcelain", "--untracked-files=all", check=True).stdout.decode()
    top = common.git("rev-parse", "--show-toplevel").stdout.decode().strip()
    rel = str(HERE.relative_to(top)) + "/"
    for line in status.splitlines():
        assert line[3:].startswith(rel), line
    changed = common.git("diff", "--name-only", common.BASE, "HEAD").stdout.decode().split()
    assert all(p.startswith(rel) for p in changed), changed
