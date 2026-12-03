"""Audit X19E tests. Run from this folder:

    OMP_NUM_THREADS=2 OPENBLAS_NUM_THREADS=2 MKL_NUM_THREADS=2 TORCH_NUM_THREADS=4 \
    ELAN_OFFLINE=1 PYTHONDONTWRITEBYTECODE=1 python3 -m pytest -p no:cacheprovider -W error -v

Live recomputations (own code) are kept to seconds: Wigner symbols against sympy, the
B=6 calibration, the B_ext=26 edge, one MST gain, one retained bath row, the exact
piecewise-linear peak against a Fraction reference. Every other number is checked from
the stage outputs written by reproduce.py, including mutation and handoff-consistency
checks, the Lean file with live mutations, figure fonts, and folder hygiene.
"""

import copy
import csv
import gzip
import hashlib
import io
import json
import math
import os
import re
import subprocess
from fractions import Fraction
from pathlib import Path

import pytest

ROOT = Path(__file__).resolve().parent
REPO = ROOT.parent.parent
LEAN = "/Users/ricfulop/.elan/toolchains/leanprover--lean4---v4.36.0/bin/lean"
PDFFONTS = "/opt/homebrew/bin/pdffonts"
TOKEN = bytes((111, 114, 120))
ALLOWED_AXIOMS = {"propext", "Classical.choice", "Quot.sound"}
FOLLOWUP = "84b24aca74345bd61456e142de537f4b0aa74459"
RESULTS = "42eb74a65db0345f8bb5551a34200c0c7987fd15"
REL19E = "exploratory/wave19_track19e_kerr_port_lehmann_response"


@pytest.fixture(scope="session", autouse=True)
def remove_bytecode_after_session():
    yield
    for path in ROOT.rglob("*.pyc"):
        path.unlink()
    for path in sorted(ROOT.rglob("__pycache__"), reverse=True):
        if not any(path.iterdir()):
            path.rmdir()


def reject_constant(term):
    raise ValueError(f"non-RFC number {term}")


def load(name):
    with (ROOT / name).open() as handle:
        return json.loads(handle.read(), parse_constant=reject_constant)


# ---------------------------------------------------------------- environment

def test_environment_caps():
    caps = {"OMP_NUM_THREADS": "2", "OPENBLAS_NUM_THREADS": "2", "MKL_NUM_THREADS": "2",
            "TORCH_NUM_THREADS": "4", "ELAN_OFFLINE": "1", "PYTHONDONTWRITEBYTECODE": "1"}
    assert {k: os.environ.get(k) for k in caps} == caps


def test_inputs_are_pinned_to_19e_commits():
    pins = {
        "prereg_19e_2baf373.json": "4e64df40c5680e8e5849ea3293fe2b76bcc931da05a6dddc473732b5460b9142",
        "posterior_summary_2baf373.json": "5c8b215802d3958878dc03a38389f52b233623f638114e9b4bc4ee28790ac4db",
    }
    for name, digest in pins.items():
        assert hashlib.sha256((ROOT / "inputs" / name).read_bytes()).hexdigest() == digest
    source = {"kerr_and_gain_42eb74a.json": "kerr_and_gain.json",
              "edge_and_uv_42eb74a.json": "edge_and_uv.json",
              "calibration_42eb74a.json": "calibration.json",
              "independent_response_42eb74a.json": "independent_response.json",
              "wave20_handoff_42eb74a.json": "wave20_handoff.json"}
    if (REPO / ".git").exists():
        for mine, theirs in source.items():
            raw = subprocess.check_output(["git", "-C", str(REPO), "show", f"{RESULTS}:{REL19E}/{theirs}"])
            assert (ROOT / "inputs" / mine).read_bytes() == raw, mine


# ---------------------------------------------------------------- probe 1

def test_preregistration_clean():
    hyg = load("hygiene_19e.json")
    assert hyg["ancestry"] == {"freeze_parent_is_main": True, "results_parent_is_freeze": True,
                               "followup_parent_is_results": True, "quarantined_ancestors": []}
    assert hyg["frozen_files_modified_after_freeze"] == []
    assert [p.rsplit("/", 1)[1] for p in hyg["freeze_files"]] == [
        "Freeze.lean", "posterior.py", "posterior_summary.json", "prereg_19e.json"]
    pre = load("inputs/prereg_19e_2baf373.json")
    for key in ("reopen", "retire_supported", "open"):
        assert pre["decision"][key]
    assert "insufficient to retire the full line" in pre["decision"]["retire_supported"]
    assert pre["port"]["gain_fractions_of_m_omega_h"] == [0.25, 0.5, 0.625, 0.75, 0.875]


# ---------------------------------------------------------------- probe 2

def test_own_wigner_symbols_against_sympy():
    from sympy.physics.wigner import wigner_3j, wigner_6j
    from wigner_own import signed_value, sixj_sq, threej000_sq
    cases = [(2, 2, 2, 2, 2, 2), (4, 4, 4, 4, 4, 4), (4, 4, 4, 33, 29, 29), (4, 6, 4, 31, 33, 29),
             (2, 4, 6, 7, 5, 3), (6, 6, 4, 9, 9, 11)]
    for args in cases:
        sign, square = sixj_sq(*args)
        ref = wigner_6j(*[Fraction(a, 2) for a in args])
        assert sign * math.sqrt(float(square)) == pytest.approx(float(ref), abs=1e-14)
        assert signed_value((sign, square)) == pytest.approx(float(ref), abs=1e-14)
    for j in ((2, 2, 2), (2, 3, 3), (4, 2, 6), (5, 3, 4)):
        sign, square = threej000_sq(*j)
        assert sign * math.sqrt(float(square)) == pytest.approx(float(wigner_3j(*j, 0, 0, 0)), abs=1e-15)


def test_calibration_live_and_m1_caps():
    from benchmark_own import pair_table, sigma_norms
    rows = pair_table()
    norms = sigma_norms(rows)
    assert len(rows) + 1 == 2497
    assert norms[6] == pytest.approx(0.1604771169401506, abs=1e-13)
    cal = load("calibration_audit.json")
    assert cal["natural_caps_j31_kBext"]["norms"]["6"] == pytest.approx(0.17872644791821882, abs=1e-13)
    assert cal["natural_caps_j31_kBext"]["dimension"] == 3277
    assert cal["max_abs_difference_vs_19e"] < 1e-13


def test_time_normalization_and_kms_beta():
    from geometry_own import kerr_scales, slot_parameters
    sc = kerr_scales(0.6787392437573332, 62.866545159035525)
    beta, edge, _ = slot_parameters(sc, sc["maps"]["1/kappa_H"], 2, 0.5)
    assert beta == pytest.approx(2 * math.pi, rel=1e-15)
    beta_r, edge_r, _ = slot_parameters(sc, sc["maps"]["r_plus"], 2, 0.5)
    assert beta_r == pytest.approx(17.111552096713197, rel=1e-14)
    assert edge_r == pytest.approx(0.6787392437573332, rel=1e-14)


def test_peak_matches_exact_fraction_reference():
    from retained_own import Retained, band_peak_real
    bath = Retained(16, 8, 2)
    delta, w, _, _ = bath.measure(0.0, 17.111552096713197)
    cent = [Fraction(float(d)) for d in delta] + [Fraction(float(-d)) for d in delta]
    mass = [Fraction(float(a)) / Fraction(float(d)) for a, d in zip(w, delta)] * 2
    h, edge = Fraction(1, 5), Fraction(0.6787392437573332)
    cands = {-edge, Fraction(0)} | {x for c in cent for x in (c - h, c, c + h) if -edge < x < 0}
    exact = max(sum((m * (h - abs(x - c)) for c, m in zip(cent, mass) if abs(x - c) < h), Fraction(0))
                for x in cands)
    fast = band_peak_real(0.6787392437573332, delta, w, 0.2)
    assert fast == pytest.approx(math.pi * float(exact / h ** 2), rel=1e-14)
    assert fast == pytest.approx(1.8379494824845433e-22, rel=1e-14)   # 19E row value


def test_response_rows_recomputed():
    s = load("response_audit.json")
    assert s["row_count"] == 8064 and s["lead_rows"] == 6048 and s["stress_rows"] == 2016
    assert s["all_fail"] and s["status_agrees_with_19e"]
    assert s["lead_fail_exact_bound"] == 6048 and s["stress_fail_witness"] == 2016
    assert s["max_all_line_upper_lead"] == pytest.approx(4.729281709554569e-73, rel=1e-12)
    diffs = s["max_relative_difference_vs_19e"]
    for key in ("beta_cost", "band_minus_nu_min", "g", "dimension", "all_line_absorption_upper",
                "dissipative_peak_per_g2", "witness_loop_gain"):
        for regime in ("lead_g2", "stress_exact"):
            assert diffs[f"{key}|{regime}"] < 1e-9, (key, regime)
    assert diffs["reactive_abs_peak_per_g2_sampled|lead_g2"] < 1e-9
    assert diffs["witness_ReZ|stress_exact"] < 1e-8 and diffs["witness_ImZ|stress_exact"] < 1e-8
    assert s["imag_rows_recomputed"] >= 7000


def test_live_response_row_and_all_line_bound():
    from geometry_own import kerr_scales, slot_parameters
    from retained_own import Retained, all_line_upper
    sc = kerr_scales(0.6787392437573332, 62.866545159035525)
    beta, _, _ = slot_parameters(sc, sc["maps"]["r_plus"], 2, 0.5)
    bath = Retained(32, 12, 2)
    assert bath.dim == 515
    up = all_line_upper(beta, 0.1, bath.force_frob2, sc["g_over_cg"])
    assert up == pytest.approx(5.600466474358033e-74, rel=1e-12)   # 19E primary row 0


# ---------------------------------------------------------------- probe 3

def test_kerr_gains_independent_and_converged():
    res = load("audit_results.json")["kerr"]
    assert res["max_best_gain_difference_vs_19e"] < 5e-10
    assert res["max_sample_gain_difference_vs_19e"] < 5e-10
    assert res["max_convergence_delta"] <= 1e-15
    for rec in res["witnesses"].values():
        assert rec["abs_difference"] < rec["guard_19e"]
        assert rec["own_best_fraction"] == 0.875
        assert rec["own_band_peak_gain"] >= rec["own_best_gain"]
    gains = load("kerr_gains_own.json")
    for spin in gains["spins"].values():
        for mode in spin["modes"].values():
            assert mode["near_bottom"]["Z_hor"] > 0 and mode["near_corotation"]["Z_hor"] > 0
            for s in mode["samples"]:
                assert s["flux_mismatch"] < 1e-25


def test_one_live_mst_gain():
    import mpmath as mp
    from kerr_mst import MST, set_precision
    set_precision(30)
    a = mp.mpf(0.6663975724242576)
    omega = mp.mpf("0.875") * a / (2 * (1 + mp.sqrt(1 - a * a)))
    res = MST(a, omega, 2, 1, nmax=40).amplification()
    gain = float(mp.sqrt(1 + res["Z_hor"]))
    assert gain == pytest.approx(1.000001998212, abs=2e-12)
    assert abs(res["Z_inf"] - res["Z_hor"]) < mp.mpf("1e-25")


def test_gain_margin_and_damping_bound():
    s = load("response_audit.json")
    res = load("audit_results.json")
    margin = s["min_guarded_margin_above_unity"]
    assert 1.99e-6 < margin < 2.01e-6
    assert margin > 1e-8 + 3000 * s["max_guard"]
    d_need = res["kerr"]["weakest_D_need_witness"]
    assert 9.98e-7 < d_need < 1.0e-6
    assert s["max_all_line_upper_lead"] * 1e66 < d_need
    slots = s["per_slot"]
    planck = slots["lead_g2|(R_A/l_P)/kappa_H"]["max_all_line_upper"]
    assert planck < 1e-110 and all(v["fail_count"] == v["rows"] for v in slots.values())


# ---------------------------------------------------------------- probe 4

def test_edges_and_uv_reproduced():
    e = load("edge_audit.json")
    assert [r["B_ext"] for r in e["edges"]] == [26, 40, 60, 80, 104, 112]
    assert e["max_edge_difference_vs_19e"] < 1e-11
    assert all(a["edge"] > b["edge"] for a, b in zip(e["edges"], e["edges"][1:]))
    assert e["max_dark_shift"] < 2e-6 and all(d["shift"] <= 0 for d in e["dark_inclusive"])
    assert abs(e["direct_B14"]["edge_direct"] - e["direct_B14"]["edge_schur"]) < 1e-10
    for row in e["vacuum_uv"]:
        assert row["chi0"] == pytest.approx(row["chi0_19e"], rel=1e-10)
        assert row["subtracted"] == pytest.approx(row["subtracted_19e"], rel=1e-10)
    ratios = [s["shift_over_g2K"] for s in e["m1_star"]]
    assert all(a > b for a, b in zip(ratios, ratios[1:])) and ratios[-1] > 0.13
    growth = e["vacuum_uv_rank_growth"]
    assert abs(growth[-1]["chi0"]) > abs(growth[0]["chi0"])
    assert growth[-1]["subtracted"] / growth[-2]["subtracted"] < 1.02


def test_live_edge_26():
    from edge_own import Lift
    edge, residue = Lift(26).edge()
    assert edge == pytest.approx(6.3768103818286, abs=1e-11)
    assert residue == pytest.approx(0.0005171534411095481, rel=1e-6)


# ---------------------------------------------------------------- probe 6

def test_posterior_and_spin_gate():
    p = load("posterior_audit.json")
    assert p["download"]["md5_matches_zenodo_listing"]
    assert all(p["frozen_19e_byte_ranges_match"].values())
    assert all(p["primary_matches_19e_bitwise"].values())
    assert p["interleaved_samples_sha256_matches_19e"]
    gate = p["x19f_spin_gate"]["primary"]
    assert gate["median_in_gate"] and gate["interval_in_gate"]
    assert gate["posterior_fraction_in_gate"] == 1.0
    assert 0.64 < gate["sample_min"] and gate["sample_max"] < 0.74
    for table, rec in p["approximant_tables"].items():
        if "final_spin" in rec:
            assert 0.64 <= rec["final_spin"][1] <= 0.74, table


# ---------------------------------------------------------------- probe 7

def test_19e_hygiene_record():
    h = load("hygiene_19e.json")
    assert h["pytest_19e"]["42eb74a"] == {"exit": 0, "summary": "20 passed"}
    assert h["pytest_19e"]["84b24ac"] == {"exit": 0, "summary": "21 passed"}
    assert h["control_bytes"]["42eb74a"]["files_with_control_bytes"]["report.md"]["count"] == 2
    assert h["control_bytes"]["84b24ac"]["files_with_control_bytes"] == {}
    assert h["backtest_new_control_test_on_42eb74a_report"]["exit"] != 0
    assert [p.rsplit("/", 1)[1] for p in h["followup_changed_paths"]] == ["report.md", "test_track19e.py"]
    assert h["followup_report_diff_backspaces"] == {"removed": 2, "added": 0, "lines_changed": 1}
    muts = h["mutations_on_84b24ac"]
    assert sum(v["caught"] for k, v in muts.items() if "control" not in k and "csv" not in k) == 4
    assert not any(v["caught"] for k, v in muts.items() if "control" in k)
    assert h["freeze_lean"] == {"exit": 0, "axiom_free_theorems": 7, "warnings": 0}
    assert h["mirror_19e"]["byte_identical"] and h["mirror_19e"]["files"] == 25
    assert h["banned_token"] == {"file_hits": 0, "commit_message_hits": 0}
    rerun = h["reproduce19e_check"]
    assert rerun["exit"] == 0 and rerun["finished_rows"] == 8064
    assert rerun["outputs_byte_identical"] and rerun["git_status_after_rerun"] == []


def test_live_git_objects_show_the_defect_and_fix():
    if not (REPO / ".git").exists():
        pytest.fail("audit must run inside the repository checkout")
    old = subprocess.check_output(["git", "-C", str(REPO), "show", f"{RESULTS}:{REL19E}/report.md"])
    new = subprocess.check_output(["git", "-C", str(REPO), "show", f"{FOLLOWUP}:{REL19E}/report.md"])
    assert old.count(b"\x08") == 2 and new.count(b"\x08") == 0
    assert old.replace(b"\x08", b"\\b") == new


# ---------------------------------------------------------------- handoff and results

def expected_handoff():
    resp = load("response_audit.json")
    res = load("audit_results.json")
    edge = load("edge_audit.json")
    post = load("posterior_audit.json")
    slots = {}
    for key, rec in resp["per_slot"].items():
        regime, slot = key.split("|")
        if regime == "lead_g2":
            slots[slot] = math.log10(res["kerr"]["weakest_D_need_witness"] / rec["max_all_line_upper"])
    return {
        "orders_short_by_slot_all_line_bound": slots,
        "max_all_line_absorption_upper": resp["max_all_line_upper_lead"],
        "min_guarded_margin_above_unity": resp["min_guarded_margin_above_unity"],
        "edge_B_ext_112": edge["edges"][-1]["edge"],
        "gw250114_spin_quantiles": post["primary_quantiles"]["final_spin"],
        "x19f_spin_gate_passes": post["x19f_spin_gate"]["primary"]["interval_in_gate"],
        "verdict": "OPEN", "recommendation": "HOLD", "derived_echo_injection_eligible": False,
        "on_source_search": False,
    }


def matches(observed, expected):
    return all(json.dumps(observed[k], sort_keys=True) == json.dumps(v, sort_keys=True)
               for k, v in expected.items())


def test_handoff_consistent_and_mutations_caught():
    observed = load("wave20_audit_handoff.json")
    expected = expected_handoff()
    assert matches(observed, expected)
    mutations = [("max_all_line_absorption_upper", lambda v: v * 10),
                 ("min_guarded_margin_above_unity", lambda v: v - 1e-7),
                 ("edge_B_ext_112", lambda v: v + 1e-9),
                 ("verdict", lambda v: "RETIRE"),
                 ("x19f_spin_gate_passes", lambda v: not v)]
    for key, fn in mutations:
        mutated = copy.deepcopy(observed)
        mutated[key] = fn(mutated[key])
        assert not matches(mutated, expected), key
    slot = copy.deepcopy(observed)
    slot["orders_short_by_slot_all_line_bound"]["r_plus"] -= 1
    assert not matches(slot, expected)


def test_results_consistent_with_stage_outputs():
    res = load("audit_results.json")
    resp = load("response_audit.json")
    for key, value in res["response"].items():
        assert value == resp[key], key
    assert res["verdicts"] == {"a_preregistration": "CLEAN", "b_calibration_response": "CONFIRMED",
                               "c_gain_screen": "CONFIRMED_8064_OF_8064_ROBUST", "d_decision": "OPEN",
                               "e_wave20_matching": "PARTLY_DECISIVE", "f_recommendation": "HOLD"}
    rows = list(csv.DictReader(io.StringIO(gzip.decompress(
        (ROOT / "response_rows_own.csv.gz").read_bytes()).decode())))
    assert len(rows) == 8064 and all(r["status"] == r["status_19e"] for r in rows)
    assert max(float(r["all_line_upper"]) for r in rows if r["regime"] == "lead_g2") == \
        resp["max_all_line_upper_lead"]


# ---------------------------------------------------------------- Lean

def lean_run(source):
    return subprocess.run([LEAN, "--stdin"], input=source, capture_output=True, text=True,
                          env={**os.environ, "ELAN_OFFLINE": "1"})


def test_lean_audit_file_and_live_mutations():
    with (ROOT / "AuditX19E.lean").open() as handle:
        text = handle.read()
    code = re.sub(r"/-.*?-/", "", text, flags=re.S)
    code = re.sub(r"--.*", "", code)
    assert "sorry" not in code and "native_decide" not in code
    assert [x for x in text.splitlines() if x.startswith("import ")] == ["import Init"]
    assert "4.36.0" in subprocess.check_output([LEAN, "--version"], text=True)
    out = subprocess.run([LEAN, str(ROOT / "AuditX19E.lean")], capture_output=True, text=True,
                         env={**os.environ, "ELAN_OFFLINE": "1"})
    assert out.returncode == 0 and "warning" not in out.stdout.lower() and "error" not in out.stdout.lower()
    lines = [x for x in out.stdout.splitlines() if x.strip()]
    assert len(lines) == 10
    for line in lines:
        if "does not depend on any axioms" in line:
            continue
        axioms = set(re.search(r"\[(.*)\]", line).group(1).replace(" ", "").split(","))
        assert axioms <= ALLOWED_AXIOMS, line
    mutations = [
        ("(1000001998 : Rat) / 10 ^ 9 - 5 / 10 ^ 10", "(1000000009 : Rat) / 10 ^ 9 - 5 / 10 ^ 10"),
        ("10 ^ 66 < 998", "10 ^ 67 < 998"),
        ("(64 : Rat) / 100 ≤ 64666657", "(65 : Rat) / 100 ≤ 64666657"),
        ("theorem x19e_literal_open : verdict evidence19E = .stayOpen",
         "theorem x19e_literal_open : verdict evidence19E = .retire"),
        ("(998 : Rat) / 10 ^ 9 * ((1000001998", "(999 : Rat) / 10 ^ 9 * ((1000001998"),
    ]
    for old, new in mutations:
        assert text.count(old) == 1, old
        result = lean_run(text.replace(old, new))
        assert result.returncode != 0 and "error" in result.stdout, old


# ---------------------------------------------------------------- figure and hygiene

def test_figure_arial_300dpi():
    from PIL import Image
    out = subprocess.check_output([PDFFONTS, str(ROOT / "orders_short.pdf")], text=True)
    fonts = {line.split()[0].split("+")[-1] for line in out.splitlines()[2:] if line.strip()}
    assert fonts and fonts <= {"ArialMT", "Arial-BoldMT"}
    with Image.open(ROOT / "orders_short.png") as picture:
        assert picture.info["dpi"] == pytest.approx((300, 300), abs=0.01)
        picture.verify()
    with (ROOT / "figure_orders.py").open() as handle:
        assert "$" not in handle.read()


def text_files():
    for path in sorted(ROOT.rglob("*")):
        if path.is_file() and path.suffix not in (".png", ".pdf", ".pyc") and "logs" not in path.parts:
            yield path


def test_strict_json_token_and_control_bytes():
    for path in ROOT.rglob("*"):
        if not path.is_file() or path.suffix == ".pyc":
            continue
        raw = path.read_bytes()
        if path.suffix == ".gz":
            raw = gzip.decompress(raw)
        assert TOKEN not in raw.lower(), path
        assert TOKEN not in str(path.relative_to(ROOT)).lower().encode(), path
        if path.suffix == ".json":
            json.loads(raw, parse_constant=reject_constant)
    for path in text_files():
        raw = path.read_bytes()
        if path.suffix == ".gz":
            raw = gzip.decompress(raw)
        bad = re.search(rb"[\x00-\x08\x0b\x0c\x0e-\x1f\x7f]", raw)
        assert bad is None, (path.name, bad and bad.start())


def test_decisions_and_report_structure():
    with (ROOT / "decisions.tsv").open() as handle:
        rows = list(csv.reader(handle, delimiter="\t"))
    assert len(rows) > 5 and len({tuple(r) for r in rows}) == len(rows)
    assert len({r[0] for r in rows}) == len(rows)
    with (ROOT / "report.md").open() as handle:
        report = handle.read()
    headings = [x for x in report.splitlines() if x.startswith("## ")]
    assert headings[-1] == "## Honest Open Limits"
    for label in ("CRITICAL", "MAJOR", "MINOR", "VERIFIED_PASS", "OPEN"):
        assert label in report
    for verdict in ("(a)", "(b)", "(c)", "(d)", "(e)", "(f)"):
        assert verdict in report
    assert "Certified" in report and "Numerical" in report
