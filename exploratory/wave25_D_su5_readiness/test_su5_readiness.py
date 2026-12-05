"""Tests for the Wave 25 D-sub SU(5) readiness projection.

Run from this folder with:
    OMP_NUM_THREADS=2 OPENBLAS_NUM_THREADS=2 MKL_NUM_THREADS=2 PYTHONDONTWRITEBYTECODE=1 \
    python3 -m pytest -p no:cacheprovider -W error -v
"""
import glob
import hashlib
import json
import math
import os
import shutil

import pytest

import reproduce as rp
import verdict as vd

HERE = os.path.dirname(os.path.abspath(__file__))
BANNED = chr(111) + chr(114) + chr(120)


def _strict(name):
    raise ValueError("non-standard JSON constant: " + name)


def _load(path):
    with open(path, "r", encoding="utf-8") as handle:
        return json.load(handle, parse_constant=_strict)


def _sha(path):
    with open(path, "rb") as handle:
        return hashlib.sha256(handle.read()).hexdigest()


@pytest.fixture(scope="session", autouse=True)
def _teardown_pycache():
    yield
    for root, dirs, files in os.walk(HERE):
        for name in files:
            if name.endswith(".pyc"):
                os.remove(os.path.join(root, name))
        for name in dirs:
            if name == "__pycache__":
                shutil.rmtree(os.path.join(root, name), ignore_errors=True)


@pytest.fixture(scope="module")
def gate():
    return _load(os.path.join(HERE, "design_gate.json"))


@pytest.fixture(scope="module")
def results():
    return _load(os.path.join(HERE, "results.json"))


@pytest.fixture(scope="module")
def handoff():
    return _load(os.path.join(HERE, "wave25_handoff.json"))


@pytest.fixture(scope="module")
def root(gate):
    return gate["input_root"]


# ---- hygiene -------------------------------------------------------------

def test_inputs_match_frozen_hashes(gate, root):
    for item in gate["inputs"]:
        assert _sha(os.path.join(root, item["file"])) == item["sha256"], item["file"]


def test_gate_unchanged_since_freeze(handoff):
    assert _sha(os.path.join(HERE, "design_gate.json")) == handoff["design_gate_sha256"]


def test_no_banned_token_anywhere():
    hits = []
    for path in glob.glob(os.path.join(HERE, "**", "*"), recursive=True):
        if not os.path.isfile(path) or path.endswith(".pyc"):
            continue
        with open(path, "rb") as handle:
            text = handle.read().decode("utf-8", errors="ignore").lower()
        if BANNED in text:
            hits.append(path)
    assert hits == []


def test_no_figures_in_lane():
    figures = [p for p in glob.glob(os.path.join(HERE, "**", "*"), recursive=True)
               if p.lower().endswith((".png", ".pdf", ".svg"))]
    assert figures == []


def test_results_is_strict_rfc8259(results):
    with open(os.path.join(HERE, "results.json"), "r", encoding="utf-8") as handle:
        text = handle.read()
    json.loads(text, parse_constant=_strict)
    assert "NaN" not in text and "Infinity" not in text


# ---- independent recomputation of the headline inputs -----------------------

def test_per_sweep_costs_reproduce_from_raw_24I(results, root):
    dg = _load(os.path.join(root, "design_gate.json"))
    cal = _load(os.path.join(root, "calibration.json"))
    su4 = _load(os.path.join(root, "su4.json"))["chains"]
    expect = {
        "su2": cal["su2"]["cpu_seconds"] / dg["chains"]["su2"]["target"],
        "su3": cal["su3"]["cpu_seconds"] / dg["chains"]["su3"]["target"],
        "su4_spread": su4["su4_spread"]["cpu_seconds"] / dg["chains"]["su4_spread"]["target"],
        "su4_commuting": su4["su4_commuting"]["cpu_seconds"] / dg["chains"]["su4_commuting"]["target"],
    }
    for key, value in expect.items():
        assert results["per_sweep_cost_s"][key] == pytest.approx(value, rel=1e-12)


def test_block_rule_reproduces_stored_24I_block_sizes(root):
    cal = _load(os.path.join(root, "calibration.json"))
    su4 = _load(os.path.join(root, "su4.json"))["chains"]
    assert rp.block_size(max(cal["su3"]["tau"].values())) == cal["su3"]["block_size"] == 653
    assert rp.block_size(max(su4["su4_spread"]["tau"].values())) == su4["su4_spread"]["block_size"] == 117
    assert rp.block_size(max(su4["su4_commuting"]["tau"].values())) == su4["su4_commuting"]["block_size"] == 109


def test_su4_snr_reproduces_stored_value(root):
    # 24I defines SNR = |complex phase mean| / SE, with SE over both components.
    su4 = _load(os.path.join(root, "su4.json"))["chains"]["su4_spread"]
    nominal = su4["nominal"]
    modulus = math.hypot(nominal["phase"][0], nominal["phase"][1])
    assert modulus / nominal["phase_se"] == pytest.approx(nominal["phase_snr"], rel=1e-9)


def test_pilot_chunk_arithmetic(results):
    for row in results["pilot_rows_7_15"]:
        expect_sweeps = int(math.floor(1200.0 / row["c5_s_per_sweep"]))
        assert row["sweeps_per_chunk"] == expect_sweeps
        assert row["n_post_burn"] == expect_sweeps - 600


def test_phi5_law_bounds(results):
    phi = results["phi"]
    assert 0.0 < phi["phi5_min_spread"] <= phi["phi5_max_spread"] < 1.0
    assert 0.38 < phi["phi5_min_spread"] < 0.40
    assert 0.41 < phi["phi5_max_spread"] < 0.43


def test_exponents_sit_between_measured_bounds(results):
    q = results["exponents"]
    assert 1.4 < q["q_23"] < 1.6
    assert 2.4 < q["q_34_spread"] < 2.5
    assert 2.1 < q["q_34_commuting"] < 2.2


# ---- headline verdicts ----------------------------------------------------

def test_headline_verdicts(results):
    assert results["pilot_overall"] == "CONDITIONAL"
    assert results["production_overall"] == "PROD-ADEQUATE"
    rows = {(r["cost_law"], r["tau_scenario"]): r for r in results["pilot_rows_7_15"]}
    assert rows[("D_law_q34_spread_central", "measured_su4_spread")]["verdict"] == "QUALIFIES"
    assert rows[("D_law_dense_cubic", "measured_su4_spread")]["verdict"] == "QUALIFIES"
    assert rows[("D_law_q34_spread_central", "measured_su3")]["verdict"] == "BLOCKED-MIXING"


def test_boundaries_match_closed_forms(results):
    central = results["boundaries"]["D_law_q34_spread_central"]
    dense = results["boundaries"]["D_law_dense_cubic"]
    assert central["tau_star_qualify"] == pytest.approx(11.8)
    assert dense["tau_star_qualify"] == pytest.approx(8.25)
    phi5 = results["phi"]["phi5_min_spread"]
    sd = results["sd"]["sd_conservative"]
    assert central["tau_star_snr5"] == pytest.approx(
        central["n_post_burn_7_15"] * phi5 ** 2 / (50.0 * sd ** 2), rel=1e-12)


def test_alternative_design_dominates_14_30_setting(results):
    alt = results["alternatives"]
    single = alt["pilot_single_setting_40min"]["D_law_q34_spread_central"]
    setting = alt["pilot_14_30_setting"]["D_law_q34_spread_central"]
    assert single["tau_star_qualify"] > results["boundaries"]["D_law_q34_spread_central"]["tau_star_qualify"]
    assert setting["tau_star_qualify"] < results["tau"]["ladder"]["N4_su4_spread"]


# ---- mutation tests: each key input flips a verdict ---------------------------

def test_mutation_shorter_chunk_blocks_qualification(results):
    n_mut = int(math.floor(120.0 / results["c5_s_per_sweep"]["D_law_q34_spread_central"])) - 600
    assert not rp.qualifies(n_mut, results["tau"]["scenarios"]["measured_su4_spread"])


def test_mutation_slow_mixing_flips_verdict(results):
    n = results["boundaries"]["D_law_q34_spread_central"]["n_post_burn_7_15"]
    tau_slow = results["tau"]["scenarios"]["measured_su3"]
    assert rp.pilot_verdict(n, tau_slow, 6.0) == "BLOCKED-MIXING"
    assert rp.pilot_verdict(n, results["tau"]["scenarios"]["measured_su4_spread"], 6.0) == "QUALIFIES"


def test_mutation_noise_doubling_flips_snr_band(results):
    n = results["boundaries"]["D_law_q34_spread_central"]["n_post_burn_7_15"]
    tau = results["tau"]["scenarios"]["measured_su4_spread"]
    phi = results["phi"]["phi5_min_spread"]
    sd = results["sd"]["sd_conservative"]
    base = rp.snr(phi, n, tau, sd)
    assert rp.pilot_verdict(n, tau, base) == "QUALIFIES"
    assert rp.pilot_verdict(n, tau, rp.snr(phi, n, tau, 2.0 * sd)) == "MARGINAL"


# ---- handoff tamper tests -------------------------------------------------------

HANDOFF_FIELDS = (
    "pilot_overall", "production_overall", "phi5_min_spread", "phi5_max_spread",
    "c5_central_s_per_sweep", "c5_dense_s_per_sweep", "tau_star_qualify_central",
    "tau_star_qualify_dense", "tau_star_snr5_central", "n_post_burn_pilot_central",
    "q_34_spread", "per_sweep_cost_su4_spread",
)


def _expected_from_results(results):
    return {
        "pilot_overall": results["pilot_overall"],
        "production_overall": results["production_overall"],
        "phi5_min_spread": results["phi"]["phi5_min_spread"],
        "phi5_max_spread": results["phi"]["phi5_max_spread"],
        "c5_central_s_per_sweep": results["c5_s_per_sweep"]["D_law_q34_spread_central"],
        "c5_dense_s_per_sweep": results["c5_s_per_sweep"]["D_law_dense_cubic"],
        "tau_star_qualify_central": results["boundaries"]["D_law_q34_spread_central"]["tau_star_qualify"],
        "tau_star_qualify_dense": results["boundaries"]["D_law_dense_cubic"]["tau_star_qualify"],
        "tau_star_snr5_central": results["boundaries"]["D_law_q34_spread_central"]["tau_star_snr5"],
        "n_post_burn_pilot_central": results["boundaries"]["D_law_q34_spread_central"]["n_post_burn_7_15"],
        "q_34_spread": results["exponents"]["q_34_spread"],
        "per_sweep_cost_su4_spread": results["per_sweep_cost_s"]["su4_spread"],
    }


def _matches(handoff, expected):
    for key in HANDOFF_FIELDS:
        a, b = handoff["headline"].get(key), expected[key]
        if isinstance(b, str):
            if a != b:
                return False
        elif a is None or not math.isclose(a, b, rel_tol=1e-12, abs_tol=0.0):
            return False
    return True


def test_handoff_headline_matches_results(handoff, results):
    assert _matches(handoff, _expected_from_results(results))


@pytest.mark.parametrize("field", HANDOFF_FIELDS)
def test_handoff_tamper_is_detected(handoff, results, field):
    tampered = json.loads(json.dumps(handoff))
    value = tampered["headline"][field]
    if isinstance(value, str):
        tampered["headline"][field] = value + "-TAMPERED"
    else:
        tampered["headline"][field] = value * 1.0001
    assert not _matches(tampered, _expected_from_results(results))


# ---- overall grades: flips, refusals and the frozen headline -----------------

LAWS = ("D_law_q34_spread_central", "D_law_dense_cubic")
SCENARIOS = ("measured_su4_spread", "stress_20", "measured_su3")


def _pilot_rows(overrides=None):
    """Six pilot rows, all QUALIFIES, with the (cost_law, scenario) cells in overrides replaced."""
    rows = [{"cost_law": law, "tau_scenario": s, "verdict": "QUALIFIES"} for law in LAWS for s in SCENARIOS]
    for row in rows:
        key = (row["cost_law"], row["tau_scenario"])
        if overrides and key in overrides:
            row["verdict"] = overrides[key]
    return rows


def _prod_rows(bad=None):
    return [{"tau_scenario": s, "verdict": "MARGINAL" if s == bad else "QUALIFIES"} for s in SCENARIOS]


@pytest.mark.parametrize("cell", [(law, s) for law in LAWS for s in SCENARIOS])
def test_pilot_grade_flips_on_any_one_cell(cell):
    assert vd.pilot_grade(_pilot_rows(), *LAWS) == "READY"
    expected = "NOT-READY" if cell[1] == "measured_su4_spread" else "CONDITIONAL"
    for bad in ("MARGINAL", "BLOCKED-MIXING"):
        assert vd.pilot_grade(_pilot_rows({cell: bad}), *LAWS) == expected, (cell, bad)


def test_frozen_pilot_grade_flips_to_ready_when_stress_and_mixing_qualify(results):
    rows = results["pilot_rows_7_15"]
    assert vd.pilot_grade(rows, *LAWS) == results["pilot_overall"] == "CONDITIONAL"
    lifted = [dict(r, verdict="QUALIFIES") if r["tau_scenario"] in ("stress_20", "measured_su3") else r
              for r in rows]
    assert vd.pilot_grade(lifted, *LAWS) == "READY"


def test_production_grade_flips_on_any_one_scenario():
    assert vd.production_grade(_prod_rows()) == "PROD-ADEQUATE"
    for s in SCENARIOS:
        assert vd.production_grade(_prod_rows(bad=s)) == "PROD-BINDING", s


def test_grades_refuse_incomplete_rows():
    rows = _pilot_rows()
    with pytest.raises(ValueError):
        vd.pilot_grade(rows[1:], *LAWS)
    with pytest.raises(ValueError):
        vd.pilot_grade(rows + [dict(rows[0])], *LAWS)
    with pytest.raises(ValueError):
        vd.production_grade(_prod_rows()[:2])
    with pytest.raises(ValueError):
        vd.production_grade([])


def test_frozen_headline_grades_follow_from_the_frozen_rows(results):
    assert vd.pilot_grade(results["pilot_rows_7_15"], *LAWS) == results["pilot_overall"]
    assert vd.production_grade(results["production_rows"]) == results["production_overall"]


def test_reproduce_regenerates_the_frozen_results_byte_identically(tmp_path, monkeypatch):
    shutil.copy(os.path.join(HERE, "design_gate.json"), str(tmp_path / "design_gate.json"))
    monkeypatch.setattr(rp, "HERE", str(tmp_path))
    rp.main()
    assert _sha(str(tmp_path / "results.json")) == _sha(os.path.join(HERE, "results.json"))


def test_errata_binds_the_gate_and_quotes_the_frozen_rule(gate):
    errata = _load(os.path.join(HERE, "design_gate_errata.json"))
    assert errata["errata_for_sha256"] == _sha(os.path.join(HERE, "design_gate.json"))
    item = next(i for i in errata["items"] if i["id"] == "EG-1")
    assert item["frozen_text"] == gate["decision_rules"]["pilot_overall"]
    assert "stress_20" in item["enforced_rule"] and "measured_su3" in item["enforced_rule"]


def test_pilot_interpretations_are_ratified_one_for_one_with_the_amendments():
    block = _load(os.path.join(HERE, "design_gate_errata.json"))["pilot_interpretations"]
    on_disk = {}
    for name in ("amendment_3.json", "amendment_4.json", "amendment_5.json"):
        for entry in _load(os.path.join(HERE, "pilot", name))["interpretations_for_director_approval"]:
            assert entry["id"] not in on_disk, entry["id"]
            on_disk[entry["id"]] = "pilot/" + name
    recorded = {item["id"]: item for item in block["items"]}
    expected = {f"I{n}" for n in range(1, 11)} | {f"L-I{n}" for n in range(1, 5)}
    assert len(recorded) == len(block["items"]) == len(on_disk) == 14
    assert set(recorded) == set(on_disk) == expected
    for key, item in recorded.items():
        assert item["source"] == on_disk[key]
        assert item["status"] == "RATIFIED"
