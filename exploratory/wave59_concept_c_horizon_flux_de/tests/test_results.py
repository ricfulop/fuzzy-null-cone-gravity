import json
from pathlib import Path

import pytest

ROOT = Path(__file__).resolve().parents[1]
RESULTS = ROOT/"results"


def load(name):
    return json.loads((RESULTS/name).read_text())


@pytest.mark.parametrize("sample", ["DESY5", "PantheonPlus", "Union3"])
def test_coupled_transfer_and_proxy(sample):
    models = load("evidence.json")["physics"][sample]
    diagnostics = load("perturbations.json")[sample]
    for key,row in models.items():
        assert row["vacuum_momentum"] == row["vacuum_pressure_rest"] == 0
        assert row["constraint"] < 1e-7
        assert row["refinement"] < 1e-6
        assert diagnostics[key]["rsd_proxy_max_absolute_error"] < 1e-5
    assert .65 < models["C-III"]["crossings"][0] < .75


def test_wrong_sign_reaches_the_metric():
    control = load("counterfactuals.json")["F1_flip_early_fluid_sign"]
    assert control["finite_k"]["metric_amplitude_log_gain"] > 60
    assert control["finite_k"]["constraint"] < 1e-9
    assert control["asymptotic"]["log_gain"] > 90
    assert control["asymptotic"]["stable_sign_log_gain"] < 0


def test_nested_control_and_entropy_scope():
    counterfactuals = load("counterfactuals.json")
    for values in counterfactuals["F0_beta_zero"].values():
        assert list(values.values()) == [0.,0.]
    assert max(counterfactuals["F2_cold_interior"]["gsl_min"].values()) < 0


def test_joint_rsd_ablation_retains_cpl_lead():
    values = load("counterfactuals.json")["F3_remove_three_eboss_points"]
    assert all(row["converged"] for row in values.values())
    assert all(row["chi2"]-values["CPL"]["chi2"] > 6
               for model,row in values.items() if model != "CPL")
