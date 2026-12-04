"""Validate audit deliverables and spot-check the live independent solver."""
from collections import Counter
from pathlib import Path
import shutil

import pytest

from exterior import qnm, scattering
from reproduce import read_json, tortoise, wall_checks

HERE = Path(__file__).resolve().parent
SEVERITIES = {"CRITICAL": 0, "MAJOR": 4, "MINOR": 6, "VERIFIED_PASS": 16, "OPEN": 4}


@pytest.fixture(scope="session", autouse=True)
def cleanup_bytecode():
    yield
    for entry in HERE.rglob("*.pyc"):
        entry.unlink()
    for entry in sorted(HERE.rglob("__pycache__"), reverse=True):
        shutil.rmtree(entry)


@pytest.fixture
def payload():
    return read_json(HERE/"audit_results.json")


def test_artifact_contract():
    forbidden = "".join(chr(i) for i in (111, 114, 120))
    files = [path for path in HERE.iterdir() if path.is_file()]
    for path in files:
        assert forbidden not in path.name.lower()
        assert forbidden.encode() not in path.read_bytes().lower()
        if path.suffix == ".json":
            read_json(path)
    decisions = (HERE/"decisions.tsv").read_text().splitlines()
    assert len(decisions) == len(set(decisions))
    ids = [row.split("\t")[0] for row in decisions[1:]]
    assert len(ids) == len(set(ids))
    report = (HERE/"report.md").read_text()
    finding_table, rest = report.split("## Findings and severities")[1].split("**Severity tally**")
    counts = Counter(row.split("|")[2].strip() for row in finding_table.splitlines()
                     if row.startswith("| ") and row.split("|")[2].strip() in SEVERITIES)
    assert {name: counts[name] for name in SEVERITIES} == SEVERITIES
    assert rest.split("\n## ")[-1].startswith("Honest Open Limits\n")
    assert not list(HERE.glob("*.png")) and not list(HERE.glob("*.pdf"))


def test_all_reference_modes_and_live_overtone(payload):
    assert len(payload["qnms"]) == 8
    assert max(row["relative_error"] for row in payload["qnms"]) < 1e-6
    assert max(row["track_abs_diff"] or 0 for row in payload["qnms"]) < 1e-12
    published = .54696353-.23735737j
    assert abs(qnm(.75, 1, published)-published)/abs(published) < 1e-6


@pytest.mark.parametrize("spin,w,target", [(.69, .31, -.00154073346), (.79, .44, -.01055392591)])
def test_live_scattering(spin, w, target):
    result = scattering(spin, w)
    assert abs(result["greybody"]-target) < 2e-8
    assert abs(result["flux_residual_horizon"]) < 1e-8
    assert abs(result["flux_residual_infty"]) < 1e-7
    assert abs(result["R_bh_c"]) > 1


def test_real_scattering_rows(payload):
    for event in payload["events"].values():
        assert len(event["scattering"]) == 5
        for row in event["scattering"]:
            assert abs(row["greybody"]-row["track_greybody"]) < 2e-8
            assert abs(row["independent_horizon_R_squared"]-row["track_horizon_R_squared"]) < 2e-8
            assert row["horizon_R_complex_error"] < 4e-8
        rel = [row["numerical_amplification"]/row["BCP_leading"]-1 for row in event["low_frequency"]]
        assert 0.01 < rel[0] < 0.02
        assert rel == sorted(rel)
    assert abs(payload["maxima_crosscheck"]["0.7"]["Z_max"]-.00273209) < 2e-8
    assert abs(payload["maxima_crosscheck"]["0.9"]["Z_max"]-.06420069) < 2e-8


def test_live_wall_kk_kms_fdt_and_thermal_deviation():
    data = wall_checks()
    for family in ("ohmic", "drude"):
        for row in data[family]:
            assert 0 < row["real_uhp"]
            assert row["uhp_error"] < 1e-11
            assert row["kk_error"] < 4e-9
            assert row["wall_modulus"] <= 1
            assert row["min_wightman"] > 0
            assert row["kms_error"] < 2e-15
            assert row["fdt_error"] < 3e-16
    assert abs(data["thermal_vs_boltzmann"]["maximum"]-.13825572) < 1e-7
    q, rho, greater, lesser = (data["signed_kms_rational"][k]
                                 for k in ("q", "rho", "greater", "lesser"))
    assert greater > 0 and lesser > 0 and rho == greater-lesser and lesser == q*greater


def validate_seconds(entry, expected, spin):
    assert entry["delay_s"] == pytest.approx(expected, abs=5e-9)
    assert entry["delay_M"]*entry["M_seconds"] == pytest.approx(entry["delay_s"], abs=1e-14)
    assert -2*tortoise(spin, 1e-80) == pytest.approx(entry["geometric_delay_M"], abs=1e-11)
    assert entry["max_serialized_unit_error_s"] < 1e-12


@pytest.mark.parametrize("name,expected,spin", [
    ("GW150914", .298982777, .69),
    ("GW190519_153544", .698536096, .79),
])
def test_headline_delay_and_phase(payload, name, expected, spin):
    fit = payload["events"][name]["headline"]
    validate_seconds(fit, expected, spin)
    assert abs(fit["phase_rad"]-fit["track_phase_rad"]) < 3e-6
    assert fit["locking_error_rad"] < 1e-12


def test_data_mutation_wrong_detector_seconds(payload):
    fit = payload["events"]["GW150914"]["headline"]
    corrupted = dict(fit, M_seconds=fit["M_seconds"]*1.1)
    with pytest.raises(AssertionError):
        validate_seconds(corrupted, .298982777, .69)


def test_template_all_gain_flags_and_modal_scope(payload):
    expected = {"valid": 80, "unstable_ergoregion": 24, "no_echo": 8}
    assert payload["template"] == {"sets": 112, "status_counts": expected, "caveats": 7}
    actual = Counter()
    for event in payload["events"].values():
        for classification in event["classification"].values():
            assert not classification["mismatch_ids"]
            actual[classification["gain_flag"]] += classification["cases"]
        for probe in event["poles"][:4]:
            assert probe["pole"]["sign_resolved"]
            assert probe["pole"]["omega"][1] > 1e-7
            assert probe["pole"]["residual"] < 1e-9
    assert dict(actual) == expected
    first, second = payload["events"].values()
    assert first["gain"]["gamma_min"] == pytest.approx(.00058693, rel=3e-5)
    assert second["gain"]["gamma_min"] == pytest.approx(.00265237, rel=3e-5)
    assert first["poles"][-1]["max_grid_gain"] > 1
    assert first["poles"][-1]["sampled_positive_gain_phase_matches"] == 0


def test_pinned_verification():
    data = read_json(HERE/"verification.json")
    assert data["archive_files"] == 45
    assert len(data["untracked_log_sha256"]) == 9
    assert not data["track_mirror_mismatches_excluding_untracked"]
    assert not data["tracked_kerr_blob_overlap"]
    assert set(data["quarantine_ancestor_exit_codes"].values()) == {1}
    assert data["same_template_numeric_payload"]
    counts = data["track_pytest"]
    assert counts["passed"] == 49
    assert not any(counts[key] for key in ("failed", "skipped", "warning", "returncode"))
    lean = data["track_lean"]
    assert "4.36.0" in lean["compiler"]
    assert not lean["explicit_imports"]
    assert lean["baseline"]["n_theorems"] == lean["baseline"]["n_axiom_lines"] == 21
    assert not any(lean["baseline"][name] for name in ("warnings", "sorry", "native_decide"))
    assert set(lean["axioms_observed"]) <= {"propext", "Classical.choice", "Quot.sound"}
    assert len(lean["mutations"]) == lean["live_mutations"] == 8
    assert len(data["track_flux_replay"]) == 6
    assert max(abs(row["cons_inf"]) for row in data["track_flux_replay"]) < 1e-16
    assert max(abs(row["cons_bh"]) for row in data["track_flux_replay"]) < 1e-16
    assert [entry["caught"] for entry in data["data_mutations"]] == [True, False, True, False, True]
