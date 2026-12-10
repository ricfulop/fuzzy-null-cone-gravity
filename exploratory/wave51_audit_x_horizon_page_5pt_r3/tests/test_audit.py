"""Evidence regressions for the independent Track 9 audit."""
from pathlib import Path
import sys

HERE = Path(__file__).resolve().parents[1]
sys.path.insert(0,str(HERE))

from reproduce import load, verify_science, check_psd, hygiene, figure_check
from lean_check import check


def test_exact_negative_minor_and_pivot():
    assert check_psd({"exact":[["1","1"],["1","1"]]})
    assert not check_psd({"exact":[["0","1"],["1","0"]]})
    assert not check_psd({"exact":[["1","2"],["2","1"]]})


def test_independent_evidence():
    verify_science(load())


def test_tamper_classes():
    attacked = load()["tamper"]
    for name in ("h1_scaled_fiction","klt_self_consistent_false_block","regge_interior_fiction",
                 "amd_claim_only","spark_self_consistent_uuid_fiction"):
        assert attacked[name]["verdict"]=="HORIZON_5PT_R3_VERIFIED"
    for name in ("h1_break_closed_form","klt_exact_only","regge_alpha_inconsistent",
                 "amd_fake_hash","spark_ledger_hash_changed"):
        assert attacked[name]["verdict"]=="INVALID_FAIL_CLOSED"
    for name in ("h1_finite_gate_failure","regge_overshoot"):
        assert attacked[name]["verdict"]=="OBSTRUCTED_HORIZON_5PT_R3"


def test_lean_mutants():
    assert check()==load()["lean"]


def test_hygiene_and_figures():
    hygiene()
    figure_check()
