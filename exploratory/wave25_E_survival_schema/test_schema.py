"""Mutation tests for the conservative Wave 25 filter contract."""

from __future__ import annotations

import json
from copy import deepcopy
from pathlib import Path
from decimal import Decimal, localcontext
from fractions import Fraction

import pytest

from validate import (
    CANDIDATE_AXIVERSE_SCREEN_CLAIM,
    CANDIDATE_YUKAWA_TEMPLATE_CLAIM,
    CORRIDOR_IDS,
    _comparison_outcome,
    _axiverse_inputs_complete,
    _efold_corner_exceeds_requirement,
    _has_unreplayed_bhsr_mode_ledger,
    _load_pinned_axiverse_owner,
    _owner_number_tree,
    _replay_axiverse_subcorridor,
    _parameter_digest,
    strict_json_loads,
    validate_document,
    validate_file,
)


HERE = Path(__file__).resolve().parent


def synthetic_candidate() -> dict:
    corridors = []
    for corridor_id in (
        "proton_decay",
        "primordial_r_and_axion_isocurvature",
        "thermal_axiverse_delta_neff",
        "axiverse_fa_and_superradiance",
        "bao_and_neutrino_mass",
        "short_range_gravity",
    ):
        evidence_id = f"synthetic-source:{corridor_id}"
        bound_label = f"synthetic:{corridor_id}"
        out_of_scope = corridor_id in {"short_range_gravity", "axiverse_fa_and_superradiance"}
        corridors.append(
            {
                "corridor_id": corridor_id,
                "owner": "synthetic-test-only",
                "version": "synthetic-1",
                "required": True,
                "applicability": "out_of_scope" if out_of_scope else "in_scope",
                "status": "not_applicable" if out_of_scope else "compatible",
                "scope": "Synthetic numeric fixture; no physics claim.",
                **({"scope_reason": "Synthetic fixture omits this candidate-specific template."} if out_of_scope else {}),
                "checks": [
                    {
                        "check_id": "synthetic-bound",
                        "purpose": "current_exclusion",
                        "status": "not_applicable" if out_of_scope else "compatible",
                        "description": "Synthetic condition lhs <= rhs.",
                        "assumptions": ["test fixture only"],
                        **({"comparison": {
                            "lhs": 1.0,
                            "operator": "<=",
                            "rhs": 2.0,
                            "unit": "arbitrary-test-units",
                            "interpretation": "Synthetic acceptance bound only.",
                            "quantity": "synthetic_measure",
                            "threshold_label": bound_label,
                            "candidate_label": bound_label,
                        }} if not out_of_scope else {}),
                        "evidence_ids": [evidence_id],
                    }
                ],
                "evidence": [
                    {
                        "kind": "internal_derivation",
                        "identifier": evidence_id,
                        "locator": "unit-test fixture",
                        "claim": "Synthetic source marker; not observational evidence.",
                    }
                ],
            }
        )
    document = {
        "schema_version": 3,
        "candidate": {
            "candidate_id": "SYNTHETIC-ONLY",
            "model_class": "test-fixture",
            "class_scope": "Synthetic fixture used only to exercise the schema.",
            "parameters": {"x": 1},
            "parameter_digest_algorithm": "exact_decimal_tagged_json_v1",
            "parameter_set_sha256": "a" * 64,
        },
        "protocol": {
            "assessment_date": "2026-12-04",
            "assessor": "test",
            "errata_snapshot": "1-68",
            "source_commit": "f1d4b6d",
        },
        "corridors": corridors,
        "aggregate": {
            "status": "survives_day0",
            "rule_version": "3.3.18",
            "required_corridors": sorted(CORRIDOR_IDS),
        },
        "limitations": ["Synthetic fixture only; no physics claim."],
    }
    document["candidate"]["parameter_set_sha256"] = _parameter_digest(document["candidate"]["parameters"])
    return document


def test_staged_template_is_unresolved_not_a_pass() -> None:
    validate_file(HERE / "template.json")


def test_synthetic_complete_candidate_reaches_day0_pass() -> None:
    validate_document(synthetic_candidate())


def test_schema_version_is_integer_v3() -> None:
    document = synthetic_candidate()
    document["schema_version"] = "3"
    with pytest.raises(ValueError, match="schema validation failed"):
        validate_document(document)


def test_comparisons_keep_exact_decimal_operands_without_float_coercion() -> None:
    with localcontext() as context:
        context.prec = 4
        assert _comparison_outcome({"lhs": Decimal("1e400"), "operator": "=", "rhs": Decimal("10e399")}) == "satisfied"
        assert _comparison_outcome({"lhs": Decimal("1e-350"), "operator": "=", "rhs": Decimal("0.10e-349")}) == "satisfied"
        assert _comparison_outcome({"lhs": Decimal("1e400"), "operator": "=", "rhs": Decimal("2e400")}) == "violated"
        assert _comparison_outcome({"lhs": {"lower": 1.0, "upper": Decimal("1.00")}, "operator": ">", "rhs": Decimal("1")}) == "unresolved"
        assert _comparison_outcome({"lhs": 1.0, "operator": "in", "rhs": [Decimal("1.00"), Decimal("1e0")]}) == "satisfied"
        assert _comparison_outcome({"lhs": float(38.6), "operator": ">", "rhs": Decimal("38.6")}) == "unresolved"


def test_pinned_axiverse_replay_accepts_normalized_interval_objects() -> None:
    reference = strict_json_loads((HERE / "axiverse_reference.json").read_text(encoding="utf-8"))
    bhsr = {
        "applicable": True,
        "route": "direct",
        "m_a_eV": {"lower": Decimal("2e-13"), "upper": Decimal("2e-13")},
        "f_pert_GeV": {"lower": Decimal("1e16"), "upper": Decimal("1e16")},
    }
    assert _axiverse_inputs_complete("bhsr", bhsr, reference)
    assert _replay_axiverse_subcorridor("bhsr", bhsr, True) == "EXCLUDED"

    qcd = {"applicable": True, "qcd_model_class": "KSVZ", "f_a_GeV": {"lower": Decimal("1e11"), "upper": Decimal("1e12")}}
    assert _axiverse_inputs_complete("qcd_cooling", qcd, reference)
    assert _replay_axiverse_subcorridor("qcd_cooling", qcd, True) == "SURVIVES_DAY0"

    ula = {
        "applicable": True,
        "m_a_eV": {"lower": Decimal("1e-28"), "upper": Decimal("1e-28")},
        "omega_a_h2": {"lower": Decimal("1e-4"), "upper": Decimal("5e-4")},
    }
    assert _axiverse_inputs_complete("ula_structure", ula, reference)
    assert _replay_axiverse_subcorridor("ula_structure", ula, True) == "SURVIVES_DAY0"


def test_direct_bhsr_near_cutoff_false_exclusions_stay_open() -> None:
    owner, gate = _load_pinned_axiverse_owner()
    cases = (
        ("2.09890377361083150676130473122964e-13", "1e-12"),
        ("3.25796220043893013469380504970240e-13", "1.5e-12"),
    )
    for lower, upper in cases:
        mass = {"lower": Decimal(lower), "upper": Decimal(upper)}
        owner_cfg = {
            "applicable": True,
            "scope_verified": True,
            "m_a_eV": mass,
            "f_pert_GeV": Decimal("1e16"),
        }
        assert owner.evaluate_bhsr(_owner_number_tree(owner_cfg), gate)["status"] == "EXCLUDED_95"
        data = {"applicable": True, "route": "direct", **owner_cfg}
        assert _replay_axiverse_subcorridor("bhsr", data, True) == "OPEN"


def test_bhsr_exclusion_is_for_the_whole_input_interval() -> None:
    owner, gate = _load_pinned_axiverse_owner()
    cases = (
        (("1e-16", "1e-10"), "OPEN"),
        (("4.175728116548326e-13", "8.566267727070512e-13"), "EXCLUDED"),
    )
    for (lower, upper), expected in cases:
        owner_cfg = {
            "applicable": True,
            "scope_verified": True,
            "m_a_eV": {"lower": Decimal(lower), "upper": Decimal(upper)},
            "f_pert_GeV": Decimal("1e16"),
        }
        owner_status = owner.evaluate_bhsr(_owner_number_tree(owner_cfg), gate)["status"]
        mapped = "EXCLUDED" if owner_status == "EXCLUDED_95" else owner_status
        data = {"applicable": True, "route": "direct", **owner_cfg}
        assert mapped == expected
        assert _replay_axiverse_subcorridor("bhsr", data, True) == expected


def test_bhsr_efold_corner_uses_exact_strict_rational_boundary() -> None:
    alpha = Fraction(1, 20)
    spin = Fraction(3, 5)
    amplitude = Fraction(1)
    exact_efolds = Fraction(21, 50)
    tiny = Fraction(1, 10**60)

    assert not _efold_corner_exceeds_requirement(alpha, spin, amplitude, exact_efolds)
    assert _efold_corner_exceeds_requirement(alpha, spin, amplitude, exact_efolds - tiny)
    assert not _efold_corner_exceeds_requirement(alpha, spin, amplitude, exact_efolds + tiny)


def test_dfsz_owner_replay_gates_local_dm_fraction_on_admx_applicability() -> None:
    reference = strict_json_loads((HERE / "axiverse_reference.json").read_text(encoding="utf-8"))
    dfsz = {
        "applicable": True,
        "qcd_model_class": "DFSZ",
        "admx_dfsz_applicable": False,
        "f_a_GeV": Decimal("2e12"),
        "local_dm_fraction": Decimal("1"),
    }
    assert _replay_axiverse_subcorridor("qcd_cooling", dfsz, True) == "OPEN"
    assert not _axiverse_inputs_complete("qcd_cooling", dfsz, reference)

    dfsz["admx_dfsz_applicable"] = True
    for fraction in (
        Decimal("0.9999999999999999999"),
        Decimal("1.0000000000000000001"),
        Decimal("1.01"),
        Decimal("2"),
    ):
        dfsz["local_dm_fraction"] = fraction
        assert _replay_axiverse_subcorridor("qcd_cooling", dfsz, True) == "OPEN"
        assert not _axiverse_inputs_complete("qcd_cooling", dfsz, reference)

    dfsz["local_dm_fraction"] = {"lower": Decimal("1"), "upper": None}
    assert _replay_axiverse_subcorridor("qcd_cooling", dfsz, True) == "OPEN"
    assert not _axiverse_inputs_complete("qcd_cooling", dfsz, reference)

    dfsz.update({"f_a_GeV": Decimal("2e12"), "local_dm_fraction": Decimal("1")})
    assert _replay_axiverse_subcorridor("qcd_cooling", dfsz, True) == "EXCLUDED"
    assert _axiverse_inputs_complete("qcd_cooling", dfsz, reference)


def test_dfsz_exact_admx_containment_rejects_float_rounded_upper_edge() -> None:
    for fa in (Decimal("1743840188975.6131"), Decimal("1743840188975.6132")):
        dfsz = {
            "applicable": True,
            "qcd_model_class": "DFSZ",
            "admx_dfsz_applicable": True,
            "f_a_GeV": fa,
            "local_dm_fraction": Decimal("1"),
        }
        assert _replay_axiverse_subcorridor("qcd_cooling", dfsz, True) == "OPEN"


def _decimal_neighbors(value: Fraction, places: int = 40) -> tuple[Decimal, Decimal]:
    scale = 10**places
    scaled = value * scale
    floor = scaled.numerator // scaled.denominator
    ceiling = floor if scaled.denominator == 1 else floor + 1
    with localcontext() as context:
        context.prec = places + 30
        return Decimal(floor) / Decimal(scale), Decimal(ceiling) / Decimal(scale)


def test_dfsz_exact_rational_checks_both_admx_band_edges() -> None:
    _, gate = _load_pinned_axiverse_owner()
    qcd = gate["primary_sources"]["qcd_axion_corridor"]
    mass_base = Fraction(qcd["m_a_at_1e12_GeV_uEV"])
    mass_sigma = Fraction(qcd["m_a_sigma_total_uEV"])
    band_lo, band_hi = (Fraction(value) for value in qcd["admx_dfsz_current_band_uEV"])
    fa_at_upper_mass_edge = (mass_base + mass_sigma) * 10**12 / band_hi
    fa_at_lower_mass_edge = (mass_base - mass_sigma) * 10**12 / band_lo
    assert fa_at_upper_mass_edge < fa_at_lower_mass_edge
    upper_edge_below, upper_edge_above = _decimal_neighbors(fa_at_upper_mass_edge)
    lower_edge_below, lower_edge_above = _decimal_neighbors(fa_at_lower_mass_edge)

    def status(fa: Decimal) -> str:
        return _replay_axiverse_subcorridor(
            "qcd_cooling",
            {
                "applicable": True,
                "qcd_model_class": "DFSZ",
                "admx_dfsz_applicable": True,
                "f_a_GeV": fa,
                "local_dm_fraction": Decimal("1"),
            },
            True,
        )

    assert status(upper_edge_below) == "OPEN"
    assert status(upper_edge_above) == "EXCLUDED"
    assert status(lower_edge_below) == "EXCLUDED"
    assert status(lower_edge_above) == "OPEN"


def test_ksvz_exact_rational_cooling_edges_keep_strict_contact() -> None:
    _, gate = _load_pinned_axiverse_owner()
    qcd = gate["primary_sources"]["qcd_axion_corridor"]
    with localcontext() as context:
        context.prec = 100
        mass_base = Decimal(qcd["m_a_at_1e12_GeV_uEV"])
        mass_sigma = Decimal(qcd["m_a_sigma_total_uEV"])
        mass_limit_uEV = Decimal(qcd["ksvz_m_a_upper_95_meV"]) * 1000
        lower_mass_contact = (mass_base - mass_sigma) * Decimal("1e12") / mass_limit_uEV
        upper_mass_contact = (mass_base + mass_sigma) * Decimal("1e12") / mass_limit_uEV
    delta = Decimal("1e-18")

    def status(fa: Decimal) -> str:
        return _replay_axiverse_subcorridor(
            "qcd_cooling",
            {"applicable": True, "qcd_model_class": "KSVZ", "f_a_GeV": fa},
            True,
        )

    assert status(lower_mass_contact - delta) == "EXCLUDED"
    assert status(lower_mass_contact) == "OPEN"
    assert status(lower_mass_contact + delta) == "OPEN"
    assert status(upper_mass_contact - delta) == "OPEN"
    assert status(upper_mass_contact) == "OPEN"
    assert status(upper_mass_contact + delta) == "SURVIVES_DAY0"


def test_ula_owner_replay_requires_exact_table_mass_singleton() -> None:
    reference = strict_json_loads((HERE / "axiverse_reference.json").read_text(encoding="utf-8"))
    for mass in (
        Decimal("1.0000000005e-28"),
        {"lower": Decimal("1e-30"), "upper": Decimal("1e-26")},
    ):
        ula = {"applicable": True, "m_a_eV": mass, "omega_a_h2": Decimal("0.001")}
        assert _replay_axiverse_subcorridor("ula_structure", ula, True) == "OPEN"
        assert not _axiverse_inputs_complete("ula_structure", ula, reference)


def test_axiverse_replay_maps_nonfinite_owner_results_to_open() -> None:
    qcd = {"applicable": True, "qcd_model_class": "KSVZ", "f_a_GeV": Decimal("1e-320")}
    assert _replay_axiverse_subcorridor("qcd_cooling", qcd, True) == "OPEN"


def test_iib_tau_at_exact_decimal_cutoff_stays_open_after_outward_conversion() -> None:
    reference = strict_json_loads((HERE / "axiverse_reference.json").read_text(encoding="utf-8"))
    tau_min = Decimal(reference["subcorridors"]["bhsr"]["tau_a_min_for_bhsr"])
    for prefactor in ("1e-8", "0.0015", "0.03"):
        bhsr = {
            "applicable": True,
            "route": "iib_instanton",
            "tau_a": tau_min,
            "instanton_prefactor_GeV": Decimal(prefactor),
        }
        assert _axiverse_inputs_complete("bhsr", bhsr, reference)
        assert _replay_axiverse_subcorridor("bhsr", bhsr, True) == "OPEN"
    bhsr["tau_a"] = Decimal("0.3183098861837907")
    assert _replay_axiverse_subcorridor("bhsr", bhsr, True) == "OPEN"


def test_iib_owner_decisive_results_stay_open_without_certified_mass_map() -> None:
    owner, gate = _load_pinned_axiverse_owner()
    tau = Decimal.from_float(1.0 / 3.141592653589793)
    for prefactor, owner_status in (
        ("1e-8", "WITHIN_SCREEN"),
        ("0.0015", "WITHIN_SCREEN"),
        ("0.03", "EXCLUDED_95"),
    ):
        lam = Decimal(prefactor)
        owner_cfg = {
            "applicable": True,
            "scope_verified": True,
            "tau_a": {"lower": tau, "upper": tau},
            "instanton_prefactor_GeV": {"lower": lam, "upper": lam},
        }
        assert owner.evaluate_bhsr(_owner_number_tree(owner_cfg), gate)["status"] == owner_status
        data = {
            "applicable": True,
            "route": "iib_instanton",
            "tau_a": tau,
            "instanton_prefactor_GeV": lam,
        }
        assert _replay_axiverse_subcorridor("bhsr", data, True) == "OPEN"


def test_axiverse_subcorridor_claim_cannot_hide_under_unresolved_or_out_of_scope() -> None:
    document = synthetic_candidate()
    _install_axiverse_assessment(document, "EXCLUDED")
    row = next(c for c in document["corridors"] if c["corridor_id"] == "axiverse_fa_and_superradiance")
    check = row["checks"][0]

    row["applicability"] = "unknown"
    row["status"] = "unresolved"
    check["status"] = "unresolved"
    check.pop("axiverse_assessment")
    check["unresolved_reason"] = "owner_screen_open"
    document["aggregate"]["status"] = "unresolved"
    with pytest.raises(ValueError, match="pinned owner assessment record"):
        validate_document(document)

    document = synthetic_candidate()
    _install_axiverse_assessment(document, "EXCLUDED")
    row = next(c for c in document["corridors"] if c["corridor_id"] == "axiverse_fa_and_superradiance")
    row["applicability"] = "out_of_scope"
    row["scope_reason"] = "Mutant hiding an explicit candidate owner result."
    row["status"] = "not_applicable"
    row["checks"][0]["status"] = "not_applicable"
    with pytest.raises(ValueError, match="axiverse_fa_and_superradiance"):
        validate_document(document)


def test_parameter_digest_algorithm_is_pinned() -> None:
    document = synthetic_candidate()
    document["candidate"]["parameter_digest_algorithm"] = "unspecified"
    with pytest.raises(ValueError, match="schema validation failed"):
        validate_document(document)


def test_future_test_priority_does_not_exclude_or_change_day0_result() -> None:
    document = synthetic_candidate()
    row = document["corridors"][0]
    row["checks"].append(
        {
            "check_id": "synthetic-future-sensitivity",
            "purpose": "future_sensitivity",
            "status": "projected_test_priority",
            "description": "Synthetic model falls within a future experiment reference reach.",
            "assumptions": ["test fixture only"],
            "comparison": {
                "lhs": 1.0,
                "operator": "<=",
                "rhs": 2.0,
                "unit": "arbitrary-test-units",
                "interpretation": "Synthetic future test-priority condition only.",
                "quantity": "synthetic_measure",
                "threshold_label": "synthetic-future-bound",
                "candidate_label": "synthetic-future-bound",
            },
            "evidence_ids": [row["evidence"][0]["identifier"]],
        }
    )
    validate_document(document)


def _install_axiverse_assessment(document: dict, status: str = "SURVIVES_DAY0") -> dict:
    ref = strict_json_loads((HERE / "axiverse_reference.json").read_text(encoding="utf-8"))
    candidate = document["candidate"]
    bhsr_inputs = {
        "SURVIVES_DAY0": {"m_a_eV": 1.0e-20, "f_pert_GeV": 1.0e12},
        "EXCLUDED": {"m_a_eV": 2.0e-13, "f_pert_GeV": 1.0e16},
        "OPEN": {
            "m_a_eV": {"lower": 1.0e-12, "upper": 5.0e-12},
            "f_pert_GeV": {"lower": 2.0e16, "upper": 3.0e16},
        },
        "FLAGGED_FOR_FOLLOWUP": {"m_a_eV": 1.0e-11, "f_pert_GeV": 2.0e16},
    }[status]
    candidate["parameters"].update(
        {
            "axiverse_scope_verified": True,
            "axiverse_subcorridors": {
                "bhsr": {
                    "applicable": True,
                    "status": status,
                    "route": "direct",
                    **bhsr_inputs,
                    "evidence_id": "synthetic-axiverse-bhsr",
                },
                "qcd_cooling": {
                    "applicable": False,
                    "status": "NOT_APPLICABLE",
                    "scope_reason": "Synthetic candidate has no QCD axion.",
                },
                "ula_structure": {
                    "applicable": False,
                    "status": "NOT_APPLICABLE",
                    "scope_reason": "Synthetic candidate has no ULA component.",
                },
            },
        }
    )
    candidate["parameter_set_sha256"] = _parameter_digest(candidate["parameters"])
    row = next(c for c in document["corridors"] if c["corridor_id"] == "axiverse_fa_and_superradiance")
    row["applicability"] = "in_scope"
    row.pop("scope_reason", None)
    mapped_status = ref["status_map"][status]
    row["status"] = mapped_status
    evidence_id = "synthetic-axiverse-bhsr"
    row["evidence"].append(
        {
            "kind": "candidate_axiverse_screen",
            "identifier": evidence_id,
            "locator": "unit-test fixture",
            "claim": "Candidate-specific axiverse subcorridor screen was evaluated against the pinned owner implementation.",
            "candidate_axiverse_screen": {
                "candidate_id": candidate["candidate_id"],
                "parameter_set_sha256": candidate["parameter_set_sha256"],
                "reference_id": ref["reference_id"],
                "owner_commit": ref["owner_commit"],
                "design_gate_sha256": ref["design_gate_sha256"],
                "handoff_sha256": ref["handoff_sha256"],
                "verdict_py_sha256": ref["verdict_py_sha256"],
                "subcorridor_id": "bhsr",
                "status": status,
                "scope_verified": True,
                "applicable": True,
            },
        }
    )
    check = row["checks"][0]
    check["status"] = mapped_status
    check["evidence_ids"] = [row["evidence"][0]["identifier"], evidence_id]
    check["axiverse_assessment"] = {
        "candidate_id": candidate["candidate_id"],
        "parameter_set_sha256": candidate["parameter_set_sha256"],
        "reference_id": ref["reference_id"],
        "owner_commit": ref["owner_commit"],
        "design_gate_sha256": ref["design_gate_sha256"],
        "handoff_sha256": ref["handoff_sha256"],
        "verdict_py_sha256": ref["verdict_py_sha256"],
        "status": status,
        "scope_verified": True,
    }
    if mapped_status == "unresolved":
        check["unresolved_reason"] = "owner_screen_open"
        document["aggregate"]["status"] = "unresolved"
        document["aggregate"].pop("exclusion_reasons", None)
    elif mapped_status == "incompatible":
        document["aggregate"]["status"] = "excluded"
        document["aggregate"]["exclusion_reasons"] = [f"{row['corridor_id']}/{check['check_id']}"]
    else:
        check.pop("unresolved_reason", None)
        document["aggregate"]["status"] = "survives_day0"
        document["aggregate"].pop("exclusion_reasons", None)
    return row


def _install_all_axiverse_subcorridors_survive(document: dict) -> dict:
    """Build a positive compatibility control without self-declared N/A rows."""
    row = _install_axiverse_assessment(document, "SURVIVES_DAY0")
    candidate = document["candidate"]
    parameters = candidate["parameters"]
    parameters["axiverse_subcorridors"]["qcd_cooling"].update(
        {
            "applicable": True,
            "status": "SURVIVES_DAY0",
            "qcd_model_class": "KSVZ",
            "f_a_GeV": 1.0e12,
        }
    )
    parameters["axiverse_subcorridors"]["qcd_cooling"].pop("scope_reason", None)
    parameters["axiverse_subcorridors"]["ula_structure"].update(
        {
            "applicable": True,
            "status": "SURVIVES_DAY0",
            "m_a_eV": 1.0e-28,
            "omega_a_h2": 0.0,
        }
    )
    parameters["axiverse_subcorridors"]["ula_structure"].pop("scope_reason", None)
    axis_reference = strict_json_loads((HERE / "axiverse_reference.json").read_text(encoding="utf-8"))
    check = row["checks"][0]
    for subcorridor_id in ("qcd_cooling", "ula_structure"):
        evidence_id = f"synthetic-axiverse-{subcorridor_id}"
        row["evidence"].append(
            {
                "kind": "candidate_axiverse_screen",
                "identifier": evidence_id,
                "locator": "unit-test fixture",
                "claim": CANDIDATE_AXIVERSE_SCREEN_CLAIM,
                "candidate_axiverse_screen": {
                    "candidate_id": candidate["candidate_id"],
                    "parameter_set_sha256": "0" * 64,
                    "reference_id": axis_reference["reference_id"],
                    "owner_commit": axis_reference["owner_commit"],
                    "design_gate_sha256": axis_reference["design_gate_sha256"],
                    "handoff_sha256": axis_reference["handoff_sha256"],
                    "verdict_py_sha256": axis_reference["verdict_py_sha256"],
                    "subcorridor_id": subcorridor_id,
                    "status": "SURVIVES_DAY0",
                    "scope_verified": True,
                    "applicable": True,
                },
            }
        )
        parameters["axiverse_subcorridors"][subcorridor_id]["evidence_id"] = evidence_id
        check["evidence_ids"].append(evidence_id)
    check["axiverse_assessment"]["status"] = "SURVIVES_DAY0"
    _rebind_axiverse_parameter_digest(document)
    return row


def _rebind_axiverse_parameter_digest(document: dict) -> None:
    candidate = document["candidate"]
    candidate["parameter_set_sha256"] = _parameter_digest(candidate["parameters"])
    row = next(c for c in document["corridors"] if c["corridor_id"] == "axiverse_fa_and_superradiance")
    row["checks"][0]["axiverse_assessment"]["parameter_set_sha256"] = candidate["parameter_set_sha256"]
    for evidence in row["evidence"]:
        typed = evidence.get("candidate_axiverse_screen")
        if typed is not None:
            typed["parameter_set_sha256"] = candidate["parameter_set_sha256"]


def _clone_candidate_screen_record(
    document: dict, identifier: str, *, exact: bool, typed_payload_only: bool = False
) -> dict:
    row = next(c for c in document["corridors"] if c["corridor_id"] == "axiverse_fa_and_superradiance")
    original = next(e for e in row["evidence"] if e.get("kind") == "candidate_axiverse_screen")
    clone = deepcopy(original)
    clone["identifier"] = identifier
    if typed_payload_only:
        clone["kind"] = "peer_artifact"
    typed = clone["candidate_axiverse_screen"]
    if exact:
        typed["evaluation_method"] = "exact_rational_direct_bhsr_v1"
        typed["exact_excluding_bhs"] = []
    else:
        typed.pop("evaluation_method", None)
        typed.pop("exact_excluding_bhs", None)
    return clone


def _future_sensitivity_check(evidence_ids: list[str], assessment: dict | None = None) -> dict:
    check = {
        "check_id": "synthetic-future-axiverse-screen",
        "purpose": "future_sensitivity",
        "status": "projected_test_priority",
        "description": "Synthetic future sensitivity control.",
        "assumptions": ["test fixture only"],
        "comparison": {
            "lhs": 1.0,
            "operator": "<=",
            "rhs": 2.0,
            "unit": "arbitrary-test-units",
            "interpretation": "Synthetic future test-priority condition only.",
            "quantity": "synthetic_measure",
            "threshold_label": "synthetic-future-bound",
            "candidate_label": "synthetic-future-bound",
        },
        "evidence_ids": evidence_ids,
    }
    if assessment is not None:
        check["axiverse_assessment"] = assessment
    return check


@pytest.mark.parametrize(
    "lambda_um, alpha, label, threshold, expected",
    [
        (40.0, 1.0, "abs_alpha", 0.877, "incompatible"),
        (40.0, 1.0, "signed_positive", 1.06, "compatible"),
        (45.0, 0.6, "abs_alpha", 0.585, "incompatible"),
        (45.0, 0.6, "signed_positive", 0.699, "compatible"),
    ],
)
def test_short_range_likelihood_label_changes_bound_outcome(
    lambda_um: float, alpha: float, label: str, threshold: float, expected: str
) -> None:
    comparison = {
        "lhs": alpha,
        "operator": "<=",
        "rhs": threshold,
        "unit": "dimensionless",
        "interpretation": "Candidate alpha must not exceed the matching labelled bound.",
        "quantity": "alpha",
        "threshold_label": label,
        "candidate_label": label,
    }
    outcome = _comparison_outcome(comparison)
    assert outcome == ("violated" if expected == "incompatible" else "satisfied")


@pytest.mark.parametrize(
    "lhs, rhs, expected",
    [
        ("5.89999999999999999999e33", "5.9e33", "violated"),
        ("1e400", "2e400", "violated"),
        ("1e-350", "2e-350", "violated"),
        ("5.9e33", "5.9e33", "satisfied"),
    ],
)
def test_equality_comparison_uses_exact_decimal_operands(lhs: str, rhs: str, expected: str) -> None:
    comparison = {
        "lhs": Decimal(lhs),
        "operator": "=",
        "rhs": Decimal(rhs),
        "unit": "test",
        "interpretation": "Exact numeric equality fixture.",
        "quantity": "test_value",
        "threshold_label": "test_bound",
        "candidate_label": "test_bound",
    }
    assert _comparison_outcome(comparison) == expected


def _install_yukawa_box(document: dict, status: str) -> dict:
    row = next(c for c in document["corridors"] if c["corridor_id"] == "short_range_gravity")
    row["applicability"] = "in_scope"
    row.pop("scope_reason", None)
    row["status"] = "incompatible" if status == "incompatible" else "unresolved"
    check = row["checks"][0]
    check.pop("comparison", None)
    check["status"] = status
    match_evidence_id = "synthetic-short-range-match"
    template_evidence_id = "synthetic-short-range-template"
    candidate = document["candidate"]
    parameters = candidate["parameters"]
    candidate["parameter_set_sha256"] = _parameter_digest(parameters)

    def response_interval(value: object) -> dict | None:
        if isinstance(value, dict):
            return value
        if value is None:
            return None
        return {"lower": value, "upper": value}

    alpha_response = response_interval(parameters.get("short_range_alpha"))
    lambda_response = response_interval(parameters.get("short_range_lambda_um"))
    document["candidate"]["short_range_template"] = {
        "template_id": "single_attractive_yukawa",
        "term_count": 1,
        "evidence_id": template_evidence_id,
    }
    typed_template = {
        "candidate_id": candidate["candidate_id"],
        "parameter_set_sha256": candidate["parameter_set_sha256"],
        "candidate_model_class": candidate["model_class"],
        "candidate_class_scope": candidate["class_scope"],
        "template_id": "single_attractive_yukawa",
        "term_count": 1,
        "short_range_alpha": alpha_response,
        "short_range_lambda_um": lambda_response,
    }
    row["evidence"].append(
        {
            "kind": "candidate_response_match",
            "identifier": match_evidence_id,
            "locator": "unit-test fixture",
            "claim": "Candidate apparatus response was evaluated and matched for the complete single-attractive-Yukawa prediction.",
        }
    )
    row["evidence"].append(
        {
            "kind": "candidate_yukawa_template",
            "identifier": template_evidence_id,
            "locator": "unit-test fixture",
            "claim": CANDIDATE_YUKAWA_TEMPLATE_CLAIM,
            "candidate_yukawa_template": typed_template,
        }
    )
    if alpha_response is not None and lambda_response is not None:
        row["evidence"][1]["candidate_response_match"] = {
            "candidate_id": candidate["candidate_id"],
            "parameter_set_sha256": candidate["parameter_set_sha256"],
            "reference_id": "lee_2020_single_yukawa_v3",
            "reference_sha256": "9e5620a9d70c9f97fa1594f16aaa251b32ea079bb8091a175383f14ac6dd3b06",
            "experiment": "lee_2020",
            "construction": "gaussian_window_2sigma",
            "likelihood_convention": "abs_alpha",
            "candidate_sign_convention": "positive_is_attractive",
            "candidate_template_id": "single_attractive_yukawa",
            "term_count": 1,
            "apparatus_match": "matched",
            "response_complete": True,
            "short_range_alpha": alpha_response,
            "short_range_lambda_um": lambda_response,
        }
    check["evidence_ids"] = [row["evidence"][0]["identifier"], match_evidence_id, template_evidence_id]
    if status == "unresolved":
        check["unresolved_reason"] = "interval_straddle"
    else:
        check.pop("unresolved_reason", None)
    check["box_exclusion"] = {
        "reference_id": "lee_2020_single_yukawa_v3",
        "reference_sha256": "9e5620a9d70c9f97fa1594f16aaa251b32ea079bb8091a175383f14ac6dd3b06",
        "experiment": "lee_2020",
        "construction": "gaussian_window_2sigma",
        "likelihood_convention": "abs_alpha",
        "candidate_sign_convention": "positive_is_attractive",
        "apparatus_match": "matched",
        "candidate_model_id": document["candidate"]["candidate_id"],
        "candidate_template_id": "single_attractive_yukawa",
        "match_evidence_id": match_evidence_id,
    }
    if status == "incompatible":
        document["aggregate"]["status"] = "excluded"
        document["aggregate"]["exclusion_reasons"] = [f"{row['corridor_id']}/{check['check_id']}"]
    else:
        document["aggregate"]["status"] = "unresolved"
        document["aggregate"].pop("exclusion_reasons", None)
    return row


def _rebind_short_range_parameter_digest(document: dict) -> None:
    candidate = document["candidate"]
    candidate["parameter_set_sha256"] = _parameter_digest(candidate["parameters"])
    row = next(c for c in document["corridors"] if c["corridor_id"] == "short_range_gravity")
    for evidence in row["evidence"]:
        match = evidence.get("candidate_response_match")
        if match is not None:
            match["parameter_set_sha256"] = candidate["parameter_set_sha256"]
        template = evidence.get("candidate_yukawa_template")
        if template is not None:
            template["parameter_set_sha256"] = candidate["parameter_set_sha256"]


@pytest.mark.parametrize(
    "alpha, lambda_um, expected",
    [
        (1.0, {"lower": 38.601, "upper": 100.0}, "incompatible"),
        (1.0, {"lower": 100.0, "upper": 100.0}, "incompatible"),
        (5.0, {"lower": 20.0, "upper": 20.0}, "open_not_excluded_by_bounded_window"),
        (5.0, {"lower": 20.0, "upper": 38.6}, "open_not_excluded_by_bounded_window"),
        (1.0, {"lower": 38.6, "upper": 38.6}, "open_not_excluded_by_bounded_window"),
        (5.0, {"lower": 38.6, "upper": 50.0}, "unresolved"),
        (1.0, {"lower": 100.0, "upper": 120.0}, "unresolved"),
        (1.0, {"lower": 100.001, "upper": 120.0}, "open_not_excluded_by_bounded_window"),
        (0.01, {"lower": 50.0, "upper": 50.0}, "open_not_excluded_by_bounded_window"),
        ({"lower": 0.99, "upper": 1.0}, {"lower": 50.0, "upper": 50.0}, "unresolved"),
        ({"lower": 1.0, "upper": 2.0}, {"lower": 50.0, "upper": 50.0}, "incompatible"),
        ({"lower": 0.99, "upper": 2.0}, {"lower": 38.6, "upper": 120.0}, "unresolved"),
    ],
)
def test_short_range_exclusion_requires_the_whole_yukawa_box(alpha: object, lambda_um: object, expected: str) -> None:
    document = synthetic_candidate()
    document["candidate"]["parameters"]["short_range_alpha"] = alpha
    document["candidate"]["parameters"]["short_range_lambda_um"] = lambda_um
    row = _install_yukawa_box(document, expected)
    row["checks"][0]["status"] = expected
    validate_document(document)


def test_short_range_reference_metadata_cannot_be_spoofed() -> None:
    document = synthetic_candidate()
    document["candidate"]["parameters"]["short_range_alpha"] = 1.0
    document["candidate"]["parameters"]["short_range_lambda_um"] = {"lower": 40.0, "upper": 50.0}
    row = _install_yukawa_box(document, "incompatible")
    row["checks"][0]["box_exclusion"]["construction"] = "profile_dchi2_6p17"
    with pytest.raises(ValueError, match="box outcome must be unresolved"):
        validate_document(document)


def test_short_range_box_without_complete_prediction_stays_unresolved() -> None:
    document = synthetic_candidate()
    document["candidate"]["parameters"]["short_range_lambda_um"] = None
    row = _install_yukawa_box(document, "unresolved")
    row["checks"][0]["unresolved_reason"] = "missing_prediction"
    validate_document(document)


def test_short_range_unmatched_apparatus_cannot_exclude_a_candidate() -> None:
    document = synthetic_candidate()
    document["candidate"]["parameters"]["short_range_alpha"] = 5.0
    document["candidate"]["parameters"]["short_range_lambda_um"] = 50.0
    row = _install_yukawa_box(document, "incompatible")
    row["checks"][0]["box_exclusion"]["apparatus_match"] = "unmatched"
    row["checks"][0]["box_exclusion"].pop("match_evidence_id")
    with pytest.raises(ValueError, match="box outcome must be unresolved"):
        validate_document(document)


def test_threshold_only_evidence_cannot_substitute_for_candidate_response_match() -> None:
    document = synthetic_candidate()
    document["candidate"]["parameters"]["short_range_alpha"] = 1.0
    document["candidate"]["parameters"]["short_range_lambda_um"] = 40.0
    row = _install_yukawa_box(document, "incompatible")
    match_record = next(e for e in row["evidence"] if e["identifier"] == "synthetic-short-range-match")
    match_record.pop("candidate_response_match")
    match_record["claim"] = "Threshold-only evidence; no candidate response was evaluated."
    with pytest.raises(ValueError, match="box outcome must be unresolved"):
        validate_document(document)


def test_threshold_evidence_kind_cannot_be_relabelled_as_candidate_response_match() -> None:
    document = synthetic_candidate()
    document["candidate"]["parameters"]["short_range_alpha"] = 1.0
    document["candidate"]["parameters"]["short_range_lambda_um"] = 40.0
    row = _install_yukawa_box(document, "incompatible")
    match_record = next(e for e in row["evidence"] if e["identifier"] == "synthetic-short-range-match")
    generic_threshold = row["evidence"][0]
    generic_threshold["candidate_response_match"] = match_record.pop("candidate_response_match")
    row["checks"][0]["box_exclusion"]["match_evidence_id"] = generic_threshold["identifier"]
    with pytest.raises(ValueError, match="box outcome must be unresolved"):
        validate_document(document)


def test_candidate_response_match_rejects_contradictory_unmatched_evidence_claim() -> None:
    document = synthetic_candidate()
    document["candidate"]["parameters"]["short_range_alpha"] = 1.0
    document["candidate"]["parameters"]["short_range_lambda_um"] = 40.0
    row = _install_yukawa_box(document, "incompatible")
    match_record = next(e for e in row["evidence"] if e["identifier"] == "synthetic-short-range-match")
    match_record["claim"] = "This apparatus response was unmatched; no candidate response was evaluated."
    with pytest.raises(ValueError, match="box outcome must be unresolved"):
        validate_document(document)


def test_candidate_response_match_cannot_be_reused_at_another_parameter_point() -> None:
    document = synthetic_candidate()
    document["candidate"]["parameters"]["short_range_alpha"] = 1.0
    document["candidate"]["parameters"]["short_range_lambda_um"] = 120.0
    row = _install_yukawa_box(document, "open_not_excluded_by_bounded_window")
    document["candidate"]["parameters"]["short_range_lambda_um"] = 40.0
    row["status"] = "incompatible"
    row["checks"][0]["status"] = "incompatible"
    row["checks"][0].pop("unresolved_reason", None)
    document["aggregate"]["status"] = "excluded"
    document["aggregate"]["exclusion_reasons"] = [f"{row['corridor_id']}/{row['checks'][0]['check_id']}"]
    with pytest.raises(ValueError, match="box outcome must be unresolved"):
        validate_document(document)


@pytest.mark.parametrize("template_mutation", ["missing", "multimode", "term_list"])
def test_short_range_exclusion_requires_candidate_single_term_template(template_mutation: str) -> None:
    document = synthetic_candidate()
    document["candidate"]["parameters"]["short_range_alpha"] = 1.0
    document["candidate"]["parameters"]["short_range_lambda_um"] = 40.0
    row = _install_yukawa_box(document, "incompatible")
    if template_mutation == "missing":
        document["candidate"].pop("short_range_template")
    elif template_mutation == "multimode":
        document["candidate"]["short_range_template"].update(
            {"template_id": "multiple_yukawa_terms", "term_count": 2}
        )
        row["checks"][0]["box_exclusion"]["candidate_template_id"] = "multiple_yukawa_terms"
    else:
        document["candidate"]["parameters"]["short_range_yukawa_terms"] = ["mode-1", "mode-2"]
    with pytest.raises(ValueError, match="box outcome must be unresolved"):
        validate_document(document)


@pytest.mark.parametrize(
    "terms",
    [
        [None],
        [{}],
        [{"alpha": Decimal("0.99999999999999999"), "lambda_um": 40}],
        [{"alpha": 1, "lambda_um": Decimal("100.0000000000000000001")}],
        [{"alpha": -5, "lambda_um": 40}],
        [{"alpha": 1, "lambda_um": 40, "sign": "repulsive"}],
        [{"alpha": 1, "lambda_um": 40, "lambda_units": "mm"}],
        [{"alpha": 1, "lambda_um": 40, "is_attractive": False}],
        [{"alpha": 1, "lambda_um": 40, "lambda_m": 0.04}],
    ],
)
def test_yukawa_term_list_must_match_exact_scored_coordinates(terms: object) -> None:
    document = synthetic_candidate()
    document["candidate"]["parameters"].update(
        {"short_range_alpha": 1, "short_range_lambda_um": 40, "short_range_yukawa_terms": terms}
    )
    row = _install_yukawa_box(document, "incompatible")
    _rebind_short_range_parameter_digest(document)
    with pytest.raises(ValueError, match="box outcome must be unresolved"):
        validate_document(document)


def test_one_typed_record_can_cover_template_and_response_roles() -> None:
    document = synthetic_candidate()
    document["candidate"]["parameters"].update({"short_range_alpha": 1, "short_range_lambda_um": 40})
    row = _install_yukawa_box(document, "incompatible")
    match_record = next(e for e in row["evidence"] if e["identifier"] == "synthetic-short-range-match")
    template_record = next(e for e in row["evidence"] if e["identifier"] == "synthetic-short-range-template")
    match_record["kind"] = "candidate_model_response"
    match_record["claim"] = "Candidate-specific Yukawa template and complete apparatus response were evaluated and matched."
    match_record["candidate_yukawa_template"] = template_record["candidate_yukawa_template"]
    document["candidate"]["short_range_template"]["evidence_id"] = match_record["identifier"]
    row["evidence"].remove(template_record)
    row["checks"][0]["evidence_ids"].remove("synthetic-short-range-template")
    validate_document(document)


def test_single_yukawa_term_accepts_only_registered_optional_metadata() -> None:
    document = synthetic_candidate()
    document["candidate"]["parameters"].update(
        {
            "short_range_alpha": 1,
            "short_range_lambda_um": 40,
            "short_range_yukawa_terms": [
                {
                    "alpha": 1,
                    "lambda_um": 40,
                    "sign": "attractive",
                    "sign_convention": "positive_is_attractive",
                }
            ],
        }
    )
    _install_yukawa_box(document, "incompatible")
    _rebind_short_range_parameter_digest(document)
    validate_document(document)


def test_short_range_template_evidence_must_match_candidate_class_scope() -> None:
    document = synthetic_candidate()
    document["candidate"]["parameters"].update({"short_range_alpha": 1, "short_range_lambda_um": 40})
    row = _install_yukawa_box(document, "incompatible")
    document["candidate"]["class_scope"] = "Two independently coupled Yukawa terms."
    with pytest.raises(ValueError, match="box outcome must be unresolved"):
        validate_document(document)


@pytest.mark.parametrize(
    "lambda_um",
    [
        -50.0,
        0.0,
        {"lower": -1.0, "upper": 50.0},
        {"lower": None, "upper": -10.0},
        {"lower": None, "upper": 0.0},
    ],
)
def test_short_range_nonpositive_wavelength_stays_unresolved(lambda_um: object) -> None:
    document = synthetic_candidate()
    document["candidate"]["parameters"]["short_range_alpha"] = 2.0
    document["candidate"]["parameters"]["short_range_lambda_um"] = lambda_um
    row = _install_yukawa_box(document, "unresolved")
    row["checks"][0]["unresolved_reason"] = "invalid_candidate_input"
    validate_document(document)


@pytest.mark.parametrize(
    "lambda_um",
    [
        {"lower": 80, "upper": 50},
        True,
        {"lower": 40, "upper": 50, "units": "mm"},
        [40, 50],
    ],
    ids=["inverted", "boolean", "extra-key", "list"],
)
def test_malformed_supplied_wavelength_is_rejected(lambda_um: object) -> None:
    document = synthetic_candidate()
    document["candidate"]["parameters"]["short_range_lambda_um"] = lambda_um
    row = next(c for c in document["corridors"] if c["corridor_id"] == "short_range_gravity")
    row["applicability"] = "in_scope"
    row.pop("scope_reason", None)
    row["status"] = "unresolved"
    row["checks"][0]["status"] = "unresolved"
    row["checks"][0]["unresolved_reason"] = "missing_prediction"
    document["aggregate"]["status"] = "unresolved"
    document["candidate"]["parameter_set_sha256"] = _parameter_digest(document["candidate"]["parameters"])
    with pytest.raises(ValueError, match="short_range_lambda_um must be a number or a lower/upper interval"):
        validate_document(document)


def test_all_null_wavelength_interval_remains_missing_prediction() -> None:
    document = synthetic_candidate()
    document["candidate"]["parameters"]["short_range_lambda_um"] = {"lower": None, "upper": None}
    row = next(c for c in document["corridors"] if c["corridor_id"] == "short_range_gravity")
    row["applicability"] = "in_scope"
    row.pop("scope_reason", None)
    row["status"] = "unresolved"
    row["checks"][0]["status"] = "unresolved"
    row["checks"][0]["unresolved_reason"] = "missing_prediction"
    document["aggregate"]["status"] = "unresolved"
    document["candidate"]["parameter_set_sha256"] = _parameter_digest(document["candidate"]["parameters"])
    validate_document(document)


@pytest.mark.parametrize("status", ["compatible", "incompatible"])
@pytest.mark.parametrize("input_mutation", ["missing_scope", "nonbool_scope", "missing_pair"])
def test_axiverse_decisive_status_requires_verified_stabilized_inputs(status: str, input_mutation: str) -> None:
    document = synthetic_candidate()
    owner_status = "EXCLUDED" if status == "incompatible" else "SURVIVES_DAY0"
    _install_axiverse_assessment(document, owner_status)
    parameters = document["candidate"]["parameters"]
    if input_mutation == "missing_scope":
        parameters.pop("axiverse_scope_verified")
    elif input_mutation == "nonbool_scope":
        parameters["axiverse_scope_verified"] = 1
    else:
        parameters["axiverse_subcorridors"]["bhsr"].pop("m_a_eV")
        parameters["axiverse_subcorridors"]["bhsr"].pop("f_pert_GeV")
    _rebind_axiverse_parameter_digest(document)
    with pytest.raises(ValueError, match="axiverse_fa_and_superradiance"):
        validate_document(document)


@pytest.mark.parametrize("owner_status", ["SURVIVES_DAY0", "EXCLUDED", "OPEN", "FLAGGED_FOR_FOLLOWUP"])
def test_valid_candidate_bound_axiverse_owner_result_is_accepted(owner_status: str) -> None:
    document = synthetic_candidate()
    if owner_status == "SURVIVES_DAY0":
        _install_all_axiverse_subcorridors_survive(document)
    else:
        _install_axiverse_assessment(document, owner_status)
    validate_document(document)


@pytest.mark.parametrize("subcorridor_id", ["bhsr", "qcd_cooling", "ula_structure"])
def test_non_applicable_axiverse_row_cannot_retain_physics_inputs(subcorridor_id: str) -> None:
    document = synthetic_candidate()
    _install_axiverse_assessment(document, "SURVIVES_DAY0")
    data = document["candidate"]["parameters"]["axiverse_subcorridors"][subcorridor_id]
    if subcorridor_id == "bhsr":
        data.update({"route": "direct", "m_a_eV": 2e-13, "f_pert_GeV": 1e16})
        data["applicable"] = False
        data["status"] = "NOT_APPLICABLE"
        data["scope_reason"] = "No supported BHSR route."
    elif subcorridor_id == "qcd_cooling":
        data.update({"f_a_GeV": 1e8, "qcd_model_class": "KSVZ"})
    else:
        data.update({"m_a_eV": 1e-28, "omega_a_h2": 0.05})
    _rebind_axiverse_parameter_digest(document)
    with pytest.raises(ValueError, match="cannot carry prediction or evidence fields"):
        validate_document(document)


@pytest.mark.parametrize("subcorridor_id", ["bhsr", "qcd_cooling", "ula_structure"])
def test_not_applicable_axiverse_row_cannot_upgrade_all_survivors(subcorridor_id: str) -> None:
    document = synthetic_candidate()
    _install_all_axiverse_subcorridors_survive(document)
    parameters = document["candidate"]["parameters"]
    data = parameters["axiverse_subcorridors"][subcorridor_id]
    evidence_id = data.pop("evidence_id")
    data.clear()
    data.update(
        {
            "applicable": False,
            "status": "NOT_APPLICABLE",
            "scope_reason": "No registered applicability derivation is supplied.",
        }
    )
    axis = next(c for c in document["corridors"] if c["corridor_id"] == "axiverse_fa_and_superradiance")
    axis["evidence"] = [record for record in axis["evidence"] if record["identifier"] != evidence_id]
    axis["checks"][0]["evidence_ids"].remove(evidence_id)
    _rebind_axiverse_parameter_digest(document)
    with pytest.raises(ValueError, match="candidate verdict must be unresolved"):
        validate_document(document)


def test_axiverse_status_is_replayed_from_pinned_owner_inputs() -> None:
    document = synthetic_candidate()
    _install_axiverse_assessment(document, "EXCLUDED")
    bhsr = document["candidate"]["parameters"]["axiverse_subcorridors"]["bhsr"]
    bhsr["m_a_eV"] = 1.0e-20
    bhsr["f_pert_GeV"] = 1.0e12
    _rebind_axiverse_parameter_digest(document)
    with pytest.raises(ValueError, match="pinned owner replay SURVIVES_DAY0"):
        validate_document(document)


def test_axiverse_ula_requires_a_mass_on_the_registered_table_grid() -> None:
    document = synthetic_candidate()
    _install_axiverse_assessment(document, "SURVIVES_DAY0")
    ula = document["candidate"]["parameters"]["axiverse_subcorridors"]["ula_structure"]
    ula.update({"applicable": True, "status": "SURVIVES_DAY0", "m_a_eV": 5.0e-25, "omega_a_h2": 0.001})
    ula.pop("scope_reason", None)
    _rebind_axiverse_parameter_digest(document)
    with pytest.raises(ValueError, match="candidate-specific stabilized inputs|pinned owner replay OPEN"):
        validate_document(document)


def test_axiverse_qcd_decisive_status_requires_supported_model_class() -> None:
    document = synthetic_candidate()
    _install_axiverse_assessment(document, "SURVIVES_DAY0")
    qcd = document["candidate"]["parameters"]["axiverse_subcorridors"]["qcd_cooling"]
    qcd.update({"applicable": True, "status": "SURVIVES_DAY0", "f_a_GeV": 1.0e12})
    qcd.pop("scope_reason", None)
    _rebind_axiverse_parameter_digest(document)
    with pytest.raises(ValueError, match="pinned owner replay OPEN|complete candidate-specific"):
        validate_document(document)


def test_axiverse_iib_instanton_route_requires_tau_at_least_one_over_pi() -> None:
    document = synthetic_candidate()
    _install_axiverse_assessment(document, "SURVIVES_DAY0")
    bhsr = document["candidate"]["parameters"]["axiverse_subcorridors"]["bhsr"]
    bhsr.pop("m_a_eV")
    bhsr.pop("f_pert_GeV")
    bhsr["route"] = "iib_instanton"
    bhsr["tau_a"] = 0.3
    bhsr["instanton_prefactor_GeV"] = 1.0e14
    _rebind_axiverse_parameter_digest(document)
    with pytest.raises(ValueError, match="complete candidate-specific stabilized inputs"):
        validate_document(document)

    bhsr["tau_a"] = 0.31830988618379067153776752674502872406891929148092
    _rebind_axiverse_parameter_digest(document)
    bhsr["status"] = "OPEN"
    row = next(c for c in document["corridors"] if c["corridor_id"] == "axiverse_fa_and_superradiance")
    row["status"] = "unresolved"
    check = row["checks"][0]
    check["status"] = "unresolved"
    check["unresolved_reason"] = "owner_screen_open"
    check["axiverse_assessment"]["status"] = "OPEN"
    document["aggregate"]["status"] = "unresolved"
    for evidence in row["evidence"]:
        candidate_screen = evidence.get("candidate_axiverse_screen")
        if candidate_screen is not None:
            candidate_screen["status"] = "OPEN"
    _rebind_axiverse_parameter_digest(document)
    validate_document(document)


@pytest.mark.parametrize("status", ["compatible", "incompatible"])
def test_axiverse_generic_comparison_cannot_bypass_owner_binding(status: str) -> None:
    document = synthetic_candidate()
    row = next(c for c in document["corridors"] if c["corridor_id"] == "axiverse_fa_and_superradiance")
    row["applicability"] = "in_scope"
    row.pop("scope_reason", None)
    row["status"] = status
    check = row["checks"][0]
    check["status"] = status
    check["comparison"] = {
        "lhs": 2.0 if status == "incompatible" else 0.5,
        "operator": "<=",
        "rhs": 1.0,
        "unit": "synthetic",
        "interpretation": "Generic synthetic comparison cannot replace the owner screen.",
        "quantity": "synthetic_axiverse_value",
        "threshold_label": "synthetic_axiverse_bound",
        "candidate_label": "synthetic_axiverse_bound",
    }
    if status == "incompatible":
        document["aggregate"]["status"] = "excluded"
        document["aggregate"]["exclusion_reasons"] = [f"{row['corridor_id']}/{check['check_id']}"]
    with pytest.raises(ValueError, match="all three owner subcorridor records"):
        validate_document(document)


def test_axiverse_candidate_without_stabilized_inputs_remains_unresolved() -> None:
    document = synthetic_candidate()
    row = next(c for c in document["corridors"] if c["corridor_id"] == "axiverse_fa_and_superradiance")
    row["applicability"] = "unknown"
    row["status"] = "unresolved"
    row.pop("scope_reason", None)
    row["scope"] = "Candidate-specific stabilized axion inputs are not available."
    row["checks"][0]["status"] = "unresolved"
    row["checks"][0]["unresolved_reason"] = "missing_stabilized_inputs"
    document["aggregate"]["status"] = "unresolved"
    validate_document(document)


@pytest.mark.parametrize("corridor_id", sorted(CORRIDOR_IDS))
@pytest.mark.parametrize("exact", [False, True], ids=["legacy", "exact"])
@pytest.mark.parametrize("typed_payload_only", [False, True], ids=["typed-kind", "hidden-payload"])
def test_candidate_screen_registry_entries_must_be_linked_and_axiverse_local(
    corridor_id: str, exact: bool, typed_payload_only: bool
) -> None:
    document = synthetic_candidate()
    _install_axiverse_assessment(document, "OPEN")
    cloned_record = _clone_candidate_screen_record(
        document,
        f"orphan-screen:{corridor_id}:{exact}:{typed_payload_only}",
        exact=exact,
        typed_payload_only=typed_payload_only,
    )
    target = next(row for row in document["corridors"] if row["corridor_id"] == corridor_id)
    target["evidence"].append(cloned_record)

    with pytest.raises(ValueError, match="candidate axiverse screen evidence"):
        validate_document(document)


@pytest.mark.parametrize(
    "corridor_id",
    sorted(CORRIDOR_IDS - {"axiverse_fa_and_superradiance"}),
)
@pytest.mark.parametrize("exact", [False, True], ids=["legacy", "exact"])
@pytest.mark.parametrize("typed_payload_only", [False, True], ids=["typed-kind", "hidden-payload"])
def test_candidate_screen_links_are_rejected_from_foreign_corridors(
    corridor_id: str, exact: bool, typed_payload_only: bool
) -> None:
    document = synthetic_candidate()
    axis = _install_axiverse_assessment(document, "OPEN")
    screen_id = f"foreign-screen:{corridor_id}:{exact}:{typed_payload_only}"
    cloned_record = _clone_candidate_screen_record(
        document, screen_id, exact=exact, typed_payload_only=typed_payload_only
    )
    target = next(row for row in document["corridors"] if row["corridor_id"] == corridor_id)
    target["evidence"].append(cloned_record)
    target["checks"][0]["evidence_ids"].append(screen_id)

    with pytest.raises(ValueError, match="candidate axiverse screen evidence"):
        validate_document(document)


@pytest.mark.parametrize(
    ("corridor_id", "purpose"),
    [
        (corridor_id, purpose)
        for corridor_id in sorted(CORRIDOR_IDS)
        for purpose in ("current_exclusion", "future_sensitivity")
        if corridor_id != "axiverse_fa_and_superradiance" or purpose != "current_exclusion"
    ],
)
def test_axiverse_assessment_is_limited_to_axiverse_current_exclusion(
    corridor_id: str, purpose: str
) -> None:
    document = synthetic_candidate()
    axis = _install_axiverse_assessment(document, "OPEN")
    current_check = axis["checks"][0]
    forged_assessment = deepcopy(current_check["axiverse_assessment"])
    forged_assessment["candidate_id"] = "UNRELATED-CANDIDATE"

    target = next(row for row in document["corridors"] if row["corridor_id"] == corridor_id)
    if purpose == "current_exclusion":
        target["checks"][0]["axiverse_assessment"] = forged_assessment
    else:
        evidence_ids = [target["evidence"][0]["identifier"]]
        if corridor_id == "axiverse_fa_and_superradiance":
            evidence_ids.append(current_check["evidence_ids"][-1])
        target["checks"].append(_future_sensitivity_check(evidence_ids, forged_assessment))

    with pytest.raises(ValueError, match="axiverse_assessment is only valid"):
        validate_document(document)


@pytest.mark.parametrize("insert_before_current", [False, True], ids=["after-anchor", "before-anchor"])
def test_future_check_may_reuse_only_the_validated_current_screen(
    insert_before_current: bool,
) -> None:
    document = synthetic_candidate()
    axis = _install_axiverse_assessment(document, "OPEN")
    current_check = axis["checks"][0]
    future_check = _future_sensitivity_check(
        [axis["evidence"][0]["identifier"], current_check["evidence_ids"][-1]]
    )
    if insert_before_current:
        axis["checks"].insert(0, future_check)
    else:
        axis["checks"].append(future_check)

    validate_document(document)


def test_check_linked_candidate_screen_still_requires_assessment_when_both_containers_are_absent() -> None:
    document = synthetic_candidate()
    axis = _install_axiverse_assessment(document, "OPEN")
    axis["checks"][0].pop("axiverse_assessment")
    document["candidate"]["parameters"].pop("axiverse_subcorridors")

    with pytest.raises(ValueError, match="all three owner subcorridor records"):
        validate_document(document)


def test_raw_json_short_range_contacts_preserve_decimal_precision() -> None:
    def bind_raw_candidate_response(document: dict) -> None:
        candidate = document["candidate"]
        candidate["parameter_set_sha256"] = _parameter_digest(candidate["parameters"])
        short_row = next(c for c in document["corridors"] if c["corridor_id"] == "short_range_gravity")
        box = short_row["checks"][0]["box_exclusion"]
        candidate_match = next(
            e["candidate_response_match"]
            for e in short_row["evidence"]
            if e["identifier"] == box["match_evidence_id"]
        )
        candidate_match["parameter_set_sha256"] = candidate["parameter_set_sha256"]
        for key in ("short_range_alpha", "short_range_lambda_um"):
            value = candidate["parameters"][key]
            interval = value if isinstance(value, dict) else {"lower": value, "upper": value}
            candidate_match[key] = interval
        template_record = next(
            e["candidate_yukawa_template"]
            for e in short_row["evidence"]
            if "candidate_yukawa_template" in e
        )
        template_record["parameter_set_sha256"] = candidate["parameter_set_sha256"]
        template_record["short_range_alpha"] = candidate_match["short_range_alpha"]
        template_record["short_range_lambda_um"] = candidate_match["short_range_lambda_um"]

    alpha_document = synthetic_candidate()
    alpha_document["candidate"]["parameters"]["short_range_alpha"] = 0.5
    alpha_document["candidate"]["parameters"]["short_range_lambda_um"] = 50.0
    _install_yukawa_box(alpha_document, "open_not_excluded_by_bounded_window")
    alpha_payload = json.dumps(alpha_document, separators=(",", ":"))
    alpha_payload = alpha_payload.replace('"short_range_alpha":0.5', '"short_range_alpha":0.99999999999999999')
    alpha_raw_document = strict_json_loads(alpha_payload)
    bind_raw_candidate_response(alpha_raw_document)
    validate_document(alpha_raw_document)

    lambda_document = synthetic_candidate()
    lambda_document["candidate"]["parameters"]["short_range_alpha"] = 1.0
    lambda_document["candidate"]["parameters"]["short_range_lambda_um"] = 100.1
    _install_yukawa_box(lambda_document, "open_not_excluded_by_bounded_window")
    lambda_payload = json.dumps(lambda_document, separators=(",", ":"))
    lambda_payload = lambda_payload.replace('"short_range_lambda_um":100.1', '"short_range_lambda_um":100.000000000000001')
    lambda_raw_document = strict_json_loads(lambda_payload)
    bind_raw_candidate_response(lambda_raw_document)
    validate_document(lambda_raw_document)


def test_owner_raw_json_boundary_fixtures_match_box_statuses() -> None:
    fixture_path = HERE / "short_range_raw_json_fixtures.json"
    fixtures = strict_json_loads(fixture_path.read_text(encoding="utf-8"))
    status_map = {
        "contained": "incompatible",
        "partial_overlap": "unresolved",
        "disjoint": "open_not_excluded_by_bounded_window",
    }
    assert len(fixtures["cases"]) == 7
    for case in fixtures["cases"]:
        candidate_box = strict_json_loads(case["raw_case"])
        assert candidate_box["model"] == "single_yukawa"
        alpha_low, alpha_high = candidate_box["alpha"]
        lambda_low, lambda_high = candidate_box["range_um"]
        document = synthetic_candidate()
        document["candidate"]["parameters"]["short_range_alpha"] = {
            "lower": alpha_low,
            "upper": alpha_high,
        }
        document["candidate"]["parameters"]["short_range_lambda_um"] = {
            "lower": lambda_low,
            "upper": lambda_high,
        }
        expected_status = status_map[case["box_relation"]]
        row = _install_yukawa_box(document, expected_status)
        row["checks"][0]["status"] = expected_status
        if expected_status == "unresolved":
            row["checks"][0]["unresolved_reason"] = "interval_straddle"
        validate_document(document)


def test_calcite_twelve_box_fixtures_match_registered_rule() -> None:
    fixture_path = HERE / "short_range_box_fixtures.json"
    fixtures = strict_json_loads(fixture_path.read_text(encoding="utf-8"))
    status_map = {
        "contained": "incompatible",
        "partial_overlap": "unresolved",
        "disjoint": "open_not_excluded_by_bounded_window",
    }
    assert len(fixtures["cases"]) == 12
    for case in fixtures["cases"]:
        alpha_low, alpha_high = case["alpha"]
        lambda_low, lambda_high = case["range_um"]
        document = synthetic_candidate()
        document["candidate"]["parameters"]["short_range_alpha"] = {
            "lower": alpha_low,
            "upper": alpha_high,
        }
        document["candidate"]["parameters"]["short_range_lambda_um"] = {
            "lower": lambda_low,
            "upper": lambda_high,
        }
        expected_status = status_map[case["expected"]]
        row = _install_yukawa_box(document, expected_status)
        row["checks"][0]["status"] = expected_status
        if expected_status == "unresolved":
            row["checks"][0]["unresolved_reason"] = "interval_straddle"
        validate_document(document)


def test_short_range_label_mismatch_is_rejected() -> None:
    document = synthetic_candidate()
    row = next(c for c in document["corridors"] if c["corridor_id"] == "short_range_gravity")
    row["applicability"] = "in_scope"
    row["status"] = "unresolved"
    check = row["checks"][0]
    check["status"] = "unresolved"
    check["unresolved_reason"] = "template_scope"
    check["comparison"] = {
        "lhs": 1.0,
        "operator": "<=",
        "rhs": 0.877,
        "unit": "dimensionless",
        "interpretation": "Synthetic label-mismatch fixture.",
        "quantity": "alpha",
        "threshold_label": "abs_alpha",
        "candidate_label": "signed_positive",
    }
    with pytest.raises(ValueError, match="labels must match"):
        validate_document(document)


def test_unlabeled_bound_is_rejected() -> None:
    document = synthetic_candidate()
    row = next(c for c in document["corridors"] if c["corridor_id"] == "short_range_gravity")
    check = row["checks"][0]
    check["comparison"] = {
        "lhs": 1.0,
        "operator": "<=",
        "rhs": 0.877,
        "unit": "dimensionless",
        "interpretation": "Synthetic unlabeled-bound fixture.",
        "quantity": "alpha",
        "candidate_label": "abs_alpha",
    }
    with pytest.raises(ValueError, match="schema validation failed"):
        validate_document(document)


def test_short_range_negative_alpha_stays_unresolved_without_exception() -> None:
    document = synthetic_candidate()
    document["candidate"]["parameters"]["short_range_alpha"] = -1.0
    row = next(c for c in document["corridors"] if c["corridor_id"] == "short_range_gravity")
    row["applicability"] = "unknown"
    row["status"] = "unresolved"
    row["checks"][0]["status"] = "unresolved"
    row["checks"][0]["unresolved_reason"] = "template_scope"
    row["checks"][0].pop("comparison", None)
    document["aggregate"]["status"] = "unresolved"
    validate_document(document)

    row["applicability"] = "in_scope"
    row["status"] = "compatible"
    check = row["checks"][0]
    check["status"] = "compatible"
    check["comparison"] = {
        "lhs": 1.0,
        "operator": "<=",
        "rhs": 2.0,
        "unit": "dimensionless",
        "interpretation": "Synthetic bound mutation.",
        "quantity": "alpha",
        "threshold_label": "abs_alpha",
        "candidate_label": "abs_alpha",
    }
    with pytest.raises(ValueError, match="non-positive or sign-uncertain"):
        validate_document(document)


@pytest.mark.parametrize(
    "interval, expected",
    [
        ({"lower": 6.0e33, "upper": 7.0e33}, "compatible"),
        ({"lower": 5.0e33, "upper": 5.8e33}, "incompatible"),
        ({"lower": 5.0e33, "upper": 5.9e33}, "unresolved"),
        ({"lower": 5.9e33, "upper": 5.9e33}, "unresolved"),
        ({"lower": 5.0e33, "upper": 6.0e33}, "unresolved"),
    ],
)
def test_proton_lifetime_interval_uses_both_endpoints(interval: dict, expected: str) -> None:
    document = synthetic_candidate()
    row = next(c for c in document["corridors"] if c["corridor_id"] == "proton_decay")
    row["status"] = expected
    check = row["checks"][0]
    check["check_id"] = "current_sk_p_to_nubar_k_partial_lifetime"
    check["status"] = expected
    if expected == "unresolved":
        check["unresolved_reason"] = "boundary_equality" if interval["upper"] == 5.9e33 else "interval_straddle"
    check["comparison"] = {
        "lhs": interval,
        "operator": ">",
        "rhs": 5.9e33,
        "unit": "years",
        "interpretation": "The full candidate partial-lifetime interval must exceed the current lower limit.",
        "quantity": "partial_lifetime_tau_over_B",
        "threshold_label": "superk_90cl_p_to_nu_bar_K_plus",
        "candidate_label": "superk_90cl_p_to_nu_bar_K_plus",
    }
    if expected == "incompatible":
        document["aggregate"]["status"] = "excluded"
        document["aggregate"]["exclusion_reasons"] = [f"{row['corridor_id']}/{check['check_id']}"]
    elif expected == "unresolved":
        document["aggregate"]["status"] = "unresolved"
    validate_document(document)


def test_reversed_candidate_interval_is_rejected() -> None:
    document = synthetic_candidate()
    row = next(c for c in document["corridors"] if c["corridor_id"] == "proton_decay")
    row["status"] = "unresolved"
    check = row["checks"][0]
    check["status"] = "unresolved"
    check["unresolved_reason"] = "missing_prediction"
    check["comparison"] = {
        "lhs": {"lower": 7.0e33, "upper": 5.0e33},
        "operator": ">",
        "rhs": 5.9e33,
        "unit": "years",
        "interpretation": "Malformed interval mutation.",
        "quantity": "partial_lifetime_tau_over_B",
        "threshold_label": "superk_90cl_p_to_nu_bar_K_plus",
        "candidate_label": "superk_90cl_p_to_nu_bar_K_plus",
    }
    document["aggregate"]["status"] = "unresolved"
    with pytest.raises(ValueError, match="lower bound exceeds upper bound"):
        validate_document(document)


def test_known_threshold_without_candidate_prediction_stays_unresolved() -> None:
    document = json.loads((HERE / "template.json").read_text(encoding="utf-8"))
    row = document["corridors"][0]
    row["applicability"] = "in_scope"
    row["scope"] = "The two proton channels apply, but the candidate prediction is absent."
    row["evidence"].append(
        {
            "kind": "peer_artifact",
            "identifier": "synthetic-current-limit-source",
            "locator": "unit-test fixture",
            "claim": "Synthetic threshold source; no proton lifetime prediction is supplied.",
        }
    )
    check = row["checks"][0]
    check["evidence_ids"] = ["synthetic-current-limit-source"]
    check["comparison"] = {
        "lhs": None,
        "operator": ">",
        "rhs": 2.4e34,
        "unit": "years",
        "interpretation": "Candidate partial lifetime must exceed the current lower limit.",
        "quantity": "partial_lifetime_tau_over_B",
        "threshold_label": "superk_90cl_p_to_e_plus_pi0",
    }
    validate_document(document)


def test_thermal_contact_with_strict_ceiling_stays_unresolved() -> None:
    document = synthetic_candidate()
    row = next(c for c in document["corridors"] if c["corridor_id"] == "thermal_axiverse_delta_neff")
    row["status"] = "unresolved"
    check = row["checks"][0]
    check["status"] = "unresolved"
    check["unresolved_reason"] = "boundary_equality"
    check["comparison"] = {
        "lhs": 0.17,
        "operator": ">",
        "rhs": 0.17,
        "unit": "delta_N_eff",
        "interpretation": "Thermal contribution must strictly exceed the ceiling to exclude.",
        "quantity": "delta_N_eff",
        "threshold_label": "act_dr6_95_positive_excess_ceiling",
        "candidate_label": "act_dr6_95_positive_excess_ceiling",
    }
    document["aggregate"]["status"] = "unresolved"
    validate_document(document)


def test_rule_coverage_gap_does_not_become_day0_compatibility() -> None:
    document = synthetic_candidate()
    row = next(c for c in document["corridors"] if c["corridor_id"] == "short_range_gravity")
    document["candidate"]["parameters"]["short_range_alpha"] = 0.5
    document["candidate"]["parameters"]["short_range_lambda_um"] = 120.0
    row = _install_yukawa_box(document, "open_not_excluded_by_bounded_window")
    check = row["checks"][0]
    check["status"] = "open_not_excluded_by_bounded_window"
    validate_document(document)

    row["status"] = "compatible"
    document["aggregate"]["status"] = "survives_day0"
    with pytest.raises(ValueError, match="compatible corridor needs"):
        validate_document(document)


def test_mutation_missing_required_evidence_is_rejected() -> None:
    document = synthetic_candidate()
    document["corridors"][0]["checks"][0].pop("evidence_ids")
    with pytest.raises(ValueError, match="schema validation failed"):
        validate_document(document)


def test_mutation_cannot_mark_a_corridor_optional() -> None:
    document = synthetic_candidate()
    document["corridors"][0]["required"] = False
    with pytest.raises(ValueError, match="schema validation failed"):
        validate_document(document)


def test_mutation_duplicate_corridor_is_rejected() -> None:
    document = synthetic_candidate()
    document["corridors"][1]["corridor_id"] = document["corridors"][0]["corridor_id"]
    with pytest.raises(ValueError, match="exactly once"):
        validate_document(document)


def test_mutation_unresolved_rows_cannot_claim_survival() -> None:
    document = json.loads((HERE / "template.json").read_text(encoding="utf-8"))
    document["aggregate"]["status"] = "survives_day0"
    with pytest.raises(ValueError, match="must be unresolved"):
        validate_document(document)


def test_mutation_unresolved_check_cannot_hide_failed_comparison() -> None:
    document = synthetic_candidate()
    check = document["corridors"][0]["checks"][0]
    check["status"] = "unresolved"
    check["unresolved_reason"] = "boundary_equality"
    check["comparison"]["lhs"] = 3.0
    with pytest.raises(ValueError, match="semantic validation failed"):
        validate_document(document)


def test_supported_failed_corridor_produces_excluded_result() -> None:
    document = synthetic_candidate()
    row = document["corridors"][0]
    row["status"] = "incompatible"
    check = row["checks"][0]
    check["status"] = "incompatible"
    check["comparison"]["lhs"] = 3.0
    document["aggregate"]["status"] = "excluded"
    document["aggregate"]["exclusion_reasons"] = [f"{row['corridor_id']}/{check['check_id']}"]
    validate_document(document)


@pytest.mark.parametrize(
    "field,value,error",
    [
        ("candidate_id", "REPLACE_WITH_LINK3_CANDIDATE_ID", "non-placeholder candidate_id"),
        ("candidate_id", "  REPLACE_WITH_LINK3_CANDIDATE_ID", "non-placeholder candidate_id"),
        ("model_class", "REPLACE_WITH_SCOPED_MODEL_CLASS", "non-placeholder model_class"),
        ("class_scope", "State the parameter region and assumptions this candidate represents.", "candidate-specific class_scope"),
    ],
)
def test_decisive_aggregate_rejects_placeholder_candidate_identity(field: str, value: str, error: str) -> None:
    document = synthetic_candidate()
    document["candidate"][field] = value
    with pytest.raises(ValueError, match=error):
        validate_document(document)


def test_decisive_aggregate_recomputes_candidate_parameter_digest() -> None:
    document = synthetic_candidate()
    document["candidate"]["parameter_set_sha256"] = "0" * 64
    with pytest.raises(ValueError, match="parameter_set_sha256 must match"):
        validate_document(document)


@pytest.mark.parametrize(
    ("field", "payload"),
    [
        (
            "bhsr_rows",
            [{"m_a_eV": "6.5e-13", "f_pert_GeV": "1e16"}],
        ),
        (
            "bhsr_rows",
            [
                {"m_a_eV": "6.5e-13", "f_pert_GeV": "1e16"},
                {"kind": "summary", "n_modes": 73},
            ],
        ),
        (
            "bhsr_rows",
            [{"mass_eV": "6.5e-13", "f_a_GeV": "1e16"}],
        ),
        (
            "bhsr_table",
            {
                "72": {"m_eV": "6.5e-13", "f_GeV": "1e16"},
                "73": {"m_a_eV": "1e-12", "f_pert_GeV": "1e16"},
            },
        ),
        (
            "axions",
            [
                {"mass_eV": "6.5e-13", "f_a_GeV": "1e16"},
                {"m_a_eV": "1e-12", "f_pert_GeV": "1e16"},
            ],
        ),
        (
            "axions",
            [{"mass_eV": "6.5e-13", "f_a_GeV": "1e16"}],
        ),
        (
            "payload",
            {"records": [{"mass": "6.5e-13", "f_a": "1e16"}]},
        ),
        (
            "mode_a",
            [{"mass": "6.5e-13", "coupling_GeV": "1e16"}],
        ),
        (
            "payload",
            {
                "records": [
                    {
                        "mode_id": 72,
                        "mass": "6.5e-13",
                        "coupling_GeV": "1e16",
                    }
                ]
            },
        ),
        (
            "axion_data",
            {
                "records": [
                    {
                        "species": "neutrino",
                        "mass_eV": "6.5e-13",
                        "coupling_GeV": "1e16",
                    }
                ]
            },
        ),
        (
            "payload",
            {
                "records": [
                    {
                        "masses": {"m_eV": "6.5e-13"},
                        "couplings": {"f_a_GeV": "1e16"},
                    }
                ]
            },
        ),
        (
            "payload",
            {
                "records": [
                    {
                        "masses": [{"mass_eV": "6.5e-13"}],
                        "couplings": [{"f_pert_GeV": "1e16"}],
                    }
                ]
            },
        ),
        (
            "neutrino_fit",
            {
                "records": [
                    {
                        "species": "neutrino",
                        "m_a_eV": "6.5e-13",
                        "f_pert_GeV": "1e16",
                    }
                ]
            },
        ),
        (
            "fields",
            {"ma_eV": "6.5e-13", "fa_GeV": "1e16"},
        ),
        (
            "bhsr_mode_ledger",
            {"columns": ["m_a_eV", "f_pert_GeV"], "rows": [["6.5e-13", "1e16"]]},
        ),
        (
            "bhsr_mode_ledger",
            "b8b_73mode_bhsr_ledger.json",
        ),
        (
            "bhsr_rows",
            [{"m_a_GeV": "6.5e-22", "f_a_GeV": "1e16"}],
        ),
        (
            "bhsr_grid",
            {"masses_eV": ["6.5e-13", "1e-12"], "couplings_GeV": ["1e16", "1e16"]},
        ),
        (
            "payload",
            {
                "mode_1": {
                    "tau_a": "50",
                    "instanton": {"instanton_prefactor_GeV": "1e16"},
                }
            },
        ),
        (
            "payload",
            {"tau_a": "50", "sub": {"instanton_prefactor_GeV": "1e16"}},
        ),
        (
            "payload",
            {
                "mode_a": {"mass": "6.5e-13", "coupling_GeV": "1e16"},
                "mode_b": {"mass": "7.0e-13", "coupling_GeV": "2e16"},
            },
        ),
        (
            "payload",
            {"f_pert_GeV": "1e16", "modes": [{"m_a_eV": "6.5e-13"}]},
        ),
        (
            "payload",
            {"mass": {"eV": "6.5e-13"}, "coupling": {"f_pert_GeV": "1e16"}},
        ),
        (
            "axiverse_inputs",
            {"log10_m_a_eV": "-12", "log10_f_a_GeV": "16"},
        ),
        (
            "axiverse_inputs",
            {"masses_eV": ["6.5e-13"], "decay_constants_GeV": ["1e16"]},
        ),
        (
            "bhsr_mode_ledger",
            [
                {"tau_a": "27", "instanton_prefactor_GeV": "1e16"},
                {"tau_a": "31", "instanton_prefactor_GeV": "1e16"},
            ],
        ),
    ],
    ids=[
        "singleton-row", "mixed-rows", "fa-alias", "dict-of-dicts", "neutral-axions",
        "singleton-neutral-axions", "neutral-nested-record", "ma-fa-alias", "ledger-columns",
        "single-mode-list", "mode-id-record", "species-does-not-mask-axion-context",
        "nested-plural-wrapper", "nested-plural-list-wrapper", "strong-axion-fields-ignore-species-label",
        "ledger-path-string", "ma-gev-fa-alias", "plural-columnar-alias", "split-tau-instanton-row",
        "split-tau-instanton-parent", "named-mode-dicts", "parent-child-row",
        "split-nested-fields", "log10-fields", "columnar-fields", "tau-instanton",
    ],
)
def test_surviving_aggregate_rejects_unreplayed_bhsr_mode_shapes(field: str, payload: object) -> None:
    document = synthetic_candidate()
    parameters = document["candidate"]["parameters"]
    parameters[field] = payload
    document["candidate"]["parameter_set_sha256"] = _parameter_digest(parameters)
    with pytest.raises(ValueError, match="survives_day0 aggregate cannot include an unreplayed BHSR mode ledger"):
        validate_document(document)


@pytest.mark.parametrize(
    "row",
    [
        {
            "masses": {"mass_eV": "6.5e-13"},
            "coupling": {"f_pert_GeV": "1e16"},
        },
        {
            "mass": {"m_eV": "6.5e-13"},
            "couplings": {"f_a_GeV": "1e16"},
        },
        {
            "Masses": {"mass_eV": "6.5e-13"},
            "COUPLINGS": {"f_pert_GeV": "1e16"},
        },
        {
            "Masses": {"mass_eV": "6.5e-13"},
            "Couplings": {"f_pert_GeV": "1e16"},
            "masses": {},
            "couplings": {},
        },
        {
            "masses": {},
            "couplings": {},
            "MASSES": [{"m_eV": "6.5e-13"}],
            "COUPLINGS": [{"f_a_GeV": "1e16"}],
        },
        {
            "mass": [{"mass_eV": "6.5e-13"}],
            "coupling": [{"f_pert_GeV": "1e16"}],
        },
    ],
    ids=[
        "plural-mass-singular-coupling",
        "singular-mass-plural-coupling",
        "mixed-case-dict-wrappers",
        "populated-before-empty-aliases",
        "empty-before-populated-aliases",
        "singular-list-wrappers",
    ],
)
def test_same_row_mass_and_coupling_wrappers_are_scanned(row: dict) -> None:
    document = synthetic_candidate()
    document["candidate"]["parameters"]["payload"] = {"records": [row]}
    document["candidate"]["parameter_set_sha256"] = _parameter_digest(
        document["candidate"]["parameters"]
    )
    with pytest.raises(ValueError, match="survives_day0 aggregate cannot include an unreplayed BHSR mode ledger"):
        validate_document(document)


def test_summary_named_mass_and_coupling_children_are_not_pooled() -> None:
    document = synthetic_candidate()
    document["candidate"]["parameters"]["payload"] = {
        "records": [
            {
                "mass_summary": {"mass_eV": "0.05"},
                "coupling_summary": {"f_pert_GeV": "1e16"},
            }
        ]
    }
    document["candidate"]["parameter_set_sha256"] = _parameter_digest(
        document["candidate"]["parameters"]
    )
    validate_document(document)


@pytest.mark.parametrize(
    ("field", "payload"),
    [
        (
            "axion_data",
            {"records": [{"mass_eV": "6.5e-13", "coupling": "1e16"}]},
        ),
        (
            "axiverse_inputs",
            {"masses": "6.5e-13", "coupling_GeV": "1e16"},
        ),
        (
            "axion_data",
            {"records": [{"mass_eV": "6.5e-13", "couplings": "1e16"}]},
        ),
        (
            "axion_data",
            {"records": [{"mass_eV": "6.5e-13", "couplings_GeV": "1e16"}]},
        ),
    ],
    ids=[
        "scalar-coupling-in-axion-record",
        "scalar-masses-alias-in-axiverse-inputs",
        "scalar-plural-coupling-in-axion-record",
        "scalar-plural-unit-coupling-in-axion-record",
    ],
)
def test_scalar_wrapper_leaves_are_scanned_in_axion_context(field: str, payload: object) -> None:
    document = synthetic_candidate()
    parameters = document["candidate"]["parameters"]
    parameters[field] = payload
    document["candidate"]["parameter_set_sha256"] = _parameter_digest(parameters)
    with pytest.raises(ValueError, match="survives_day0 aggregate cannot include an unreplayed BHSR mode ledger"):
        validate_document(document)


def test_weak_coupling_aliases_do_not_classify_neutral_tables() -> None:
    document = synthetic_candidate()
    parameters = document["candidate"]["parameters"]
    parameters["payload"] = {
        "records": [{"mass_eV": "0.05", "coupling": "1e16"}]
    }
    parameters["neutrino_fit"] = {
        "records": [{"mass_eV": "0.05", "couplings_GeV": "1e16"}]
    }
    document["candidate"]["parameter_set_sha256"] = _parameter_digest(parameters)
    validate_document(document)


@pytest.mark.parametrize(
    "parameters",
    [
        {"payload": {"records": [{"m_a_eV": "6.5e-13", "coupling_GeV": "1e16"}]}},
        {"payload": {"records": [{"m_a_eV": "6.5e-13", "couplings_GeV": "1e16"}]}},
        {
            "payload": {
                "records": [
                    {"masses": [{"m_a_eV": "6.5e-13"}], "coupling_GeV": "1e16"}
                ]
            }
        },
        {
            "payload": {
                "records": [
                    {"mass_eV": "6.5e-13", "couplings": [{"f_pert_GeV": "1e16"}]}
                ]
            }
        },
        {
            "payload": {
                "records": [
                    {"masses": "6.5e-13", "couplings": [{"f_pert_GeV": "1e16"}]}
                ]
            }
        },
        {
            "axion_data": {
                "records": [
                    {"masses": [{"mass_eV": "6.5e-13"}], "coupling": "1e16"}
                ]
            }
        },
        {
            "axion_data": {
                "records": [
                    {"masses": "6.5e-13", "couplings": [{"f_pert_GeV": "1e16"}]}
                ]
            }
        },
        {
            "payload": {
                "masses_eV": ["6.5e-13"],
                "records": [{"f_pert_GeV": "1e16"}],
            }
        },
        {
            "payload": {
                "m_a_eV": "6.5e-13",
                "records": [{"coupling_GeV": "1e16"}],
            }
        },
        {
            "payload": {
                "coupling_GeV": "1e16",
                "records": [{"m_a_eV": "6.5e-13"}],
            }
        },
        {
            "payload": {
                "couplings_GeV": "1e16",
                "records": [{"m_a_eV": "6.5e-13"}],
            }
        },
        {
            "payload": {
                "Coupling-GeV": None,
                "coupling_GeV": "1e16",
                "records": [{"m_a_eV": "6.5e-13"}],
            }
        },
        {
            "payload": {
                "coupling_GeV": "1e16",
                "Coupling-GeV": None,
                "records": [{"m_a_eV": "6.5e-13"}],
            }
        },
        {
            "payload": {
                "coupling": "1e16",
                "records": [{"m_a_eV": "6.5e-13"}],
            }
        },
        {
            "payload": {
                "couplings": "1e16",
                "records": [{"m_a_eV": "6.5e-13"}],
            }
        },
        {
            "payload": {
                "coupling_GeV": "1e16",
                "rows": {"0": {"m_a_eV": "6.5e-13"}},
            }
        },
        {
            "payload": {
                "coupling_GeV": "1e16",
                "axion_data": {"mass_eV": "6.5e-13"},
            }
        },
        {
            "payload": {
                "coupling_GeV": "1e16",
                "records": {"records": [{"params": {"m_a_eV": "6.5e-13"}}]},
            }
        },
        {
            "payload": {
                "coupling_GeV": "1e16",
                "records": [{"params": {"m_a_eV": "6.5e-13"}}],
            }
        },
    ],
    ids=[
        "explicit-axion-mass-plus-singular-weak-coupling",
        "explicit-axion-mass-plus-plural-weak-coupling",
        "wrapped-axion-mass-plus-weak-coupling",
        "mixed-weak-mass-and-strong-coupling-wrapper",
        "mixed-scalar-mass-and-strong-coupling-wrapper",
        "axion-context-list-mass-and-scalar-coupling",
        "axion-context-scalar-mass-and-list-coupling",
        "inherited-masses-ev-plus-strong-child-coupling",
        "inherited-axion-mass-plus-weak-child-coupling",
        "parent-singular-unit-coupling-plus-axion-child",
        "parent-plural-unit-coupling-plus-axion-child",
        "non-null-coupling-survives-null-case-collision",
        "non-null-coupling-survives-reversed-null-case-collision",
        "parent-scalar-coupling-plus-axion-child",
        "parent-scalar-couplings-plus-axion-child",
        "parent-coupling-with-indexed-row-map",
        "parent-coupling-with-axion-data-dict",
        "parent-coupling-with-nested-collection-path",
        "parent-coupling-with-nested-mass-in-row",
    ],
)
def test_axion_mass_coupling_pairs_are_checked_within_rows_and_immediate_collections(
    parameters: dict,
) -> None:
    document = synthetic_candidate()
    candidate_parameters = document["candidate"]["parameters"]
    candidate_parameters.update(parameters)
    document["candidate"]["parameter_set_sha256"] = _parameter_digest(candidate_parameters)
    with pytest.raises(ValueError, match="survives_day0 aggregate cannot include an unreplayed BHSR mode ledger"):
        validate_document(document)


@pytest.mark.parametrize(
    "payload",
    [
        {"records": [{"m_a_eV": "6.5e-13", "f_GeV": "1e16"}]},
        {"coupling_GeV": "1e16", "records": [{"mass_eV": "0.05"}]},
        {"coupling_GeV": None, "records": [{"m_a_eV": "6.5e-13"}]},
        {
            "coupling_GeV": "1e16",
            "axiverse_axion_note": {"mass_eV": "6.5e-13"},
        },
        {
            "coupling_GeV": "1e16",
            "group": {"records": [{"m_a_eV": "6.5e-13"}]},
        },
        {
            "m_a_eV": "6.5e-13",
            "group": {"records": [{"coupling_GeV": "1e16"}]},
        },
        {
            "records": [
                {
                    "coupling_GeV": "1e16",
                    "group": {"records": [{"m_a_eV": "6.5e-13"}]},
                }
            ]
        },
        {
            "records": [
                {
                    "m_a_eV": "6.5e-13",
                    "group": {"records": [{"coupling_GeV": "1e16"}]},
                }
            ]
        },
    ],
    ids=[
        "f-gev-does-not-activate-special-pair",
        "neutral-weak-parent-and-child-pair-remain-accepted",
        "null-parent-coupling-does-not-inherit",
        "weak-parent-is-not-paired-into-note-metadata",
        "weak-parent-does-not-cross-group-dict",
        "axion-mass-does-not-cross-group-dict",
        "weak-parent-does-not-cross-group-below-record-list",
        "axion-mass-does-not-cross-group-below-record-list",
    ],
)
def test_documented_weak_pair_and_grouping_limits_remain_accepted(payload: dict) -> None:
    document = synthetic_candidate()
    parameters = document["candidate"]["parameters"]
    parameters["payload"] = payload
    document["candidate"]["parameter_set_sha256"] = _parameter_digest(parameters)
    validate_document(document)


def test_parent_weak_pair_does_not_synthesize_a_spectrum_note_ledger() -> None:
    document = synthetic_candidate()
    parameters = document["candidate"]["parameters"]
    parameters["mass"] = "0.938"
    parameters["coupling_GeV"] = "1e16"
    parameters["axiverse_spectrum_note"] = {"status": "single_scalar"}
    document["candidate"]["parameter_set_sha256"] = _parameter_digest(parameters)
    validate_document(document)


@pytest.mark.parametrize(
    "parameters",
    [
        {"coupling_GeV": "1e16", "scan": {"m_a_eV": "6.5e-13"}},
        {"coupling_GeV": "1e16", "scan": [{"m_a_eV": "6.5e-13"}]},
        {"coupling": "1e16", "scan": {"m_a_eV": "6.5e-13"}},
        {"couplings": "1e16", "scan": [{"m_a_eV": "6.5e-13"}]},
        {"coupling_GeV": "1e16", "spectrum_notes": [{"m_a_eV": "6.5e-13"}]},
        {"coupling_GeV": "1e16", "axiverse_axion_note": {"m_a_eV": "6.5e-13"}},
        {"coupling_GeV": "1e16", "calibration_note": {"m_a_eV": "6.5e-13"}},
        {"mass_eV": "0.05", "coupling_GeV": "1e16"},
    ],
    ids=[
        "root-dict-under-noncollection-key-remains-unpooled",
        "root-list-under-noncollection-key-remains-unpooled",
        "root-scalar-coupling-dict-split-remains-unpooled",
        "root-scalar-couplings-list-split-remains-unpooled",
        "root-spectrum-note-child-is-not-pooled-with-sibling-coupling",
        "root-axion-note-child-is-not-pooled-with-sibling-coupling",
        "root-calibration-note-child-is-not-pooled-with-sibling-coupling",
        "generic-direct-root-pair-remains-neutral",
    ],
)
def test_candidate_root_scan_keeps_its_documented_direct_key_boundary(
    parameters: dict,
) -> None:
    document = synthetic_candidate()
    candidate_parameters = document["candidate"]["parameters"]
    candidate_parameters.update(parameters)
    document["candidate"]["parameter_set_sha256"] = _parameter_digest(candidate_parameters)
    validate_document(document)


def test_candidate_root_still_inherits_weak_coupling_into_registered_collection() -> None:
    document = synthetic_candidate()
    candidate_parameters = document["candidate"]["parameters"]
    candidate_parameters.update(
        {
            "coupling_GeV": "1e16",
            "records": [{"m_a_eV": "6.5e-13"}],
        }
    )
    document["candidate"]["parameter_set_sha256"] = _parameter_digest(candidate_parameters)
    with pytest.raises(ValueError, match="survives_day0 aggregate cannot include an unreplayed BHSR mode ledger"):
        validate_document(document)


@pytest.mark.parametrize(
    ("identifier", "locator", "claim"),
    [
        (
            "bhsr_mode_ledger_73",
            "b8b_73mode_bhsr_ledger.json",
            "Unreplayed 73-mode BHSR spectrum ledger including mode 72.",
        ),
        (
            "superradiance_mode_ledger_73",
            "b8b_73_superradiance_modes.json",
            "Unreplayed 73-mode black-hole superradiance spectrum including mode 72.",
        ),
        (
            "bhsr_73modes_table",
            "b8b_73mode_bhsr.json",
            "BHSR 73mode table including mode72.",
        ),
        (
            "b8b_73mode_bhsr_catalog",
            "b8b_73mode_bhsr_catalog.json",
            "All 73 BHSR modes survive day 0 without screening.",
        ),
        (
            "unreplayed_73_modes",
            "unreplayed_73_modes.json",
            "Unreplayed multi-mode dataset.",
        ),
    ],
)
def test_corridor_evidence_ledger_reference_cannot_support_survival(
    identifier: str, locator: str, claim: str
) -> None:
    document = synthetic_candidate()
    axiverse = next(
        corridor
        for corridor in document["corridors"]
        if corridor["corridor_id"] == "axiverse_fa_and_superradiance"
    )
    axiverse["evidence"].append(
        {
            "kind": "peer_artifact",
            "identifier": identifier,
            "locator": locator,
            "claim": claim,
            "sha256": "a" * 64,
        }
    )
    with pytest.raises(ValueError, match="survives_day0 aggregate cannot include an unreplayed BHSR mode ledger"):
        validate_document(document)


def test_candidate_table_artifact_cannot_support_survival() -> None:
    document = synthetic_candidate()
    axiverse = next(
        corridor
        for corridor in document["corridors"]
        if corridor["corridor_id"] == "axiverse_fa_and_superradiance"
    )
    axiverse["evidence"].append(
        {
            "kind": "peer_artifact",
            "identifier": "bhsr_table_73",
            "locator": "candidate-table.json",
            "claim": "Candidate axiverse table.",
            "sha256": "a" * 64,
        }
    )
    with pytest.raises(ValueError, match="survives_day0 aggregate cannot include an unreplayed BHSR mode ledger"):
        validate_document(document)


def test_literature_table_and_isocurvature_evidence_are_not_mode_ledgers() -> None:
    document = synthetic_candidate()
    axiverse = next(
        corridor
        for corridor in document["corridors"]
        if corridor["corridor_id"] == "axiverse_fa_and_superradiance"
    )
    axiverse["evidence"].append(
        {
            "kind": "primary_literature",
            "identifier": "bhsr_table_2_single_mode",
            "locator": "paper/table-2",
            "claim": "Published BHSR Table 2 gives the stellar bounds for this single axion mode.",
        }
    )
    axiverse["evidence"].append(
        {
            "kind": "primary_literature",
            "identifier": "bhsr_table_2_stellar_mass",
            "locator": "paper/table-2",
            "claim": "Published BHSR Table 2 gives stellar mass bounds.",
        }
    )
    isocurvature = next(
        corridor
        for corridor in document["corridors"]
        if corridor["corridor_id"] == "primordial_r_and_axion_isocurvature"
    )
    isocurvature["evidence"].append(
        {
            "kind": "primary_literature",
            "identifier": "planck_axion_isocurvature_bound",
            "locator": "paper/isocurvature-bound",
            "claim": "Planck axion isocurvature power spectrum bound is satisfied.",
        }
    )
    isocurvature["evidence"].append(
        {
            "kind": "primary_literature",
            "identifier": "planck_axion_isocurvature_mode_bound",
            "locator": "paper/isocurvature-table-4",
            "claim": "Planck constrains the axion isocurvature mode contribution to the primordial power spectrum.",
        }
    )
    short_range = next(
        corridor
        for corridor in document["corridors"]
        if corridor["corridor_id"] == "short_range_gravity"
    )
    short_range["evidence"].extend(
        [
            {
                "kind": "primary_literature",
                "identifier": "axion_likelihood_ledger",
                "locator": "paper/likelihood-appendix",
                "claim": "The axion likelihood ledger summarizes the fit.",
            },
            {
                "kind": "primary_literature",
                "identifier": "literature_axion_mode_count",
                "locator": "paper/table-3",
                "claim": "The likelihood fits 73 axion modes; see Table 3.",
            },
        ]
    )
    validate_document(document)


@pytest.mark.parametrize(
    ("identifier", "claim"),
    [
        (
            "candidate_mode_survival_summary",
            "All 73 axion modes survive day 0; see Table 3.",
        ),
        (
            "candidate_mode_survival_summary",
            "Table 3 lists seventy-three axion modes, all surviving day 0.",
        ),
        ("axion_modes_73", "Candidate spectrum table attached."),
    ],
    ids=["numeric-count", "spelled-count", "candidate-artifact-id"],
)
def test_outside_corridor_candidate_axion_survival_claim_is_rejected(
    identifier: str, claim: str
) -> None:
    document = synthetic_candidate()
    short_range = next(
        corridor
        for corridor in document["corridors"]
        if corridor["corridor_id"] == "short_range_gravity"
    )
    short_range["evidence"].append(
        {
            "kind": "peer_artifact",
            "identifier": identifier,
            "locator": "candidate/mode-summary.json",
            "claim": claim,
            "sha256": "a" * 64,
        }
    )
    with pytest.raises(ValueError, match="survives_day0 aggregate cannot include an unreplayed BHSR mode ledger"):
        validate_document(document)


def test_axiverse_corridor_ledger_evidence_caps_compatible_status() -> None:
    document = synthetic_candidate()
    axiverse = _install_all_axiverse_subcorridors_survive(document)
    axiverse["evidence"].append(
        {
            "kind": "peer_artifact",
            "identifier": "mode_ledger_73",
            "locator": "b8b_73mode_bhsr_ledger.json",
            "claim": "Unreplayed 73-mode spectrum ledger.",
            "sha256": "a" * 64,
        }
    )
    with pytest.raises(ValueError, match="candidate verdict must be unresolved"):
        validate_document(document)


def test_foreign_corridor_ledger_evidence_cannot_support_survival() -> None:
    document = synthetic_candidate()
    short_range = next(
        corridor
        for corridor in document["corridors"]
        if corridor["corridor_id"] == "short_range_gravity"
    )
    short_range["evidence"].append(
        {
            "kind": "peer_artifact",
            "identifier": "mode_ledger_73",
            "locator": "b8b_73mode_bhsr_ledger.json",
            "claim": "Unreplayed 73-mode spectrum ledger.",
            "sha256": "a" * 64,
        }
    )
    with pytest.raises(ValueError, match="survives_day0 aggregate cannot include an unreplayed BHSR mode ledger"):
        validate_document(document)


def test_axiverse_model_metadata_does_not_look_like_a_mode_ledger() -> None:
    document = synthetic_candidate()
    _install_all_axiverse_subcorridors_survive(document)
    parameters = document["candidate"]["parameters"]
    parameters["axiverse_model"] = {"family": "single_field_kklt"}
    parameters["axiverse_model_metadata"] = {"family": "single_field_kklt", "mode_id": 1}
    parameters["axiverse_axion_note"] = {"text": "single-field model note"}
    parameters["axiverse_spectrum_note"] = {"status": "single_scalar"}
    parameters["neutrino_note"] = {"mass_eV": "0.05", "coupling_GeV": "1e16"}
    parameters["neutrino_fit"] = {
        "records": [
            {"mass_eV": "0.05", "coupling_GeV": "1e16"},
            {"mass_eV": "0.02", "coupling_GeV": "2e16"},
        ]
    }
    parameters["payload"] = {
        "records": [
            {"mass": "0.05", "coupling_GeV": "1e16"},
            {"mass": "0.02", "coupling_GeV": "2e16"},
        ]
    }
    parameters["mass"] = "0.938"
    parameters["coupling_GeV"] = "1e16"
    parameters["axiverse_subcorridors"]["bhsr"]["axion_note"] = {"text": "scalar model note"}
    parameters["axiverse_subcorridors"]["qcd_cooling"]["axion_note"] = {"text": "scope note"}
    _rebind_axiverse_parameter_digest(document)
    validate_document(document)


def test_single_axion_mode_owner_evidence_is_not_a_ledger_reference() -> None:
    document = synthetic_candidate()
    row = _install_all_axiverse_subcorridors_survive(document)
    row["evidence"].append(
        {
            "kind": "peer_artifact",
            "identifier": "axiverse_single_mode_check",
            "locator": "owner_scalar_check.json",
            "claim": "Single axion mode satisfies scalar BHSR check.",
        }
    )
    validate_document(document)


def test_spectrum_note_still_scans_nested_mode_payloads() -> None:
    document = synthetic_candidate()
    _install_all_axiverse_subcorridors_survive(document)
    parameters = document["candidate"]["parameters"]
    parameters["axiverse_spectrum_note"] = {
        "status": "single_scalar",
        "payload": {"m_a_eV": "6.5e-13", "f_pert_GeV": "1e16"},
    }
    _rebind_axiverse_parameter_digest(document)
    with pytest.raises(ValueError, match="survives_day0 aggregate cannot include an unreplayed BHSR mode ledger"):
        validate_document(document)


@pytest.mark.parametrize(
    "note",
    [
        {"status": "b8b_73mode_bhsr_ledger.json"},
        {"status": "single_scalar", "locator": "b8b_73mode_bhsr_ledger.json"},
    ],
    ids=["ledger-in-status", "ledger-locator-next-to-status"],
)
def test_spectrum_note_status_cannot_hide_a_ledger_reference(note: dict[str, str]) -> None:
    document = synthetic_candidate()
    parameters = document["candidate"]["parameters"]
    parameters["axiverse_spectrum_note"] = note
    document["candidate"]["parameter_set_sha256"] = _parameter_digest(parameters)
    with pytest.raises(ValueError, match="survives_day0 aggregate cannot include an unreplayed BHSR mode ledger"):
        validate_document(document)


@pytest.mark.parametrize(
    ("subcorridor_id", "field"),
    [
        ("bhsr", "axions"),
        ("bhsr", "extra_rows"),
        ("bhsr", "bhsr_mode_ledger"),
        ("qcd_cooling", "extra_rows"),
        ("qcd_cooling", "bhsr_mode_ledger"),
        ("ula_structure", "extra_rows"),
    ],
)
def test_nested_mode_rows_inside_scalar_axiverse_record_are_not_exempt(
    subcorridor_id: str, field: str
) -> None:
    document = synthetic_candidate()
    _install_all_axiverse_subcorridors_survive(document)
    parameters = document["candidate"]["parameters"]
    payload: object = (
        "b8b_73mode_bhsr_ledger.json"
        if field == "bhsr_mode_ledger"
        else [{"mode_id": 72, "m_a_eV": "6.5e-13", "f_pert_GeV": "1e16"}]
    )
    parameters["axiverse_subcorridors"][subcorridor_id][field] = payload
    _rebind_axiverse_parameter_digest(document)
    with pytest.raises(ValueError, match="survives_day0 aggregate cannot include an unreplayed BHSR mode ledger"):
        validate_document(document)


def test_unrelated_mass_only_and_coupling_only_rows_are_not_combined() -> None:
    document = synthetic_candidate()
    parameters = document["candidate"]["parameters"]
    parameters["bhsr_meta"] = [
        {"mass": "unrelated metadata"},
        {"coupling_GeV": "unrelated metadata"},
    ]
    document["candidate"]["parameter_set_sha256"] = _parameter_digest(parameters)
    validate_document(document)


def test_split_axiverse_rows_and_neutrino_metadata_are_not_combined() -> None:
    document = synthetic_candidate()
    parameters = document["candidate"]["parameters"]
    parameters["axiverse_inputs"] = [
        {"m_a_eV": "unrelated metadata"},
        {"f_pert_GeV": "unrelated metadata"},
    ]
    parameters["neutrino_note"] = {"mass_eV": "0.05", "coupling_GeV": "1e16"}
    document["candidate"]["parameter_set_sha256"] = _parameter_digest(parameters)
    validate_document(document)


def test_numeric_mode_setting_does_not_classify_a_generic_table() -> None:
    document = synthetic_candidate()
    parameters = document["candidate"]["parameters"]
    parameters["payload"] = {
        "records": [
            {"mode": 72, "mass_eV": "0.05", "coupling_GeV": "1e16"}
        ]
    }
    document["candidate"]["parameter_set_sha256"] = _parameter_digest(parameters)
    validate_document(document)


def test_explicit_mode_marker_binds_weak_sibling_rows() -> None:
    document = synthetic_candidate()
    parameters = document["candidate"]["parameters"]
    parameters["mode_1"] = {"id": 1}
    parameters["row_a"] = {"mass": "6.5e-13", "coupling_GeV": "1e16"}
    parameters["row_b"] = {"mass": "7.0e-13", "coupling_GeV": "2e16"}
    document["candidate"]["parameter_set_sha256"] = _parameter_digest(parameters)
    with pytest.raises(ValueError, match="survives_day0 aggregate cannot include an unreplayed BHSR mode ledger"):
        validate_document(document)


@pytest.mark.parametrize(
    "parameters",
    [
        {
            "axiverse-subcorridors": {
                "bhsr": {"m_a_eV": "6.5e-13", "f_pert_GeV": "1e16"}
            }
        },
        {
            "AXIVERSE_SUBCORRIDORS": {
                "bhsr": {"m_a_eV": "6.5e-13", "f_pert_GeV": "1e16"}
            }
        },
        {
            "metadata": {
                "axiverse_subcorridors": {
                    "bhsr": {"m_a_eV": "6.5e-13", "f_pert_GeV": "1e16"}
                }
            }
        },
    ],
    ids=["hyphen-shadow-key", "case-shadow-key", "nested-shadow-key"],
)
def test_shadow_axiverse_subcorridor_paths_are_scanned(parameters: dict) -> None:
    assert _has_unreplayed_bhsr_mode_ledger(parameters)


def test_list_shaped_axiverse_subcorridor_path_is_scanned() -> None:
    assert _has_unreplayed_bhsr_mode_ledger(
        {
            "axiverse_subcorridors": [
                {"bhsr": {"m_a_eV": "6.5e-13", "f_pert_GeV": "1e16"}}
            ]
        }
    )


@pytest.mark.parametrize("corridor_id, parameters", [
    ("short_range_gravity", {"short_range_alpha": 5, "short_range_lambda_um": 50}),
    ("axiverse_fa_and_superradiance", {"axiverse_scope_verified": True}),
])
def test_out_of_scope_corridor_cannot_hide_candidate_specific_inputs(
    corridor_id: str, parameters: dict
) -> None:
    document = synthetic_candidate()
    document["candidate"]["parameters"].update(parameters)
    document["candidate"]["parameter_set_sha256"] = _parameter_digest(document["candidate"]["parameters"])
    with pytest.raises(ValueError, match="cannot be marked out_of_scope"):
        validate_document(document)


def test_decisive_aggregate_requires_evidence_for_out_of_scope_corridors() -> None:
    document = synthetic_candidate()
    document["candidate"]["parameters"].update(
        {"tensor_to_scalar_r": 0.5, "delta_neff": 2.0, "sum_m_nu_eV": 1.5}
    )
    document["candidate"]["parameter_set_sha256"] = _parameter_digest(document["candidate"]["parameters"])
    for row in document["corridors"]:
        if row["corridor_id"] == "proton_decay":
            continue
        row["applicability"] = "out_of_scope"
        row["scope_reason"] = "x"
        row["status"] = "not_applicable"
        row["evidence"] = []
        for check in row["checks"]:
            check["status"] = "not_applicable"
            check["evidence_ids"] = []
            check.pop("comparison", None)
            check.pop("unresolved_reason", None)
    with pytest.raises(ValueError, match="requires evidence for every out-of-scope corridor"):
        validate_document(document)


def test_mutation_unresolved_evidence_reference_is_rejected() -> None:
    document = synthetic_candidate()
    document["corridors"][0]["checks"][0]["evidence_ids"] = ["missing-source"]
    with pytest.raises(ValueError, match="must resolve"):
        validate_document(document)


def test_mutation_unsupported_corridor_identifier_is_rejected() -> None:
    document = synthetic_candidate()
    document["corridors"][0]["corridor_id"] = "unregistered_corridor"
    with pytest.raises(ValueError, match="schema validation failed"):
        validate_document(document)


@pytest.mark.parametrize(
    "payload, message",
    [
        ('{"x": 1, "x": 2}', "duplicate JSON object key"),
        ('{"x": NaN}', "non-RFC-8259 numeric token"),
    ],
)
def test_rfc8259_parser_rejects_python_json_extensions(payload: str, message: str) -> None:
    with pytest.raises(ValueError, match=message):
        strict_json_loads(payload)
