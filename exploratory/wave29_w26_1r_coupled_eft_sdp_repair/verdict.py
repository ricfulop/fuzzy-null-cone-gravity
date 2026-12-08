"""Frozen Task-0 verdict rules for Track W26-1R.

This file is committed together with design_gate.json before any solver run
and is never modified afterwards.  It maps a record of boolean checks to one
of PASS, SCOPED_OBSTRUCTION, HOLD_EXACT_OPEN_GAP or REFUTED.

Usage:
    python verdict.py RECORD.json     print the verdict for a check record
    python verdict.py --selftest      exercise every rule on synthetic records
"""
from __future__ import annotations

import json
import sys
from fractions import Fraction as Q
from math import ceil
from pathlib import Path
from typing import Any

LANE = Path(__file__).resolve().parent
GATE_PATH = LANE / "design_gate.json"

VERDICTS = ("REFUTED", "HOLD_EXACT_OPEN_GAP", "SCOPED_OBSTRUCTION", "PASS")
OUTCOMES = ("REPAIRED", "SCOPED", "OPEN", "FAILED")


# ---------------------------------------------------------------------------
# Strict JSON
# ---------------------------------------------------------------------------
def _reject_constant(token: str) -> Any:
    raise ValueError(f"non-finite JSON constant {token!r}")


def _no_duplicates(pairs: list[tuple[str, Any]]) -> dict[str, Any]:
    out: dict[str, Any] = {}
    for key, value in pairs:
        if key in out:
            raise ValueError(f"duplicate JSON key {key!r}")
        out[key] = value
    return out


def load_strict_json(path: Path | str) -> Any:
    with open(path, "r", encoding="utf-8") as handle:
        return json.load(handle, parse_constant=_reject_constant, object_pairs_hook=_no_duplicates)


def dump_strict_json(obj: Any) -> str:
    return json.dumps(obj, indent=2, sort_keys=True, allow_nan=False) + "\n"


# ---------------------------------------------------------------------------
# Frozen exact rules
# ---------------------------------------------------------------------------
def phi_univ_coefficients() -> list[Q]:
    """Dense coefficients of (1-p)^6 (23 p + 30 p^2 + 395 p^3)."""
    from math import comb

    out = [Q(0)] * 10
    for k, c in ((1, 23), (2, 30), (3, 395)):
        for j in range(7):
            out[k + j] += Q(c) * (-1) ** j * comb(6, j)
    return out


def moment(coeffs: list[Q], power: int) -> Q:
    return sum((c / (k + power + 1) for k, c in enumerate(coeffs)), Q(0))


def exact_constants() -> dict[str, Q]:
    phi = phi_univ_coefficients()
    mu0 = moment(phi, 0)
    mu2 = moment(phi, 2)
    alpha = Q(3, 4)
    return {
        "mu0": mu0,
        "mu2": mu2,
        "c1": phi[1],
        "beta2_a_of_p": 4 * alpha * (mu0 - mu2),
        "beta2_constant_a": 4 * alpha * mu0,
        "J3_x1_constant_a": mu0 / 4 - mu2,
        "J3_x1_envelope": (mu0 - mu2) / 4,
        "single_channel_log_coeff": phi[1] / (4 * alpha * (mu0 - mu2)),
    }


BETA2_PER_W = Q(1759, 660)
W_STEP = Q(1, 10000)


def net_beta2(gamma_gg: Q, w_hg: Q) -> Q:
    return gamma_gg - BETA2_PER_W * w_hg


def resolve_w_hg(gamma_gg: Q, w_pinned: Q) -> Q:
    """Pre-registered rule: keep the pinned weight if net <= 0, else the least multiple of 1/10000."""
    if net_beta2(gamma_gg, w_pinned) <= 0:
        return w_pinned
    k = ceil(gamma_gg / BETA2_PER_W / W_STEP)
    w = k * W_STEP
    while net_beta2(gamma_gg, w - W_STEP) <= 0:
        w -= W_STEP
    while net_beta2(gamma_gg, w) > 0:
        w += W_STEP
    return w


# ---------------------------------------------------------------------------
# Outcome rules
# ---------------------------------------------------------------------------
def _true(record: dict[str, Any], key: str) -> bool:
    return record.get(key) is True


def _explicit_false(record: dict[str, Any], key: str) -> bool:
    return record.get(key) is False


def outcome_c1(spec: dict[str, Any], checks: dict[str, Any], witnesses: dict[str, Any], witness_ids: list[str]) -> str:
    exact = [checks.get(k) for k in spec["exact_checks"]]
    if any(v is False for v in exact):
        return "FAILED"
    for wid in witness_ids:
        w = witnesses.get(wid, {})
        if w.get("all_spin_blocks_certified") is True and w.get("independent_samples_positive") is False:
            return "FAILED"
    if not all(v is True for v in exact):
        return "OPEN"
    passing = []
    for wid in witness_ids:
        w = witnesses.get(wid, {})
        passing.append(all(w.get(k) is True for k in spec["per_witness_checks"]))
    if all(passing):
        return "REPAIRED"
    others_withdrawn = all(
        ok or witnesses.get(wid, {}).get("withdrawn") is True for wid, ok in zip(witness_ids, passing)
    )
    if any(passing) and others_withdrawn:
        return "SCOPED"
    return "OPEN"


def outcome_c2(spec: dict[str, Any], checks: dict[str, Any]) -> str:
    for key in ("C2.counterexample_reproduced", "C2.no_certified_point_negative", "C2.error_bound_verified_explicit_spins"):
        if _explicit_false(checks, key):
            return "FAILED"
    core = all(_true(checks, k) for k in spec["checks"]) and all(_true(checks, k) for k in spec["consistency_checks"])
    if not core:
        return "OPEN"
    if _true(checks, spec["unconditional_check"]):
        return "REPAIRED"
    if _explicit_false(checks, spec["unconditional_check"]):
        return "SCOPED"
    return "OPEN"


FAILED_TRIGGERS = {
    "M1": ("M1.x26_probe_21_of_21", "M1.fuzz_in_process_clean"),
    "M2": ("M2.direct_seam_points_positive",),
    "m1": ("m1.labels_exact",),
    "m2": ("m2.hmrv_citation_correct",),
    "REG": ("REG.exact_checks_adapted",),
}


def outcome_simple(name: str, spec: dict[str, Any], checks: dict[str, Any]) -> str:
    if any(_explicit_false(checks, k) for k in FAILED_TRIGGERS[name]):
        return "FAILED"
    if all(_true(checks, k) for k in spec["checks"]):
        return "REPAIRED"
    return "OPEN"


def evaluate(record: dict[str, Any], gate: dict[str, Any] | None = None) -> dict[str, Any]:
    gate = load_strict_json(GATE_PATH) if gate is None else gate
    if not isinstance(record, dict):
        raise TypeError("record must be a JSON object")
    checks = record.get("checks", {})
    witnesses = record.get("witnesses", {})
    deliverables = record.get("deliverables", {})
    scope = record.get("scope_invariants", {})
    findings = gate["findings"]
    witness_ids = sorted(gate["witnesses"])
    outcomes = {
        "C1": outcome_c1(findings["C1"], checks, witnesses, witness_ids),
        "C2": outcome_c2(findings["C2"], checks),
    }
    for name in ("M1", "M2", "m1", "m2", "REG"):
        outcomes[name] = outcome_simple(name, findings[name], checks)
    assert set(outcomes) == set(findings), "finding list drift between gate and verdict rules"

    scope_ok = {k: scope.get(k) is True for k in gate["scope_invariants"]}
    deliverables_ok = {k: deliverables.get(k) is True for k in gate["deliverables"]}
    if not all(scope_ok.values()) or any(v == "FAILED" for v in outcomes.values()):
        verdict = "REFUTED"
    elif any(v == "OPEN" for v in outcomes.values()) or not all(deliverables_ok.values()):
        verdict = "HOLD_EXACT_OPEN_GAP"
    elif any(v == "SCOPED" for v in outcomes.values()):
        verdict = "SCOPED_OBSTRUCTION"
    else:
        verdict = "PASS"
    return {
        "verdict": verdict,
        "finding_outcomes": outcomes,
        "scope_invariants": scope_ok,
        "deliverables": deliverables_ok,
    }


# ---------------------------------------------------------------------------
# Self-test on synthetic records
# ---------------------------------------------------------------------------
def _full_record(gate: dict[str, Any]) -> dict[str, Any]:
    checks: dict[str, Any] = {}
    for name, spec in gate["findings"].items():
        for key in ("exact_checks", "checks", "consistency_checks"):
            for check in spec.get(key, []):
                checks[check] = True
    checks[gate["findings"]["C2"]["unconditional_check"]] = True
    witnesses = {
        wid: {k: True for k in gate["findings"]["C1"]["per_witness_checks"]} | {"withdrawn": False}
        for wid in gate["witnesses"]
    }
    return {
        "checks": checks,
        "witnesses": witnesses,
        "deliverables": {k: True for k in gate["deliverables"]},
        "scope_invariants": {k: True for k in gate["scope_invariants"]},
    }


def selftest() -> dict[str, Any]:
    gate = load_strict_json(GATE_PATH)
    const = exact_constants()
    expect = gate["exact_constants"]
    assert const["mu0"] == Q(expect["phi_univ_mu0"])
    assert const["mu2"] == Q(expect["phi_univ_mu2"])
    assert const["c1"] == Q(expect["phi_univ_c1"])
    assert const["beta2_a_of_p"] == Q(expect["beta2_coeff_per_unit_w_hg_a_of_p"]) == BETA2_PER_W
    assert const["beta2_constant_a"] == Q(expect["beta2_coeff_per_unit_w_hg_constant_a"])
    assert const["J3_x1_constant_a"] == Q(expect["J3_x1_entry_constant_a"])
    assert const["J3_x1_envelope"] == Q(expect["J3_x1_entry_target_envelope"])
    assert const["J3_x1_constant_a"] < const["J3_x1_envelope"]
    assert const["single_channel_log_coeff"] == Q(expect["single_channel_hgamma_univ_log_coeff"])

    # Weight rule behaves as stated on synthetic inputs.
    assert resolve_w_hg(Q(1, 2), Q(1)) == Q(1)
    w = resolve_w_hg(Q(1, 2), Q(1, 10))
    assert net_beta2(Q(1, 2), w) <= 0 < net_beta2(Q(1, 2), w - W_STEP) and (w / W_STEP).denominator == 1

    cases = []
    base = _full_record(gate)
    cases.append(("all_repaired", base, "PASS"))

    scoped = json.loads(json.dumps(base))
    scoped["checks"][gate["findings"]["C2"]["unconditional_check"]] = False
    cases.append(("c2_scoped", scoped, "SCOPED_OBSTRUCTION"))

    missing = json.loads(json.dumps(scoped))
    del missing["checks"]["C2.corridor_certified_all_gate_witnesses"]
    cases.append(("c2_missing_check", missing, "HOLD_EXACT_OPEN_GAP"))

    no_deliv = json.loads(json.dumps(scoped))
    no_deliv["deliverables"]["D.lean_clean"] = False
    cases.append(("deliverable_false", no_deliv, "HOLD_EXACT_OPEN_GAP"))

    c1_fail = json.loads(json.dumps(scoped))
    c1_fail["checks"]["C1.beta2_coefficient_exact"] = False
    cases.append(("c1_exact_false", c1_fail, "REFUTED"))

    c1_contra = json.loads(json.dumps(scoped))
    c1_contra["witnesses"]["rn_wgc_2x2"]["independent_samples_positive"] = False
    cases.append(("c1_contradiction", c1_contra, "REFUTED"))

    c1_withdrawn = json.loads(json.dumps(scoped))
    c1_withdrawn["witnesses"]["rn_wgc_4x4"].update(all_spin_blocks_certified=False, withdrawn=True)
    cases.append(("c1_one_withdrawn", c1_withdrawn, "SCOPED_OBSTRUCTION"))

    c1_open = json.loads(json.dumps(scoped))
    c1_open["witnesses"]["rn_wgc_4x4"]["all_spin_blocks_certified"] = False
    cases.append(("c1_not_withdrawn", c1_open, "HOLD_EXACT_OPEN_GAP"))

    scope_bad = json.loads(json.dumps(base))
    scope_bad["scope_invariants"]["S.file_scope"] = False
    cases.append(("scope_violation", scope_bad, "REFUTED"))

    probe_bad = json.loads(json.dumps(scoped))
    probe_bad["checks"]["M1.x26_probe_21_of_21"] = False
    cases.append(("probe_false", probe_bad, "REFUTED"))

    seam_missing = json.loads(json.dumps(scoped))
    seam_missing["checks"]["M2.cell_cover_proof"] = "yes"
    cases.append(("non_boolean", seam_missing, "HOLD_EXACT_OPEN_GAP"))

    neg_point = json.loads(json.dumps(scoped))
    neg_point["checks"]["C2.no_certified_point_negative"] = False
    cases.append(("certified_point_negative", neg_point, "REFUTED"))

    results = {}
    for name, record, expected in cases:
        got = evaluate(record, gate)["verdict"]
        assert got == expected, f"selftest {name}: expected {expected}, got {got}"
        results[name] = got
    return {"selftest_cases": len(cases), "results": results}


def main(argv: list[str]) -> int:
    if len(argv) == 2 and argv[1] == "--selftest":
        sys.stdout.write(dump_strict_json(selftest()))
        return 0
    if len(argv) != 2:
        sys.stderr.write(__doc__)
        return 2
    record = load_strict_json(argv[1])
    sys.stdout.write(dump_strict_json(evaluate(record)))
    return 0


if __name__ == "__main__":
    raise SystemExit(main(sys.argv))
