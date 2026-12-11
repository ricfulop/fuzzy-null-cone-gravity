"""Frozen Task-0 verdict classifier for Wave 58 Track 1A independent audit."""

import argparse
from hashlib import sha256
import json
import math
from pathlib import Path
import re

ROOT = Path(__file__).resolve().parent
INVALID = "INVALID_FAIL_CLOSED"


def _reject_duplicate_keys(pairs):
    out = {}
    for key, value in pairs:
        if key in out:
            raise ValueError(f"duplicate JSON key: {key}")
        out[key] = value
    return out


def _reject_nonfinite_constant(token):
    raise ValueError(f"nonfinite JSON constant: {token}")


def _finite_float(raw):
    value = float(raw)
    if not math.isfinite(value):
        raise ValueError(f"nonfinite float: {raw}")
    return value


def load_strict_json(path):
    return json.loads(
        Path(path).read_bytes(),
        object_pairs_hook=_reject_duplicate_keys,
        parse_constant=_reject_nonfinite_constant,
        parse_float=_finite_float,
    )


def file_sha256(path):
    p = Path(path)
    if not p.is_file() or p.is_symlink():
        raise ValueError(f"missing or symlinked file: {path}")
    return sha256(p.read_bytes()).hexdigest()


DESIGN = load_strict_json(ROOT / "design_gate.json")
TARGET_VERDICT = DESIGN["target"]["verdict"]
ALLOWED_TARGET_VERDICTS = set(DESIGN["allowed_target_verdicts"])
MIN_COUNTS = DESIGN["minimum_counts"]
RESULT_FILES = set(DESIGN["result_files"])

TOP_KEYS = {
    "schema_version",
    "audit_lean_version",
    "results_sha256",
    "custody",
    "verification",
    "decisive",
    "counterfactuals",
    "flags",
    "counts",
}
FLAG_KEYS = {
    "verifier_hardening_gap",
    "scope_amendment_required",
}
COUNT_KEYS = {
    "target_pytest_passed",
    "tamper_fixtures_total",
    "tamper_verdict_rejected",
    "tamper_verdict_accepted",
    "tamper_boundary_rejected",
    "tamper_boundary_accepted",
    "target_lean_theorems",
    "target_lean_mutations_killed",
    "audit_lean_theorems",
    "audit_lean_mutations_killed",
    "audit_lean_axioms",
    "audit_lean_imports",
    "audit_lean_sorry",
    "audit_lean_warnings",
    "gigalean_pins_checked",
    "gigalean_pins_verified",
    "gigalean_vbm_writes",
    "figures_rendered",
    "s3_commuting_pairs_checked",
    "s3_tau_points_checked",
    "s3_modular_dps",
    "paid_usd",
    "remote_launches",
}


def _is_int(value):
    return type(value) is int


def _is_bool(value):
    return type(value) is bool


def _mapping_ok(record, keys, allowed):
    return (
        type(record) is dict
        and set(record) == set(keys)
        and all(type(v) is str and v in allowed for v in record.values())
    )


def _hashes_ok(hashes, root):
    if type(hashes) is not dict or set(hashes) != RESULT_FILES:
        return False
    for rel, digest_hex in hashes.items():
        if type(digest_hex) is not str or not re.fullmatch(r"[0-9a-f]{64}", digest_hex):
            return False
        if root is not None:
            try:
                if file_sha256(Path(root) / rel) != digest_hex:
                    return False
            except (OSError, ValueError):
                return False
    return True


def _counts_consistent(counts, lean_version, verification, decisive, flags):
    if type(lean_version) is not str or lean_version != "4.36.0":
        return False
    if type(counts) is not dict or set(counts) != COUNT_KEYS:
        return False
    if any(not _is_int(v) or v < 0 for v in counts.values()):
        return False
    if (
        counts["gigalean_vbm_writes"] != 0
        or counts["paid_usd"] != 0
        or counts["remote_launches"] != 0
    ):
        return False
    if (
        counts["audit_lean_axioms"] != 0
        or counts["audit_lean_imports"] != 0
        or counts["audit_lean_sorry"] != 0
        or counts["audit_lean_warnings"] != 0
    ):
        return False
    if counts["audit_lean_mutations_killed"] > counts["audit_lean_theorems"]:
        return False
    if counts["target_lean_mutations_killed"] > counts["target_lean_theorems"]:
        return False
    if counts["gigalean_pins_verified"] > counts["gigalean_pins_checked"]:
        return False

    total = counts["tamper_fixtures_total"]
    v_rej = counts["tamper_verdict_rejected"]
    v_acc = counts["tamper_verdict_accepted"]
    b_rej = counts["tamper_boundary_rejected"]
    b_acc = counts["tamper_boundary_accepted"]
    if v_rej + v_acc != total or b_rej + b_acc != total:
        return False
    if (v_acc > 0 or b_acc > 0) and not flags["verifier_hardening_gap"]:
        return False

    if verification["probe1_fresh_replay"] == "pass":
        if counts["target_pytest_passed"] < MIN_COUNTS["target_pytest_passed"]:
            return False
    if verification["probe1_tamper_suite"] == "pass":
        if total < MIN_COUNTS["tamper_fixtures_total"]:
            return False
    if verification["probe3_s3_orbifold_audit"] == "pass":
        if (
            counts["s3_commuting_pairs_checked"] < MIN_COUNTS["s3_commuting_pairs_checked"]
            or counts["s3_tau_points_checked"] < MIN_COUNTS["s3_tau_points_checked"]
            or counts["s3_modular_dps"] < MIN_COUNTS["s3_modular_dps"]
        ):
            return False
    if verification["probe4_lean_and_live_pins"] == "pass":
        if (
            counts["audit_lean_theorems"] < MIN_COUNTS["audit_lean_theorems"]
            or counts["audit_lean_mutations_killed"] != counts["audit_lean_theorems"]
            or counts["gigalean_pins_checked"] < MIN_COUNTS["gigalean_pins_checked"]
        ):
            return False
    if decisive["lean_or_pin_contradiction"] == "clear":
        if (
            counts["target_lean_theorems"] != MIN_COUNTS["target_lean_theorems"]
            or counts["target_lean_mutations_killed"] != MIN_COUNTS["target_lean_theorems"]
            or counts["gigalean_pins_checked"] < MIN_COUNTS["gigalean_pins_checked"]
            or counts["gigalean_pins_verified"] != counts["gigalean_pins_checked"]
        ):
            return False
    if verification["probe5_figures"] == "pass":
        if counts["figures_rendered"] < MIN_COUNTS["figures_rendered"]:
            return False
    return True


def classify(evidence, root=None):
    if type(evidence) is not dict or set(evidence) != TOP_KEYS:
        return INVALID
    if not _is_int(evidence["schema_version"]) or evidence["schema_version"] != 1:
        return INVALID
    if not _hashes_ok(evidence["results_sha256"], root):
        return INVALID

    custody = evidence["custody"]
    verification = evidence["verification"]
    decisive = evidence["decisive"]
    counterfactuals = evidence["counterfactuals"]
    flags = evidence["flags"]
    counts = evidence["counts"]
    lean_version = evidence["audit_lean_version"]

    if not (
        _mapping_ok(custody, DESIGN["custody_keys"], {"pass", "fail", "unresolved"})
        and _mapping_ok(verification, DESIGN["verification_keys"], {"pass", "fail", "unresolved"})
        and _mapping_ok(decisive, DESIGN["decisive_keys"], {"witness", "clear", "unresolved"})
        and _mapping_ok(counterfactuals, DESIGN["counterfactual_keys"], ALLOWED_TARGET_VERDICTS)
        and type(flags) is dict
        and set(flags) == FLAG_KEYS
        and all(_is_bool(v) for v in flags.values())
    ):
        return INVALID

    if not _counts_consistent(counts, lean_version, verification, decisive, flags):
        return INVALID

    cf_all_match = all(v == TARGET_VERDICT for v in counterfactuals.values())
    if not cf_all_match and decisive["counterfactual_verdict_flip"] != "witness":
        return INVALID
    if cf_all_match and decisive["counterfactual_verdict_flip"] == "witness":
        return INVALID

    if any(v != "pass" for v in custody.values()):
        return INVALID

    if "witness" in decisive.values() or not cf_all_match:
        return "REFUTED"

    if (
        flags["verifier_hardening_gap"]
        or flags["scope_amendment_required"]
        or any(v != "pass" for v in verification.values())
        or any(v != "clear" for v in decisive.values())
    ):
        return "AMENDED"

    return "VERIFIED"


def read_verdict(path, root=ROOT):
    try:
        evidence = load_strict_json(path)
    except (OSError, ValueError, TypeError, OverflowError, RecursionError):
        return INVALID
    return classify(evidence, root=root)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument(
        "evidence",
        nargs="?",
        type=Path,
        default=ROOT / "results/evidence.json",
    )
    parser.add_argument(
        "--root",
        type=Path,
        default=ROOT,
    )
    args = parser.parse_args()
    result = read_verdict(args.evidence, root=args.root)
    print(result)
    raise SystemExit(1 if result == INVALID else 0)


if __name__ == "__main__":
    main()
