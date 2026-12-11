"""Frozen zero-import verdict classifier for Wave 59 Track 3A audit."""

SCHEMA_VERSION = 1
TRACK = "W59-XCONCEPT-B-4D-POSITIVITY"
BASELINE = "d0d3c7865657a8f517787b8b214d5a475ef354f7"
TARGET_VERDICT = "CONCEPT_B_PARTIALLY_CONSTRAINED"
REGULATORS = ("R1", "R2", "R3", "R4")

CONFIRMED = "CONFIRMED"
AMENDED = "AMENDED"
REFUTED = "REFUTED"

TARGET_COUNTS = {
    "target_pytest_passed": 45,
    "target_files_per_copy": 25,
    "target_lean_theorems": 27,
    "target_pins_verified": 5,
    "target_pin_declarations": 295,
    "black_disc_controls": 60,
}

MIN_COUNTS = {
    "tamper_cases": 30,
    "audit_lean_theorems": 24,
    "figures_rendered": 2,
}

BUDGET_KEYS = ("paid_usd", "spark", "cloud_gpu", "paid_api", "vbm_writes")

RANGES = {
    "vs_g4": (2.404113806, 2.404113807),
    "vs_g5_over_g4": (-1e-12, 1e-12),
    "negative_r4_slack": (-1.000001, -0.999999),
    "j_le_2_ratio_upper": (1.416942886, 1.416942888),
    "required_pole_ratio": (2.074074073, 2.074074075),
    "black_disc_pole_min_pct": (0.593, 0.595),
    "black_disc_pole_max_pct": (0.877, 0.879),
    "finite_grid_g4_lower": (0.575, 0.577),
    "finite_grid_g4_upper": (65.1, 65.4),
    "mp_kernel_max_error": (0.0, 1e-11),
    "cut_log_coeff": (3.992673, 3.992675),
    "cut_nonuniversal_u": (-0.246161, -0.246160),
    "cut_max_rel_error": (0.0, 1e-10),
    "cut_j0_optical_rel_error": (0.0, 1e-30),
    "friedrichs_w1": (0.20538, 0.20539),
    "friedrichs_w2": (2.43669, 2.43671),
    "friedrichs_w3": (5.14945, 5.14947),
    "heavy_arc_2500": (6.895, 6.905),
    "heavy_arc_6000": (7.415, 7.425),
}

CORE_FLAGS = (
    "target_replay_pass",
    "target_mirror_parity",
    "target_scope_flags_accurate",
    "regulators_distinct",
    "all_b_f0_obstruction_holds",
    "disc_alone_fails_pole",
    "cut_shift_invariance_holds",
)

QUALIFICATION_FLAGS = (
    "target_proof_semantic_gap",
    "upper_dual_ir_basis_qualification",
    "eikonal_disc_crossing_qualification",
    "c2_dispersion_arc_qualification",
)

ALL_FLAG_KEYS = set(CORE_FLAGS) | set(QUALIFICATION_FLAGS)

COUNT_KEYS = (
    set(TARGET_COUNTS)
    | set(MIN_COUNTS)
    | {
        "tamper_rejected",
        "tamper_accepted",
        "target_lean_mutations_killed",
        "audit_lean_mutations_killed",
        "audit_lean_axioms",
        "audit_lean_warnings",
    }
)

ADVERSARIAL_KEYS = {
    "ir_regulated_upper_g4_ratio_max_min",
    "eikonal_plus_disc_pole_recovery_pct",
    "pure_h0_disc_eikonal_x4_positive",
    "higher_moment_c2_sensitivity",
    "subquadratic_arc_c2_halfwidth",
}

TOP_KEYS = {
    "schema_version",
    "track",
    "baseline",
    "target_verdict",
    "regulators",
    "budget",
    "counts",
    "metrics",
    "flags",
    "adversarial",
    "tamper",
    "evidence_sha256",
}

VALID_STAGES = {"verdict", "pins", "reproduce", "lean", "schema", "custody"}
HEX_CHARS = set("0123456789abcdef")
CASE_START = set("abcdefghijklmnopqrstuvwxyz")
CASE_CHARS = CASE_START | set("0123456789_")


def need(condition, label):
    if not condition:
        raise ValueError(label)


def exact_dict(obj, keys, label):
    need(type(obj) is dict and set(obj) == set(keys), label + " keys")
    return obj


def strict_bool(value, label):
    need(type(value) is bool, label + " bool")
    return value


def strict_int(value, label, lo=0, hi=100000):
    need(type(value) is int and lo <= value <= hi, label + " int")
    return value


def strict_float(value, label):
    need(type(value) in (int, float), label + " number")
    val = float(value)
    need(-float("inf") < val < float("inf"), label + " finite")
    return val


def is_hex64(value):
    return type(value) is str and len(value) == 64 and all(ch in HEX_CHARS for ch in value)


def is_case_name(value):
    return (
        type(value) is str
        and 2 <= len(value) <= 80
        and value[0] in CASE_START
        and all(ch in CASE_CHARS for ch in value)
    )


def evaluate(evidence):
    doc = exact_dict(evidence, TOP_KEYS, "evidence")
    need(type(doc["schema_version"]) is int and doc["schema_version"] == SCHEMA_VERSION, "schema_version")
    need(type(doc["track"]) is str and doc["track"] == TRACK, "track")
    need(type(doc["baseline"]) is str and doc["baseline"] == BASELINE, "baseline")
    need(type(doc["target_verdict"]) is str and doc["target_verdict"] == TARGET_VERDICT, "target_verdict")
    regs = doc["regulators"]
    need(type(regs) is list and tuple(regs) == REGULATORS, "regulators")
    need(is_hex64(doc["evidence_sha256"]), "evidence_sha256")

    budget = exact_dict(doc["budget"], BUDGET_KEYS, "budget")
    for key in BUDGET_KEYS:
        need(strict_int(budget[key], "budget." + key, 0, 0) == 0, "budget." + key)

    counts_raw = exact_dict(doc["counts"], COUNT_KEYS, "counts")
    counts = {key: strict_int(counts_raw[key], "counts." + key) for key in COUNT_KEYS}
    need(counts["audit_lean_axioms"] == 0, "audit_lean_axioms")
    need(counts["audit_lean_warnings"] == 0, "audit_lean_warnings")
    need(counts["target_lean_mutations_killed"] <= counts["target_lean_theorems"], "target_mutation_overcount")
    need(counts["audit_lean_mutations_killed"] <= counts["audit_lean_theorems"], "audit_mutation_overcount")
    need(counts["tamper_rejected"] + counts["tamper_accepted"] == counts["tamper_cases"], "tamper_sum")

    metrics_raw = exact_dict(doc["metrics"], RANGES, "metrics")
    bad = []
    for key, (low, high) in RANGES.items():
        val = strict_float(metrics_raw[key], "metrics." + key)
        if low == 0.0:
            need(val >= 0.0, "metrics." + key + " negative")
        if not (low <= val <= high):
            bad.append("metric:" + key)

    for key, expected in TARGET_COUNTS.items():
        if counts[key] != expected:
            bad.append("count:" + key)
    for key, minimum in MIN_COUNTS.items():
        if counts[key] < minimum:
            bad.append("count:" + key)
    if counts["target_lean_mutations_killed"] != counts["target_lean_theorems"]:
        bad.append("count:target_lean_mutations_killed")
    if counts["audit_lean_mutations_killed"] != counts["audit_lean_theorems"]:
        bad.append("count:audit_lean_mutations_killed")

    flags_raw = exact_dict(doc["flags"], ALL_FLAG_KEYS, "flags")
    flags = {key: strict_bool(flags_raw[key], "flags." + key) for key in ALL_FLAG_KEYS}
    for key in CORE_FLAGS:
        if not flags[key]:
            bad.append("flag:" + key)

    adv = exact_dict(doc["adversarial"], ADVERSARIAL_KEYS, "adversarial")
    ir_ratio = strict_float(adv["ir_regulated_upper_g4_ratio_max_min"], "adversarial.ir_ratio")
    need(ir_ratio >= 0.0, "adversarial.ir_ratio negative")
    eik_pct = strict_float(adv["eikonal_plus_disc_pole_recovery_pct"], "adversarial.eik_pct")
    need(0.0 <= eik_pct <= 200.0, "adversarial.eik_pct range")
    strict_bool(adv["pure_h0_disc_eikonal_x4_positive"], "adversarial.pure_h0_x4")
    hm_sens = strict_float(adv["higher_moment_c2_sensitivity"], "adversarial.hm_sens")
    need(hm_sens >= 0.0, "adversarial.hm_sens negative")
    arc_hw = strict_float(adv["subquadratic_arc_c2_halfwidth"], "adversarial.arc_hw")
    need(arc_hw >= 0.0, "adversarial.arc_hw negative")
    if flags["upper_dual_ir_basis_qualification"]:
        need(ir_ratio > 0.0, "upper_dual_ir_basis_qualification witness")
    if flags["c2_dispersion_arc_qualification"]:
        need(arc_hw < 1e12, "c2_dispersion_arc_qualification witness")

    tamper = doc["tamper"]
    need(type(tamper) is list and len(tamper) == counts["tamper_cases"], "tamper length")
    seen_cases = set()
    accepted_cases = []
    for row in tamper:
        rec = exact_dict(row, ("case", "stage", "accepted"), "tamper row")
        name = rec["case"]
        stage = rec["stage"]
        need(is_case_name(name) and name not in seen_cases, "tamper.case")
        need(type(stage) is str and stage in VALID_STAGES, "tamper.stage")
        seen_cases.add(name)
        if strict_bool(rec["accepted"], "tamper.accepted"):
            accepted_cases.append("tamper:" + stage + ":" + name)
    need(len(accepted_cases) == counts["tamper_accepted"], "tamper_accepted mismatch")

    if bad:
        return {"verdict": REFUTED, "reason": "scoped gates failed", "details": sorted(bad)}

    qualifications = list(accepted_cases)
    for key in QUALIFICATION_FLAGS:
        if flags[key]:
            qualifications.append("qualification:" + key)

    if qualifications:
        return {
            "verdict": AMENDED,
            "reason": "verifier or scope qualification",
            "details": sorted(qualifications),
        }
    return {
        "verdict": CONFIRMED,
        "reason": "all scoped gates passed without qualification",
        "details": [],
    }


def classify(evidence):
    try:
        return evaluate(evidence)
    except (ValueError, TypeError, RecursionError) as exc:
        return {"verdict": REFUTED, "reason": "invalid evidence", "details": [str(exc)]}
