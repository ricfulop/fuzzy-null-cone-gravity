"""Frozen verdict code for Track 24J (erratum 51): every grade is computed from measured checks.

Nothing here hard-codes a grade. Each function takes the measurement dictionary written by the
committed computation and returns a grade; the tests flip one measured value at a time and check
that the grade moves (grade-flip test). design_gate.json pins this file's sha256 at the gate commit.
"""
from fractions import Fraction as Q
import hashlib
import json
from pathlib import Path, PurePosixPath
import re
import subprocess

ROOT = Path(__file__).resolve().parent
MARGIN = Q(100, 10**10)
PIECES = ("P1", "P2", "P3", "P4")
GATES = ("G0", "G1", "G2", "G3", "G4")


def _q(value):
    if type(value) not in (str, int):
        raise ValueError("measured rationals must be strings or integers")
    return Q(value)


def _grade(grade, kind=None, reason=""):
    return {"grade": grade, "kind": kind, "reason": reason}


# ------------------------------------------------------------------ gates

def grade_g0(m):
    """H10: rigorous sub-arc enclosure, pure-GR origin strictly inside the inner set on P1-P4."""
    if not isinstance(m, dict) or "pieces" not in m:
        return _grade("INCOMPLETE", None, "no G0 measurement")
    if m.get("rigorous") is not True:
        return _grade("FAIL", "data", "enclosure not rigorous")
    pieces = m["pieces"]
    if set(pieces) != set(PIECES):
        return _grade("INCOMPLETE", None, "missing pieces")
    bad = [p for p in PIECES if _q(pieces[p]["min_slack"]) <= MARGIN]
    if bad:
        return _grade("FAIL", "data", f"origin slack not above margin on {bad}")
    return _grade("PASS", None, "origin inside on all pieces")


def grade_g1(m):
    """Exact a3^2 transcription; BKZ (6.12) coefficient -1; bosonic (6.7) inside (6.13)."""
    if not isinstance(m, dict) or "checks" not in m:
        return _grade("INCOMPLETE", None, "no G1 measurement")
    c = m["checks"]
    needed = ("unit_coefficient", "label_map_24e_bkz", "row_residue_identity", "n8_slice_a3_zero")
    failed = [k for k in needed if c.get(k) is not True]
    if _q(c.get("bkz_612_a3sq_coefficient", "0")) != -1:
        failed.append("bkz_612_a3sq_coefficient")
    if _q(c.get("bosonic_613_slack_lower", "0")) <= MARGIN:
        failed.append("bosonic_613_slack_lower")
    if failed:
        return _grade("FAIL", "data", f"failed checks {failed}")
    return _grade("PASS", None, "transcription exact")


def grade_g2_literal(m):
    """Brief's wording: nonzero exact a3^2 coefficients in R3, R4; R1, R2 exactly 0."""
    if not isinstance(m, dict) or "coefficients" not in m:
        return _grade("INCOMPLETE", None, "no G2 measurement")
    c = {r: _q(v) for r, v in m["coefficients"].items()}
    if m.get("exact") is not True or m.get("smearing_finite") is not True:
        return _grade("FAIL", "data", "coefficients not exact or smearing not finite")
    if abs(c["R3"]) > MARGIN and abs(c["R4"]) > MARGIN and c["R1"] == 0 and c["R2"] == 0:
        return _grade("PASS", None, "pattern as specified")
    if c["R3"] == 0 and c["R4"] == 0 and abs(c["R1"]) > MARGIN and abs(c["R2"]) > MARGIN:
        return _grade("FAIL", "structural", "channel-swapped pattern: the a3^2 pole sits in the "
                      "dispersion channel s = t_B, so cf5 rows vanish exactly and cf3 rows carry <q>")
    return _grade("FAIL", "data", "pattern neither as specified nor channel-swapped")


def grade_g2_channel(m):
    """Diagnostic G2': exact, finite-smearing, nonzero in at least one frozen row."""
    if not isinstance(m, dict) or "coefficients" not in m:
        return _grade("INCOMPLETE", None, "no G2 measurement")
    c = [_q(v) for v in m["coefficients"].values()]
    if m.get("exact") is True and m.get("smearing_finite") is True and any(abs(x) > MARGIN for x in c):
        return _grade("PASS", None, "a3^2 enters at least one frozen row")
    return _grade("FAIL", "structural", "a3^2 absent from every frozen row")


def grade_g3(m):
    """a3 = 0: 24E boxes and 24H widths reproduced exactly (N8 control reported separately)."""
    if not isinstance(m, dict) or "boxes" not in m or "widths_24h" not in m:
        return _grade("INCOMPLETE", None, "no G3 measurement")
    if set(m["boxes"]) != set(PIECES):
        return _grade("INCOMPLETE", None, "missing pieces")
    bad = [p for p in PIECES if not (m["boxes"][p]["equal"] is True and m["boxes"][p]["tiled"] is True)]
    if bad or m["widths_24h"].get("equal") is not True:
        return _grade("FAIL", "data", f"replay mismatch on {bad} or 24H widths")
    return _grade("PASS", None, "exact replay")


def grade_g4_piece(p):
    """PASS only for a finite certified two-sided joint |a3| bound with margin."""
    bound = p.get("finite_joint_bound")
    if bound is not None:
        if p.get("unbounded_ray_certified") is True:
            raise ValueError("contradictory G4 measurement")
        if _q(p.get("exclusion_margin", "0")) > MARGIN:
            return _grade("PASS", None, f"|a3| <= {bound}")
        return _grade("OPEN", "data", "finite bound without margin")
    if (p.get("unbounded_ray_certified") is True and p.get("regular_C_certified") is True
            and p.get("origin_inner_certified") is True):
        return _grade("OPEN", "structural", "certified unbounded null ray (4 rows, 5 unknowns)")
    return _grade("OPEN", "data", "no finite bound and no certified obstruction")


def grade_g4(m):
    if not isinstance(m, dict) or set(m.get("pieces", {})) != set(PIECES):
        return {p: _grade("INCOMPLETE", None, "no G4 measurement") for p in PIECES}
    return {p: grade_g4_piece(m["pieces"][p]) for p in PIECES}


def grade_controls(m):
    """Erratum 33 controls; a control that cannot apply is reported, never silently passed."""
    out = {}
    for name, rec in m.items():
        if rec.get("applicable") is False:
            out[name] = "NOT-APPLICABLE"
        else:
            out[name] = "PASS" if rec.get("observed") == rec.get("expected") else "CONTROL_FAILURE"
    return out


# ------------------------------------------------------------------ pilot verdict

def pilot_verdict(grades, g2_key="G2"):
    """grades: {G0, G1, G2 (or G2'), G3: grade dict; G4: {piece: grade dict}}."""
    gates = {g: grades.get(g if g != "G2" else g2_key) for g in GATES}
    if any(v is None for v in gates.values()):
        return {"verdict": "INCOMPLETE", "failures": [], "stop_rule": False, "g4_pass_pieces": []}
    g4 = gates["G4"]
    flat = [gates[g]["grade"] for g in GATES[:4]] + [g4[p]["grade"] for p in PIECES]
    stop = [(g, gates[g]["kind"]) for g in ("G0", "G1") if gates[g]["grade"] == "FAIL"]
    if stop:
        return {"verdict": "PILOT-FAIL", "failures": stop, "stop_rule": True, "g4_pass_pieces": []}
    if "INCOMPLETE" in flat:
        return {"verdict": "INCOMPLETE", "failures": [], "stop_rule": False, "g4_pass_pieces": []}
    passing = [p for p in PIECES if g4[p]["grade"] == "PASS"]
    if all(gates[g]["grade"] == "PASS" for g in GATES[:4]):
        if len(passing) == len(PIECES):
            return {"verdict": "A3-BOUND-CERTIFIED", "failures": [], "stop_rule": False,
                    "g4_pass_pieces": passing}
        if passing:
            return {"verdict": "A3-BOUND-PARTIAL", "failures": [], "stop_rule": False,
                    "g4_pass_pieces": passing}
    failures = [(g, gates[g]["kind"]) for g in GATES[:4] if gates[g]["grade"] != "PASS"]
    kinds = sorted({g4[p]["kind"] for p in PIECES if g4[p]["grade"] != "PASS"})
    failures += [("G4", k) for k in kinds]
    return {"verdict": "PILOT-FAIL", "failures": failures, "stop_rule": False, "g4_pass_pieces": passing}


def pilot_label(v):
    if v["verdict"] != "PILOT-FAIL":
        return v["verdict"] + (f" {v['g4_pass_pieces']}" if v["verdict"] == "A3-BOUND-PARTIAL" else "")
    return "PILOT-FAIL [" + ", ".join(f"{g}-{k}" for g, k in v["failures"]) + "]"


# ------------------------------------------------------------------ L1-g, C5, next step

def l1g_grade(pilot):
    """L1-g stays OPEN overall without Standard Model content; record progress separately."""
    if pilot["verdict"] in ("A3-BOUND-CERTIFIED", "A3-BOUND-PARTIAL"):
        return {"grade": "OPEN", "progress": "PARTIAL-PROGRESS: certified a3 entry"}
    if pilot["verdict"] == "PILOT-FAIL" and all(k == "structural" for _, k in pilot["failures"]):
        return {"grade": "OPEN", "progress": "NO-A3-ENTRY: scoped structural obstruction banked"}
    return {"grade": "OPEN", "progress": "NO-A3-ENTRY"}


def c5_grade(replay):
    """READY iff every replayed record meets its pre-registered class, nothing crashes and
    each hardening item X02, X03, X04, X06 is verified by a measured check."""
    records = [r for group in replay["groups"].values() for r in group]
    mismatched = [r["name"] for r in records if r["got"] != r["expected"]]
    crashed = [r["name"] for r in records if r.get("crashed")]
    fixes = replay["fixes"]
    missing = [k for k in ("X02", "X03", "X04", "X06") if fixes.get(k) is not True]
    ok = not mismatched and not crashed and not missing and len(records) == replay["expected_count"]
    return {"grade": "READY" if ok else "NOT-READY", "mismatched": mismatched, "crashed": crashed,
            "unverified_fixes": missing, "records": len(records),
            "scope": "N=8 MHV slice on the frozen 24E rows; replay benchmarks are literal only"}


def next_step(pilot, candidates):
    """Cheapest candidate (by upper cost) whose precondition is met and which addresses the
    binding failure: G4 when it failed, else the first failed gate, else L1-g itself.
    Falls back to the cheapest met candidate."""
    failed = [g for g, _ in pilot["failures"]]
    target = "G4" if "G4" in failed else (failed[0] if failed else "L1-g")
    met = [c for c in candidates if c["precondition_met"] is True]
    aimed = [c for c in met if target in c["addresses"]]
    pool = aimed or met
    if not pool:
        return None
    best = min(pool, key=lambda c: (Q(c["cost_core_h"][1]), Q(c["cost_core_h"][0]), c["name"]))
    return {"name": best["name"], "cost_core_h": best["cost_core_h"], "addresses": target}


# ------------------------------------------------------------------ Link 1 v2 (pinned)

DEFINITION_PATH = "inputs/24h/link1_pass_definition_v2.json"
DEFINITION_SHA = "52b1f767bf6607d75c1ba59e30f683d4e39238bff2aaa07878aff423ceb0f1fd"
# Production approvals: empty. No reviewed Standard Model evidence exists in this release.
APPROVED_LINK1_ARTIFACTS = {}


def load_definition(path=DEFINITION_PATH, digest=DEFINITION_SHA):
    data = (ROOT / path).read_bytes()
    if hashlib.sha256(data).hexdigest() != digest:
        return None
    return json.loads(data)


def committed_bytes(commit, path):
    if not isinstance(commit, str) or not re.fullmatch(r"[0-9a-f]{40}", commit):
        return None
    if not isinstance(path, str) or not path or PurePosixPath(path).is_absolute():
        return None
    if ".." in PurePosixPath(path).parts or ":" in path:
        return None
    kind = subprocess.run(["git", "cat-file", "-t", commit], cwd=ROOT, capture_output=True, check=False)
    if kind.stdout != b"commit\n":
        return None
    obj = subprocess.run(["git", "show", f"{commit}:{path}"], cwd=ROOT, capture_output=True, check=False)
    return obj.stdout if obj.returncode == 0 else None


def supported_artifacts(definition, refs, contract, approvals, resolve):
    roles = definition.get("required_artifacts") if isinstance(definition, dict) else None
    if not isinstance(roles, dict) or not roles:          # X06: an empty role table fails closed
        return False
    if not isinstance(contract, str) or not contract.strip():
        return False
    schemes = set()
    for role, rules in roles.items():
        ref = refs.get(role)
        if not isinstance(ref, dict) or ref != approvals.get(role) or set(ref) != {"commit", "path", "sha256"}:
            return False
        data = resolve(ref["commit"], ref["path"])
        if data is None or hashlib.sha256(data).hexdigest() != ref["sha256"]:
            return False
        try:
            doc = json.loads(data)
        except (UnicodeError, ValueError):
            return False
        if not isinstance(doc, dict) or doc.get("role") != role or doc.get("contract") != contract:
            return False
        for key, expected in rules.items():
            if key == "requires_nonempty":
                if any(not isinstance(doc.get(k), (str, dict, list)) or not doc[k] for k in expected):
                    return False
            elif doc.get(key) != expected:
                return False
        if "ir_scheme" in doc:                              # X06: one IR scheme, a single value
            if not isinstance(doc["ir_scheme"], str) or not doc["ir_scheme"].strip():
                return False
            schemes.add(doc["ir_scheme"])
    return len(schemes) == 1


def link1(grades, refs=None, contract=None, approvals=None, resolve=committed_bytes, definition=None):
    definition = load_definition() if definition is None else definition
    if definition is None:
        return {"verdict": "LINK1-CONDITIONAL", "reason": "PASS definition digest mismatch: fail closed"}
    values = [grades.get(item) for item in definition.get("grades", [])]
    if not values:
        return {"verdict": "LINK1-CONDITIONAL", "reason": "empty grade list: fail closed"}
    if "OBSTRUCTED" in values:
        return {"verdict": "LINK1-FAIL", "reason": "an obstructed criterion"}
    approvals = APPROVED_LINK1_ARTIFACTS if approvals is None else approvals
    if all(v == "CERTIFIED" for v in values) and supported_artifacts(
            definition, refs or {}, contract, approvals, resolve):
        return {"verdict": "LINK1-PASS", "reason": "all criteria certified with approved artifacts"}
    return {"verdict": "LINK1-CONDITIONAL", "reason": "criteria not all certified or artifacts unapproved"}
