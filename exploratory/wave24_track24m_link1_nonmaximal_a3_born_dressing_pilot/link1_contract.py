"""Digest-pinned Wave 24H Link 1 contract, retained from Wave 24J."""
import hashlib
import json
from pathlib import Path, PurePosixPath
import re
import subprocess

ROOT = Path(__file__).resolve().parent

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
