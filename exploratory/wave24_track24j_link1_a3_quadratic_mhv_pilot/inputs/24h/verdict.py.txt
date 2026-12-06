"""Frozen erratum-60 and two-stage grade rules."""

import hashlib
import json
from pathlib import Path, PurePosixPath
import re
import subprocess


ROOT = Path(__file__).resolve().parent
DEFINITION = json.loads((ROOT / 'link1_pass_definition_v2.json').read_text())
ARTIFACTS = DEFINITION['required_artifacts']
STAGE1 = ('transcription', 'poles', 'tree_parity', 'coupled_caps', 'rank',
          'consistency', 'positive_controls', 'negative_controls')
STAGE2 = ('support', 'enclosures')
C5 = ('replay', 'critical_guards', 'reachability', 'adversarial')
# This release has no reviewed Standard Model evidence. An auditor must review
# future approvals and pin them here; the entry point never trusts caller data.
APPROVED_LINK1_ARTIFACTS = {}


def committed_bytes(commit, path):
    """Read only a pinned object; neither a worktree file nor a caller revision."""
    if not isinstance(commit, str) or not re.fullmatch(r'[0-9a-f]{40}', commit):
        return None
    if not isinstance(path, str) or not path or PurePosixPath(path).is_absolute():
        return None
    if '..' in PurePosixPath(path).parts or ':' in path:
        return None
    kind = subprocess.run(['git', 'cat-file', '-t', commit], cwd=ROOT,
                          capture_output=True, check=False)
    if kind.stdout != b'commit\n':
        return None
    obj = subprocess.run(['git', 'show', f'{commit}:{path}'], cwd=ROOT,
                         capture_output=True, check=False)
    return obj.stdout if obj.returncode == 0 else None


def supported_artifacts(refs, contract, approvals, resolve):
    """The production approvals and resolver are separate from submitted refs."""
    if not isinstance(contract, str) or not contract.strip():
        return False
    for role, rules in ARTIFACTS.items():
        ref = refs.get(role)
        if not isinstance(ref, dict) or ref != approvals.get(role):
            return False
        if set(ref) != {'commit', 'path', 'sha256'}:
            return False
        data = resolve(ref['commit'], ref['path'])
        if data is None or hashlib.sha256(data).hexdigest() != ref['sha256']:
            return False
        try:
            doc = json.loads(data)
        except (UnicodeError, ValueError):
            return False
        if not isinstance(doc, dict) or doc.get('role') != role or doc.get('contract') != contract:
            return False
        for key, expected in rules.items():
            if key == 'requires_nonempty':
                if any(not isinstance(doc.get(k), (str, dict, list)) or not doc[k]
                       for k in expected):
                    return False
            elif doc.get(key) != expected:
                return False
    return True


def _link1(grades, refs, contract, approvals, resolve):
    values = [grades.get(item) for item in DEFINITION['grades']]
    if 'OBSTRUCTED' in values:
        return 'LINK1-FAIL'
    if all(value == 'CERTIFIED' for value in values) and supported_artifacts(
            refs, contract, approvals, resolve):
        return 'LINK1-PASS'
    return 'LINK1-CONDITIONAL'


def link1(grades, refs=None, contract=None):
    return _link1(grades, refs or {}, contract, APPROVED_LINK1_ARTIFACTS, committed_bytes)


def pilot(stage1, stage2):
    for failure, label in (('STRUCTURAL', 'PILOT-FAIL-STRUCTURAL'),
                           ('DATA_FAILURE', 'PILOT-FAIL-DATA-OR-TRANSCRIPTION'),
                           ('CONTROL_FAILURE', 'PILOT-FAIL-CONTROL')):
        if any(stage1.get(item) == failure for item in STAGE1):
            return label
    if not all(stage1.get(item) == 'PASS' for item in STAGE1):
        return 'INCOMPLETE'
    if all(stage2.get(item) == 'PASS' for item in STAGE2):
        return 'L1G-STEP1-CERTIFIED'
    return 'L1G-STEP1-PILOT-PASS'


def interface_grade(grades):
    return 'READY' if all(grades.get(item) == 'PASS' for item in C5) else 'NOT-READY'
