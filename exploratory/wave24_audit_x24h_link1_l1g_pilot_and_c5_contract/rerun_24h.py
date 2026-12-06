"""Probe 6 and the C5 replay: rerun Track 24H at 76e0353 in a throwaway extraction.

The tree comes from `git archive 76e0353` (read-only); a bare-bones .git with
an alternates link and a detached HEAD lets 24H's ancestry tests read objects.
Nothing is checked out or merged in the audit worktree.  Every job goes
through guard.run_job (load check first, 2 threads, 30 core-minute cap).
"""

import hashlib
import json
import re
import shutil
import subprocess
import sys
import tempfile
from pathlib import Path

from common import FIXTURES, GATE, HERE, REPO, TRACK, TRACK_DIR, git_blob
from guard import LEDGER, run_job

PY = sys.executable
PDFFONTS = '/opt/homebrew/bin/pdffonts'


def extract(dest):
    repo = dest / 'repo'
    repo.mkdir()
    archive = subprocess.run(['git', 'archive', '--format=tar', TRACK], cwd=REPO, capture_output=True, check=True)
    subprocess.run(['tar', '-x', '-C', str(repo)], input=archive.stdout, check=True)
    common = Path(subprocess.check_output(['git', 'rev-parse', '--git-common-dir'], cwd=REPO, text=True).strip())
    if not common.is_absolute():
        common = (REPO / common).resolve()
    subprocess.run(['git', 'init', '-q', str(repo)], check=True)
    (repo / '.git/objects/info/alternates').write_text(str(common / 'objects') + '\n')
    (repo / '.git/HEAD').write_text(TRACK + '\n')
    return repo, repo / TRACK_DIR


def preregistration():
    listing = lambda commit: sorted(subprocess.check_output(
        ['git', 'ls-tree', '-r', '--name-only', commit, '--', TRACK_DIR], cwd=REPO, text=True).split())
    gate_files = listing(GATE)
    fixture_files = sorted(set(listing(FIXTURES)) - set(gate_files))
    final = listing(TRACK)
    unchanged = {Path(f).name: git_blob(GATE, f) == git_blob(TRACK, f) for f in gate_files}
    gate = json.loads(git_blob(GATE, f'{TRACK_DIR}/design_gate.json'))
    production = [f for f in final if f.endswith('.py') and not Path(f).name.startswith('test_')]
    fixture_refs = {Path(f).name: bool(re.search(r'fixtures|3e1ac64', git_blob(TRACK, f).decode()))
                    for f in production}
    times = {c: subprocess.check_output(['git', 'show', '-s', '--format=%cI', c], cwd=REPO, text=True).strip()
             for c in (GATE, FIXTURES, TRACK)}
    parents = {c: subprocess.check_output(['git', 'show', '-s', '--format=%P', c], cwd=REPO, text=True).strip()
               for c in (GATE, FIXTURES, TRACK)}
    return {'gate_files': [Path(f).name for f in gate_files], 'fixture_commit_adds': [Path(f).name for f in fixture_files],
            'final_file_count': len(final), 'gate_files_unchanged_at_final': unchanged,
            'rank_rule_at_gate': {k: gate['stage1']['rank'][k] for k in ('tolerance', 'factor')},
            'no_result_at_gate': not any(re.search(r'certificate|results|replay_results|wilson_box', f) for f in gate_files),
            'production_files_mentioning_fixtures': sorted(k for k, v in fixture_refs.items() if v),
            'commit_times': times, 'parents': parents}


def parse_pytest(text):
    counts = {}
    for key in ('passed', 'failed', 'skipped', 'warnings', 'errors', 'error'):
        m = re.search(rf'(\d+) {key}\b', text)
        counts[key] = int(m.group(1)) if m else 0
    return counts


def rerun(scratch):
    repo, folder = extract(scratch)
    out = {}
    proc, _ = run_job('24H pytest', [PY, '-B', '-m', 'pytest', '-p', 'no:cacheprovider', '-W', 'error', '-q'],
                      folder)
    tail = proc.stdout.decode()[-1500:]
    out['pytest'] = dict(parse_pytest(tail), exit=proc.returncode, tail=tail.strip().splitlines()[-1])

    committed = {}
    for path in folder.rglob('*'):
        if path.is_file():
            committed[str(path.relative_to(folder))] = hashlib.sha256(path.read_bytes()).hexdigest()
    proc, _ = run_job('24H reproduce.py all', [PY, '-B', 'reproduce.py', 'all'], folder)
    out['reproduce'] = {'exit': proc.returncode, 'stdout': proc.stdout.decode().strip().splitlines()[-6:]}
    changed = []
    for path in folder.rglob('*'):
        rel = str(path.relative_to(folder))
        if path.is_file() and '.mpl-cache' not in path.parts and committed.get(rel) != hashlib.sha256(path.read_bytes()).hexdigest():
            changed.append(rel)
    out['reproduce']['files_changed_vs_commit'] = sorted(changed)
    status = json.loads((folder / 'lean/status.json').read_text())
    out['lean'] = {'version': status['version'], 'theorems': len(status['theorems']), 'warnings': status['warnings'],
                   'sorry': status['sorry'], 'axioms': status['axioms'], 'mutations': status['mutations']}
    fonts = subprocess.check_output([PDFFONTS, str(folder / 'figures/wilson_widths.pdf')], text=True)
    out['figure_fonts'] = sorted({row.split()[0].rsplit('+', 1)[-1] for row in fonts.splitlines()[2:] if row.strip()})
    out['cpu_reported'] = [line for line in out['reproduce']['stdout'] if 'CPU' in line]
    return repo, folder, out


def classify_with_track(folder, scratch, items, label):
    records = scratch / f'{label}.json'
    result = scratch / f'{label}_out.json'
    records.write_text(json.dumps(items, allow_nan=False))
    proc, _ = run_job(f'24H classifier: {label}', [PY, '-I', '-B', str(HERE / 'harness_24h.py'), str(folder),
                                                   str(records), str(result)], scratch)
    if proc.returncode:
        raise RuntimeError(proc.stderr.decode()[-2000:])
    return json.loads(result.read_text())


def run(tamper_root_builder, base=None):
    """All extractions go to a fresh directory under the system temp area; it is
    left in place (no recursive deletes) and its path is returned."""
    from c5_audit import adversaries, archived_records
    scratch = Path(tempfile.mkdtemp(prefix='x24h-audit-', dir=base))
    pre = preregistration()
    (scratch / 'a').mkdir()
    _, _, out = rerun(scratch / 'a')
    pristine = Path(tempfile.mkdtemp(prefix='pristine-', dir=scratch))
    _, clean_folder = extract(pristine)
    archived = archived_records()
    items = ([{'name': f"{r['group']}:{r['name']}:raw", 'record': r['raw']} for r in archived] +
             [{'name': f"{r['group']}:{r['name']}:reviewed", 'record': r['reviewed']} for r in archived])
    track_archived = classify_with_track(clean_folder, scratch, items, 'archived')
    adv = adversaries()
    normal = [a for a in adv if not a['tamper_evidence']]
    tampered = [a for a in adv if a['tamper_evidence']]
    track_adv = classify_with_track(clean_folder, scratch, [
        {'name': a['name'], 'record': a['record'], 'admission': a['admission']} for a in normal], 'adversarial')
    tamper_folder = Path(tempfile.mkdtemp(prefix='tamper-', dir=scratch)) / 'track'
    shutil.copytree(clean_folder, tamper_folder)
    path = tamper_folder / 'inputs/24e/c5_runs.json'
    data = path.read_bytes()
    path.write_bytes(data[:-1] + b' ' + data[-1:])
    track_adv += classify_with_track(tamper_folder, scratch, [
        {'name': a['name'], 'record': a['record'], 'admission': a['admission']} for a in tampered], 'tampered')
    proc, _ = run_job('24H verdict harness', [PY, '-I', '-B', str(HERE / 'harness_verdict.py'), str(clean_folder),
                                              str(scratch / 'verdict_out.json')], clean_folder)
    if proc.returncode:
        raise RuntimeError(proc.stderr.decode()[-2000:])
    verdict_probe = json.loads((scratch / 'verdict_out.json').read_text())
    own_tamper = tamper_root_builder(scratch / 'own_tamper')
    return {'preregistration': pre, 'rerun': out, 'track_archived': track_archived,
            'track_adversarial': track_adv, 'verdict_probe': verdict_probe}, own_tamper
