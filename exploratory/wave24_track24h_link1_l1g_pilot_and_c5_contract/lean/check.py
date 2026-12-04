"""Generate Wilson vertex assertions and compile them with live mutations."""

import re
import subprocess
from tempfile import TemporaryDirectory

from exact import LOG, Model, Q, ROOT, load


LEAN = '/Users/ricfulop/.elan/toolchains/leanprover--lean4---v4.36.0/bin/lean'


def vertex_source():
    pieces = load('wilson_box_widths.json')['pieces']
    model = Model()
    out = ['import Init', '', '-- Closed rational interval endpoints for a fixed sample vertex.',
           'def loTerm (g lo hi : Rat) : Rat := if 0 ≤ g then g*lo else g*hi',
           'def hiTerm (g lo hi : Rat) : Rat := if 0 ≤ g then g*hi else g*lo', '']
    for i, (piece, vid, row) in enumerate((('P1', 0, 2), ('P4', 15, 1)), 1):
        box = pieces[piece]
        coupling = Q(box['lambda'][1])
        log = LOG[0 if i == 1 else 1]
        radius = model.r[row]/coupling
        source, columns = list(model.components(coupling, log))[row]
        vertex = box['vertices'][vid]['point']
        out.append(f'-- {piece}, vertex {vid}, R{row+1}, lambda = {coupling}, ln E = {log}.')
        out.append(f'def radius{i} : Rat := {radius}')
        for label in ('lo', 'hi'):
            rhs = ' + '.join([f'({getattr(source, label)})'] + [
                f'{label}Term ({point}) ({col.lo}) ({col.hi})' for point, col in zip(vertex, columns)])
            out.append(f'def {label}{i} : Rat := {rhs}')
        out.append(f'theorem vertex{i} : -radius{i} ≤ lo{i} ∧ hi{i} ≤ radius{i} := by decide +kernel')
        out.append(f'#print axioms vertex{i}')
        out.append('')
    return '\n'.join(out)


def compile_source(path):
    return subprocess.run([LEAN, str(path)], cwd=ROOT, capture_output=True, text=True, check=False)


def verify():
    version = subprocess.check_output([LEAN, '--version'], text=True).strip()
    assert 'version 4.36.0' in version
    vertex_file = ROOT/'lean/Widths.lean'
    vertex_file.write_text(vertex_source())
    files = [ROOT/'lean/Wave24H.lean', vertex_file]
    allowed_axioms = {'propext', 'Classical.choice', 'Quot.sound'}
    proofs = []
    axioms = set()
    for file in files:
        source = file.read_text()
        assert not re.search(r'\bsorry\b|native_decide', source)
        process = compile_source(file)
        log = process.stdout + process.stderr
        if process.returncode or 'warning:' in log:
            raise RuntimeError(log)
        reported = re.findall(r"'([^']+)' (?:depends on axioms: \[([^\]]*)\]|does not depend on any axioms)", log)
        assert len(reported) == len(re.findall(r'^theorem ', source, flags=re.M))
        for name, used in reported:
            proofs.append(name)
            axioms.update(a.strip() for a in used.split(',') if a.strip())
    assert axioms <= allowed_axioms

    changes = [('F34 coefficient', '/(360*', '/(361*'),
               ('cutoff lower gate', 'l < -10', 'l < -11'),
               ('artifact count', 'verifiedRoles == 6', 'verifiedRoles == 0')]
    text = files[0].read_text()
    mutations = {}
    with TemporaryDirectory(dir=ROOT/'lean', prefix='mutation-') as scratch:
        for name, before, after in changes:
            assert text.count(before) == 1
            file = ROOT / scratch / 'Changed.lean'
            file.write_text(text.replace(before, after))
            process = compile_source(file)
            assert process.returncode and 'error:' in (process.stdout+process.stderr)
            mutations[name] = 'REJECTED'
    return {'version': version, 'theorems': proofs, 'warnings': 0, 'sorry': 0,
            'axioms': sorted(axioms), 'mutations': mutations}
