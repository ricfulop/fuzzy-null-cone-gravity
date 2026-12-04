"""Run and mutate the local exact-arithmetic certificate."""
import re
import subprocess

from jobs import wait_for_load
from recompute import HERE, dump

LEAN = '/Users/ricfulop/.elan/toolchains/leanprover--lean4---v4.36.0/bin/lean'
MUTATIONS = [('= 536 *', '= 537 *'), ('= 240 ∧', '= 239 ∧'),
             ('2436 * projectedDen', '3400 * projectedDen')]


def compile_text(text):
    wait_for_load()
    return subprocess.run([LEAN, '--stdin'], input=text, text=True, capture_output=True)


def run():
    text = (HERE/'Audit.lean').read_text()
    code = '\n'.join(line.split('--')[0] for line in text.splitlines())
    base = compile_text(text)
    output = base.stdout + base.stderr
    axioms = {name.strip() for match in re.findall(r'depends on axioms: \[([^\]]*)\]', output)
              for name in match.split(',') if name.strip()}
    assert axioms <= {'propext', 'Classical.choice', 'Quot.sound'}
    assert base.returncode == 0, output
    assert not re.search(r'\b(?:sorry|native_decide)\b', code) and 'warning:' not in output
    mutations = []
    for old, new in MUTATIONS:
        assert text.count(old) == 1
        case = compile_text(text.replace(old, new))
        assert case.returncode != 0 and 'error:' in case.stdout + case.stderr
        mutations.append({'change': f'{old} to {new}', 'failed_as_expected': True})
    return {'theorems': len(re.findall(r'^theorem ', code, re.M)), 'warnings': 0, 'sorry': 0,
            'axioms': sorted(axioms), 'version': subprocess.check_output([LEAN, '--version'], text=True).strip(),
            'mutations': mutations, 'output': output}


if __name__ == '__main__':
    dump('lean_replay.json', run())
