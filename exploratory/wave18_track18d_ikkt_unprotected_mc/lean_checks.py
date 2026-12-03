"""Compile Track18D.lean with pure-Init Lean 4.36.0 and run live mutations.

Writes results/lean_checks.json: theorem count, warnings, sorry, native_decide, axioms per theorem,
and for each mutation whether Lean rejected it (it must).
"""
from __future__ import annotations

import json
import os
import re
import subprocess
import sys

HERE = os.path.dirname(os.path.abspath(__file__))
LEAN = '/Users/ricfulop/.elan/toolchains/leanprover--lean4---v4.36.0/bin/lean'
SRC = os.path.join(HERE, 'Track18D.lean')
ALLOWED_AXIOMS = {'propext', 'Classical.choice', 'Quot.sound'}

# (description, old, new): each mutated file must fail to compile.
MUTATIONS = [
    ('classical value at Omega = 8 changed 18 -> 19',
     '((3 ^ 3 - 3 : Rat) / 12) = 18 :=', '((3 ^ 3 - 3 : Rat) / 12) = 19 :='),
    ('one-loop SO(7) coefficient 536/35 -> 537/35',
     '(64 : Rat) * (3 / (9 * 1 * 2 + 2) + 5 / (9 * 2 * 3 + 2)) = 536 / 35', '(64 : Rat) * (3 / (9 * 1 * 2 + 2) + 5 / (9 * 2 * 3 + 2)) = 537 / 35'),
    ('one-loop cancellation fluctuation coefficient 1688/189 -> 1689/189',
     '(6032 / 945 : Rat) + 1688 / 189 = 536 / 35', '(6032 / 945 : Rat) + 1689 / 189 = 536 / 35'),
    ('barrier height 5 Omega^4/24576 -> 7 Omega^4/24576',
     '(O / 8) ^ 4 / 2 - O * (O / 8) ^ 3 / 3 + 3 * O ^ 2 * (O / 8) ^ 2 / 64 = 5 * O ^ 4 / 24576',
     '(O / 8) ^ 4 / 2 - O * (O / 8) ^ 3 / 3 + 3 * O ^ 2 * (O / 8) ^ 2 / 64 = 7 * O ^ 4 / 24576'),
    ('Ward identity W1 normalization 3/128 -> 3/64',
     'S = 36 - 3 * O ^ 2 * T / 128', 'S = 36 - 3 * O ^ 2 * T / 64'),
]


def _env():
    env = dict(os.environ)
    env['ELAN_OFFLINE'] = '1'
    return env


def compile_text(text):
    p = subprocess.run([LEAN, '--stdin'], input=text, capture_output=True, text=True, env=_env())
    return p.returncode, p.stdout + p.stderr


def main():
    with open(SRC) as fh:
        src = fh.read()
    p = subprocess.run([LEAN, SRC], capture_output=True, text=True, env=_env())
    out = p.stdout + p.stderr
    theorems = re.findall(r'^theorem\s+(\w+)', src, flags=re.M)
    axioms = {}
    for name in theorems:
        m = re.search(rf"'{name}' depends on axioms: \[([^\]]*)\]", out)
        if m:
            axioms[name] = sorted(a.strip() for a in m.group(1).split(',') if a.strip())
        elif re.search(rf"'{name}' does not depend on any axioms", out):
            axioms[name] = []
        else:
            axioms[name] = None
    code_only = re.sub(r'/-.*?-/', '', src, flags=re.S)
    res = {
        'lean': LEAN, 'exit_code': p.returncode, 'n_theorems': len(theorems), 'theorems': theorems,
        'n_warnings': len(re.findall(r'warning', out, flags=re.I)),
        'n_errors': len(re.findall(r'error', out, flags=re.I)),
        'n_sorry': len(re.findall(r'\bsorry\b', code_only)),
        'n_native_decide': len(re.findall(r'native_decide', code_only)),
        'axioms': axioms,
        'axioms_ok': all(v is not None and set(v) <= ALLOWED_AXIOMS for v in axioms.values()),
        'mutations': [],
    }
    for desc, old, new in MUTATIONS:
        if src.count(old) != 1:
            raise SystemExit(f'mutation anchor not unique: {desc}')
        rc, mout = compile_text(src.replace(old, new))
        res['mutations'].append({'mutation': desc, 'exit_code': rc, 'rejected': rc != 0})
    res['n_mutations_rejected'] = sum(m['rejected'] for m in res['mutations'])
    with open(os.path.join(HERE, 'results', 'lean_checks.json'), 'w') as fh:
        json.dump(res, fh, indent=1, allow_nan=False)
    print(json.dumps({k: res[k] for k in ('exit_code', 'n_theorems', 'n_warnings', 'n_sorry', 'n_native_decide',
                                          'axioms_ok', 'n_mutations_rejected')}))
    return 0 if (res['exit_code'] == 0 and res['n_warnings'] == 0 and res['axioms_ok']
                 and res['n_mutations_rejected'] == len(MUTATIONS)) else 1


if __name__ == '__main__':
    sys.exit(main())
