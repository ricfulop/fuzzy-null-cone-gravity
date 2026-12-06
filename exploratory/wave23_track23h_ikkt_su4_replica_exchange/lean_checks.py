"""Compile Track23H.lean (Lean 4.36.0, pure Init), check axioms, sorry, native_decide and warnings, and run
live mutations (each must break compilation). Writes results/lean_checks.json."""
from __future__ import annotations

import json
import os
import re
import subprocess
import sys

sys.dont_write_bytecode = True

HERE = os.path.dirname(os.path.abspath(__file__))
LEAN = '/Users/ricfulop/.elan/toolchains/leanprover--lean4---v4.36.0/bin/lean'
SRC = os.path.join(HERE, 'Track23H.lean')
ALLOWED = {'propext', 'Classical.choice', 'Quot.sound'}
MUTATIONS = [
    ('theorem classical_su4_omega8 : classicalTrace 4 8 = 45', 'theorem classical_su4_omega8 : classicalTrace 4 8 = 46'),
    ('= 7464 / 385', '= 7465 / 385'),
    ('= 3136 / 625', '= 3137 / 625'),
    ('theorem barrier_su4_omega8 : radialV 15 8 1 = 25 / 2', 'theorem barrier_su4_omega8 : radialV 15 8 1 = 13'),
    ('radialV C Om (Om / 8) = 5 * C', 'radialV C Om (Om / 8) = 6 * C'),
]


def strip_comments(s):
    s = re.sub(r'/-.*?-/', '', s, flags=re.S)
    return re.sub(r'--[^\n]*', '', s)


def compile_src(text):
    env = dict(os.environ, ELAN_OFFLINE='1')
    r = subprocess.run([LEAN, '--stdin'], input=text, capture_output=True, text=True, env=env, cwd=HERE)
    return r.returncode, r.stdout + r.stderr


def run():
    with open(SRC) as f:
        src = f.read()
    code, out = compile_src(src)
    body = strip_comments(src)
    axioms = set()
    for m in re.finditer(r"depends on axioms: \[([^\]]*)\]", out):
        axioms |= {a.strip() for a in m.group(1).split(',') if a.strip()}
    res = {
        'lean': LEAN, 'exit_code': code,
        'errors': out.count('error'), 'warnings': out.count('warning'),
        'theorems': len(re.findall(r'^theorem ', body, flags=re.M)),
        'sorry': body.count('sorry'), 'native_decide': body.count('native_decide'),
        'axioms': sorted(axioms), 'axioms_ok': axioms <= ALLOWED,
        'mutations': [],
    }
    for old, new in MUTATIONS:
        assert src.count(old) == 1, old
        c2, o2 = compile_src(src.replace(old, new))
        res['mutations'].append({'from': old, 'to': new, 'exit_code': c2, 'broke': c2 != 0 and 'error' in o2})
    res['mutations_live'] = sum(1 for m in res['mutations'] if m['broke'])
    os.makedirs(os.path.join(HERE, 'results'), exist_ok=True)
    with open(os.path.join(HERE, 'results', 'lean_checks.json'), 'w') as f:
        json.dump(res, f, indent=1, allow_nan=False)
        f.write('\n')
    return res


if __name__ == '__main__':
    r = run()
    print(json.dumps({k: v for k, v in r.items() if k != 'mutations'}, indent=1))
