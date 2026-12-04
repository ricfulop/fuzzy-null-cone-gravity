"""Summarize fresh archived checks after the full recheck and Lean compilation finish."""
from collections import Counter
from hashlib import sha256
from pathlib import Path
import json
import re
import subprocess
import sys

import numpy as np


def summarize(work):
    target=work/'exploratory'/'wave17_track17c_one_loop_tail_boundary'
    recheck=json.loads((work/'recheck_rebuilt.json').read_text())
    pinned=json.loads((work/'recheck_pinned.json').read_text())
    assert int((work/'recheck.exit').read_text())==0
    new={}
    for p in sorted((work/'states').glob('states38*.npz')):
        h=sha256()
        with np.load(p) as states:
            for k in ('sc_rows','sc_cap','bl_rows','bl_cap','sc_meta','bl_meta'):
                h.update(np.ascontiguousarray(states[k]).tobytes())
        new[p.stem.removeprefix('states38_')]=h.hexdigest()
    assert new==recheck['states_sha256']==pinned['states_sha256']
    kinds=Counter(v['kind'] for v in recheck['files'].values())
    pytestlog=(work/'pytest_complete.log').read_text()
    last=next(s for s in reversed(pytestlog.splitlines()) if 'passed' in s and ' in ' in s)
    counts={k:next(iter(map(int,re.findall(rf'([0-9]+) {k}\b',last))),0)
            for k in ('passed','failed','skipped','warnings')}
    lean=(work/'lean_audit.log').read_text()
    code=(target/'lean'/'T17C.lean').read_text()
    deps=re.findall(r'depends on axioms: \[([^\]]*)\]',lean)
    ax=sorted({x.strip() for group in deps for x in group.split(',') if x.strip()})
    ntheorems=len(re.findall(r'^theorem ',code,re.M))
    seen=len(deps)+lean.count('does not depend on any axioms')
    assert (work/'lean_audit.exit').read_text().strip()=='0' and seen==ntheorems
    lean_exe=Path.home()/'.elan'/'toolchains'/'leanprover--lean4---v4.36.0'/'bin'/'lean'
    version=subprocess.check_output([str(lean_exe),'--version'],text=True).strip()
    bases=('35f67a9','c3c4dca','a0a5f68','417c8be')
    commits=('HEAD','3b8bac9','0983877','33bf4aa')
    ancestry={c:{p:subprocess.run(['git','merge-base','--is-ancestor',p,c],check=False).returncode
                 for p in bases} for c in commits}
    assert ancestry['HEAD'][bases[0]]==0 and all(r[p]==1 for r in ancestry.values() for p in bases[1:])
    return dict(recheck=recheck['summary'],recheck_by_kind=dict(kinds),state_hashes=new,
                upstream_pytest=counts,upstream_pytest_failure='test_attack1_exposing_certificate_exact',
                lean=dict(theorems=ntheorems,observed_dependencies=seen,axioms=ax,
                          warnings=lean.count('warning:'),errors=lean.count('error:'),
                          sorry=len(re.findall(r'\bsorry\b',code)),version=version,
                          native_decide=len(re.findall(r'\bnative_decide\b',code))),
                ancestry=ancestry)


if __name__=='__main__':
    print(json.dumps(summarize(Path(sys.argv[1])),indent=2,allow_nan=False))
