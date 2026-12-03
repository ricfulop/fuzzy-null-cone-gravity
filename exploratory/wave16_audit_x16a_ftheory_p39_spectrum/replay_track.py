"""Rerun tests and mutate archived JSON in a disposable directory."""
import io
import json
import os
import re
import subprocess
import sys
import tarfile
import tempfile
from pathlib import Path

from reproduce import BASE_COMMIT, FOLDER, HERE, SOURCE, write

MUTATIONS = (
    ('base volume invariant','p39_geometry_handoff.json',('base','Kbar3'),19,'test_base_headline'),
    ('shifted order','p39_geometry_handoff.json',('flux','integrality','min_n_shifted'),1,'test_integrality_record'),
    ('Higgs node count','p39_spectrum_handoff.json',
     ('matter_curves','(1,2)_-1/2','singularities','nodes'),17,'test_genus_degree'),
    ('claimed rational h1','p39_spectrum_handoff.json',
     ('matter_curves','(3,2)_1/6','toric_line_bundles','2D6','h1_QQ'),0,None),
    ('fourfold Hodge h21','p39_geometry_handoff.json',('fourfold','hodge','h21'),5,None),
)
LEAN = Path('/Users/ricfulop/.elan/toolchains/leanprover--lean4---v4.36.0/bin/lean')


def git(*args):
    return subprocess.run(['git',*args],cwd=HERE.parents[1],capture_output=True)


def pytest_call(path, env, test=None):
    target = 'test_wave16_track16a.py'
    if test:
        target += '::'+test
    p = subprocess.run([sys.executable,'-m','pytest','-p','no:cacheprovider','-W','error','-v',target],
                       cwd=path,env=env,text=True,stdout=subprocess.PIPE,stderr=subprocess.STDOUT)
    summary = p.stdout.strip().splitlines()[-1]
    counts = {k:int(match[1]) if (match:=re.search(rf'(\d+) {k}\b',summary)) else 0
              for k in ('passed','failed','skipped','warnings')}
    return {'returncode':p.returncode,'summary':summary.strip('= '),**counts},p.stdout


def audit_all_axioms(path, env):
    source = (path/'lean'/'Track16A.lean').read_text()
    names = re.findall(r'^theorem (\w+)',source,flags=re.M)
    imports = re.findall(r'^import (.*)$',source,flags=re.M)
    assert imports in ([],['Init']) and not re.search(r'^prelude\b',source,re.M)
    # The appended declarations use qualified theorem names.
    checks = '\n'.join(f'#print axioms Track16A.{name}' for name in names)
    copy = path/'lean'/'AllAxioms.lean'
    copy.write_text(source+'\n'+checks+'\n')
    p = subprocess.run([str(LEAN),str(copy)],cwd=copy.parent,env=env,text=True,
                       stdout=subprocess.PIPE,stderr=subprocess.STDOUT,check=True)
    assert 'warning' not in p.stdout.lower()
    for name in names:
        assert f"'Track16A.{name}'" in p.stdout
    used = {a.strip() for printed in re.findall(r'depends on axioms: \[([^\]]*)\]',p.stdout)
            for a in printed.split(',') if a.strip()}
    assert used <= {'propext','Classical.choice','Quot.sound'}
    copy.unlink()
    return {'theorems_checked':len(names),'imports':imports or ['Init (implicit)'],'axioms':sorted(used)}


def hygiene():
    parents = git('rev-list','--first-parent','--max-count=4',SOURCE).stdout.decode().splitlines()
    assert parents[-1]==BASE_COMMIT
    assert all(git('merge-base','--is-ancestor','c3c4dca',ref).returncode==1
               for ref in (*parents,'HEAD','8b739c2','dd4807d'))
    env = dict(os.environ,OMP_NUM_THREADS='2',OPENBLAS_NUM_THREADS='2',MKL_NUM_THREADS='2',
               TORCH_NUM_THREADS='4',ELAN_OFFLINE='1',PYTHONDONTWRITEBYTECODE='1')
    archive = git('archive',SOURCE,'--',FOLDER)
    archive.check_returncode()
    with tempfile.TemporaryDirectory(prefix='x16a-track-replay-') as tmp:
        with tarfile.open(fileobj=io.BytesIO(archive.stdout)) as a:
            a.extractall(tmp,filter='data')
        path = Path(tmp)/FOLDER
        baseline,baseline_output = pytest_call(path,env)
        if baseline['returncode']:
            raise RuntimeError(baseline_output)
        p = subprocess.run([sys.executable,'-c','import json, lean_check; print(json.dumps(lean_check.check()))'],
                           cwd=path,env=env,text=True,capture_output=True,check=True)
        lean = json.loads(p.stdout)
        lean['audit_all_axioms'] = audit_all_axioms(path,env)
        mutation_results = []
        for label,file,keys,value,test in MUTATIONS:
            target = path/file
            original = target.read_bytes()
            data = json.loads(original)
            obj = data
            for key in keys[:-1]:
                obj = obj[key]
            prev = obj[keys[-1]]
            obj[keys[-1]] = value
            try:
                write(target,data)
                status,_ = pytest_call(path,env,test)
            finally:
                target.write_bytes(original)
            mutation_results.append({'label':label,'path':[file,*keys],'original':prev,'mutated':value,
                                     'caught':status['returncode']==1 and status['failed']>0,**status})
        lean['version'] = subprocess.check_output([str(LEAN),'--version'],text=True,env=env).strip()
    return {'track_first_parent_chain':parents,'quarantine_ancestor':False,
            'pytest':baseline,'lean':lean,'json_mutations':mutation_results}


if __name__=='__main__':
    write(HERE/'hygiene_result.json',hygiene())
