"""Generate and check pure-Init certificates and three live mutations."""
import argparse
from fractions import Fraction as Q
import json
from math import lcm
from pathlib import Path
import re
import subprocess
from tempfile import NamedTemporaryFile

from controls import dump
from model import HERE

LEAN = Path('/Users/ricfulop/.elan/toolchains/leanprover--lean4---v4.36.0/bin/lean')
THEOREMS = ('fi_charge_sums', 'phase_contrasts', 'disjoint_baryon_requirements', 'subgroup_anomaly_residues')
ALLOWED_AXIOMS = {'propext', 'Classical.choice', 'Quot.sound'}
PREAMBLE = '''import Init

set_option maxRecDepth 100000
set_option maxHeartbeats 0

def sumCharge (terms : List (Int × List Int)) : List Int :=
  terms.foldl (fun acc (k, w) => List.zipWith (fun a b => a + k*b) acc w)
    (List.replicate 16 0)

def fiValid (terms : List (Int × List Int)) (target : List Int) : Bool :=
  terms.all (fun (k,w) => k > 0 && w.length == 16) && sumCharge terms == target

def contrastValid (rows : List (Int × List Int × Int)) (target : List Int)
    (geo phase : Int) : Bool :=
  sumCharge (rows.map (fun (k,w,_) => (k,w))) == target &&
    ((rows.foldl (fun a (k,_,r) => a + k*r) geo) % 4 == phase)

def baryonMultisetsDiffer (p2 p3 p4 p5 : Int) : Bool :=
  !([[p4,p5], [p5,p4]].any (fun x => x == [p2,p3]))

def subgroupValid (raw : List Int) (gauge gravity multiple denominator : Int) : Bool :=
  raw.all (fun r => multiple * (r + gauge) % denominator == 0) &&
    multiple * gravity % denominator == 0
'''


def lean(value):
    if isinstance(value,list):
        return '['+', '.join(map(lean,value))+']'
    if isinstance(value,tuple):
        return '('+', '.join(map(lean,value))+')'
    assert isinstance(value,int)
    return str(value)


def integral(value):
    value = Q(value)
    assert value.denominator == 1
    return int(value)


def groups(data):
    """Share one literal Lean input for runs with byte-identical certificates."""
    unique = {}
    for name,record in data.items():
        sig = json.dumps(record,sort_keys=True)
        if sig not in unique:
            unique[sig] = (name,record,[])
        unique[sig][2].append(name)
    return list(unique.values())


def source(data):
    definitions = []
    names = {t:[] for t in THEOREMS}
    for testid, pair, ids in groups(data):
        definitions.append('-- Identical certificates: '+', '.join(ids))
        suffix = testid.replace('-','_')
        d, s = pair['D1_certificate'], pair['S1_certificate']
        terms = [(k,[integral(24*Q(v)) for v in row])
                 for k,row in zip(d['integer_exponents'],d['invariant_weights'])]
        target = [integral(24*d['exponent_scale']*Q(v)) for v in d['FI_target']]
        names['fi_charge_sums'].append(f'fiValid d_{suffix} {lean(target)}')
        definitions.append(f'def d_{suffix} : List (Int × List Int) := {lean(terms)}')
        phase_values = []
        for label,cert in s['contrasts'].items():
            terms = [(coefficient,s['constraint_rows'][i][1],integral(4*Q(s['constraint_rows'][i][2])))
                     for i,coefficient in cert['combination']]
            geo = integral(4*Q(cert['geometric_difference']))
            phase = integral(4*Q(cert['phase_turns_mod_1']))
            phase_values.append(phase)
            tag = f's_{suffix}_{label}'
            definitions.append(f'def {tag} : List (Int × List Int × Int) := {lean(terms)}')
            names['phase_contrasts'].append(f'contrastValid {tag} {lean(cert["contrast_4p"])} ({geo}) ({phase})')
        definitions.append(f'def b_{suffix} : List Int := {lean(phase_values)}')
        names['disjoint_baryon_requirements'].append(
            f'baryonMultisetsDiffer (b_{suffix}[0]!) (b_{suffix}[1]!) (b_{suffix}[2]!) (b_{suffix}[3]!)')
        vals = [Q(v) for v in s['raw_geometric_mixed_turns'].values()]
        gauge, grav = [Q(s[k]) for k in ('raw_gauge_mixed_turns','raw_gravity_turns')]
        denominator = lcm(4, *(x.denominator for x in (*vals,gauge,grav)))
        definitions.append(f'def a_{suffix} : List Int := {lean([int(v*denominator) for v in vals])}')
        names['subgroup_anomaly_residues'].append(
            f'subgroupValid a_{suffix} ({int(gauge*denominator)}) ({int(grav*denominator)}) {s["order"]//2} {denominator}')
    return (PREAMBLE+'\n'+'\n'.join(definitions)+'\n\n'+'\n\n'.join(
        f'theorem {key} :\n  '+' &&\n  '.join(expr)+' := by\n  decide +kernel\n#print axioms '+key
        for key,expr in names.items())+'\n')


def run(text):
    with NamedTemporaryFile('w', prefix='LeanMutation', suffix='.lean', dir=HERE) as file:
        file.write(text)
        file.flush()
        return subprocess.run([str(LEAN),file.name], cwd=HERE, capture_output=True, text=True, timeout=150)


def main():
    parser = argparse.ArgumentParser()
    parser.add_argument('--write', action='store_true', help='Regenerate the checked Lean source')
    args = parser.parse_args()
    data = json.loads((HERE/'witnesses.json').read_text())
    src = source(data)
    path = HERE/'Checks.lean'
    if args.write:
        path.write_text(src)
    assert path.read_text() == src
    v = subprocess.check_output([str(LEAN),'--version'], text=True).strip()
    assert '4.36.0' in v
    checked = subprocess.run([str(LEAN),str(path)], cwd=HERE, capture_output=True, text=True, timeout=150)
    if checked.returncode:
        raise RuntimeError(checked.stdout+checked.stderr)
    output = checked.stdout+checked.stderr
    assert 'warning:' not in output and 'sorry' not in src and 'native_decide' not in src
    axioms = set()
    for found in re.findall(r'depends on axioms: \[([^\]]*)\]',output):
        axioms.update(key.strip() for key in found.split(','))
    assert axioms <= ALLOWED_AXIOMS, output
    assert all(t in output for t in THEOREMS)
    mutations = {}
    counterexamples = [
        ('fi_exponent',r'(def d_z4r_8 .*? := \[\()\d+',r'\g<1>0','fi_charge_sums'),
        ('phase_equation',r'(contrastValid s_z4r_8_x2 .*?\) \()\d+\)',r'\g<1>2)','phase_contrasts'),
        ('mixed_anomaly',r'(def a_z4r_8 .*? := \[)-?\d+',r'\g<1>10001','subgroup_anomaly_residues'),
    ]
    for name,pattern,replacement,theorem in counterexamples:
        changed, count = re.subn(pattern,replacement,src,count=1)
        assert count and changed != src
        result = run(changed)
        assert result.returncode and 'error:' in result.stdout + result.stderr
        combined = result.stdout + result.stderr
        assert 'is false' in combined, combined
        mutations[name] = {'rejected':True,'theorem':theorem}
    status = {'version':v,'theorems':list(THEOREMS),'warnings':0,'sorry':0,
              'axioms':sorted(axioms),'mutations':mutations,
              'witness_groups': [ids for _,_,ids in groups(data)]}
    dump('lean_status.json',status)
    print(json.dumps(status))


if __name__ == '__main__':
    main()
