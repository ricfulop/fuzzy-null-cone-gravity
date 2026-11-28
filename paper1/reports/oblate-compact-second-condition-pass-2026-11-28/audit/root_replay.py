#!/usr/bin/env python3
"""Independent stdlib replay of stored second-condition evidence; no geometry imports."""
import argparse
from dataclasses import dataclass
from fractions import Fraction as F
from math import comb, factorial
from pathlib import Path
import hashlib
import json
import subprocess
import sys

if hasattr(sys, 'set_int_max_str_digits'):
    sys.set_int_max_str_digits(0)
GRID=2**128

def rat(s):
    assert isinstance(s,str)
    v=F(s); assert str(v)==s
    return v

@dataclass(frozen=True)
class Box:
    lo:F
    hi:F
    def __post_init__(self):assert self.lo<=self.hi
    def __add__(self,o):
        o=box(o);return Box(self.lo+o.lo,self.hi+o.hi)
    __radd__=__add__
    def __neg__(self):return Box(-self.hi,-self.lo)
    def __sub__(self,o):return self+-box(o)
    def __rsub__(self,o):return box(o)+-self
    def __mul__(self,o):
        o=box(o);v=[a*b for a in (self.lo,self.hi) for b in (o.lo,o.hi)];return Box(min(v),max(v))
    __rmul__=__mul__
    def mid(self):return (self.lo+self.hi)/2
    def mag(self):return max(abs(self.lo),abs(self.hi))
    def rounded(self):return Box(F(self.lo*GRID//1,GRID),F(-(-self.hi*GRID//1),GRID))

def box(v):return v if isinstance(v,Box) else Box(F(v),F(v))
def dot(a,b):
    assert len(a)==len(b)
    return sum((x*y for x,y in zip(a,b)),F(0))
def mv(a,v):return [dot(row,v) for row in a]
def match(raw,want):
    if isinstance(want,Box):assert isinstance(raw,list) and len(raw)==2 and Box(*map(rat,raw))==want
    elif isinstance(want,F):assert rat(raw)==want
    elif isinstance(want,dict):
        assert type(raw) is dict and raw.keys()==want.keys()
        for k,v in want.items():match(raw[k],v)
    elif isinstance(want,list):
        assert type(raw) is list and len(raw)==len(want)
        for a,b in zip(raw,want):match(a,b)
    else:assert type(raw) is type(want) and raw==want

def walk(data,shape,fn):
    if not shape:return fn(data)
    assert type(data) is list and len(data)==shape[0]
    return [walk(v,shape[1:],fn) for v in data]

def replay(cert):
    e=cert['evidence'];sp=e['specs'];delta=F(1,225);needed=set(); spec_count=0
    def terms(raw):
        nonlocal spec_count
        assert type(raw) is list
        spec_count+=1
        for term in raw:
            assert set(term)=={'n','k','coefficient'}
            n,k=term['n'],term['k']; assert type(n) is int and type(k) is int and n>=0 and k>=0
            rat(term['coefficient']);needed.add((n,k))
        return raw
    walk(sp['gram'],(5,21),terms);walk(sp['stencil'],(3,3,6,6),terms)
    assert set(sp['beta'])=={'lambda','V'}
    for v in sp['beta'].values():walk(v,(2,),terms)
    for grade in sp['stencil'][2]:
        for row in (0,2):assert all(v==[] for v in grade[row])
    assert len(e['moments'])==len(needed)
    tab={}
    for row,(n,k) in zip(e['moments'],sorted(needed)):
        assert row['n']==n and row['k']==k and k*delta<1
        if k:
            seq=[F((-1)**j*comb(k+j-1,j),2*n+2*j+1)*delta**j for j in range(25)]
            low=sum(seq[:24]);v=Box(low,low+seq[24])
        else:v=box(F(1,2*n+1))
        match(row['interval'],v);tab[n,k]=v
    def integral(raw):return sum((rat(t['coefficient'])*tab[t['n'],t['k']] for t in raw),box(0)).rounded()
    grams=[]
    for grade in sp['gram']:
        g=[[None]*6 for _ in range(6)];it=iter(grade)
        for i in range(6):
            for j in range(i,6):g[i][j]=g[j][i]=integral(next(it))
        grams.append(g)
    stencil=walk(sp['stencil'],(3,3,6,6),integral)
    beta={k:walk(v,(2,),integral) for k,v in sp['beta'].items()}
    match(e['angular'],{'gram':grams,'stencil':stencil,'beta':beta});assert beta['V'][0].lo>0
    g=grams[0];q=[[v.mid() for v in row] for row in g];pre=e['preconditioner'];match(pre['Q'],q)
    inv=[[rat(v) for v in row] for row in pre['Q_inverse']];assert len(inv)==6 and all(len(r)==6 for r in inv)
    for a,b in ((q,inv),(inv,q)):
        assert [[dot(row,list(col)) for col in zip(*b)] for row in a]==[[F(i==j) for j in range(6)] for i in range(6)]
    rows=[sum((box(i==j)-dot(inv[i],list(col))).mag() for j,col in enumerate(zip(*g))) for i in range(6)]
    eta=max(rows);assert 0<=eta<1;match(pre['row_sum_bounds'],rows);match(pre['eta'],eta)
    def solves(raw,forcing):
        assert len(raw)==len(forcing);out=[]
        for n,(record,d) in enumerate(zip(raw,forcing)):
            rhs=d[:]
            for j in range(1,n+1):rhs=[x-y for x,y in zip(rhs,mv(grams[j],out[n-j]))]
            rhs=[x.rounded() for x in rhs];center=mv(inv,[x.mid() for x in rhs])
            residual=[x-y for x,y in zip(rhs,mv(g,center))];pr=mv(inv,residual);radius=max(x.mag() for x in pr)/(1-eta)
            sol=[(box(x)+Box(-radius,radius)).rounded() for x in center]
            match(record,{'rhs':rhs,'center':center,'residual':residual,'preconditioned_residual':pr,'correction_radius':radius,'solution':sol});out.append(sol)
        return out
    forcing=[[box(0) for _ in range(6)] for _ in range(5)];forcing[0][5]=box(400)
    a0=solves(e['solve_a0'],forcing)
    def curvature(a,orders,rows,ells):
        out=[]
        for n in range(orders):
            vals=[]
            for row in rows:
                v=box(0)
                for ell in ells:
                    for i in range(n+1):v+=F(factorial(n-i+ell),factorial(n-i))*dot(stencil[ell][i][row],a[n-i+ell])
                vals.append(v.rounded())
            out.append(vals)
        return out
    f0=curvature(a0,3,range(6),range(3));match(e['f0'],f0)
    def conv(a,b):return [a[0]*b[0],a[1]*b[0]+a[0]*b[1]]
    def residual(f,vi):
        r=F(3,2);wl=[v.rounded() for v in conv([r*r,2*r],[f[0][0],f[1][0]])];wv=[v.rounded() for v in conv([r**3,3*r*r],[f[0][vi],f[1][vi]])]
        dl=[(a-b).rounded() for a,b in zip(conv(beta['V'],wl),conv(beta['lambda'],wv))]
        return {'w_lambda':wl,'w_V':wv,'delta_lambda':dl}
    r0=residual(f0,2);match(e['residual0'],r0);d0=r0['delta_lambda'];assert F(-5292,1000)<d0[0].lo<=d0[0].hi<F(-5291,1000)
    a1=solves(e['solve_a1'],[[2*x for x in row] for row in f0]);f1=curvature(a1,2,(0,2),range(2));match(e['f1'],f1)
    r1=residual(f1,1);match(e['residual1'],r1);d1=r1['delta_lambda'];omega=(d0[0]*d1[1]-d0[1]*d1[0]).rounded();match(e['omega'],omega)
    assert F(266855,1000)<omega.lo<=omega.hi<F(266856,1000)
    assert cert['status']=='passed' and cert['failure_mode'] is None and cert['second_condition_independence_certified'] is True and type(cert['omega_sign']) is int and cert['omega_sign']==1
    names=['fixed_epsilon_frame_taylor','full_einstein_conformal_and_gauge','radial_gauss_codazzi_and_principal_rows','dewitt_dual_density_and_projection_factor','gram_and_stencil_taylor_product','validated_taylor_solves','homogeneous_shift_and_wronskian_sign','moment_grid_and_large_rational']
    assert cert['manufactured_controls']=={'case_count':8,'cases':[{'name':n,'passed':True} for n in names]}
    assert all(v is (k in ('odd_sector_only','single_point_only')) for k,v in cert['scope'].items())
    return {'moment_count':len(needed),'spec_scalar_count':spec_count,'gram_upper_Taylor_entries':105,'stencil_entries':324,'beta_Taylor_entries':4,'inverse_products':2,'validated_solves':8,'eta':str(eta),'omega_interval':[str(omega.lo),str(omega.hi)],'coarse_strict_omega_band':['266855/1000','266856/1000'],'old_delta_band_reproduced':True,'all_stored_intermediates_matched':True}

def sha(p):return hashlib.sha256(p.read_bytes()).hexdigest()
def events(path):return [json.loads(line[len('::orx:: '):]) for line in path.read_text().splitlines() if line.startswith('::orx:: ')]
def main():
    ap=argparse.ArgumentParser();ap.add_argument('--bundle',type=Path,required=True);ap.add_argument('--repo',type=Path,required=True);ap.add_argument('--engine',type=Path,required=True);ap.add_argument('--output',type=Path,required=True);args=ap.parse_args();b=args.bundle
    ex=json.loads((b/'execution.json').read_text());launch=json.loads((b/'launch.json').read_text());metrics=json.loads((b/'metrics.json').read_text());mark=json.loads((b/'terminal-evidence.json').read_text());samples=json.loads((b/'resource-samples.json').read_text());cp=b/'outputs/second-condition-certificate.json';cert=json.loads(cp.read_text());commit='467e56c6a4f91a7bddc8be4dc309773ae1a1095b'
    assert ex['source_commit']==launch['source_commit']==commit and ex['status']==ex['scientific_status']=='passed'
    assert ex['exit_code']==0 and ex['scientific_invocations']==1 and ex['group_disposition']=={'status':'empty','probe':'ESRCH'}
    assert ex['stop_reason'] is ex['supervisor_error'] is None
    for k in ('cleanup_errors','relay_errors','received_signals'):assert ex[k]==[]
    assert mark=={'status':'passed','execution_sha256':sha(b/'execution.json'),'metrics_sha256':sha(b/'metrics.json')}
    assert ex['metrics']==metrics and sha(cp)==ex['certificate_sha256']
    before=ex['source_sha256_before'];assert len(before)==14 and before==launch['source_sha256_before']==ex['source_sha256_after']==ex['source_snapshot_sha256_after']
    for rel,digest in before.items():
        p=b/'sources'/rel;assert sha(p)==digest
        assert p.read_bytes()==subprocess.check_output(['git','-C',str(args.repo),'show',commit+':paper1/'+rel])
    assert cert['input_sha256']==ex['checker_input_sha256']
    for key,row in cert['dependencies'].items():
        assert row['commit']=='8d4b6f8d89f6b4a490697ce5266a9f44aeffb7a2';assert row['sha256']==before[row['path']]==cert['input_sha256'][key]
        assert hashlib.sha256(subprocess.check_output(['git','-C',str(args.repo),'show',row['commit']+':paper1/'+row['path']])).hexdigest()==row['sha256']
    assert len(cert['dependencies'])==6
    child=events(b/'verification.log');engine=events(args.engine);assert len(child)==20 and len(engine)==22 and child==engine[1:-1]
    assert child[-1]['output_sha256']==sha(cp) and engine[-1]['m']==metrics
    phases=['input_verification','gram_jets','einstein_stencils','manufactured_controls','moment_enclosures','first_projection','first_curvature','second_projection','wronskian','final_export']
    for n,phase in enumerate(phases):
        for j,state in enumerate(('begin','end')):assert child[2*n+j]['phase']==phase and child[2*n+j]['state']==state and child[2*n+j]['step']==j
    assert len(samples)==ex['rss_sample_count']==16 and max(v['rss_bytes'] for v in samples)==ex['sampled_max_rss_bytes']==110804992
    replayed=replay(cert)
    report={'status':'root_exact_stored_evidence_and_provenance_GO','run_id':ex['run_id'],'source_commit':commit,'certificate_sha256':sha(cp),'certificate_bytes':cp.stat().st_size,'audit_script_sha256':sha(Path(__file__)),'replay':replayed,'provenance':{'source_Git_before_after_snapshot_count':14,'historical_dependency_count':6,'terminal_markers_verified':True,'raw_child_events':20,'raw_engine_events':22,'raw_child_events_match_engine':True,'one_clean_child_and_empty_group':True,'elapsed_seconds':ex['elapsed_seconds'],'rss_samples':16,'max_sampled_rss_bytes':110804992},'limits':{'science_imports':False,'scientific_controls_reexecuted':False,'scientific_invocations':0,'geometry_to_spec_recomputed':False,'stored_rational_evidence_replayed':True,'all_orders_or_evolution_claim':False}}
    with args.output.open('x') as stream:json.dump(report,stream,indent=2);stream.write('\n')
    print(json.dumps({'status':report['status'],'omega_band':replayed['coarse_strict_omega_band'],'moments':40,'solves':8,'audit_sha256':sha(args.output),'script_sha256':sha(Path(__file__))}))

if __name__=='__main__':main()
