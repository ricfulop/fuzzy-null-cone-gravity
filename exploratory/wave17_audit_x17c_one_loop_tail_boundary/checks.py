"""Archived hygiene, live mutations, interval-tail cross-check and Attack 1."""
from fractions import Fraction as Q
from hashlib import sha256
from pathlib import Path
import json
import subprocess
import sys

from reproduce import FAMILIES, independent_norms, read, v_polynomials


def tail(source):
    import mpmath as mp
    from flint import acb, arb, ctx
    import tailcert
    sys.set_int_max_str_digits(0)
    ctx.prec=128
    mp.mp.dps=55
    certs=source/'certs'
    cert=read(certs/'outside_b300_j1000_ray00.json')
    y=list(map(Q,cert['y']))
    poly=v_polynomials(y)
    flint_y=[tailcert.to_fmpq(v) for v in y]
    archived=read(certs/'tailcert_b300_j1000_ray00.json')['nodes']
    extension=read(source/'results'/'massext.json')['extension_nodes']
    entries=[archived[k] for k in (0,9,18,27,36,45,54,63,69,72)]
    entries += [dict(x=str(Q(extension[k]['x']))) for k in (1,4,8)]
    out=[]
    for n in entries:
        x=Q(n['x'])
        for family in FAMILIES:
            v=independent_norms(poly,x,family)
            fn,_=tailcert.make_integrand(flint_y,tailcert.to_fmpq(x),family)
            ball=acb.integral(fn,acb(tailcert.P_MIN),acb(tailcert.P_MAX),rel_tol=arb(2)**-40,
                              eval_limit=10**7).real
            val=arb(mp.nstr(v,53))
            up=n.get(family,{}).get('N_upper')
            upper_pass=up is None or (v <= mp.mpf(Q(up).numerator)/Q(up).denominator)
            out.append(dict(x=float(x),family=family,norm=float(v),contains=bool(ball.contains(val)),
                            archived_upper=upper_pass if up else None,ball=str(ball)))
            print(out[-1],file=sys.stderr,flush=True)
    return out


def archive(source,mirror):
    paths=[p for p in source.rglob('*') if p.is_file()]
    dif=subprocess.run(['diff','-r',str(source),str(mirror)],capture_output=True,text=True)
    bad=[]
    for p in paths:
        b=p.read_bytes()
        try:
            b.decode('utf-8')
        except UnicodeDecodeError:
            continue
        controls=sorted({i for i in b if (i<32 and i not in (9,10)) or i==127})
        if controls:
            bad.append([str(p.relative_to(source)),controls])
    return dict(files=len(paths),mirror_exit=dif.returncode,mirror_diff=dif.stdout.splitlines(),
                mirror_error=dif.stderr.splitlines(),control_bytes=bad)


def mutations(source):
    commands=[
        ('ray0_bracket', 'island_v2.json', ('rays',0,'best_bracket','inside'), '400', 'island_best_brackets_and_x3'),
        ('T6_verdict', 'matching_v2.json', ('verdict','islandT6'), 'OUTSIDE', 'matching_values or t6_box_covers_scheme_shifts or t6_membership_witnesses_exact'),
        ('model_cap_exponent', 'island_v2.json', ('model','caps'), '2(2J+1)dx/(pi lam x^5)', 'island'),
        ('certificate_cap_exponent','certs/outside_b300_j1000_p3_ray00.json',('model','cap_power'),4,'island_best_brackets_and_x3'),
    ]
    out={}
    for name,fn,chain,repl,select in commands:
        path=source/fn
        data=read(path)
        raw=path.read_bytes()
        branch=data
        for k in chain[:-1]:
            branch=branch[k]
        assert branch[chain[-1]]!=repl
        branch[chain[-1]]=repl
        try:
            path.write_text(json.dumps(data,allow_nan=False,indent=2)+'\n')
            p=subprocess.run([sys.executable,'-m','pytest','-p','no:cacheprovider','-W','error','-q',
                              'test_track17c.py','-k',select],cwd=source,capture_output=True,text=True)
        finally:
            path.write_bytes(raw)
        out[name]=dict(returncode=p.returncode,last_lines=p.stdout.splitlines()[-6:])
    return out


def lean(source):
    import lean_build as lb
    code=(source/'lean'/'T17C.lean').read_text()
    record=read(source/'results'/'lean_status.json')
    assert sha256(code.encode()).hexdigest()==record['lean_sha256']
    assert code.startswith(lb.CORE)
    body=code[len(lb.CORE):].split('#print axioms',1)[0]
    out={}
    for name,(mutate,keep) in lb.mutation_specs(record['sections']).items():
        part=lb.reduced(lb.CORE,[body],keep)
        changed=mutate(part)
        assert changed!=part
        clean,cleanlog=lb.run(part)
        status,log=lb.run(changed)
        out[name]=dict(kept=keep,control=clean,control_warnings=cleanlog.count('warning:'),
                       status=status,reason=next((x for x in log.splitlines() if 'error:' in x),''))
        print(name,out[name],file=sys.stderr,flush=True)
    return out


def attack(source):
    import attack1_facial as af
    from reproduce import dot
    state,_=af.system_in_memory()
    cert=read(source/'certs'/'attack1_exposing_16_1.json')
    y=list(map(Q,cert['y']))
    s,a,b,c=[[dot(y,row) for row in state[key]] for key in ('M_sc_s','M_0p_s','M_4p_s','M_04_s')]
    assert min(s)>=0 and all(i>=0 and j>=0 and 4*i*j>=k*k for i,j,k in zip(a,b,c))
    t=sum(s)+sum(a)+sum(b)
    d0,dg,da,daa,df=[dot(y,state[key]) for key in af.RHS_KEYS]
    crit=-da/(2*daa)
    aa=(*af.BOXA,crit) if daa<0 and af.BOXA[0]<=crit<=af.BOXA[1] else af.BOXA
    upper=max(d0+dg*g+da*v+daa*v*v for g in af.BOXG for v in aa)/t
    return dict(scalars=len(s),blocks=len(a),support_exact=[i for i,v in enumerate(y) if v],
                negative_rhs_or_pairing=False,min_scalar=float(min(s)),min_psd_det4=float(min(4*i*j-k*k for i,j,k in zip(a,b,c))),
                T=float(t),T_delta=float(t-Q(cert['T'])),uniform_bound=float(upper),uniform_bound_exact=str(upper),
                point_16_1=float((d0+16*dg+da+daa)/t),f0_dependence=float(df))


def linkage(source):
    import linkage as lk
    record=read(source/'results'/'linkage.json')
    new=[lk.evaluate(source/'certs'/e['witness']) for e in record['evaluations']]
    dif=max(abs(a['re_dispersive']-b['re_dispersive'])
            for got,ref in zip(new,record['evaluations']) for a,b in zip(got['rows'],ref['rows']))
    r0=next(r for r in new[1]['rows'] if r['J']==0 and r['s']==.75)
    linked=read(source/'results'/'linked.json')
    return dict(samples=sum(len(e['rows']) for e in new),
                maxima=[max(abs(r['re_dispersive']) for r in e['rows']) for e in new],
                max_abs_delta=dif,ray0=r0,linked_frozen=linked)


if __name__=='__main__':
    mode=sys.argv[1]
    src=Path(sys.argv[2]).resolve()
    sys.path.insert(0,str(src))
    result=globals()[mode](src,*map(Path,sys.argv[3:]))
    print(json.dumps(result,indent=2,allow_nan=False))
