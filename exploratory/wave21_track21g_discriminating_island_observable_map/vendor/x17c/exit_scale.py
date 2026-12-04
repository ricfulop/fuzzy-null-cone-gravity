"""Best exclusion along the T6 ray among the available frozen separators."""
import json
from fractions import Fraction as F
from math import ceil
from pathlib import Path
import sys

from reproduce import LAM, dot, read

sys.set_int_max_str_digits(0)


def exclusions(source,reach_path):
    cdata=read(source/'matching_v2.json')
    control=list(map(F,cdata['membership']['center_dyadic']))
    modular=list(map(lambda a:F(str(a)),cdata['total_at_gap'].values()))
    distance=max(abs(x-y) for x,y in zip(control,modular))
    reach=read(reach_path)['controls']
    export=read(source/'certs'/'t6rows_islandT6.json')
    lam=F(export['config']['lam'])
    ratio=LAM/lam
    src=export['source']
    C=export['C']
    best={}
    for p in sorted((source/'certs').glob('outside_b300_j1000*.json')):
        cert=read(p)
        model=cert['model']
        if model['factor']!=4:
            continue
        power=model.get('cap_power',4)
        y=list(map(F,cert['y']))
        yc=[dot(y,col) for col in zip(*C)]
        bdot=dot(y,src)
        old=F(cert['sigma_explicit_robust_upper'])+F(cert['tail_upper'])
        # Cover independently rounded T6 caps with 1e-12 slack in rescaling the weighted support.
        sig=ratio*old*(1+F(1,10**12))
        for label,values in [('dyadic',control),('modular',modular)]:
            slope=dot(yc,values)
            if slope<=0:
                continue
            threshold=(sig-bdot)/slope
            prior=best.get((power,label))
            if prior is None or threshold<prior[0]:
                synthetic=ceil(threshold)+1
                assert bdot+synthetic*slope>sig
                best[(power,label)]=(threshold,p.name,synthetic)
    answer={}
    h=F(1,4)
    for (power,label),v in sorted(best.items()):
        lower=max(int(k) for k,r in reach[f'T6_p{power}']['direction']['lower_checks'].items()
                  if r.get('exact'))
        # Mix a certified point Lc with c+[-h,h]^4. On the unrounded direction m,
        # the needed translated box point has displacement s(m-c)/(1-(s-1)/(L-1)).
        lower=F(lower) if label=='dyadic' else h*lower/(h+distance*(lower-1))
        answer[f'p{power}_{label}']=dict(lower=float(lower),lower_rational=str(lower),
                                        upper=float(v[0]),rational=str(v[0]),
                                        separator=v[1],outside_scale=v[2])
    return answer


if __name__=='__main__':
    print(json.dumps(exclusions(*map(Path,sys.argv[1:])),allow_nan=False,indent=2))
