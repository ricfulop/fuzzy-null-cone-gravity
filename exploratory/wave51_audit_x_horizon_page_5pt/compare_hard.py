"""Compare fresh five-point amplitudes against the pinned implementation in a child."""
from decimal import Decimal as D
import json
from pathlib import Path

from horizon import W50,child

SCRIPT=r"""
from decimal import Decimal as D,localcontext
from fractions import Fraction
import json,sys
sys.path.insert(0,sys.argv[1])
import h2_5pt_cinf as w
fresh=json.loads(open(sys.argv[2]).read())['five_point']['fresh']
out=[]
for sample in fresh:
    with localcontext() as ctx:
        ctx.prec=w.PREC
        l,t=[[[D(Fraction(x).numerator)/D(Fraction(x).denominator) for x in v] for v in side] for side in sample['spinors']]
        kern=w._compute_klt_z_cinf_kernel(l,t)
        values={}
        for key,ref in sample['channels'].items():
            sector,parity=key.split('/')
            a,b,*_=w.sector_builders(sector,'split' if parity=='True' else 'mhv')
            val=w._contract_m5_cinf(kern,l,t,a,b)
            expected=D(ref['amplitude'])
            values[key]={'pinned':str(val),'relative':float(abs(val/expected-1))}
        out.append(values)
print(json.dumps(out))
"""

if __name__=="__main__":
    root=Path(__file__).resolve().parent
    repo=root.parents[1]
    rows=child(repo,SCRIPT,repo/W50,root/"results/spark_payload.json")
    print(json.dumps(rows,indent=2,sort_keys=True))
