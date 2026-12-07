"""Exact cover, independent block assembly and high-precision point evaluation."""
from collections import Counter, defaultdict
from fractions import Fraction as Q

from flint import arb, ctx, fmpq, arb_poly

from audit_data import document, read
from math_audit import (P, T, ball, direct_blocks, exact_constants, integrated_series, integral, jacobi,
                        recalc_direct, series, uniform_psd)


def m2():
    ctx.prec=768
    witnesses=document("w2r_cells")["witnesses"]
    seams=document("m2_seams")["seam_points"]
    k0=(ball(Q(1,10)).sqrt().asin()/ball(Q(1,10)).sqrt())
    k20=ball(Q(20,403)).asin()/ball(Q(20,403))
    ledger=document("w2r_engine")["seam_ledger"]
    assert k0<ball(Q(ledger["kappa0_ub"]))<ball(Q("1.0175"))
    assert k20<ball(Q(ledger["kappa20_ub"]))<ball(Q("1.0005"))
    assert 20*k20<130 and 20+Q(60,403)<21
    counts={}
    for name,w in witnesses.items():
        per_spin=defaultdict(list)
        bounds={}
        for cell in w["cells"]:
            j=cell["J"]
            if j is not None:
                per_spin[j].append((Q(cell["x_lo"]),Q(cell["x_hi"])))
            else:
                bounds[cell["zone"]]=cell
            assert all(p>0 for p in uniform_psd(cell,w["weights"],w["dim"])), (name,cell)
        assert set(per_spin)==set(range(201))
        for bins in per_spin.values():
            bins.sort()
            assert bins[0][0]==0 and bins[-1][1]==1
            assert all(hi==nlo for (_,hi),(nlo,_) in zip(bins,bins[1:]))
        a,b,c,d=(bounds[k] for k in ("T3_C1","T3_C2","T3_C3","T2"))
        assert Q(a["B_lo"])==0 and Q(a["B_hi"])==Q(b["B_lo"])==20
        assert Q(b["B_hi"])==Q(c["B_lo"]) and c["B_hi"] is None
        assert Q(a["x_hi"])>=Q(400,403**2) and Q(a["x_lo"])==0
        assert all(Q(z["x_lo"])==0 and Q(z["x_hi"])>=Q(1,10) for z in (b,c))
        assert Q(d["x_lo"])<=Q(1,10) and Q(d["x_hi"])==1 and Q(d["B_lo"])**2<=Q(403**2,10)
        assert d["B_hi"] is None
        counts[name]=dict(Counter(cell["zone"] for cell in w["cells"]))
    rows=[]
    actual_gap=0
    coded_gap=0
    for point in seams:
        j,x=point["J"],Q(point["x"])
        u,gg,e=direct_blocks(j,x)
        ps={n:recalc_direct(j,x,u,gg["pure" if n=="pure_g2" else "rn"],e,w["weights"],w["dim"])
            for n,w in witnesses.items()}
        B=(2*j+1)*ball(x).sqrt()
        angle=(2*j+1)*ball(x).sqrt().asin()
        gap20=B<20<angle
        seam_gaps=[threshold for threshold in (20,130,165) if B<threshold<angle]
        actual_gap += gap20
        coded_gap += "angular gap" in point["label"]
        rows.append({"J":j,"x":str(x),"label":point["label"],"B":float(B),"gap20":bool(gap20),
                     "straddled_angular_seams":seam_gaps,"min_pivots":{k:v.lower().str(10,radius=False) for k,v in ps.items()},
                     "pass":all(v>0 for v in ps.values())})
        if len(rows)%24==0:
            print(f"seam points {len(rows)}",flush=True)
            integrated_series.cache_clear()
    return {"kappa0":k0.str(25,radius=False),"kappa20":k20.str(25,radius=False),
            "c1":exact_constants(),"cells":counts,"points":rows,
            "labelled_angular_gap":coded_gap,"strict_B_lt20_lt_angle":actual_gap}


def minor():
    ctx.prec=900
    import json
    old=json.loads(read("results/w1_hgamma_g2_g3_sm.json","ab0ae252909ea3676fcc61daf1d6cb4ac542625e",
                        "exploratory/wave26_1_coupled_multichannel_eft_sdp"))["part1_a3b_cutoff_resolution"]
    z=Q(old["refutation_witness"]["z_rational"])
    ep=[fmpq(old[k]) for k in ("eps_cert_lb_rational","eps_refute_ub_rational")]
    phi84=T**4*(84*P-189*P**2)
    p=jacobi(197,0,6)
    values=[arb_poly([ball(c*integral(phi84*P**(2*k),e,1)) for k,c in enumerate(p.coeffs())])(ball(z)) for e in ep]
    assert values[0]>0 and ball(Q("-2.7013e-21"))<values[1]<ball(Q("-2.70129e-21"))
    phi30=T**3*(30*P+fmpq(285,4)*P**2-fmpq(945,4)*P**3)
    kernel=jacobi(2,0,6)(P**2)
    labels=[integral(phi30*kernel*k) for k in (P**0,1-P**2)]
    assert labels == [fmpq(-43,77),fmpq(-61,572)]
    return {"bracket_values":[v.str(24) for v in values],"labels":[str(v) for v in labels],
            "valid_upper":"-2.70129e-21","rejected_upper":"-2.7013e-21"}
