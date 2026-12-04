"""BHOP dimension-five charge screen and isolated QQQL stress thresholds."""
from collections import Counter
from fractions import Fraction as Q
from itertools import combinations, combinations_with_replacement, product
from math import hypot, pi, prod, sqrt

from geometry import char_scale, char_sum, IDENTITY
from rge import LOOP, gauge_evolution, integrate, SM, MSSM


def stress_benchmarks(reference, gauge_inputs):
    """Recompute the per-contraction published-lifetime normalization."""
    ap = gauge_inputs["alpha_s_centre_sigma"][0]
    mt = gauge_inputs["mt_centre_sigma_GeV"][0]
    mstr = gauge_inputs["string_prefactor"]*0.7
    aZ = [1/(0.6*127.93*(1-0.23122)),1/(127.93*0.23122),ap]

    def qcd(nf):
        return lambda _, g: -LOOP*g**3*((11-2*nf/3) + LOOP*(102-38*nf/3)*g*g)

    gmb = integrate(qcd(5),91.1876,4.18,[sqrt(4*pi*ap)])[0]
    g2 = integrate(qcd(4),4.18,2.0,[gmb])[0]
    along = (gmb*gmb/(4*pi*ap))**(6/23) * (g2/gmb)**(12/25)
    mp, mpi, mk = 0.938272, 0.134977, 0.493677
    limits = {"e_pi": (2.4e34,mpi,(0.151+hypot(0.014,0.008,0.026))/sqrt(2)),
              "nu_K": (5.9e33,mk,0.1006+hypot(0.0080,0.0060,0.0046))}
    results = []
    for ms,target in zip(reference["MS_GeV"],reference["dimensionless_limits"]):
        sm, dr, uv = gauge_evolution(ms,0.7,ap,mt,gauge_inputs)
        sm_run = prod((az*ams)**(-gamma/(2*b)) for az,ams,gamma,b
                      in zip(aZ,sm,(1/10,9/2,4),SM[0]))
        mssm_run = prod((hi/lo)**(-gamma/(2*b)) for hi,lo,gamma,b
                        in zip(uv,dr,(2/5,6,8),MSSM[0]))
        wino = 1/(8*pi*sm[1]*ms)
        unit_c6 = along*sm_run*mssm_run*wino/mstr
        row = {"MS_GeV":ms,"X24C_reference":target}
        for channel,(yrs,meson,W) in limits.items():
            prefactor = mp/(32*pi)*(1-(meson/mp)**2)**2
            amp_max = sqrt(6.582119569e-25/(yrs*31557600*prefactor))
            row[channel] = amp_max/(W*unit_c6)
        results.append(row)
    return results


def screen(gauge_data, vacuum, gauge_inputs):
    spinor, vector = gauge_data["spinor"], gauge_data["vector"]
    fields = spinor | {"T":dict(Y=Q(-1,3),x=-2,character=vector["T"]),
                       "Tbar":dict(Y=Q(1,3),x=2,character=vector["Tbar"])}

    def charges(names):
        fs = [fields[name] for name in names]
        wl = char_sum(*(field["character"] for field in fs))
        return dict(Y=sum(Q(field["Y"]) for field in fs), x=sum(field["x"] for field in fs),
                    Wilson=wl, internal=char_scale(-1,wl))

    vertices = {"QQT":("Q","Q","T"), "ueT":("u","e","T"), "dNT":("d","N","T"),
                "QLTbar":("Q","L","Tbar"), "udTbar":("u","d","Tbar")}
    operators = {"QQQL":("Q","Q","Q","L"), "ucucdcec":("u","u","d","e")}
    vertex_rows = {k:charges(v) for k,v in vertices.items()}
    operator_rows = {k:charges(v) for k,v in operators.items()}
    assert all(row["Y"]==row["x"]==0 and row["Wilson"]==IDENTITY
               for row in list(vertex_rows.values())+list(operator_rows.values()))
    generations = range(1,vacuum["observable_massless"]["Q"]+1)
    # QQQL: epsilon colour and doublet recoupling give the Young type (2,1)
    # on the three Q slots. One basis vector for two equal Q labels, two for all distinct.
    left = [{"Q_flavours":list(q),"L_flavour":l,"independent_contractions":len(Counter(q))-1}
            for q,l in product(combinations_with_replacement(generations,3),generations) if len(set(q))>1]
    # The colour epsilon makes the two u slots antisymmetric.
    right = [{"u_flavours":list(u),"d_flavour":d,"e_flavour":e}
             for u,d,e in product(combinations(generations,2),generations,generations)]
    return dict(vertices=vertex_rows, operators=operator_rows,
                triplet_internal_chars={k:char_scale(-1,vector[k]) for k in ("T","Tbar")},
                left_flavour_support=left, right_flavour_support=right,
                left_independent=sum(row["independent_contractions"] for row in left),
                right_independent=len(right),
                harmonic_triplets=[vacuum["observable_massless"][k] for k in ("T","Tbar")],
                massive_exchange_status="CHARGE-ALLOWED; OVERLAPS OPEN",
                amplitudes={k:None for k in operators},
                dimension_amplitudes=dict.fromkeys(("4","5","6")),
                benchmarks=stress_benchmarks(vacuum["reference_D5_X24C"],gauge_inputs))
