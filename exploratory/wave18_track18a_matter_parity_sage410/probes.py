"""Compute fallback and retwist probes using the common exact engine."""
from fractions import Fraction
from base import add,scale,unit
from geometry import Geometry,dump
from intersection import Model
from screening import forced_singular
from weights import run_weights,split_singlets
from witness import exact_graph


def probes():
    out={}
    for row in [(410,4,6),(410,2,3),(356,1,0),(420,0,4)]:
        geom=Geometry(*row)
        model=Model(geom)
        result,g=model.numeric()
        key="_".join(map(str,row))
        out[key]={"weights":run_weights(model,g),"structural_singular":forced_singular(geom),
                  "split_singlets":split_singlets(model,g),
                  "formal_N_D3":result["formal_N_D3"]}
        if row in ((410,2,3),(356,1,0)):
            H=1 if row==(410,2,3) else 4
            out[key]["graph_witness"]=exact_graph(model,g,H,geom.graph_coefficients(H))
    for name,shift in [("K_plus_D4",unit(4)),("K_minus_D2",scale(-1,unit(2)))]:
        geom=Geometry(410,6,4,add((1,)*9,shift))
        model=Model(geom)
        data,g=model.numeric()
        out[name]={"W2_W3":[6,4],"S7_offset":shift,"S9":"Kbar",
                   "h0":[len(s) for s in geom.sections.values()],"structural_singular":forced_singular(geom),
                   **{k:data.get(k) for k in ("chi","G_squared","formal_N_D3",
                     "x_nonintegral_toric_pairings","target_rank","target_augmented_rank")}}
    return out


if __name__=="__main__":
    out=probes()
    dump("probes.json",out)
    print(out,flush=True)
