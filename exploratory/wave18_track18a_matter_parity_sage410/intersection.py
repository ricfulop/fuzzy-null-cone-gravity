"""Integral Chow pairings and constrained vertical fluxes for the KS top.

Generalizes X17A 1ab4db9 rows.py and 17A 25897e0 intersections.py.
The second integral functional uses equivariant localization instead of SR
reduction and checks all product pairings and the Euler/Todd integrals.
"""
import argparse
from functools import cache
from itertools import combinations, combinations_with_replacement
from math import prod

from sage.all__sagemath_singular import QQ
from sympy import Matrix, ZZ, ilcm
from sympy.matrices.normalforms import hermite_normal_form, smith_normal_form

from chow import Chow
from geometry import Geometry, dump
from paper_data import MATTER, TABLE_A1, TARGET, d_u1, d_z2, flux_basis, parse


def q(a,b):
    return QQ(a)/QQ(b)


def serialize(poly):
    return [[list(map(int,e)), str(c)] for e,c in sorted(poly.dict().items())]


class Model:
    def __init__(self, geometry):
        self.geometry = geometry
        self.ch = Chow(geometry.rays,geometry.cones)
        ch = self.ch
        self.v = ch.v
        self.p = sum(self.v.values())
        self.base = [sum(self.v[n] for n in pull) for pull in geometry.pulls]
        self.K = sum(self.base)
        self.pickle_classes = {i:self.linear(d) for i,d in geometry.classes.items()}
        self.basis_rays = geometry.base.picard_basis()[0]
        self.basis = {f"D{i}":self.base[i] for i in self.basis_rays}
        self.basis.update({n:self.v[n] for n in ("x","y","e1","f1","f2")})
        self.pairs = list(combinations_with_replacement(self.basis,2))
        self.products = [ch.mul(self.basis[a],self.basis[b]) for a,b in self.pairs]
        self.gram = Matrix([[int(self.on_y(ch.mul(a,b))) for b in self.products] for a in self.products])
        self.hermite = hermite_normal_form(self.gram)
        self.piv = list(self.hermite.T.rref()[1])
        self.h_inv = self.hermite[self.piv,:].inv()
        self.c = [ch.R.one()]
        for k in range(1,5):
            e_k = sum(ch.mul(*kset) for kset in combinations(ch.v.values(),k))
            self.c.append(ch.nf(e_k-ch.mul(self.p,self.c[-1])))
        assert self.c[1] == 0
        self.loc = self.localization()

    def linear(self,coeff):
        return sum(int(c)*v for c,v in zip(coeff,self.base,strict=True))

    def on_y(self,a):
        return self.ch.integrate(self.ch.mul(self.p,a))

    @cache
    def pairings(self,a):
        return Matrix([str(self.on_y(self.ch.mul(a,b))) for b in self.products])

    def localization(self):
        for w in [(11,29,83,137,239),(13,39,89,143,251)]:
            weights = []
            for c in self.geometry.cones:
                names = sorted(c)
                a = Matrix.hstack(*(Matrix(self.geometry.rays[n]) for n in names))
                lambdas = tuple(map(int,a.inv()*Matrix(w)))
                if 0 in lambdas:
                    break
                weights.append((tuple(dict(zip(names,lambdas)).get(n,0) for n in self.ch.names),
                                lambdas))
            if len(weights) == len(self.geometry.cones):
                return weights
        raise ValueError("localization weights met a toric wall")

    def localize_check(self):
        # Independent implementation from local tangent weights and evaluations
        # of the unreduced named divisor basis.
        acc = [[QQ(0) for _ in self.pairs] for _ in self.pairs]
        euler, c2sq = QQ(0), QQ(0)
        for values, lambdas in self.loc:
            by_name = dict(zip(self.ch.names,values,strict=True))
            base = [sum(by_name[n] for n in p) for p in self.geometry.pulls]
            bs = {f"D{i}":base[i] for i in self.basis_rays}
            bs.update(by_name)
            nums = [bs[a]*bs[b] for a,b in self.pairs]
            factor = q(sum(lambdas),prod(lambdas))
            for i,ni in enumerate(nums):
                if ni:
                    for j in range(i+1):
                        if nums[j]:
                            acc[i][j] += ni*nums[j]*factor
            c = [1]
            for k in range(1,5):
                c.append(sum(map(prod,combinations(lambdas,k)))-sum(lambdas)*c[-1])
            euler += c[4]*factor
            c2sq += c[2]**2*factor
        assert all(acc[i][j] == int(self.gram[i,j]) for i in range(len(acc)) for j in range(i+1))
        assert euler == self.on_y(self.c[4])
        assert c2sq == self.on_y(self.ch.mul(self.c[2],self.c[2]))
        return True

    def matter(self):
        g = self.geometry
        v = self.v
        ch = self.ch
        k, w2, w3 = self.K, *(self.base[i] for i in g.stacks)
        s7,s9 = self.linear(g.s7), self.linear(g.s9)
        sym = dict(K=k,W2=w2,W3=w3,S7=s7,S9=s9,E1=v["e1"],F1=v["f1"],F2=v["f2"],
                   F0=v["f0"],X=v["x"],Y=v["y"])
        surfaces = {m:ch.nf(parse(TABLE_A1[m],sym)) for m in MATTER}
        # 17A residual degree classes without replacing them by multiples of H.
        surfaces["2_1"] = ch.mul(v["e0"], self.pickle_classes[5]+2*v["y"]
                                 +v["f1"]+v["f2"]-v["e1"])
        a = self.pickle_classes[1]+v["e0"]+2*v["x"]
        c = self.pickle_classes[7]+v["x"]+v["t"]
        surfaces["1p"] = ch.nf(a*c-v["y"]*a-v["s"]*c-v["t"]*v["f0"])
        gcls = {
            "2_1": (w2,2*k-w3+2*s9),
            "2_2": (w2,6*k-2*w2-2*w3-2*s9),
            "3_1": (w3,self.pickle_classes[1]),
            "3_2": (w3,s7+s9-w3),
            "3_3": (w3,3*k+s7-s9-w2-2*w3),
            "3_4": (w3,3*k-s7+s9),
            "32": (w2,w3),
        }
        f = flux_basis(sym,surfaces,{"g32":gcls["3_2"][1],"g34":gcls["3_4"][1]},q)
        return surfaces,gcls,ch.nf(d_u1(sym,q)),ch.nf(d_z2(sym,q)),f

    def numeric(self):
        ch = self.ch
        geom = self.geometry
        rank = len(self.piv)
        smith = [abs(int(t)) for t in smith_normal_form(self.gram,domain=ZZ).diagonal() if t]
        chi = int(self.on_y(self.c[4]))
        c2sq = int(self.on_y(ch.mul(self.c[2],self.c[2])))
        consistency = self.localize_check()
        data = {"chi":chi,"chi_over_24":str(q(chi,24)),"c2_squared":c2sq,
                "todd_numerator":3*c2sq-chi,"rank_L":rank,"smith_L":smith,
                "abs_disc_L":prod(smith),"localization_agrees":consistency,
                "divisor_basis":list(self.basis),"products":self.pairs,
                "gram":[list(map(int,row)) for row in self.gram.tolist()],
                "chern_polynomials_reduced":[serialize(x) for x in self.c]}
        surfaces, curves, hyper, discrete, ansatz = self.matter()
        base = [self.base[i] for i in self.basis_rays]
        transverse = [ch.mul(a,b) for a in base for b in self.basis.values() if b != self.basis["y"]]
        massless = [ch.mul(a,hyper) for a in base]
        seq = transverse+massless
        ss = Matrix.vstack(*(self.pairings(a).T for a in seq))
        target = Matrix([TARGET[m] for m in MATTER])
        chiral = Matrix.vstack(*(self.pairings(surfaces[m]).T for m in MATTER))
        a = ss.col_join(chiral)
        b = Matrix.zeros(ss.rows,1).col_join(target)
        data.update({
            "modular_charges_table_3_1":dict(zip(MATTER,[1,0,1,0,1,0,1,0,1])),
            "target":dict(zip(MATTER,map(int,target))),
            "curve_classes_SR_reduced":{m:serialize(ch.mul(*c)) for m,c in curves.items()},
            "matter_surfaces_SR_reduced":{m:serialize(v) for m,v in surfaces.items()},
            "transversal_massless_rank":ss.rank(),
            "target_rank":a.rank(),
            "target_augmented_rank":a.row_join(b).rank(),
        })
        if data["target_rank"] != data["target_augmented_rank"]:
            incompatible = next(r for r in a.T.nullspace() if (r.T*b)[0])
            data["inconsistent_row_combination"] = [[i,str(t)] for i,t in enumerate(incompatible) if t]
            return data,None
        sol, symbols = a.gauss_jordan_solve(b)
        g = ch.nf(sum(QQ(str(t.subs(dict.fromkeys(symbols,0))))*d
                      for t,d in zip(sol,self.products,strict=True)))
        idx = {m: str(self.on_y(ch.mul(g,s))) for m,s in surfaces.items()}
        assert all(idx[m] == str(TARGET[m]) for m in MATTER)
        matr = Matrix.hstack(*(self.pairings(d) for d in ansatz+[ch.mul(hyper,h) for h in base]))
        assert matr.rank() <= self.gram.rank()
        rhs = self.pairings(g)
        eq319 = matr.row_join(rhs).rank() == matr.rank()
        coords = None
        if eq319:
            v, free = matr.gauss_jordan_solve(rhs)
            coords = [str(t.subs(dict.fromkeys(free,0))) for t in v]
        x = ch.nf(g+self.c[2]/2)
        gx = self.pairings(g)
        cx = self.pairings(self.c[2])
        sx = self.pairings(x)
        def order(v):
            z = self.h_inv*v[self.piv,:]
            assert self.hermite*z == v
            return int(ilcm(*(i.q for i in z)))
        sq = self.on_y(ch.mul(g,g))
        formal = q(chi,24)-sq/2
        data.update({
            "vertical_target_kernel":rank-a.rank(),
            "chiralities":idx,"Eq_3_19_span_matches":bool(eq319),"Eq_3_19_coordinates":coords,
            "flux_SR_reduced":serialize(g),"G_squared":str(sq),
            "formal_N_D3":str(formal),
            "x_squared":str(self.on_y(ch.mul(x,x))),
            "order_x_mod_L":order(sx),
            "order_c2_over_2_mod_L":order(cx/2),
            "G_pairings":list(map(str,gx)),
            "c2_pairings":list(map(int,cx)),
            "x_nonintegral_toric_pairings":[[list(p),str(t)] for p,t in zip(self.pairs,sx,strict=True)
                                           if t.q != 1],
            "x_matter_pairings":{m:str(self.on_y(ch.mul(x,s))) for m,s in surfaces.items()},
            "primitive_pairing_matrix":[
                [str(self.on_y(ch.mul(g,d,e))) for e in self.basis.values()] for d in self.basis.values()
            ],
            "family_toric_nonintegrals_n0_n24":[[n,sum(t.q != 1 for t in n*gx/3+cx/2)]
                                                for n in range(25)],
            "family_order_mod_L_n0_n24":[[n,order(n*gx/3+cx/2)] for n in range(25)],
        })
        return data,g


if __name__ == "__main__":
    parser = argparse.ArgumentParser()
    parser.add_argument("row",nargs=3,type=int)
    args = parser.parse_args()
    model = Model(Geometry(*args.row))
    data,_ = model.numeric()
    dump("intersection_"+"_".join(map(str,args.row))+".json",data)
    print({k:v for k,v in data.items() if k in ("chi","smith_L","target_rank","target_augmented_rank",
          "G_squared","formal_N_D3","order_x_mod_L","x_nonintegral_toric_pairings",
          "x_matter_pairings","inconsistent_row_combination")},flush=True)
