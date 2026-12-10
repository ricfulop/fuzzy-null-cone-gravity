"""Exact additional block norms, spectral projectors and exchange envelopes."""

from functools import cache
from itertools import product
from math import log, log1p

import numpy as np

from exchange import Pair, apply_dense_pair, defect
from geometry import SPIN, Particle, adj, comm, norm
from sweep import GATE, main


def spectral_columns(p):
    ea, fa, eb, fb = (p.compact_matrix(s, d) for s,d in ((0,1),(0,2),(1,1),(1,2)))
    cross = comm(ea,fb)
    boost = comm(((ea+fa)-(eb+fb))/(2j), ((ea-fa)-(eb-fb))/-2)+1j*np.diag(p.w/2)
    metrics = {"cross_spectral_band":0.0,"boost_spectral_band":0.0,
               "spectral_top_shell_overlap":0.0,"spectral_rank":0}
    for w,i in p.weights.items():
        values, vectors = p.eig[w]
        band = vectors[:, abs(values)<=1]
        if band.shape[1] == 0:
            continue
        metrics["spectral_rank"] += band.shape[1]
        for key,operator in (("cross_spectral_band",cross),("boost_spectral_band",boost)):
            metrics[key] = max(metrics[key],norm(operator[np.ix_(i,i)] @ band))
        edge = p.j[i] == p.j[-1]
        if np.any(edge):
            metrics["spectral_top_shell_overlap"] = max(
                metrics["spectral_top_shell_overlap"], norm(band[edge, :])
            )
    return metrics


def leading_bounds(pair):
    """Bound log norms of R and R^-1 using nilpotence of each chiral series."""
    def phase_bound(series):
        return 2*abs(series.h)*max(abs(x).max() for x in series.a.values())*max(
            abs(x).max() for x in series.b.values())

    def series_bound(series):
        eta = 0.
        for n,scale in enumerate(series.weights[1:],1):
            left = max(norm(m) for (_,k),m in series.left.items() if k == n)
            right = max(norm(m) for (_,k),m in series.right.items() if k == n)
            eta += abs(scale)*left*right
        nilpotence = len(series.weights)-1
        log_inverse = float(np.logaddexp.reduce(np.arange(nilpotence+1)*log(eta))) if eta else 0.
        return log1p(eta), log_inverse

    a, b = pair.a, pair.b
    af, ai = series_bound(a)
    bf, bi = series_bound(b)
    both = phase_bound(a)+phase_bound(b)
    return both+af+bi, both+bf+ai


def full_pair(pair):
    full = fixed = growing = 0.0
    for total in pair.totals:
        r, layout = pair.dense(total)
        full = max(full,defect(r))
        delta = adj(r) @ r - np.eye(len(r))
        for margin in ("fixed","growing"):
            left = pair.left
            right = pair.right
            stop_l = left.s + (1 if margin == "fixed" else left.depth-3)
            stop_r = right.s + (1 if margin == "fixed" else right.depth-3)
            blocks = []
            for w,(idx,jdx,sl) in layout.items():
                v = left.eig[w][1][left.j[idx] < stop_l, :].conj().T
                u = right.eig[total-w][1][right.j[jdx] < stop_r, :].conj().T
                if v.shape[1] and u.shape[1]:
                    blocks.append(delta[:,sl] @ np.kron(v,u))
            value = norm(np.concatenate(blocks,axis=1)) if blocks else 0.
            if margin == "fixed":
                fixed = max(fixed,value)
            else:
                growing = max(growing,value)
    return {"full_gram": full,"lowest_type_gram":fixed,"growing_interior_gram":growing}


class AdjointPair:
    """Dense pair operator on the reversed domain, with the flip at output."""
    def __init__(self, pair):
        self.pair = pair

    @property
    def totals(self):
        return self.pair.totals

    @cache
    def dense(self,total):
        a, layout = self.pair.dense(total)
        permutation = np.concatenate([
            np.arange(sl.start,sl.stop).reshape(len(i),len(j)).T.ravel()
            for i,j,sl in layout.values()
        ])
        return adj(a)[np.ix_(permutation,permutation)], {
            total-w:(j,i,sl) for w,(i,j,sl) in layout.items()
        }


def triple_witness(word, particles, pairs, duals, edge=False):
    vectors = []
    for x in word:
        p = particles[x]
        w = max(p.weights) - 2 if edge else int(2*p.s)
        seed = np.zeros(len(p.j), complex)
        seed[p.weights[w]] = p.eig[w][1][-1 if edge else 0,:].conj()
        vectors.append(seed)
    initial = np.einsum("i,j,k->ijk",*vectors)
    state = initial
    names = list(word)
    for at in (0,1,0):
        a,b = names[at:at+2]
        state = apply_dense_pair(state,state.shape,at,pairs[a+b])
        names[at:at+2] = [b,a]
    for at in (0,1,0):
        b,a = names[at:at+2]
        state = apply_dense_pair(state,state.shape,at,duals[a+b])
        names[at:at+2] = [a,b]
    return float(np.linalg.norm(state-initial))


def measure(selected=None,on_step=lambda phase,step,total,metric: None):
    grid = ([(a,d,p) for a in GATE["areas"] for d in GATE["shell_depths"]
             for p in GATE["profiles"]] if selected is None else selected)
    rows = []
    for step,(area,depth,profile) in enumerate(grid,1):
        parts = {n:Particle(n,depth,area,profile) for n in SPIN}
        bands = {k:spectral_columns(v) for k,v in parts.items()}
        pairs = {a+b:Pair(parts[a],parts[b]) for a,b in product("gf",repeat=2)}
        bounds = {k:leading_bounds(p) for k,p in pairs.items()}
        out = {}
        for word in GATE["exchange_words"]:
            a,b,*middle = word
            keys = (a+b,a+middle[0],b+middle[0]) if middle else (a+b,)
            log_norm = sum(bounds[k][0] for k in keys)
            log_inverse_norm = sum(bounds[k][1] for k in keys)
            # log(1+upper bound on ||R*R-I||); uses both ends of singular spectrum.
            upper_log = max(2*log_norm, log1p(-np.expm1(-2*log_inverse_norm)))
            out[word] = {"full_gram_upper_log1p":upper_log}
        if depth <= 8:
            for word in ("gg","gf","ff"):
                out[word].update(full_pair(pairs[word]))
            duals = {w:AdjointPair(v) for w,v in pairs.items()}
            for word in ("ggg","ggf","gff"):
                out[word]["lowest_type_seed_gram"] = triple_witness(word,parts,pairs,duals)
                out[word]["edge_seed_gram"] = triple_witness(word,parts,pairs,duals,edge=True)
            AdjointPair.dense.cache_clear()
        rows.append({"area":area,"depth":depth,"profile":profile,"spectral_bands":bands,"exchange":out})
        on_step("sweep",step,len(grid),{"g_spectral_band_cross":bands["g"]["cross_spectral_band"],
                                        "gf_gram_upper_log1p":out["gf"]["full_gram_upper_log1p"]})
    return {"rows":rows}


if __name__ == "__main__":
    main(lambda on_step:measure(on_step=on_step))
