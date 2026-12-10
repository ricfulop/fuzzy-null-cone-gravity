"""Wave 46 exchange in invariant total-magnetic-weight blocks.

Every computed block retains all shell states at its total weight. Pair actions
use the finite triangular series, including its algebraic inverse and adjoint.
The common working basis is the magnetic-block Kz eigenbasis.
"""

from functools import cached_property
from itertools import product

import numpy as np

from geometry import adj


def cube(dimensions):
    return tuple(product(*(range(d) for d in dimensions)))


class ChiralSeries:
    def __init__(self, left, right, sector, swapped=False):
        left_a, left_e, left_f = left.factors[sector]
        right_a, right_e, right_f = right.factors[sector]
        self.h = h = left.h
        self.a, self.b = left_a, right_a
        self.step = step = -2 if swapped else 2
        order = min(np.ptp(list(left_a)), np.ptp(list(right_a)))//2
        self.weights = [1.]
        for n in range(1, order+1):
            qn = np.sinh(h*n)/np.sinh(h)
            self.weights.append(self.weights[-1]*np.exp(h*(n-1))*2*np.sinh(h)/qn)
        self.left = self.powers(left_a, left_f if swapped else left_e, step, not swapped)
        self.right = self.powers(right_a, right_e if swapped else right_f, -step, swapped)

    def powers(self, values, single, step, raising):
        result = {}
        for w in values:
            power = np.eye(len(values[w]))
            for n in range(1, len(self.weights)):
                edge = w + (n-1)*step
                if edge not in single:
                    break
                power = single[edge] @ power
                phase = np.exp(self.h*n*values[edge+step if raising else w])
                result[w, n] = (phase[:, None]*power if raising else power/phase)
        return result

    def diagonal(self, total, w):
        return np.exp(2*self.h*np.outer(self.a[w], self.b[total-w]))

    def apply(self, total, data, *, inverse=False, adjoint=False):
        sign = -1 if adjoint else 1
        order = sorted(data, reverse=sign*self.step < 0)
        ds = {w: self.diagonal(total, w) for w in data}
        if adjoint:
            ds = {w: x.conj() for w, x in ds.items()}
        diagonal_first = inverse != adjoint
        out = {w: (x / ds[w] if inverse else x * ds[w]) if diagonal_first else x.copy()
               for w, x in data.items()}
        coefficient = -1 if inverse else 1
        for source in order:
            x = out[source] if inverse else (
                data[source]*ds[source] if diagonal_first else data[source]
            )
            for n, scale in enumerate(self.weights[1:], 1):
                target = source+sign*n*self.step
                if target not in out:
                    break
                w = target if adjoint else source
                a, b = self.left[w, n], self.right[total-w, n]
                if adjoint:
                    a, b = adj(a), adj(b)
                out[target] += coefficient*scale*(a @ x @ b.T)
        if not diagonal_first:
            out = {w: x / ds[w] if inverse else x * ds[w] for w, x in out.items()}
        return out

    def dense(self, total, weights, limits):
        offsets = limits
        matrix = np.zeros((offsets[-1], offsets[-1]), complex)
        location = {w: i for i, w in enumerate(weights)}
        for i, w in enumerate(weights):
            source = slice(*offsets[i:i+2])
            matrix[source, source] = np.diag(self.diagonal(total, w).ravel())
            for n, scale in enumerate(self.weights[1:], 1):
                v = w+n*self.step
                if v not in location:
                    break
                j = location[v]
                target = slice(*offsets[j:j+2])
                block = np.kron(self.left[w, n], self.right[total-w, n])
                matrix[target, source] = (scale*self.diagonal(total, v).ravel())[:, None]*block
        return matrix


class Pair:
    def __init__(self, left, right):
        self.left, self.right = left, right
        self.a = ChiralSeries(left, right, 0)
        self.b = ChiralSeries(left, right, 1, swapped=True)
        self.cache = {}

    @cached_property
    def totals(self):
        return sorted(set(a+b for a in self.left.weights for b in self.right.weights))

    def weights(self, total):
        return sorted(a for a in self.left.weights if total-a in self.right.weights)

    def dense(self, total):
        if total not in self.cache:
            weights = self.weights(total)
            offsets = np.cumsum([0]+[len(self.left.weights[w])*len(self.right.weights[total-w])
                                      for w in weights])
            a, b = (s.dense(total, weights, offsets) for s in (self.a, self.b))
            matrix = np.linalg.solve(b.T, a.T).T
            layout = {}
            for i, w in enumerate(weights):
                ix, iy = self.left.weights[w], self.right.weights[total-w]
                layout[w] = (ix, iy, slice(*offsets[i:i+2]))
            self.cache[total] = (matrix, layout)
        return self.cache[total]

    def apply(self, total, data):
        return self.a.apply(total, self.b.apply(total, data, inverse=True))

    def apply_adjoint(self, total, data):
        return self.b.apply(total, self.a.apply(total, data, adjoint=True),
                            inverse=True, adjoint=True)

    def fixed_witness(self):
        u, v = self.left, self.right
        w, z = int(2*u.s), int(2*v.s)
        total = w+z
        data = {i: np.zeros((len(u.weights[i]), len(v.weights[total-i])), complex)
                for i in self.weights(total)}
        data[w] = np.outer(u.eig[w][1][0, :].conj(), v.eig[z][1][0, :].conj())
        out = self.apply(total, data)
        gram = self.apply_adjoint(total, out)
        return {
            "fixed_gram_column": float(np.sqrt(sum(np.linalg.norm(gram[k]-x)**2 for k,x in data.items()))),
            "fixed_norm_shift": float(abs(sum(np.linalg.norm(x)**2 for x in out.values())-1)),
        }


def defect(matrix):
    values = np.linalg.eigvalsh(adj(matrix) @ matrix)
    return float(max(abs(values[0]-1), abs(values[-1]-1)))


def compact_coords(particles, total):
    """Basis for near-stretched blocks. Each site is restricted by the total."""
    max_weights = [max(p.weights) for p in particles]
    deficit = sum(max_weights)-total
    choices = [[(w, i) for w, idx in p.weights.items() if high-w <= deficit
                for i in range(len(idx))]
               for high,p in zip(max_weights, particles)]
    return [state for state in product(*choices) if sum(w for w,_ in state) == total]


def edge_braid(word, particles, pairs, deficit):
    names = list(word)
    ordered = [particles[x] for x in names]
    total = sum(max(p.weights) for p in ordered)-2*deficit
    original = compact_coords(ordered, total)
    old = original
    out = np.eye(len(original), dtype=complex)
    for at in (0,1,0):
        a, b = names[at:at+2]
        names[at:at+2] = [b,a]
        new = compact_coords([particles[x] for x in names], total)
        flipmap = {s:i for i,s in enumerate(new)}
        step = np.zeros((len(new),len(old)), complex)
        for col, state in enumerate(old):
            (wa, ia), (wb, ib) = state[at:at+2]
            matrix, layout = pairs[a+b].dense(wa+wb)
            _, jb, src = layout[wa]
            for w, (ka,kb,dst) in layout.items():
                block = matrix[dst, src.start+ia*len(jb)+ib].reshape(len(ka),len(kb))
                for i,j in cube(block.shape):
                    target = (*state[:at], (wa+wb-w,j), (w,i), *state[at+2:])
                    step[flipmap[target], col] = block[i,j]
        out = step @ out
        old = new
    return out


def apply_dense_pair(array, dims, at, pair):
    """Apply each full pair block and the flip on an entire test vector."""
    moved = np.moveaxis(array.reshape(dims), (at, at+1), (0,1))
    out = np.zeros_like(moved)
    for total in pair.totals:
        matrix, layout = pair.dense(total)
        data = np.concatenate([moved[np.ix_(x,y)].reshape(len(x)*len(y),-1)
                               for x,y,_ in layout.values()])
        result = matrix @ data
        for x,y,segment in layout.values():
            out[np.ix_(x,y)] = result[segment].reshape(len(x),len(y),*moved.shape[2:])
    return np.moveaxis(out.swapaxes(0,1), (0,1), (at,at+1))


def small_triple(word, particles, pairs):
    names = list(word)
    seeds = []
    for x in names:
        p = particles[x]
        seed = np.zeros(len(p.w), complex)
        w = int(2*p.s)
        seed[p.weights[w]] = p.eig[w][1][0, :].conj()
        seeds.append(seed)
    result = np.einsum("i,j,k->ijk", *seeds)
    for at in (0,1,0):
        a,b = names[at:at+2]
        result = apply_dense_pair(result, result.shape, at, pairs[a+b])
        names[at:at+2] = [b,a]
    return float(abs(np.linalg.norm(result)**2-1))


def measure(particles, depth):
    pairs = {a+b: Pair(particles[a], particles[b]) for a,b in product("gf", repeat=2)}
    rows = {}
    for word in ("gg","gf","ff"):
        pair = pairs[word]
        result = pair.fixed_witness()
        result["edge_block_lower_bound"] = max(
            defect(pair.dense(t)[0]) for t in pair.totals[-4:]
        )
        result["full_norm"] = max(defect(pair.dense(t)[0]) for t in pair.totals) if depth == 4 else None
        rows[word] = result
    for word in ("ggg","ggf","gff"):
        rows[word] = {
            "edge_block_lower_bound": max(defect(edge_braid(word, particles, pairs, d)) for d in (1,2,3)),
            "fixed_norm_shift": small_triple(word, particles, pairs) if depth == 4 else None,
            "full_norm": None,
        }
    return rows
