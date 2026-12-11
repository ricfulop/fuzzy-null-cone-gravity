"""Independent shell, oscillator clock and compression calculation."""
from collections import defaultdict
from functools import lru_cache
from itertools import combinations
import json
from pathlib import Path

import mpmath as mp
import numpy as np
from scipy.linalg import eigh_tridiagonal
from scipy.sparse import coo_matrix, csr_matrix, eye, kron
from scipy.sparse.linalg import LinearOperator, eigsh

mp.mp.dps = 68
AREAS = [2**p for p in (12, 15, 18, 20, 23, 26)]
RANKS = [32, 64, 128, 256, 512]
CYCLES = [(0, 1, 2), (1, 2, 0), (2, 0, 1)]


def radial(rank, shape):
    vec = [mp.mpf(n)**(shape // 2) * mp.exp(-mp.mpf(5)*n/8) for n in range(rank)]
    norm = mp.norm(vec)
    return [value/norm for value in vec]


def stress():
    # Fermionic wedge^2 of the single-particle hopping matrix, tensored with four gauge states.
    pairs = list(combinations(range(16), 2))
    index = {p: i for i, p in enumerate(pairs)}
    matrix = np.zeros((480, 480))
    links = defaultdict(list)
    gauge = [np.eye(4)[:, np.arange(4) ^ k] for k in range(4)]
    for start in (0, 8):
        for src in range(start, start + 4):
            op = gauge[1 + start//8] - np.eye(4)/4
            links[src].append((src+4, op))
            links[src+4].append((src, op))
    for src in range(4, 8):
        links[src].append((src+4, gauge[0]))
        links[src+4].append((src, gauge[0]))
    for col, pair in enumerate(pairs):
        block = slice(4*col, 4*col+4)
        flux = (sum(n < 8 for n in pair) + 1) % 2
        matrix[block, block] = np.diag([0, 2.8, 2.8, 5.6]) + 0.7*flux*gauge[0] - 0.54*gauge[3]
        if pair in ((12, 13), (14, 15)):
            other = index[(14, 15) if pair == (12, 13) else (12, 13)]
            matrix[block, block] -= 4*gauge[0]
            matrix[4*other:4*other+4, block] += 2*gauge[0]
        for src, spectator in (pair, pair[::-1]):
            for dst, op in links[src]:
                if dst == spectator:
                    continue
                row = index[tuple(sorted((dst, spectator)))]
                sign = 1 if (src < spectator) == (dst < spectator) else -1
                matrix[4*row:4*row+4, block] += sign*op
    vals = np.linalg.eigvalsh(matrix)
    return float(vals[0]), float(vals[-1])


def rotations(states):
    index = {s: i for i, s in enumerate(states)}
    p = np.zeros((len(states), len(states)), complex)
    for col, (l, m) in enumerate(states):
        if m < l:
            p[index[l, m+1], col] = np.sqrt((l-m)*(l+m+1))
    return p, np.diag([m for _, m in states]).astype(complex)


def cart(p, n, z):
    return [(p+n)/2, (p-n)/(2j), z]


@lru_cache(None)
def shell_base():
    states = [(j, m) for j in range(2, 18) for m in range(-j, j+1)]
    p, z = rotations(states)
    index = {s: i for i, s in enumerate(states)}
    j, m = np.array(states).T
    b = np.diag(2*m/(j*(j+1))).astype(complex)
    for col, (top, mag) in enumerate(states):
        if (top-1, mag) in index:
            row = index[top-1, mag]
            b[row, col] = 1j*np.sqrt((top**2-mag**2)*(top**2-4)*(top**2+1)/(top**2*(4*top**2-1)))
            b[col, row] = b[row, col].conjugate()
    bp = b@p-p@b
    blocks = {mag: np.flatnonzero(m == mag) for mag in range(-17, 18)}
    spectra = {mag: np.linalg.eigh(b[np.ix_(rows, rows)]) for mag, rows in blocks.items()}
    return states, p, z, b, bp, blocks, spectra


def geometry(area, truncated=False):
    states, p, z, b, bp, blocks, spectra = shell_base()
    h = mp.pi/(mp.mpf(area)/4+2)
    up, down = np.zeros_like(bp), np.zeros_like(bp)
    for mag in range(-17, 17):
        low, high = blocks[mag], blocks[mag+1]
        vals, eig = spectra[mag]
        ix = np.ix_(high, low)
        rev = np.ix_(low, high)
        for s in (-1, 1):
            ell = (1+s*mp.j)/2
            factors = []
            for value in vals:
                diagonal = (mag+s*mp.j*float(value))/2
                a, c = ell-diagonal, ell+diagonal+1
                # Compute the deformed ladder multiplier before rounding its small increment.
                sinhc_a = mp.sinh(h*a)/(h*a) if a else 1
                sinhc_c = mp.sinh(h*c)/(h*c) if c else 1
                f = sinhc_a*sinhc_c/(mp.sinh(h)/h)**2
                factors.append(complex(mp.sqrt(f)-1))
            delta = (eig*np.array(factors))@eig.conj().T
            up[ix] += (p[ix]+s*1j*bp[ix])@delta*s/(2j)
            down[rev] += delta@(p[ix].T+s*1j*bp.conj().T[rev])*s/(2j)
    if truncated:
        j = np.array([v[0] for v in states])
        up *= np.abs(j[:, None]-j) <= 1
        down *= np.abs(j[:, None]-j) <= 1
    return states, cart(p, p.T.conj(), z), cart(bp, bp.T.conj(), b), cart(up, down, b*0)


def shell_relations(rot, base, delta, seed):
    # The undeformed seed and its two-step neighbourhood lie inside the shell.
    # Subtract the exact undeformed relation algebraically, before taking any norms.
    for i, j, k in CYCLES:
        yield ("LL", i, j, k), np.zeros_like(seed)
    for i in range(3):
        for j in range(3):
            k = 3-i-j if i != j else i
            sign = 0 if i == j else (1 if (i, j, k) in CYCLES else -1)
            yield ("LK", i, j, k), rot[i]@(delta[j]@seed)-delta[j]@(rot[i]@seed)-1j*sign*(delta[k]@seed)
    for i, j, k in CYCLES:
        yield ("KK", i, j, k), (
            base[i]@(delta[j]@seed)-delta[j]@(base[i]@seed)
            +delta[i]@((base[j]+delta[j])@seed)-(base[j]+delta[j])@(delta[i]@seed))


class Clock:
    states = [(l, m) for l in range(4) for m in range(-l, l+1)]

    def __init__(self, rank, lam, nodes=144, mp_enabled=False):
        self.rank = rank
        self.lam = mp.mpf(lam)
        self.nodes = nodes
        self.inverses = {}
        self.edges = [defaultdict(list) for _ in range(3)]
        root2 = mp.sqrt(2)
        index = {s: i for i, s in enumerate(self.states)}
        # Build both Hermitian directions from the creation operator and its adjoint.
        # For the y axis store K_y / i as a real skew matrix.
        for src, (l, m) in enumerate(self.states):
            for dl in (-1, 1):
                ll = l + dl
                if not 0 <= ll <= 3:
                    continue
                for dm in (-1, 0, 1):
                    if (ll, m+dm) not in index:
                        continue
                    dst = index[ll, m+dm]
                    if dl == 1:
                        angular = {0: 2*((l+1)**2-m*m), 1: (l+m+1)*(l+m+2),
                                   -1: (l-m+1)*(l-m+2)}[dm]
                        angular = mp.sqrt(mp.mpf(angular)/((2*l+1)*(2*l+3)))
                        weights = [angular*mp.sqrt(n+l+mp.mpf('1.5')) for n in range(rank)]
                        shift = 0
                    else:
                        angular = {0: 2*(l*l-m*m), 1: (l-m)*(l-m-1),
                                   -1: (l+m)*(l+m-1)}[dm]
                        angular = mp.sqrt(mp.mpf(angular)/((2*l-1)*(2*l+1)))
                        weights = [angular*mp.sqrt(n+1)*(1 if dm == 0 else -1) for n in range(rank-1)]
                        shift = 1
                    if dm == 0:
                        directions = [(2, 1/root2, 1)]
                    else:
                        directions = [(0, mp.mpf(-dm)/2, 1), (1, mp.mpf(1)/2, -1)]
                    for axis, coefficient, star in directions:
                        fwd = [coefficient*w for w in weights]
                        self.edges[axis][src].append((dst, shift, 0, fwd))
                        self.edges[axis][dst].append((src, 0, shift, [star*w for w in fwd]))
        if mp_enabled:
            self.diagonal = {}
            self.off = {}
            for l in range(4):
                self.diagonal[l] = [2*n+l+mp.mpf('10.5')+6*self.lam for n in range(rank)]
                self.off[l] = [-mp.sqrt((n+1)*(n+l+mp.mpf('1.5'))) for n in range(rank-1)]

    def float_operators(self):
        p, z = rotations(self.states)
        rank = self.rank
        size = rank*len(self.states)
        l_ops = [kron(op, eye(rank), format='csr') for op in cart(p, p.conj().T, z)]
        q_ops = []
        for axis, edges in enumerate(self.edges):
            chunks = [(rank*dst+out+np.arange(len(w)), rank*src+inn+np.arange(len(w)),
                       np.asarray(w, float)*(1j if axis == 1 else 1))
                      for src, links in edges.items() for dst, out, inn, w in links]
            rr, cc, vv = (np.concatenate(a) for a in zip(*chunks))
            q_ops.append(coo_matrix((vv, (rr, cc)), shape=(size, size)).tocsr())

        h_blocks = {}
        for l in range(4):
            n = np.arange(rank)
            vals, eig = eigh_tridiagonal(2*n+l+10.5+6*float(self.lam), -np.sqrt(n[1:]*(n[:-1]+l+1.5)))
            h_blocks[l] = (eig*np.sqrt(vals))@eig.T

        def h(v):
            return np.concatenate([h_blocks[l]@v[i*rank:(i+1)*rank]
                                   for i, (l, _) in enumerate(self.states)], axis=0)

        def boost(axis, v):
            q = q_ops[axis]
            return (q@h(v)+h(q@v))/2

        return l_ops, boost

    def factorizations(self, l):
        if l in self.inverses:
            return self.inverses[l]
        factored = []
        c = mp.mpf(14)
        for k in range(self.nodes):
            theta = mp.pi*(2*k+1)/(4*self.nodes)
            cos2 = mp.cos(theta)**2
            shift = c*c*(1-cos2)
            off = [v*cos2 for v in self.off[l]]
            diagonal = self.diagonal[l]
            d = [1/(shift+cos2*diagonal[0])]
            for i, e in enumerate(off):
                d.append(1/(shift+cos2*diagonal[i+1]-e*e*d[-1]))
            factored.append((d, off))
        self.inverses[l] = factored
        return factored

    def root(self, l, v):
        diag, off = self.diagonal[l], self.off[l]
        n = self.rank
        rhs = [diag[i]*v[i] + (off[i-1]*v[i-1] if i else 0)
               + (off[i]*v[i+1] if i+1 < n else 0) for i in range(n)]
        result = [mp.mpf(0)]*n
        for d, e in self.factorizations(l):
            x = [rhs[0]*d[0]]
            for i in range(n-1):
                x.append((rhs[i+1]-e[i]*x[-1])*d[i+1])
            for i in reversed(range(n-1)):
                x[i] -= e[i]*d[i]*x[i+1]
            result = [a+b for a, b in zip(result, x)]
        return [v*14/self.nodes for v in result]

    def q(self, axis, vec):
        out = defaultdict(lambda: [mp.mpf(0)]*self.rank)
        for src, v in vec.items():
            for dst, offset, start, weights in self.edges[axis][src]:
                block = out[dst]
                for i, w in enumerate(weights):
                    block[i+offset] += w*v[i+start]
        return out

    def kk(self, vec, seed):
        def boost(axis, blocks, rooted=None):
            if rooted is None:
                rooted = {idx: self.root(self.states[idx][0], b) for idx, b in blocks.items()}
            qh = self.q(axis, rooted)
            qv = self.q(axis, blocks)
            return {idx: [(a+b)/2 for a, b in zip(qh[idx], self.root(self.states[idx][0], v))]
                    for idx, v in qv.items()}

        index = self.states.index(seed)
        rooted = {index: self.root(seed[0], vec)}
        first = [boost(axis, {index: vec}, rooted) for axis in range(3)]
        ls = cart(*self._angular_cart_inputs())
        answer = {}
        for i, j, k in CYCLES:
            left, right = boost(i, first[j]), boost(j, first[i])
            phase = 1
            out = {}
            for idx in sorted(set(left) | set(right) | set(np.flatnonzero(ls[k][:, index]))):
                l, m = self.states[idx]
                initial_l, initial_m = seed
                coeff = mp.mpf(0)
                if l == initial_l:
                    if k == 2 and m == initial_m:
                        coeff = m
                    elif k != 2 and abs(m-initial_m) == 1:
                        amplitude = mp.sqrt(l*(l+1)-m*initial_m)/2
                        coeff = amplitude if k == 0 else (amplitude if m > initial_m else -amplitude)
                d1 = left.get(idx, [0]*self.rank)
                d2 = right.get(idx, [0]*self.rank)
                c = coeff
                out[idx] = [a-b+c*x for a, b, x in zip(d1, d2, vec)]
            answer[i, j] = (
                mp.sqrt(mp.fsum(v*v for block in out.values() for v in block)),
                (out.get(index, [0]*self.rank), phase))
        return answer

    @staticmethod
    def _angular_cart_inputs():
        p, z = rotations(Clock.states)
        return p, p.conj().T, z


def leak(rank, packet, pad):
    # The two paths through the finite clock matrix differ only at its walls.
    result = mp.mpf(0)
    for x in range(2):
        for y in range(2):
            dx, dy = 2*(2*x-1), 4*(2*y-1)
            for r, value in enumerate(packet):
                final = r+dx+dy
                if -pad <= final < rank:
                    a = -pad <= r+dx < rank
                    b = -pad <= r+dy < rank
                    if a != b:
                        result += value**2/4
    return mp.sqrt(result)


def float_tensor(clock, area, seed, shape, mode):
    states, rot, base, delta = geometry(area)
    omega = np.array([2*(j-2) for j, _ in states])
    rank = clock.rank
    ll, kk = clock.float_operators()
    dim = len(clock.states)*rank
    r = np.tile(np.arange(rank), len(clock.states))
    mask = r[:, None] >= omega if mode == "projected" else np.ones((dim, len(states)), bool)
    want = (4, 2) if mode == "projected" else (2, 2)
    initial = np.zeros(mask.shape, complex)
    index = clock.states.index(seed)
    initial[index*rank:(index+1)*rank, states.index(want)] = np.array(radial(rank, shape), float)
    spill = np.linalg.norm(initial[~mask])**2
    initial *= mask
    initial /= np.linalg.norm(initial)
    combos = []
    shifts = omega[:, None]-omega
    for op in (a+b for a, b in zip(base, delta)):
        if mode == "projected":
            combos.append([(0, csr_matrix(op))])
        else:
            combos.append([(d, csr_matrix(op*(shifts == d))) for d in np.unique(shifts[op != 0])])
    rotations_sparse = list(map(csr_matrix, rot))

    def apply(kind, axis, state):
        if kind == "L":
            return (ll[axis]@state + (rotations_sparse[axis]@state.T).T)*mask
        out = kk(axis, state).reshape(-1, rank, len(states))
        for d, matrix in combos[axis]:
            term = (matrix@state.T).T.reshape(out.shape)
            start, stop = max(0, -d), min(rank, rank-d)
            out[:, start:stop] += term[:, start+d:stop+d]
        return out.reshape(state.shape)*mask

    acts = {(kind, i): apply(kind, i, initial) for kind in "LK" for i in range(3)}
    defects = []
    for code, i, j, k in [(code, i, j, k) for code in ("LL", "KK") for i, j, k in CYCLES]+[
        ("LK", i, j, 3-i-j if i!=j else i) for i in range(3) for j in range(3)
    ]:
        a, b = code
        sign = 0 if i==j else (1 if (i,j,k) in CYCLES else -1)
        rhs = 1j*sign*acts[("K" if code=="LK" else "L"), k]*(1 if code=="KK" else -1)
        defects.append(np.linalg.norm(apply(a, i, acts[b,j])-apply(b,j,acts[a,i])+rhs))
    return float(max(defects)), float(spill)


def slope(x, y):
    return float(np.polyfit(np.log(x), np.log(y), 1)[0])


def run():
    stress_min, stress_max = stress()
    benchmark = 2**23
    lam_bench = 4*np.pi*stress_max/benchmark
    grid = []
    truncation = None
    for area in AREAS:
        lam = 4*mp.pi*stress_max/area
        states, l_ops, k_ops, delta = geometry(area)
        phi = np.zeros(len(states), complex)
        phi[states.index((4, 2))] = 1
        geo = list(shell_relations(l_ops, k_ops, delta, phi))
        for rank in RANKS:
            vec = radial(rank, 28)
            clock = Clock(rank, lam, mp_enabled=True)
            obs = clock.kk(vec, (1, 1))
            all_values = []
            for (kind, i, j, _), g in geo:
                gn = np.linalg.norm(g)
                if kind == "KK":
                    on, (central, phase) = obs[i, j]
                    ov = float(mp.fdot(vec, central))*phase*(1j if 1 in (i,j) else 1)
                    norm = np.sqrt(max(0, gn**2+float(on)**2+2*np.real(np.vdot(g, phi)*ov)))
                else:
                    norm = gn
                all_values.append(float(norm/lam))
            grid.append(dict(A=area, K=rank, raw=max(all_values)*float(lam),
                             norm=max(all_values), relations=all_values,
                             pure_clock=float(max(value[0] for value in obs.values()))))
            print(f"Area {area} rank {rank}: {grid[-1]['norm']:.8g}", flush=True)
            if area == benchmark and rank == 128:
                truncation = []
                _, _, _, narrow = geometry(area, truncated=True)
                for (kind, i, j, _), g in shell_relations(l_ops, k_ops, narrow, phi):
                    gn = np.linalg.norm(g)
                    if kind == "KK":
                        on, (center, phase) = obs[i, j]
                        ov = float(mp.fdot(vec, center))*phase*(1j if 1 in (i,j) else 1)
                        gn = np.sqrt(max(0, gn**2+float(on)**2+2*np.real(np.vdot(g,phi)*ov)))
                    truncation.append(float(gn/lam))
                omega_relative = abs(max(all_values)-max(truncation))/max(truncation)

    # Increase quadrature order independently at the smallest reported pure-clock residual.
    lam = 4*mp.pi*stress_max/AREAS[-1]
    check = Clock(512, lam, nodes=208, mp_enabled=True).kk(radial(512,28), (1,1))
    high_nodes = float(max(value[0] for value in check.values()))
    opnorm, angular, leaks = [], [], []
    for rank in RANKS:
        clock = Clock(rank, lam_bench)
        ll, kk = clock.float_operators()
        dim = rank*len(clock.states)

        def defect(v, i=0, j=1, k=2):
            return kk(i, kk(j, v))-kk(j, kk(i,v))+1j*(ll[k]@v)

        if rank <= 256:
            operator = LinearOperator((dim, dim), matvec=lambda v: 1j*defect(v), dtype=complex)
            seed = np.random.default_rng(587).normal(size=dim).astype(complex)
            val, vec = eigsh(operator, k=1, which="LM", tol=1e-11, v0=seed)
            opnorm.append(dict(K=rank, norm=float(abs(val[0])/lam_bench),
                               residual=float(np.linalg.norm(operator@vec[:,0]-val[0]*vec[:,0])/abs(val[0]))))
        wave = np.zeros(dim, complex)
        wave[-rank:] = np.array(radial(rank,28), float)
        angular.append(dict(K=rank, norm=float(max(np.linalg.norm(defect(wave,i,j,k))
                                                    for i,j,k in CYCLES)/lam_bench)))
        gauss = [mp.exp(-(mp.mpf(i)-mp.mpf('22.4'))**2/(4*mp.mpf('4.23')**2)) for i in range(rank)]
        norm = mp.norm(gauss)
        gauss = [v/norm for v in gauss]
        for name, vec in [
            ("gamma", radial(rank,28)),
            ("Gaussian", gauss),
            ("compact", [mp.exp(-1/(1-((mp.mpf(i)-22)/12)**2))
                          if abs(i-22)<12 else mp.mpf(0) for i in range(rank)]),
        ]:
            norm = mp.norm(vec)
            vec = [v/norm for v in vec]
            bilateral, half_line = leak(rank,vec,8), leak(rank,vec,0)
            leaks.append(dict(K=rank, packet=name, bilateral=float(bilateral), half_line=float(half_line),
                              bilateral_log10=float(mp.log10(bilateral)) if bilateral else None,
                              half_line_log10=float(mp.log10(half_line)) if half_line else None))

    clk = Clock(128, lam_bench)
    q_raw, spill = float_tensor(clk, benchmark, (1,1), 4, "projected")
    undressed, _ = float_tensor(Clock(128, float(lam)), AREAS[-1], (1,1), 28, "undressed")
    l_ops, boost = clk.float_operators()
    reference = np.zeros(128*len(clk.states), complex)
    b = clk.states.index((1,1))
    reference[b*128:(b+1)*128] = np.array(radial(128,28), float)

    def translate(vector, offset):
        arr = vector.reshape(-1,128)
        shifted = np.zeros_like(arr)
        if offset > 0:
            shifted[:,offset:] = arr[:,:-offset]
        else:
            shifted[:,:offset] = arr[:,-offset:]
        return shifted.ravel()

    shifts = []
    for offset in (4, 8):
        base = boost(2, reference)
        moved = translate(boost(2, translate(reference, offset)), -offset)
        shifts.append(float(np.linalg.norm(moved-base)/np.linalg.norm(base)))

    wide = [row for row in grid if row["K"] == 512]
    narrow = [row for row in grid if row["K"] == 64]
    samples = [row for row in grid if row["A"] == AREAS[-1]]
    final_gamma = next(row for row in leaks if row["K"]==512 and row["packet"]=="gamma")
    return dict(grid=grid, stress_extrema=[stress_min,stress_max], leakage=leaks,
                pure_clock_208_nodes=high_nodes, opnorm=opnorm, angular=angular,
                q_spill=spill, undressed_raw=undressed, observer_generator_shifts=shifts,
                metrics=dict(area_slope=slope(AREAS,[r["norm"] for r in wide]),
                             fixed_rank_slope=slope(AREAS[-2:],[r["norm"] for r in narrow[-2:]]),
                             rank32_raw=samples[0]["pure_clock"],rank512_raw=samples[-1]["pure_clock"],
                             omega_relative=omega_relative, opnorm_slope=slope([r["K"] for r in opnorm],[r["norm"] for r in opnorm]),
                             q_wall=q_raw/lam_bench, angular_wall=angular[-1]["norm"],
                             bilateral=final_gamma["bilateral"],half_line=final_gamma["half_line"]))


if __name__ == "__main__":
    path = Path(__file__).with_name("results")/"geometry.json"
    path.parent.mkdir(exist_ok=True)
    path.write_text(json.dumps(run(), indent=2, sort_keys=True, allow_nan=False)+"\n")
