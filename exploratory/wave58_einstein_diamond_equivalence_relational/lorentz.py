"""Shared radial actions and controlled relative-clock dressing on INV-1."""
from itertools import product
from math import pi, sqrt
from types import ModuleType

from common import git

import numpy as np
from scipy import sparse


def reference(base, path):
    """Reuse the frozen construction without importing from a mutable checkout."""
    source = git("show", f"{base}:{path}")
    module = ModuleType("wave56_reference")
    exec(compile(source, path, "exec"), module.__dict__)
    return module


def relative_fiber(probe):
    """Explicit matrix audit of the shift lift on a finite slice of its exact fiber."""
    energies = np.array([0, 1, 2, 4, 5, 6])
    observer = np.array([0, 1, 0, 1, 0, 1])
    matter = np.array([0, 0, 0, 1, 1, 1])
    charges = np.stack((energies + observer, matter), axis=1)
    charge_basis = sorted({tuple(c) for c in -charges} | {tuple(c) for c in 1-charges})
    width = len(charge_basis)
    reference_labels = np.array(charge_basis)
    total = charges[:, None, :] + reference_labels
    physical = np.all(total == (0, 0), axis=-1).ravel()
    physical_indices = np.flatnonzero(physical)
    matrix = probe[:6, :6]
    lift = np.zeros((len(physical), len(physical)), complex)
    for row, col in product(range(6), repeat=2):
        shift = charges[col] - charges[row]
        for register, value in enumerate(reference_labels):
            dest = tuple(value + shift)
            if dest in charge_basis:
                lift[row*width+charge_basis.index(dest), col*width+register] = matrix[row, col]
    commutation = max(np.linalg.norm(
        (tot.ravel()[:, None] - tot.ravel()[None, :]) * lift) for tot in total.transpose(2, 0, 1))
    return dict(dimension=len(physical_indices), constraint=float(commutation),
                intertwiner=float(np.linalg.norm(lift[np.ix_(physical_indices, physical_indices)] - matrix)))


class SharedActions:
    def __init__(self, model, j, lmat, kmat, n, top, lam):
        self.model = model
        self.geometry = [sparse.csr_matrix(a) for a in lmat]
        self.omega = (2*(j-2)).astype(int)
        shifts = self.omega[:, None] - self.omega
        self.boost = [{d: sparse.csr_matrix(a * (shifts == d)) for d in (-2, 0, 2)} for a in kmat]
        self.factor_boost = [sum(parts.values()) for parts in self.boost]
        self.idx, self.obs_l, self.obs_k, _, _, _ = model.orbital(n, top, lam)
        self.n, self.d, self.nb = n, len(j), len(self.idx)
        energy = np.tile(np.arange(n)[:, None] + self.omega, (self.nb, 1))
        self.window = {
            "hard": energy <= n-1,
            "tapered": np.exp(-np.maximum(0, (energy-.55*(n-1))/(.30*n))**4),
        }

    def seed(self, l, phi, radial):
        wave = np.zeros((self.nb*self.n, self.d), complex)
        block = self.idx[l, l]
        wave[block*self.n:(block+1)*self.n] = radial[:, None]*phi
        return wave

    def apply(self, kind, axis, state, mode, sector="both"):
        if kind == "L":
            g = (self.geometry[axis] @ state.T).T if sector != "obs" else 0
            o = self.obs_l[axis] @ state if sector != "geo" else 0
            return g + o
        window = self.window.get(mode)
        source = state if window is None else state * window
        g = 0
        if sector != "obs":
            if mode == "factorized":
                g = (self.factor_boost[axis] @ source.T).T
            else:
                g = np.zeros_like(source)
                out = g.reshape(self.nb, self.n, self.d)
                for shift, operator in self.boost[axis].items():
                    shifted = (operator @ source.T).T.reshape(self.nb, self.n, self.d)
                    if shift < 0:
                        out[:, 2:] += shifted[:, :-2]
                    elif shift > 0:
                        out[:, :-2] += shifted[:, 2:]
                    else:
                        out += shifted
        o = self.obs_k(axis, source) if sector != "geo" else 0
        return g+o if window is None else (g+o)*window

    def measure(self, mode, wave, scale, check_adjoint=False):
        norm = np.linalg.norm
        removed = 0.0
        if mode == "hard":
            mask = self.window[mode]
            removed = float(norm(wave[~mask])**2)
            wave = wave * mask
            wave /= norm(wave)
        act = {(kind, a): self.apply(kind, a, wave, mode) for kind, a in product("LK", range(3))}
        geo = [self.apply("K", a, wave, mode, "geo") for a in range(3)]
        obs = [act["K", a]-geo[a] for a in range(3)]
        per_relation, mixed = [], []
        for rel, i, j in self.model.LABELS:
            first, second = rel
            resid = self.apply(first, i, act[second, j], mode) - self.apply(second, j, act[first, i], mode)
            if i != j:
                sign, axis = self.model.EPS[i, j]
                resid += (1 if rel == "KK" else -1)*1j*sign*act[second if rel == "LK" else "L", axis]
            per_relation.append(float(norm(resid)/scale))
            if rel == "KK":
                cross = (self.apply("K", i, obs[j], mode, "geo") - self.apply("K", j, geo[i], mode, "obs")
                         + self.apply("K", i, geo[j], mode, "obs") - self.apply("K", j, obs[i], mode, "geo"))
                mixed.append(float(norm(cross)/scale))
        adjoint = 0.0
        if check_adjoint:
            rng = np.random.default_rng(58)
            probe = rng.normal(size=wave.shape) + 1j*rng.normal(size=wave.shape)
            if mode == "hard":
                probe *= self.window[mode]
            probe /= norm(probe)
            adjoint = float(max(abs(np.vdot(probe, val) - np.vdot(self.apply(kind, a, probe, mode), wave))
                                for (kind, a), val in act.items()))
        return dict(relations=per_relation, mixed=mixed, removed=removed, adjoint=adjoint,
                    boost_action=float(max(norm(act["K", a]) for a in range(3))))


def combine(a, b):
    """Equal coherent branches in orthogonal physical stress eigenspaces."""
    return dict(relations=(np.hypot(a["relations"], b["relations"])/sqrt(2)).tolist(),
                mixed=(np.hypot(a["mixed"], b["mixed"])/sqrt(2)).tolist(),
                removed=(a["removed"]+b["removed"])/2,
                adjoint=max(a["adjoint"], b["adjoint"]),
                boost_action=float(np.hypot(a["boost_action"], b["boost_action"])/sqrt(2)))


def compute(model):
    slab = model.inv1()
    benchmark = (128, 2**23)
    grid = [(k, benchmark[1]) for k in (32, 64, 128, 160, 256)]
    grid += [(128, a) for a in (2**19, 2**21, 2**25, 2**27)]
    points = []
    for n, area in grid:
        check = (n, area) == benchmark
        lam = 4*pi*slab["stress_max"]/area
        full_j, full_m, full_l, full_k = model.shell(2, 16, area)
        # All shared geometry boosts hop at most one j and rotations preserve j.
        # J <= 6 includes the entire two-action support of the j=4 seed.
        keep = full_j <= 6
        j, m = full_j[keep], full_m[keep]
        lmat, kmat = ([op[np.ix_(keep, keep)] for op in group] for group in (full_l, full_k))
        low = np.asarray((j == 2) & (m == 2), float)
        exc = np.asarray((j == 4) & (m == 2), float)
        radial = model.gamma_state(n, 28)
        pos = SharedActions(model, j, lmat, kmat, n, 3, lam)
        neg = SharedActions(model, j, lmat, kmat, n, 3, 4*pi*slab["stress_min"]/area)
        low_seed, exc_seed, neg_seed = pos.seed(1, low, radial), pos.seed(1, exc, radial), neg.seed(2, exc, radial)
        modes = {}
        for mode in ("hard", "faithful", "tapered", "factorized"):
            lo = pos.measure(mode, low_seed, lam, check)
            excited = pos.measure(mode, exc_seed, lam, check)
            minus = neg.measure(mode, neg_seed, lam, check)
            modes[mode] = dict(low_spin=lo, excited=excited, entangled=combine(lo, minus))
        points.append(dict(K=n, A=area, normalization=lam, modes=modes,
                           taper_min=float(np.min(pos.window["tapered"]))))
        if check:
            parent = model.shared_clock(full_j, full_l, full_k, model.orbital(n, 3, lam), n,
                                        np.asarray((full_j == 2) & (full_m == 2), float),
                                        radial, [(1, 1, 1.)], lam)
            parent_difference = max(np.abs(np.array(parent["per_relation"])-modes["hard"]["low_spin"]["relations"]))
            probe = np.array([[0., 1., 0, 2., 0, 3.], [1., 2., 0, 1., 0, 0],
                             [0., 0, 0, 1j, 0, 0], [2., 1., -1j, 0, 2, 0],
                             [0., 0, 0, 2, 0, 1], [3., 0, 0, 0, 1, 0]])
    # The linearized fixed-axis scalar residual saturates the trace bound at X=Y=0.
    _, _, rotations, boosts = model.shell(.5, 2)
    rhs = np.eye(len(rotations[0]))
    control = model.floor_check(rotations[0], boosts[1], rhs)
    return dict(slab=slab, labels=["%s_%d%d" % label for label in model.LABELS], grid=points,
                reference_error=float(parent_difference), fiber=relative_fiber(probe),
                scalar_floor=abs(float(np.trace(rhs))/len(rhs)), scalar_witness=control)


def diagnostics(model, data):
    """Publish local secants and audit the signed radial change of coordinates."""
    from math import log
    states = ("low_spin", "excited", "entangled")
    sweep = {}
    for x, fixed, value in (("K", "A", 2**23), ("A", "K", 128)):
        rows = sorted((p for p in data["grid"] if p[fixed] == value), key=lambda p: p[x])
        sweep[x] = {}
        for mode in rows[0]["modes"]:
            sweep[x][mode] = {}
            for state in states:
                normed = [max(p["modes"][mode][state]["relations"]) for p in rows]
                raw = [p["normalization"]*v for p, v in zip(rows, normed)]
                xs = [p[x] for p in rows]

                def secants(seq):
                    return [log(y1/y0)/log(x1/x0) for x0, x1, y0, y1 in zip(xs, xs[1:], seq, seq[1:])]

                sweep[x][mode][state] = dict(x=xs, normalized=normed, raw=raw,
                                             normalized_secants=secants(normed), raw_secants=secants(raw))

    n, area = 128, 2**23
    j, m, lm, km = model.shell(2, 5, area)
    lam = 4*pi*data["slab"]["stress_max"]/area
    action = SharedActions(model, j, lm, km, n, 3, lam)
    omega = action.omega
    idx = np.arange(n)[:, None] + max(omega) - omega
    shape = (action.nb, n+max(omega), len(j))
    radial_chart = np.arange(action.nb)[:, None, None] * shape[1] * shape[2] + idx * len(j) + np.arange(len(j))
    flat = radial_chart.ravel()
    require_unique = len(np.unique(flat)) == len(flat)
    if not require_unique:
        raise ValueError("signed radial chart is not injective")

    def embed(v):
        out = np.zeros(np.prod(shape), complex)
        out[flat] = v.ravel()
        return out

    def restrict(v):
        return v[flat].reshape(action.nb*n, len(j))

    phi = np.asarray((j == 4) & (m == 2), float)
    radial = model.gamma_state(n, 28)
    v = action.seed(1, phi, radial)
    chart = embed(v)
    w = action.window["tapered"]
    edge = action.seed(1, phi, np.eye(n)[90])
    l_error = max(float(np.linalg.norm(w*action.apply("L", a, edge, "faithful") -
                                       action.apply("L", a, w*edge, "faithful"))) for a in range(3))
    k_error = max(float(np.linalg.norm(w*action.apply("K", a, edge, "faithful") -
                                       action.apply("K", a, w*edge, "faithful"))) for a in range(3))

    # Execute both orderings after inserting the signed radial map and its inverse.
    a_then_b = embed(action.apply("K", 0, restrict(embed(action.apply("K", 1, v, "factorized"))),
                                  "factorized"))
    b_then_a = embed(action.apply("K", 1, restrict(embed(action.apply("K", 0, v, "factorized"))),
                                  "factorized"))
    target = 1j*embed(action.apply("L", 2, restrict(chart), "factorized"))
    archived = next(p for p in data["grid"] if (p["K"], p["A"]) == (n, area))
    archive_bb = archived["modes"]["factorized"]["excited"]["relations"][12]
    # Nonlocal q deformation is computed on a depth-16 shell in the production grid.
    # Here the short shell checks the coordinate implementation against its own pullback.
    reduced = action.measure("factorized", v, lam)["relations"][12]
    mapped = float(np.linalg.norm(a_then_b-b_then_a+target)/lam)
    return dict(secants=sweep, signed_chart=dict(rank=len(flat), min_q=int(-max(omega)),
                                               norm_error=float(abs(np.linalg.norm(chart)-1)),
                                               roundtrip_error=float(np.linalg.norm(restrict(chart)-v)),
                                               xy_residual=mapped, xy_pullback_error=abs(mapped-reduced),
                                               xy_full_shell_control=archive_bb),
                taper_on_edge=dict(rotation_commutator=l_error, boost_commutator=k_error))
