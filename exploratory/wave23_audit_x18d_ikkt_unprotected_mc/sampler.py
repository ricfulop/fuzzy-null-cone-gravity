import argparse
import json
import math
import os
from pathlib import Path
import resource
import time

import numpy as np
from scipy.linalg.lapack import zgetrf, zgetri


def generators(n):
    basis = []
    for row in range(n):
        for col in range(row + 1, n):
            entry = np.zeros((n, n), complex)
            entry[row, col] = 1
            basis.extend([(entry + entry.T) / np.sqrt(2),
                          -1j * (entry - entry.T) / np.sqrt(2)])
    for k in range(1, n):
        diagonal = [1] * k + [-k] + [0] * (n - k - 1)
        basis.append(np.diag(diagonal) / np.sqrt(k * (k + 1)))
    return np.array(basis)


def weyl():
    pauli = [np.eye(2), np.array([[0, 1], [1, 0]]),
             np.array([[0, -1j], [1j, 0]]), np.diag([1, -1])]
    words = [('2210', 1), ('2302', 1), ('3000', -1), ('2102', -1),
             ('2023', 1), ('1000', 1), ('2222', 1), ('2021', -1),
             ('2230', 1)]
    result = []
    for word, sign in words:
        value = np.array([[sign]])
        for letter in word:
            value = np.kron(value, pauli[int(letter)])
        result.append(value)
    return np.array(result + [1j * np.eye(16)])


def spin_matrices(n):
    ladder = np.diag(np.sqrt(np.arange(1, n) * np.arange(n - 1, 0, -1)), 1)
    return np.array([(ladder + ladder.T) / 2,
                     (ladder - ladder.T) / (2j),
                     np.diag(np.arange(n - 1, -n, -2) / 2)])


def phase_skew(matrix):
    # Pivoted skew Schur complements. Track the product of unit pivots,
    # including the parity of moving the pivot into the second position.
    a = matrix.copy(order='C')
    phase = complex(1)
    for k in range(0, len(a) - 2, 2):
        partner = k + 1 + np.argmax(np.abs(a[k, k+1:]))
        if partner != k + 1:
            a[[k+1, partner], k:] = a[[partner, k+1], k:]
            a[k:, [k+1, partner]] = a[k:, [partner, k+1]]
            phase = -phase
        pivot = a[k, k+1]
        u = a[k, k+2:] / pivot
        v = a[k+1, k+2:]
        a[k+2:, k+2:] += np.outer(v, u) - np.outer(u, v)
        phase *= pivot / abs(pivot)
    pivot = a[-2, -1]
    return phase * pivot / abs(pivot)


class Model:
    def __init__(self, n, omega):
        self.n = n
        self.omega = omega
        self.basis = generators(n)
        self.d = len(self.basis)
        products = self.basis[:, None] @ self.basis[None, :]
        comm = products - products.swapaxes(0, 1)
        self.structure = np.einsum('kij,acji->akc', self.basis, comm).imag
        # structure[k] maps adjoint components of Y to -i[T_k,Y].
        self.flat = self.structure.reshape(self.d, -1)
        gamma = weyl()
        self.spin_mass = 1j * omega / 4 * (gamma[0] @ gamma[1] @ gamma[2])
        self.mass = np.kron(self.spin_mass, np.eye(self.d))
        self.phase0 = phase_skew(self.mass)
        self.rows = np.arange(16)
        self.cols = np.argmax(np.abs(gamma), axis=-1)
        self.spin = -1j * np.take_along_axis(gamma, self.cols[..., None], axis=-1)[..., 0]
        self.mass_b = (omega**2 / 64 * np.array([3] * 3 + [1] * 7))[:, None]

    def initial(self, block, rng):
        x = rng.normal(0, 0.12, (10, self.d))
        if block > 1:
            x[:3] += (3 * self.omega / 8) * np.einsum(
                'aij,mji->ma', self.basis[:, :block, :block], spin_matrices(block)).real
        return x

    def boson(self, x, adjoint):
        brackets = np.einsum('iab,jb->ija', adjoint, x)
        quartic = np.sum(brackets * brackets) / 4
        cubic = -self.omega * np.dot(x[0], brackets[1, 2])
        quadratic = np.sum(self.mass_b * x**2)
        grad = np.einsum('jak,ijk->ia', adjoint, brackets) + 2 * self.mass_b * x
        grad[:3] -= self.omega * brackets[[1, 2, 0], [2, 0, 1]]
        return np.array([quartic, cubic, quadratic]), grad

    def evaluate(self, x):
        d = self.d
        adjoint = (x @ self.flat).reshape(10, d, d)
        action, gradient = self.boson(x, adjoint)
        matrix = self.mass.copy().reshape(16, d, 16, d).transpose(0, 2, 1, 3)
        for gamma_index, (cols, spin) in enumerate(zip(self.cols, self.spin)):
            matrix[self.rows, cols] += spin[:, None, None] * adjoint[gamma_index]
        matrix = matrix.transpose(0, 2, 1, 3).reshape(16*d, 16*d)
        lu, piv, info = zgetrf(matrix)
        if info:
            raise FloatingPointError("singular fermion matrix")
        logabs = np.log(np.abs(lu.diagonal())).sum() / 2
        inverse, info = zgetri(lu, piv, lwork=64 * len(lu), overwrite_lu=True)
        if info:
            raise FloatingPointError("singular fermion inverse")
        blocks = inverse.T.reshape(16, d, 16, d).transpose(0, 2, 1, 3)
        spin_trace = np.array([
            np.einsum('r,rab->ab', spin, blocks[self.rows, cols]).real
            for cols, spin in zip(self.cols, self.spin)
        ])
        gradient -= 0.5 * (spin_trace.reshape(10, d*d) @ self.flat.T)
        return action.sum() - logabs, gradient, matrix, inverse, action

    def measure(self, x, state):
        _, _, matrix, inverse, action = state
        phase = phase_skew(matrix) / self.phase0
        radii = np.sum(x*x, axis=1)
        r3, r10 = radii[:3].mean(), radii[3:].mean()
        gate = r3 - r10
        mass_trace = np.einsum('ij,ji->', inverse, self.mass) / 2
        # Save both Ward estimators before applying the complex phase.
        w1 = action.sum() + (3 * self.omega**2 / 128) * gate
        w2 = action @ [4, 3, 2] + mass_trace
        xp = np.einsum('ia,abc->ibc', x[:3], self.basis)
        casimir = np.linalg.eigvalsh(np.sum(xp @ xp, axis=0)) / (3*self.omega/8)**2
        return np.array([r3, r10, gate, phase.real, phase.imag, w1, w2.real,
                         w2.imag, *casimir])


def verlet(model, x, momentum, state, step, length):
    momentum = momentum - 0.5 * step * state[1]
    for k in range(length):
        x = x + step * momentum
        state = model.evaluate(x)
        momentum -= (0.5 if k == length-1 else 1) * step * state[1]
    return x, momentum, state


def run(args):
    if os.getloadavg()[0] > 16:
        raise SystemExit("load above 16; try later")
    # Enforces a per-launch limit even if one trajectory becomes very slow.
    resource.setrlimit(resource.RLIMIT_CPU, (1750, 1790))
    model = Model(args.n, args.omega)
    rng = np.random.default_rng(args.seed)
    x = model.initial(args.block, rng)
    path = Path(args.output)
    count = 0
    previous_cpu = 0
    if path.exists():
        with np.load(path, allow_pickle=False) as saved:
            old = saved['rows']
            count = len(old)
            x = saved['position']
            metadata = json.loads(str(saved['metadata']))
            config = vars(args).copy()
            del config['samples'], config['output']
            if config != metadata['config']:
                raise SystemExit("resume parameters differ")
            previous_cpu = metadata['cpu_seconds']
            rng.bit_generator.state = metadata['rng']
    begin = time.process_time()
    state = model.evaluate(x)
    rows = []
    for _ in range(args.samples):
        if time.process_time() - begin > 1710 or os.getloadavg()[0] > 16:
            break
        p = rng.standard_normal(x.shape)
        length = int(rng.integers(args.min_steps, args.max_steps + 1))
        try:
            with np.errstate(over="raise", invalid="raise", divide="raise"):
                trial, q, update = verlet(model, x, p, state, args.step, length)
                delta = update[0] - state[0] + (np.sum(q*q) - np.sum(p*p)) / 2
        except FloatingPointError:
            delta = math.inf
        # Draw the uniform variate even when the proposal overflowed.
        accepted = np.log(rng.random()) < -delta and np.isfinite(delta)
        if accepted:
            x, state = trial, update
        rows.append(np.r_[model.measure(x, state), int(accepted), delta])
    if rows:
        rows = np.array(rows)
        config = vars(args).copy()
        del config['samples'], config['output']
        elapsed = time.process_time() - begin
        metadata = {'config': config, 'rng': rng.bit_generator.state,
                    'cpu_seconds': previous_cpu + elapsed}
        tmp = path.with_suffix('.tmp.npz')
        np.savez_compressed(tmp, rows=np.concatenate([old, rows]) if count else rows,
                            metadata=json.dumps(metadata, allow_nan=False), position=x)
        tmp.replace(path)
        print(f'{path} rows={count + len(rows)}, cpu={elapsed:.2f}s, '
              f'accept={rows[:, -2].mean():.4f}, load={os.getloadavg()[0]:.1f}', flush=True)


if __name__ == '__main__':
    parser = argparse.ArgumentParser()
    parser.add_argument('output')
    parser.add_argument('--omega', type=float, required=True)
    parser.add_argument('--n', type=int, default=3)
    parser.add_argument('--seed', type=int, required=True)
    parser.add_argument('--block', type=int, required=True)
    parser.add_argument('--step', type=float, required=True)
    parser.add_argument('--min-steps', type=int, required=True)
    parser.add_argument('--max-steps', type=int, required=True)
    parser.add_argument('--samples', type=int, required=True)
    run(parser.parse_args())
