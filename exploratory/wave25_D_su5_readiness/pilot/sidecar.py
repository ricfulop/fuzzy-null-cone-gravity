"""D4c sidecar for the SU(5) pilot: per-row quadrupole data and block aggregation.

Operator and conventions are those frozen by nickel (#153, #164) and recorded in
amendment_1.json. The module uses numpy only. The orthonormal basis of su(N) is passed in
by the caller, so the module never imports the kernel.
"""
import numpy as np

GRID = (0.0, 0.25, 0.5, 1.0, 2.0, 4.0)
PAIRS = ((0, 0), (0, 1), (0, 2), (1, 1), (1, 2), (2, 2))   # upper triangle of the 3 x 3 symmetric Q
ROW_LENGTH = 1 + len(GRID) * len(PAIRS)                     # 37 complex values per row
TRANSVERSE = (0, 1, 2)
MOMENTUM_AXIS = 3


ZERO_DENOMINATOR = 1e-12   # |D| at or below this holds a block: the 24I stats.py stability threshold


def normalized_matrices(x, basis):
    """Ten Hermitian matrices X_mu = A_mu / R with R^2 = sum_mu Tr(A_mu^2) / N.

    x has shape (10, d) and basis has shape (d, N, N) and is orthonormal under Tr. N is read from the basis
    (the pilot runs N = 5). A zero or non-finite configuration has no finite positive radius and is refused,
    not divided (amendment 4, M-3).
    """
    n = basis.shape[1]
    r_squared = float(np.sum(x * x)) / float(n)
    if not (np.isfinite(r_squared) and r_squared > 0.0):
        raise ValueError("zero or non-finite radius: the normalized matrices X_mu = A_mu / R are undefined")
    matrices = np.einsum("ia,abc->ibc", x, basis)
    radius = float(np.sqrt(r_squared))
    return matrices / radius, radius


def sidecar_row(x, basis, phase):
    """The 37 complex values kept for one sample: the anchored phase, then Q_ab(p) for a <= b at each p.

    W_ab(p) = Tr(exp(i p X_3) {X_a, X_b}) / (2 N): the frozen /10 at N = 5 (amendment 1)."""
    big_x, _ = normalized_matrices(x, basis)
    n = basis.shape[1]
    eigenvalues, vectors = np.linalg.eigh(big_x[MOMENTUM_AXIS])
    values = [complex(phase)]
    for p in GRID:
        unitary = (vectors * np.exp(1j * p * eigenvalues)) @ vectors.conj().T   # exp(i p X_3)
        w = np.zeros((3, 3), dtype=complex)
        for a in TRANSVERSE:
            for b in TRANSVERSE:
                anticommutator = big_x[a] @ big_x[b] + big_x[b] @ big_x[a]
                w[a, b] = np.trace(unitary @ anticommutator) / (2.0 * float(n))
        q = w - np.eye(3) * (np.trace(w) / 3.0)
        values.extend(complex(q[a, b]) for a, b in PAIRS)
    return np.array(values, dtype=complex)


def unpack(rows):
    """Rows of shape (n, 37) to phase (n,) and Q(p) full symmetric (n, 6, 3, 3)."""
    rows = np.asarray(rows, dtype=complex)
    phase = rows[:, 0]
    q = np.zeros((rows.shape[0], len(GRID), 3, 3), dtype=complex)
    for k in range(len(GRID)):
        for j, (a, b) in enumerate(PAIRS):
            value = rows[:, 1 + k * len(PAIRS) + j]
            q[:, k, a, b] = value
            q[:, k, b, a] = value
    return phase, q


def aggregate(rows, zero=ZERO_DENOMINATOR):
    """Block aggregation. D, and per momentum U_plus, U_minus and M, are additive and always returned.

    C = M/D - tr(U_minus U_plus)/D^2 is formed only when |D| > zero. Otherwise C is None and the block is held.
    """
    phase, q_plus = unpack(rows)
    q_minus = np.conj(np.transpose(q_plus, (0, 1, 3, 2)))          # Q(-p) = Q(p)^dagger per sample
    d = complex(np.sum(phase))
    formed = bool(abs(d) > zero)
    out = {"D": d, "C_formed": formed, "per_momentum": []}
    for k, p in enumerate(GRID):
        u_plus = np.einsum("i,iab->ab", phase, q_plus[:, k])
        u_minus = np.einsum("i,iab->ab", phase, q_minus[:, k])
        m = complex(np.sum(phase * np.einsum("iab,iba->i", q_minus[:, k], q_plus[:, k])))
        c = (m / d - complex(np.trace(u_minus @ u_plus)) / d**2) if formed else None
        out["per_momentum"].append({"p": p, "U_plus": u_plus, "U_minus": u_minus, "M": m, "C": c})
    return out


def control_rows():
    """Nickel's two-block control. Pooled C must equal 1/4."""
    h = np.diag([0.5, -0.5, 0.0]).astype(complex)
    first = np.zeros(ROW_LENGTH, dtype=complex)
    first[0] = 1.0
    second = np.zeros(ROW_LENGTH, dtype=complex)
    second[0] = 1j
    for k in range(len(GRID)):
        if GRID[k] == 0.25:
            for j, (a, b) in enumerate(PAIRS):
                second[1 + k * len(PAIRS) + j] = 1j * h[a, b]
    return first, second, h
