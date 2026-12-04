"""Integer-lattice helpers for Task 4: integer kernels and strongly connected singlet graphs."""
from __future__ import annotations


def integer_kernel(rows):
    """Z-basis of {n in Z^m : sum_i n_i rows[i] = 0} for integer row vectors rows[i] in Z^d.

    Row reduction of [rows | I_m] by unimodular integer row operations (extended Euclid on
    columns of the left block); rows whose left part vanishes span the kernel.
    """
    m = len(rows)
    d = len(rows[0]) if rows else 0
    aug = [list(r) + [1 if j == i else 0 for j in range(m)] for i, r in enumerate(rows)]
    piv_row = 0
    for col in range(d):
        # bring gcd of column entries (rows >= piv_row) into piv_row
        while True:
            nz = [i for i in range(piv_row, m) if aug[i][col] != 0]
            if not nz:
                break
            imin = min(nz, key=lambda i: abs(aug[i][col]))
            aug[piv_row], aug[imin] = aug[imin], aug[piv_row]
            done = True
            for i in range(piv_row + 1, m):
                if aug[i][col]:
                    q = aug[i][col] // aug[piv_row][col]
                    aug[i] = [a - q * b for a, b in zip(aug[i], aug[piv_row])]
                    if aug[i][col]:
                        done = False
            if done:
                break
        if any(aug[i][col] for i in range(piv_row, m)):
            piv_row += 1
        if piv_row == m:
            break
    kern = [r[d:] for r in aug if not any(r[:d])]
    # sanity check
    for n in kern:
        for c in range(d):
            if sum(n[i] * rows[i][c] for i in range(m)) != 0:
                raise RuntimeError("kernel check failed")
    return kern


def scc_edges(edges, n=5):
    """Edges (a,b) lying on a directed cycle (both ends in one strongly connected component)."""
    reach = [[False] * n for _ in range(n)]
    for a, b in edges:
        reach[a][b] = True
    for k in range(n):
        for i in range(n):
            if reach[i][k]:
                for j in range(n):
                    if reach[k][j]:
                        reach[i][j] = True
    return [(a, b) for (a, b) in edges if reach[b][a]]

