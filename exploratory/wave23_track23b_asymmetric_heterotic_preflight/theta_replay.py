"""High-precision replay of the cusp using Jacobi theta functions.

The proto-graviton grows on the cusp before Fourier averaging. High precision
keeps that cancellation well-conditioned at the upper integration boundary.
"""
import mpmath as mp
from scipy.special import roots_legendre

from fermions import LEFT_MASK, RIGHT_MASK


def theta_weights(model):
    counts = {}
    for a, boundary in enumerate(model.sectors):
        for b, insertion in enumerate(model.sectors):
            if boundary & insertion:
                continue
            pattern = tuple((flags & mask).bit_count() for mask in (LEFT_MASK, RIGHT_MASK)
                            for flags in (boundary, insertion))
            counts[pattern] = counts.get(pattern, 0) + model.phase(a, b)
    return [(key, val) for key, val in counts.items() if val]


def cusp_replay(model, c00, order, ymax):
    terms = theta_weights(model)
    left = set(t[:2] for t, _ in terms)
    right = set(t[2:] for t, _ in terms)
    u, w = roots_legendre(order)
    nodes = (1+(ymax-1)*(1+u)/2).tolist()
    weights = (w*(ymax-1)/2).tolist()
    with mp.workdps(37):
        half = mp.mpf("0.5")
        width = 2*order
        xs = [mp.mpf(j)/width for j in range(width//2+1)]

        def val(x, y):
            s = mp.exp(mp.pi * (-y+mp.j*x))
            theta = [mp.jtheta(j, 0, s) for j in (3, 4, 2)]
            # s^(1/12) is evaluated on the same branch as q^(1/24).
            eta = mp.exp(mp.pi * (-y+mp.j*x)/12)*mp.fprod(1-s**(2*n) for n in range(1, 19))
            sq = [mp.sqrt(t) for t in theta]

            def cases(parts, n, conjugate):
                def power_table(x):
                    return [x**j for j in range(n+1)]
                p3, p4, p2 = (power_table(t) for t in sq)
                denominator = eta**(n//2+2)
                op = mp.conj if conjugate else lambda val: val
                return {(a, b): op(p3[n-a-b]*p4[b]*p2[a]/denominator) for a,b in parts}

            l = cases(left, 20, False)
            r = cases(right, 44, True)
            return mp.re(mp.fsum(c*l[k[:2]]*r[k[2:]] for k, c in terms)) / model.size

        total = mp.mpf(c00)/2
        for node, weight in zip(nodes, weights):
            y = mp.mpf(node)
            samples = [val(x, y) for x in xs]
            avg = (samples[0]+samples[-1]+2*mp.fsum(samples[1:-1])) / width
            total += mp.mpf(weight) * (avg-c00) / y**3
        return float(total)
