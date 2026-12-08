"""Positive-atom rational amplitude, shifted root solver and Arb contour certificates."""
from math import pi

from flint import arb, ctx
import numpy as np
from scipy.optimize import brentq

from hopf import bracket


def lattice(area, horizon=False):
    k = area // 4
    p = k + 2
    n = np.arange(1, (p - 1) // 2 + 1)
    heights = bracket(n, p) ** 2
    scale = 16 * pi / area if horizon else 1 / (k * heights[-1])
    t = scale * heights
    w = 73 / (480 * pi**2) * scale * bracket(2 * n - 1, p)
    return p, n, scale, t, w


def numerical_gap_roots(p, n, scale, t, w):
    """Solve in fractions of the local gap, retaining adjacent-level resolution."""
    gaps = scale * bracket(2 * n - 1, p)
    residues = []
    offsets = []
    min_relative_bracket_margin = float("inf")
    for start in range(0, len(n), 128):
        stop = min(start + 128, len(n))
        targets = n[start:stop, None]
        diff = scale * bracket(n - targets, p) * bracket(n + targets, p)
        gap = gaps[start:stop]
        threshold = t[start:stop]
        mass = w[start:stop]
        diagonal = np.arange(stop - start), np.arange(start, stop)
        mask_w = np.broadcast_to(w, diff.shape).copy()
        mask_w[diagonal] = 0
        diff[diagonal] = 1

        def other(offset):
            den = diff + (offset * gap)[:, None]
            return np.sum(mask_w / den, axis=1)

        u = mass * threshold / gap
        for _ in range(6):
            u = mass / (gap * (1 / (threshold - u * gap) - other(u)))
        lo, hi = u * (1 - 1e-8), u * (1 + 1e-8)

        def fraction_value(offset):
            z = threshold - offset * gap
            return z * (mass / (offset * gap) + other(offset)) - 1

        margin = min(float(np.min(fraction_value(lo))), float(np.min(-fraction_value(hi))))
        min_relative_bracket_margin = min(min_relative_bracket_margin, margin)
        if not (np.all(0 < lo) and np.all(hi < 1) and margin > 0):
            raise AssertionError("failed to bracket a gap root")
        z = threshold - u * gap
        deriv = 1 / z**2 + mass / (u * gap)**2 + np.sum(mask_w / (diff + (u * gap)[:, None])**2, axis=1)
        residues.extend((-1 / (z**2 * deriv)).tolist())
        offsets.extend(u.tolist())
    return np.array(residues), np.array(offsets), min_relative_bracket_margin


def arb_contours(area):
    """Enclose each entire contour side via the positive-atom real/imaginary identities."""
    with ctx.workprec(160):
        k = area // 4
        p = k + 2
        count = (p - 1) // 2
        angle = arb.pi() / p
        top_sin = (count * angle).sin()
        ratios = [(j * angle).sin() / top_sin for j in range(1, count + 1)]
        levels = [arb(0), *(r*r / k for r in ratios)]
        co = 73 / (480 * arb.pi()**2)
        w = [arb(1), *(co * (kth - prior) for prior, kth in zip(levels, levels[1:]))]
        assert all(weight > 0 for weight in w)
        # Rational boxes strictly in each half-plane, and the legacy boxes.
        # Bounds on nonreal roots globally follow from the same formula, without a contour cut-off.
        h = arb(1) / (k * 65536)
        boxes = {
            "upper_near_real": (-arb(1) / k, arb(2) / k, h, arb(2) / k),
            "lower_near_real": (-arb(1) / k, arb(2) / k, -arb(2) / k, -h),
            "legacy_left": (arb(-128), arb(-1), arb(-4), arb(4)),
            "legacy_upper": (arb(3), arb(11), arb(3), arb(11)),
        }

        def interval(lo, hi):
            return (lo + hi) / 2 + arb(0, (hi - lo) / 2)

        results = {}
        for label, (xl, xr, yb, yt) in boxes.items():
            xs, ys = interval(xl, xr), interval(yb, yt)
            assert xs.contains(xl) and xs.contains(xr) and ys.contains(yb) and ys.contains(yt)
            sides = [(xs, yb), (xr, ys), (xs, yt), (xl, ys)]
            minima = []
            for x, y in sides:
                if label == "legacy_left":
                    # Every t-x>0. Use the mass-one term as a strict real-part lower bound.
                    den = x.abs_upper()**2 + y.abs_upper()**2
                    margin = (-x).lower() / den
                else:
                    # Every term has the same imaginary sign. Keep only the atom at zero
                    # to get a rigorous lower bound without interval dependency in division.
                    den = x.abs_upper()**2 + y.abs_upper()**2
                    margin = y.abs_lower() / den
                assert margin > 0
                minima.append(float(margin.lower()))
            results[label] = {"sides": 4, "minimum_halfplane_margin": min(minima), "winding": 0}
        horizon_mass = co * (16 * arb.pi() / area) * (top_sin / angle.sin())**2
        return results, bool(horizon_mass > 1), bool(horizon_mass < 1)


def spectral_audit(areas):
    rows = []
    for area in areas:
        p, n, scale, t, w = lattice(area)
        residuals, offsets, brackets = numerical_gap_roots(p, n, scale, t, w)
        weight = float(np.sum(w))
        residue_sum = float(np.sum(residuals))
        exact = -weight / (1 + weight)
        _, _, _, ht, hw = lattice(area, horizon=True)
        wp = float(np.sum(hw))
        boxes, above, below = arb_contours(area)
        tachyon = None
        if above:
            def euclidean(x):
                return 1 - np.dot(hw, x / (ht + x))

            x = brentq(euclidean, 0, 1e6)
            residue = -1 / (x * np.sum(hw * ht / (ht + x)**2))
            tachyon = {"x": x, "residue": float(residue)}
        x = np.geomspace(100 * t[0], t[-1] / 100, 40)
        slope = float(np.polyfit(np.log(x), np.sum(w / (t + x[:, None]), axis=1), 1)[0])
        rows.append({"area": area, "levels": len(n), "ghosts": len(residuals),
                     "largest_residue": float(np.max(residuals)), "residue_sum": residue_sum,
                     "residue_sum_rule": exact, "residue_abs_error": abs(residue_sum - exact),
                     "max_gap_fraction": float(np.max(offsets)), "min_root_bracket_margin": brackets,
                     "task_W_prime": weight, "horizon_W_prime": wp, "horizon_above_one": above,
                     "horizon_below_one": below, "tachyon": tachyon, "arb_contours": boxes,
                     "ir_log_ratio": slope / (-73 / (480 * pi**2))})
    return rows
