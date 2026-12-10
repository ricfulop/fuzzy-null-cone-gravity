"""Width-one W51 five-point disk diagnostics, one energy per job."""

from dataclasses import dataclass
import math
from time import perf_counter

from disk_source import (
    MP, PAIRS, STATES, TRANSFERS, adjacent, central, component, geometry,
    pair_weights, switched,
)
from disk_source.series import direct


ENERGIES = (64, 100, 250, 625)
WIDTH = 1
MESH_TOLERANCE = 1e-10
GAUSS_ORDER = 16
MAX_PANELS = 4096
CONTOURS = ("real", "source_contour")
FIXED_TENSIONS = {"T=2": (2, 0), "T=2-0.15i": (2, -.15)}


def _sector_dict(values):
    return dict(zip(STATES, values))


def _values(ctx, amplitudes):
    return {
        "amplitudes": _sector_dict([[float(z.real), float(z.imag)] for z in amplitudes]),
        "log_abs": _sector_dict([float(ctx.log(abs(z))) for z in amplitudes]),
    }


class DiskPoint:
    """Tension-independent kinematics and five helicity contractions."""

    def __init__(self, energy, digits=112):
        self.ctx = ctx = MP.clone()
        ctx.dps = digits
        self.inv, angle, square = geometry(ctx, energy, *TRANSFERS, WIDTH)
        self.orders = tuple(tuple(map(central, pair)) for pair in PAIRS)
        builders = [tuple(component(angle, square, states, side) for side in (0, 1))
                    for states in STATES.values()]
        self.opened = [
            tuple(tuple((ym(order), ym(switched(order))) for order, ym in zip(pair, side_builders))
                  for pair in self.orders)
            for side_builders in builders
        ]
        self.nodes = self.terms = 0
        self.worst_solver_error = ctx.zero

    def evaluate(self, tension, audit=False):
        ctx = self.ctx
        values = [ctx.zero] * len(STATES)
        errors = [ctx.zero] * len(STATES)
        for i, (left, _) in enumerate(PAIRS):
            sine = pair_weights(ctx, self.inv, tension, left)
            factors = [direct(ctx, adjacent(self.inv, order, tension), audit=audit)
                       for order in self.orders[i]]
            self.terms += sum(terms for _, _, terms in factors)
            for k, opened in enumerate(self.opened):
                left_value, right_value = [
                    a*columns[0] + b*columns[1]
                    for (a, b), (columns, _, _) in zip(opened[i], factors)
                ]
                left_error, right_error = [
                    abs(a)*error[0] + abs(b)*error[1]
                    for (a, b), (_, error, _) in zip(opened[i], factors)
                ]
                values[k] += sine*left_value*right_value
                errors[k] += abs(sine)*(left_error*abs(right_value)
                                        + right_error*abs(left_value) + left_error*right_error)
        relative_error = max(err/abs(val) for err, val in zip(errors, values))
        if relative_error > ctx.mpf("1e-17"):
            raise ArithmeticError(f"Direct disk cancellation exceeds solver budget: {float(relative_error):.3g}")
        self.nodes += 1
        self.worst_solver_error = max(self.worst_solver_error, relative_error)
        return values


@dataclass
class Panel:
    left: object
    right: object
    halves: tuple
    summed: list
    delta: list


def _integrate(point, energy, contour, rule, normal):
    ctx = point.ctx
    before_nodes, before_terms = point.nodes, point.terms
    depth = ctx.zero if contour == "real" else ctx.one/5
    displacement = -ctx.j*depth
    tolerance = ctx.mpf(str(MESH_TOLERANCE))

    def cell(lo, hi):
        mid, half = (lo+hi)/2, (hi-lo)/2
        terms = []
        for node, weight in rule:
            x = mid + half*node
            z = x + displacement*(1-x*x)
            tension = (7+3*z)/4
            measure = (1-2*displacement*x)*ctx.exp(-1/(1-z*z))/normal
            terms.append([weight*half*measure*value for value in point.evaluate(tension)])
        return [ctx.fsum(v) for v in zip(*terms)]

    def compare(lo, hi, coarse=None):
        if coarse is None:
            coarse = cell(lo, hi)
        mid = (lo+hi)/2
        left, right = cell(lo, mid), cell(mid, hi)
        fine = [a+b for a, b in zip(left, right)]
        return Panel(lo, hi, (left, right), fine, [b-a for a, b in zip(coarse, fine)])

    def totals(panels):
        result = [ctx.fsum(sector) for sector in zip(*(p.summed for p in panels))]
        scales = [abs(value) for value in result]
        deltas = list(zip(*(p.delta for p in panels)))
        local_sums = [ctx.fsum(map(abs, sector))/scale for sector, scale in zip(deltas, scales)]
        signed = [abs(ctx.fsum(sector))/scale for sector, scale in zip(deltas, scales)]
        return result, scales, local_sums, signed

    # Uniform reciprocal real tensions limit the number of nearby resonances
    # per initial real panel. The displaced contour is seeded independently.
    initial = max(4, math.ceil(3*energy/40)) if contour == "real" else 4
    ends = [(4/(1-ctx.mpf(3)*i/(5*initial))-7)/3 for i in range(initial+1)]
    panels = [compare(lo, hi) for lo, hi in zip(ends, ends[1:])]
    history = []
    while True:
        result, scales, relative, signed = totals(panels)
        worst = float(max(relative))
        history.append({"panels": len(panels), "worst_local_sum_drift": worst})
        if max(relative) < tolerance or len(panels) >= MAX_PANELS:
            break

        # Split the panels responsible for most of the estimated local error.
        # Already computed half-panels become the next coarse values.
        priorities = sorted(
            ((max(abs(delta)/scale for delta, scale in zip(p.delta, scales)), i)
             for i, p in enumerate(panels)),
            reverse=True,
        )
        scores = ctx.fsum(priority for priority, _ in priorities)
        selected = set()
        selected_score = ctx.zero
        for priority, i in priorities:
            selected.add(i)
            selected_score += priority
            if selected_score >= scores/2 or len(selected) >= MAX_PANELS-len(panels):
                break
        refined = []
        for i, p in enumerate(panels):
            if i in selected:
                mid = (p.left+p.right)/2
                refined += [compare(p.left, mid, p.halves[0]), compare(mid, p.right, p.halves[1])]
            else:
                refined.append(p)
        panels = refined

    return {
        **_values(ctx, result),
        "form": "integrated",
        "mesh_comparison": "sum of absolute panel differences divided by absolute fine integral",
        "peak_displacement": [0., float(-3*depth/4)],
        "gauss_order": GAUSS_ORDER,
        "coarse_nodes": GAUSS_ORDER * len(panels),
        "doubled_nodes": 2 * GAUSS_ORDER * len(panels),
        "evaluated_nodes": point.nodes - before_nodes,
        "series_terms": point.terms - before_terms,
        "relative_mesh_drift": _sector_dict([float(v) for v in signed]),
        "local_sum_mesh_drift": _sector_dict([float(v) for v in relative]),
        "worst_mesh_drift": worst,
        "mesh_converged": max(relative) < tolerance,
        "mesh_history": history,
    }


def run_job(energy):
    """Evaluate two integrated contours and two distinct fixed-tension samples."""
    if energy not in ENERGIES:
        raise ValueError(f"Expected an energy in {ENERGIES}")
    start = perf_counter()
    point = DiskPoint(energy)
    ctx = point.ctx
    fixed = {}
    for name, (real, imag) in FIXED_TENSIONS.items():
        before_terms = point.terms
        tension = ctx.mpc(real, imag)
        amplitude = point.evaluate(tension)
        witness = point.evaluate(tension, audit=True)
        crosscheck = max(abs(a/b-1) for a, b in zip(amplitude, witness))
        if crosscheck > ctx.mpf("1e-17"):
            raise ArithmeticError(f"Fixed-tension cutoff cross-check: {float(crosscheck):.3g}")
        fixed[name] = {
            **_values(ctx, witness),
            "form": "fixed",
            "tension": [real, imag],
            "cutoff_crosscheck": float(crosscheck),
            "series_terms": point.terms - before_terms,
        }
    nodes, weights = ctx.gauss_quadrature(GAUSS_ORDER, "legendre")
    rule = tuple(zip(nodes, weights))
    normal = 2*ctx.quad(lambda x: ctx.exp(-1/(1-x*x)), [0, ctx.mpf(".75"), 1])
    contours = {name: _integrate(point, energy, name, rule, normal) for name in CONTOURS}
    return {
        "energy": energy,
        "s": energy,
        "width": WIDTH,
        "transfers": list(TRANSFERS),
        "contours": contours,
        "fixed": fixed,
        "both_contours": len(contours) == 2,
        "relative_contour_difference": {
            name: abs(complex(*contours["real"]["amplitudes"][name])
                      / complex(*contours["source_contour"]["amplitudes"][name]) - 1)
            for name in STATES
        },
        "mesh_converged": all(row["mesh_converged"] for row in contours.values()),
        "worst_mesh_drift": max(row["worst_mesh_drift"] for row in contours.values()),
        "mesh_tolerance": MESH_TOLERANCE,
        "worst_estimated_solver_error": float(point.worst_solver_error),
        "evaluated_nodes": point.nodes,
        "series_terms": point.terms,
        "wall_seconds": perf_counter() - start,
    }


def secants(rows):
    """Return adjacent log-amplitude/log-energy slopes for each prescription."""
    rows = sorted(rows, key=lambda row: row["energy"])
    grid = [row["energy"] for row in rows]
    if len(grid) != len(set(grid)):
        raise ValueError("Secant energies must be distinct")
    return {
        group: {
            name: {
                "s_grid": grid,
                "slopes": {
                    sector: [
                        (right[group][name]["log_abs"][sector] - left[group][name]["log_abs"][sector])
                        / math.log(right["energy"]/left["energy"])
                        for left, right in zip(rows, rows[1:])
                    ]
                    for sector in STATES
                },
            } for name in names
        } for group, names in (("contours", CONTOURS), ("fixed", FIXED_TENSIONS))
    }
