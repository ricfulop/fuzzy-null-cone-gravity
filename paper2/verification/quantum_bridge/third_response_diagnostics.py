"""Bounded diagnostics for one original-recursion u3/W2 chain; inert on import.

The raw-grid PDE test uses a different stencil from the solver. Exterior
moment-error transfer uses the full scalar/Kelvin interior polynomial. It
    includes the interior divergence induced by an exterior vector source.
Neither construction supplies a bound on the intervening FD/interpolation
error. No integrated H6 or convergence claim is made here.
"""

from fractions import Fraction as F
from itertools import product
from math import fsum, inf, isfinite, nextafter

from solid_harmonic_reference import solid_harmonic
from spherical_york_reference import SumProviders


def _finite(value, nonnegative=False):
    value = float(value)
    if not isfinite(value) or (nonnegative and value < 0):
        raise ArithmeticError("Nonfinite value or negative error bound")
    return value


def _up(value):
    if value < 0:
        raise ValueError("A bound must be nonnegative")
    out = _finite(value, True)
    if F.from_float(out) < value:
        out = nextafter(out, inf)
    return _finite(out, True)


class DiagnosticWork:
    def __init__(self, maximum):
        if type(maximum) is not int or maximum <= 0:
            raise ValueError("Positive diagnostic operation cap required")
        self.maximum, self.used = maximum, 0

    def charge(self, count=1):
        if type(count) is not int or count < 0 or self.used+count > self.maximum:
            raise RuntimeError("Third-response diagnostic work cap exceeded")
        self.used += count

    def snapshot(self):
        return {"operations": self.used, "maximum": self.maximum,
                "meaning": "explicit polynomial/stencil/scalar-bound operations; not CPU FLOPs"}


def _derivative(poly, axes, work):
    out = dict(poly)
    for axis in axes:
        work.charge(len(out))
        new = {}
        for powers, coefficient in out.items():
            if powers[axis]:
                p = list(powers)
                p[axis] -= 1
                new[tuple(p)] = coefficient*powers[axis]
        out = new
    return out


def _poly_value(poly, point, work):
    work.charge(len(poly))
    return sum((c*point[0]**p[0]*point[1]**p[1]*point[2]**p[2]
                for p, c in poly.items()), F(0))


def _times_s(poly, work):
    out = {}
    work.charge(3*len(poly))
    for p, c in poly.items():
        for axis in range(3):
            q = list(p)
            q[axis] += 2
            key = tuple(q)
            out[key] = out.get(key, F(0))+c
    return out


def _shape(values, rank):
    if rank == 0:
        return _up(values[()])
    def nested(prefix):
        return _up(values[prefix]) if len(prefix) == rank else tuple(nested(prefix+(i,)) for i in range(3))
    return nested(())


def regular_bounds_to_cartesian(bounds, point, order, work):
    """Exact-positive Leibniz transfer, followed by upward float conversion.

    Input errors bound G, G_s, ... in the unnormalized H convention. Absolute
    polynomial values are computed exactly at the supplied binary64 point.
    No signed summation between modes or product-rule terms reduces a bound.
    """
    x = tuple(F.from_float(_finite(v)) for v in point)
    out = {}
    for rank in range(order+1):
        for axes in product(range(3), repeat=rank):
            total = F(0)
            for mode, errors in bounds.items():
                e = tuple(F.from_float(_finite(v, True)) for v in errors)
                if len(e) < order+1:
                    raise ValueError("Insufficient regular error derivatives")
                h = solid_harmonic(*mode).poly
                for mask in range(1 << rank):
                    work.charge()
                    g_axes = tuple(axes[j] for j in range(rank) if mask & (1 << j))
                    h_axes = tuple(axes[j] for j in range(rank) if not mask & (1 << j))
                    n = len(g_axes)
                    if n == 0:
                        g = e[0]
                    elif n == 1:
                        g = 2*abs(x[g_axes[0]])*e[1]
                    elif n == 2:
                        i, j = g_axes
                        g = 2*(i == j)*e[1]+4*abs(x[i]*x[j])*e[2]
                    elif n == 3:
                        i, j, k = g_axes
                        g = 4*((i == j)*abs(x[k])+(i == k)*abs(x[j])+(j == k)*abs(x[i]))*e[2]
                        g += 8*abs(x[i]*x[j]*x[k])*e[3]
                    else:
                        raise ValueError("Only Cartesian derivatives through three are supported")
                    if g:
                        total += g*abs(_poly_value(_derivative(h, h_axes, work), x, work))
            out[axes] = total
    return {name: _shape({key: value for key, value in out.items() if len(key) == rank}, rank)
            for rank, name in enumerate(("value", "gradient", "hessian", "third")) if rank <= order}


def _leaves(provider):
    if isinstance(provider, SumProviders):
        return tuple(leaf for part in provider.providers for leaf in _leaves(part))
    return (provider,) if provider is not None else ()


def scalar_correction_bounds(field, point, radius, side, order, work):
    """The provider's direct correction only; not its complete propagated FD error."""
    # The radius is the caller's binary64 Euclidean norm. Errors due to the
    # coordinate-to-radius rounding are separately outside this contribution.
    from math import sqrt
    if radius != sqrt(fsum(float(x)*float(x) for x in point)):
        raise ValueError("Correction radius and Cartesian point disagree")
    nominal, inherited, records = {}, {}, []
    for mode in field.mode_keys:
        work.charge()
        nominal[mode] = field.correction_error_bounds(*mode, radius, order=order, side=side)
        sums = [F(0)]*(order+1)
        for provider in _leaves(field.provider):
            if mode not in provider.mode_keys:
                continue
            rec = provider.coefficient_error_records(*mode, radius, field.alpha, order=order, side=side)
            if not rec.get("available"):
                raise ValueError("Inherited exterior coefficient envelope unavailable")
            for j, value in enumerate(rec["response_absolute_bounds"]):
                sums[j] += F.from_float(_finite(value, True))
            records.append(rec)
        inherited[mode] = tuple(_up(value) for value in sums)
    return {"nominal": regular_bounds_to_cartesian(nominal, point, order, work),
            "inherited": regular_bounds_to_cartesian(inherited, point, order, work),
            "regular_nominal": [{"mode": key, "bounds": value} for key, value in nominal.items()],
            "regular_inherited": [{"mode": key, "bounds": value} for key, value in inherited.items()],
            "coefficient_records": records,
            "scope": "Direct provider corrections; no interior FD or induced-source propagation bound"}


def combine_york_correction_bounds(vector_bounds, chi_bounds, work):
    """Positive W=-V-grad(chi)/4 and L0W transfer for a named partial error."""
    if len(vector_bounds) != 3:
        raise ValueError("Three scalar V-component bounds are required")
    def pair(a, b):
        work.charge()
        return _up(F.from_float(_finite(a, True))+F.from_float(_finite(b, True))/4)
    value = tuple(pair(vector_bounds[i]["value"], chi_bounds["gradient"][i]) for i in range(3))
    gradient = tuple(tuple(pair(vector_bounds[i]["gradient"][a], chi_bounds["hessian"][a][i])
                           for i in range(3)) for a in range(3))
    hessian = tuple(tuple(tuple(pair(vector_bounds[i]["hessian"][a][b], chi_bounds["third"][a][b][i])
                               for i in range(3)) for b in range(3)) for a in range(3))
    trace = sum((F.from_float(gradient[i][i]) for i in range(3)), F(0))
    work.charge(9)
    strain = tuple(tuple(_up(F.from_float(gradient[i][j])+F.from_float(gradient[j][i])
                              +(F(2, 3)*trace if i == j else 0)) for j in range(3)) for i in range(3))
    return {"value": value, "gradient": gradient, "hessian": hessian, "L0W": strain}


def full_inside_exterior_transfer(providers, point, radius, work):
    """Full continuum response to exterior-source moment errors, at |x|<=R.

    For vector component j: W_i = -delta_ij B H/d
      + B partial_ij(sH)/(8d(2l+3)) - C partial_ij H/(8d(2l-1)).
    This includes the interior h induced by that exterior source, unlike a
    bound on chi's direct exterior residual alone. Matched FD errors are not
    included. Nominal and inherited exterior-source uncertainties stay apart.
    """
    x = tuple(F.from_float(_finite(v)) for v in point)
    if set(providers) != {"F3", "r0", "r1", "r2"}:
        raise ValueError("Full exterior transfer requires F3 and all three vector components")
    if any(provider.radius_exact != F(radius) for provider in providers.values()):
        raise ValueError("Full exterior transfer requires a common exact anchor")
    if sum(v*v for v in x) > F(radius)**2:
        raise ValueError("Interior moment transfer requested outside R")
    tables = {kind: {"u3": {}, "W2": {}} for kind in ("nominal", "inherited")}
    moment_rows = []
    for name, provider in providers.items():
        component = None if name == "F3" else int(name[1:])
        for mode in provider.mode_keys:
            ell, m = mode
            h = solid_harmonic(ell, m).poly
            sh = _times_s(h, work)
            record = provider.moment_records(ell, m, radius)
            inherited = provider.coefficient_error_records(ell, m, radius, 1, order=0, side="left")
            if not inherited.get("available"):
                raise ValueError("Missing inherited exterior moment bounds")
            moment_rows.append({"family": name, "mode": mode, "nominal": record,
                                "inherited": inherited})
            errors = {
                "nominal": {k: F.from_float(_finite(record["moments"][k]["absolute_error_bound"], True)) for k in ("B", "C")},
                "inherited": {k: F.from_float(_finite(inherited["moment_absolute_bounds"][k], True)) for k in ("B", "C")}}
            d = 2*ell+1
            for rank in range(3):
                for axes in product(range(3), repeat=rank):
                    hp = _poly_value(_derivative(h, axes, work), x, work)
                    if component is None:
                        for kind in errors:
                            dest = tables[kind]["u3"]
                            dest[axes] = dest.get(axes, F(0))+errors[kind]["B"]*abs(hp)/F(8*d)
                    else:
                        for i in range(3):
                            ddh = _poly_value(_derivative(h, axes+(i, component), work), x, work)
                            ddsh = _poly_value(_derivative(sh, axes+(i, component), work), x, work)
                            bfactor = -(i == component)*hp/d+ddsh/F(8*d*(2*ell+3))
                            cfactor = -ddh/F(8*d*(2*ell-1))
                            key = axes+(i,)
                            for kind in errors:
                                dest = tables[kind]["W2"]
                                dest[key] = dest.get(key, F(0))+errors[kind]["B"]*abs(bfactor)+errors[kind]["C"]*abs(cfactor)
    output = {"moment_rows": moment_rows, "scope": "Full continuum interior response to declared exterior source moment errors only",
              "boundary_trace": "interior/left; exterior Hessian jump excluded",
              "core_FD_error_included": False, "origin_source_error_included": False}
    for kind, fields in tables.items():
        output[kind] = {}
        for field, values in fields.items():
            offset = int(field == "W2")
            output[kind][field] = {name: _shape({k: v for k, v in values.items() if len(k) == rank+offset}, rank+offset)
                                   for rank, name in enumerate(("value", "gradient", "hessian"))}
    return output


def raw_grid_pde(field, tolerance, work):
    """Independent fourth-order stencil on raw FD unknowns, away from joins."""
    grid = field.grid
    rows = []
    # Preserve the six original N=128 physical probe radii on dyadic refinements.
    if grid.intervals % 128:
        raise ValueError("Raw-grid comparison requires a multiple of the original 128 intervals")
    indices = [i*(grid.intervals//128) for i in (24, 37, 50, 73, 91, 106)]
    patch = max(row.radius for row in field.spec.origin_series.values())
    indices = [i for i in indices if 2 <= i <= grid.intervals-2 and grid.radii[i] > patch+2*grid.h
               and all(abs(grid.radii[i]-r) > 2*grid.h for r in grid.breakpoints)]
    if not indices:
        raise ValueError("No independent raw-grid PDE probes remain")
    for mode, values in field.base.values.items():
        ell, m = mode
        for i in indices:
            work.charge(48)  # independent five-point test plus native three-point diagnostic
            r, h = grid.radii[i], grid.h
            first = (values[i-2]-8*values[i-1]+8*values[i+1]-values[i+2])/(12*h)
            second = (-values[i-2]+16*values[i-1]-30*values[i]+16*values[i+1]-values[i+2])/(12*h*h)
            source = field.spec.samples[mode][i]
            residual = fsum((second, 2*first/r, -ell*(ell+1)*values[i]/(r*r), field.alpha*source))
            scaled = abs(residual)/max(1.0, abs(field.alpha*source))
            native = fsum(((1/h**2-1/(r*h))*values[i-1],
                          (-2/h**2-ell*(ell+1)/r**2)*values[i],
                          (1/h**2+1/(r*h))*values[i+1], field.alpha*source))
            rows.append({"mode": mode, "index": i, "radius": r, "raw_value": values[i],
                         "source": source, "residual": _finite(residual), "scaled_error": _finite(scaled),
                         "stencil_indices": list(range(i-2, i+3)),
                         "stencil_raw_values": [_finite(values[j]) for j in range(i-2, i+3)],
                         "first_derivative": _finite(first), "second_derivative": _finite(second),
                         "native_three_point_residual": _finite(native),
                         "native_three_point_scaled_error": _finite(abs(native)/max(1.0, abs(field.alpha*source)))})
    maximum = max(row["scaled_error"] for row in rows)
    return {"rows": rows, "maximum": maximum, "tolerance": tolerance, "passed": maximum <= tolerance,
            "grid_intervals": grid.intervals, "grid_spacing": grid.h, "inverse_alpha": field.alpha,
            "native_three_point_maximum": max(row["native_three_point_scaled_error"] for row in rows),
            "native_three_point_is_diagnostic_only": True,
            "probe_radius_fractions_of_outer_radius": ["3/16", "37/128", "25/64", "73/128", "91/128", "53/64"],
            "raw_base_unknowns": True, "ODE_generated_derivatives_used": False,
            "explicit_correction_is_harmonic_inside_R": True, "convergence_established": False}
