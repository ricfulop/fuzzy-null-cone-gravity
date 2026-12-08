"""Principal values, fixed-transfer growth, and interval winding certificates."""

import itertools

from flint import acb, arb, ctx
import mpmath as mp
import numpy as np

from algebra import RHO
from scattering import bounds, density, form_vector, gamma_ratio, hybrid_norm, kernels, pairs, pv_mp, residue


def residue_control():
    with mp.workdps(75):
        theta = mp.mpf(1)/4
        expected = mp.mpf(3)/32
        epsilon = mp.mpf("1e-30")
        observations = []
        for sign in (-1, 1):
            x = 2+sign*epsilon
            observed = (2-x)*gamma_ratio((x,-x*theta,-x*(1-theta)))
            assert abs(observed-expected) < 5*epsilon
            observations.append(mp.nstr(observed, 45))
        assert residue(2, theta) == expected
        return {"n": 2, "z": "1/2", "gamma_residue_in_2_minus_x": "3/32",
                "wave44_residue_in_2_minus_x": "3/64", "two_sided_limits": observations}


def pv_checks():
    rows = []
    for kind in ("b", "c"):
        for center in (1, 2):
            for side in (-1, 1):
                with mp.workdps(55):
                    s = mp.mpf(center)+side*mp.mpf("0.0000001")
                    z = mp.mpf(".37")
                    d = (s-mp.mpf("1e-12"))*(-s*(1-z)/2-mp.mpf("1e-12"))*(-s*(1+z)/2-mp.mpf("1e-12"))
                    ref = pv_mp(s, z, kind).real/d
                with mp.workdps(75):
                    s = mp.mpf(center)+side*mp.mpf("0.0000001")
                    z = mp.mpf(".37")
                    d = (s-mp.mpf("1e-12"))*(-s*(1-z)/2-mp.mpf("1e-12"))*(-s*(1+z)/2-mp.mpf("1e-12"))
                    hi = pv_mp(s, z, kind).real/d
                    approx = form_vector(float(s), np.array([float((1-z)/2)]), kind, 96, True)[0].real/float(d)
                    rows.append({"kind": kind, "s": float(s), "z": float(z), "reference": float(hi),
                                 "rule96": approx, "relative_error": float(abs(approx/hi-1)),
                                 "precision_agreement": float(abs(ref/hi-1))})
    return rows


def regge_crossing():
    regge = []
    for kind in ("b", "c"):
        for t in (-.2, -.5, -.8):
            values = []
            for s in (40.5, 80.5, 160.5):
                u = -s-t
                v = form_vector(s, np.array([-t/s]), kind, 64)[0]
                d = (s-1e-12)*(t-1e-12)*(u-1e-12)
                (uv_s, box_s), (_, box_t), (_, box_u) = [kernels(x, 1e-12) for x in (s, t, u)]
                grav = RHO*v/d + RHO**2/4*v*pairs((box_s, box_t, box_u))
                beta_part = 4*RHO*s*s*(-u)*uv_s*kernels(t, 1e-12)[0]/(4/15)**2
                values.append((abs(s**4*grav), abs(-s**3*u*grav + (beta_part if kind == "c" else 0))))
            slopes = np.diff(np.log(np.array(values)), axis=0)/np.diff(np.log([40.5, 80.5, 160.5]))[:, None]
            regge.append({"profile": kind, "t": t, "hh_slopes": slopes[:, 0].tolist(),
                          "hg1_slopes": slopes[:, 1].tolist(),
                          "hh_power_upper": 2+2*t/bounds(kind)[1],
                          "hg1_asymptotic_s2_coefficient_if_c":
                              float((-8*RHO/(3*(4/15)**2)*kernels(t, 1e-12)[0]).real) if kind == "c" else None})
    with mp.workdps(55):
        tri = (mp.mpf(".53"), mp.mpf("-.17"), mp.mpf("-.36"))
        crossing = {}
        for kind in ("b", "c"):
            lo, hi = bounds(kind, mp.mpf)
            vals = [mp.quad(lambda v: density(v, kind)*gamma_ratio([x/v for x in perm]), [lo, hi])
                    for perm in itertools.permutations(tri)]
            crossing[kind] = float(max(abs(x/vals[0]-1) for x in vals))
    return {"crossing_relative_error_six_permutations": crossing, "regge": regge}


def rectangle(center, half_width, count):
    corners = [(-half_width, -half_width), (half_width, -half_width),
               (half_width, half_width), (-half_width, half_width)]
    vertices = [center + acb((x*(count-k)+xx*k)/count, (y*(count-k)+yy*k)/count)
                for (x, y), (xx, yy) in zip(corners, corners[1:]+corners[:1])
                for k in range(count)]
    return list(zip(vertices, vertices[1:]+vertices[:1]))


def arb_winding():
    """Interval-enclose all segment images and sum outward-rounded principal increments."""
    ctx.prec = 160
    rows = []
    d = arb("1e-12")
    with mp.workdps(80):
        # Closed antiderivative for the Cauchy-shaped profile.
        lo, hi = bounds("c", mp.mpf)
        half = mp.mpf(".2")
        def primitive(v):
            r = v-1
            return (-r + ((1-lo)*(hi-1)+half**2)/half*mp.atan(r/half)
                    +(hi+lo-2)/2*mp.log(r*r+half*half))
        assert abs((primitive(hi)-primitive(lo))/hybrid_norm()-1) < mp.mpf("1e-75")
    for kind in ("b", "c"):
        l, h = bounds(kind, arb)
        if kind == "c":
            half = arb(".2")
            def primitive_ball(v):
                r = v-1
                return (-r + ((1-l)*(h-1)+half**2)/half*(r/half).atan()
                        +(h+l-2)/2*(r*r+half*half).log())
            norm = primitive_ball(h)-primitive_ball(l)

        def profile(v):
            e = (v-l)*(h-v)
            if kind == "b":
                return 6*e
            return e*(arb(".7")/(norm*((v-1)**2+arb(".04")))+arb(".3")/((h-l)**3/6))

        def strip(s, panels):
            result = acb(0)
            step = (h-l)/panels
            for k in range(panels):
                ball = acb(l+(k+arb("0.5"))*step+arb(0, step/2))
                x = s/ball
                g = (1-x).gamma()*(1+x).rgamma()*((1+x/2).gamma()*(1-x/2).rgamma())**2
                result += profile(ball)*g*step
            return result

        for name, center, radius in (("shifted_IR", acb(d), d/4),
                                      ("upper_complex", acb(1, arb(".2")), arb(".008")),
                                      ("lower_complex", acb(1, -arb(".2")), arb(".008"))):
            edges = rectangle(center, radius, 8)
            # All scale-weighted images in a single zero-free right half-plane
            # after rotation certify winding zero for the form factor.
            ref = strip(center, 256).mid()
            assert ref != 0
            min_real = float("inf")
            for a, b in edges:
                segment = acb(a.real.union(b.real), a.imag.union(b.imag))
                rotated = strip(segment, 256)/ref
                assert rotated.real > 0, (kind, name, rotated)
                min_real = min(min_real, float(rotated.real.lower()))
            def inverse_den(s):
                return 1/((s-d)*(-s/2-d)**2)
            for a, b in edges:
                assert abs(((b-d)/(a-d)).arg()) < arb.pi()/4
                assert abs(((-b/2-d)/(-a/2-d)).arg()) < arb.pi()/4
            winding = sum((inverse_den(b)/inverse_den(a)).arg() for a, b in edges)/(2*arb.pi())
            integer = winding.unique_fmpz()
            assert integer is not None
            rows.append({"kind": kind, "contour": name, "segments": len(edges), "scale_panels": 256,
                         "form_factor_min_rotated_real_lower": min_real, "form_factor_winding": 0,
                         "shifted_kernel_winding": int(integer), "denominator_winding_ball": str(winding)})
    return rows
