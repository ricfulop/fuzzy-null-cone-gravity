"""Enclose the argument principle on compact first-sheet rectangles."""

from flint import acb, arb, ctx

LEFT = (-128, -1, -4, 4)
PRIOR_UPPER = (3, 11, 3, 11)
PRIOR_LOWER = (3, 11, -11, -3)
CASES = (
    ("matter", "matter", LEFT, 1),
    ("log_enhanced", "log_enhanced", LEFT, 1),
    ("regge_tail", "regge_tail", LEFT, 1),
    ("fractional_power", "fractional_power", LEFT, 1),
    ("soft_cut_left", "soft_cut", LEFT, 0),
    ("soft_cut_upper", "soft_cut", PRIOR_UPPER, 0),
    ("essential_left", "essential", (-12, -1, -2, 2), 0),
    ("essential_upper", "essential", PRIOR_UPPER, 0),
    ("prior_subcritical_upper", "prior_subcritical", PRIOR_UPPER, 1),
    ("prior_subcritical_lower", "prior_subcritical", PRIOR_LOWER, 1),
    ("prior_critical_double", "prior_critical", (-40, -25, -6, 6), 2),
    ("prior_supercritical_near", "prior_supercritical", (-26, -15, -4, 4), 1),
    ("prior_supercritical_far", "prior_supercritical", (-64, -49, -4, 4), 1),
)


def model(s, analytic, name):
    """Return Pi and its complex derivative in reduced Planck units."""
    k = 73 / (480 * arb.pi() ** 2)
    b = arb(1) / 64
    if name == "soft_cut":
        root = (-s).sqrt(analytic=analytic)
        return b / (1 + root), b / (2 * root * (1 + root) ** 2)
    if name == "essential":
        f, prime = inverse_f(s, analytic, name)
        return f + 1 / s, prime - 1 / s**2
    ell = (-s).log(analytic=analytic)
    if name.startswith("prior_"):
        k *= 2
        scale_log = {
            "prior_subcritical": arb(0),
            "prior_critical": 1 - k.log(),
            "prior_supercritical": arb(100).log(),
        }[name]
        return k * (ell - scale_log), k / s

    pi, prime = -k * ell, -k / s
    if name == "log_enhanced":
        if analytic and s.imag.contains(0) and not s.real < 1:
            return acb("nan"), acb("nan")
        return pi + b * s.polylog(2), prime - b * (1 - s).log(analytic=analytic) / s
    if name == "regge_tail":
        tail, tail_prime = model(s, analytic, "soft_cut")
        return pi + tail, prime + tail_prime
    if name == "fractional_power":
        power = (ell / 4).exp()
        return pi - b * power, prime - b * power / (4 * s)
    if name != "matter":
        raise ValueError(name)
    return pi, prime


def inverse_f(s, analytic, name):
    if name == "essential":
        root = (-s).sqrt(analytic=analytic)
        k = 73 / (480 * arb.pi() ** 2)
        base = 4 * k * (1 + 1 / root).log(analytic=analytic) - 1 / s
        dbase = 2 * k / (root**2 * (1 + root)) + 1 / s**2
        exponential = s.exp()
        return exponential * base, exponential * (base + dbase)
    pi, prime = model(s, analytic, name)
    return pi - 1 / s, prime + 1 / s**2


def certify_edge(a, b, name, depth=0):
    """Cover a full edge with interval images of D excluding zero."""
    center = (a + b) / 2
    radius = b - center
    domain = acb(arb(center.real, abs(radius.real)), arb(center.imag, abs(radius.imag)))
    f, _ = inverse_f(domain, True, name)
    d = domain**2 * f
    if d.is_finite() and not d.contains(0):
        return 1
    if depth == 28:
        raise ArithmeticError(f"Could not certify edge for {name}")
    return certify_edge(a, center, name, depth + 1) + certify_edge(center, b, name, depth + 1)


def rectangle_winding(name, bounds):
    xmin, xmax, ymin, ymax = bounds
    if not (xmax < 0 or ymin > 0 or ymax < 0):
        raise ValueError("The closed rectangle must avoid the first-sheet cut.")
    vertices = [acb(xmin, ymin), acb(xmax, ymin), acb(xmax, ymax), acb(xmin, ymax)]

    def integrand(s, analytic):
        f, prime = inverse_f(s, analytic, name)
        return 2 / s + prime / f

    cover = 0
    value = acb(0)
    for a, b in zip(vertices, vertices[1:] + vertices[:1], strict=True):
        cover += certify_edge(a, b, name)
        edge = acb.integral(integrand, a, b, abs_tol=arb(2) ** -45,
                            rel_tol=arb(2) ** -45, eval_limit=30000)
        if not edge.is_finite():
            raise ArithmeticError(f"Nonfinite integral for {name}")
        value += edge
    result = value / acb(0, 2 * arb.pi())
    integer = result.real.unique_fmpz()
    if integer is None or not result.imag.contains(0):
        raise ArithmeticError(f"Winding not isolated for {name}: {result}")
    return {"winding": int(integer), "edge_boxes": cover,
            "real_ball": result.real.str(12), "imag_ball": result.imag.str(12)}


def euclidean_bracket(name):
    lower, upper = arb(1), arb(128)
    for _ in range(44):
        middle = (lower + upper) / 2
        pi, _ = model(acb(-middle), True, name)
        value = (pi + 1 / middle).real
        if value > 0:
            lower = middle
        elif value < 0:
            upper = middle
        else:
            raise ArithmeticError("Could not isolate a Euclidean sign.")
    return arb((lower + upper) / 2, (upper - lower) / 2).str(12)


def dispersion_results():
    with ctx.workprec(112):
        results = {}
        for key, name, bounds, expected in CASES:
            item = rectangle_winding(name, bounds)
            if item["winding"] != expected:
                raise ArithmeticError(f"Unexpected winding for {key}")
            item["rectangle"] = bounds
            if key in ("matter", "log_enhanced", "regge_tail", "fractional_power"):
                item["euclidean_x"] = euclidean_bracket(name)
            results[key] = item
        return results
