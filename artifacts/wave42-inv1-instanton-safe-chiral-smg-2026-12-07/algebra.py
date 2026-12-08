"""Exact exterior-algebra and Fock-space tools for the on-site three-family mirror.

Each family carries 16 complex modes, one per Weyl component of the Standard
Model with a singlet neutrino. The local layout follows W34-C:

    Q^{ia} -> 2i+a  (colour i, weak index a, a = 0 has T3 = +1/2)
    u^c_i  -> 6+i,   d^c_i -> 9+i,   L^a -> 12+a,   e^c -> 14,   nu^c -> 15

Family f occupies global modes 16f..16f+15. Creation operators carry the
charges of the field they create. A polynomial is a dictionary from an
ascending tuple of global modes to an integer coefficient and denotes the
ordered product of creation operators.
"""

from collections import defaultdict
from itertools import permutations, product

FAMILY_MODES = 16
FAMILIES = 3


def q_mode(i, a):
    return 2 * i + a


def u_mode(i):
    return 6 + i


def d_mode(i):
    return 9 + i


def l_mode(a):
    return 12 + a


E_MODE, N_MODE = 14, 15

# Integer charges (6Y, 3B, L) of each local creation operator.
FIELD_CHARGES = {"Q": (1, 1, 0), "u": (-4, -1, 0), "d": (2, -1, 0),
                 "L": (-3, 0, 1), "e": (6, 0, -1), "n": (0, 0, -1)}


def field_of(local):
    if local < 6:
        return "Q"
    if local < 9:
        return "u"
    if local < 12:
        return "d"
    if local < 14:
        return "L"
    return "e" if local == E_MODE else "n"


def local_charges(local):
    return FIELD_CHARGES[field_of(local)]


def colour_weight(local):
    """Colour weight as an integer 3-vector (fundamental +e_i, antifundamental -e_i)."""
    w = [0, 0, 0]
    if local < 6:
        w[local // 2] += 1
    elif local < 12:
        w[(local - 6) % 3] -= 1
    return tuple(w)


def weak_t3_doubled(local):
    if local < 6:
        return 1 - 2 * (local % 2)
    if local in (12, 13):
        return 1 - 2 * (local - 12)
    return 0


# ---------------------------------------------------------------- polynomials

def canonical(modes):
    """Sort a product of distinct creation operators; return (tuple, sign) or None."""
    modes = list(modes)
    if len(set(modes)) != len(modes):
        return None
    sign = 1
    for i in range(len(modes)):
        for j in range(len(modes) - 1 - i):
            if modes[j] > modes[j + 1]:
                modes[j], modes[j + 1] = modes[j + 1], modes[j]
                sign = -sign
    return tuple(modes), sign


def add_term(poly, modes, coefficient):
    result = canonical(modes)
    if result is None or coefficient == 0:
        return
    key, sign = result
    poly[key] += sign * coefficient
    if poly[key] == 0:
        del poly[key]


def multiply(p, q):
    out = defaultdict(int)
    for a, x in p.items():
        for b, y in q.items():
            add_term(out, a + b, x * y)
    return dict(out)


def scale(p, c):
    return {k: c * v for k, v in p.items() if c * v}


def plus(*polys):
    out = defaultdict(int)
    for p in polys:
        for k, v in p.items():
            out[k] += v
    return {k: v for k, v in out.items() if v}


def shift(p, family):
    return {tuple(m + FAMILY_MODES * family for m in k): v for k, v in p.items()}


def derivation(poly, generator):
    """Commutator [G, P] for G = sum g c_m^dag c_n acting on creation polynomials.

    generator maps a mode k to a list of (m, g_mk); [G, c_k^dag] = sum_m g_mk c_m^dag.
    """
    out = defaultdict(int)
    for modes, coefficient in poly.items():
        for position, k in enumerate(modes):
            for m, g in generator.get(k, ()):
                add_term(out, modes[:position] + (m,) + modes[position + 1:], coefficient * g)
    return {k: v for k, v in out.items() if v}


# ------------------------------------------------------------- the operators

def quark_quartic():
    """W34-C quark vertex eps_ab Q^{ia} Q^{jb} u_i d_j (unit coefficients)."""
    poly = defaultdict(int)
    for i, j in product(range(3), repeat=2):
        for a, sign in ((0, 1), (1, -1)):
            add_term(poly, (q_mode(i, a), q_mode(j, 1 - a), u_mode(i), d_mode(j)), sign)
    return dict(poly)


def lepton_quartic():
    poly = defaultdict(int)
    add_term(poly, (l_mode(0), l_mode(1), E_MODE, N_MODE), 1)
    return dict(poly)


def epsilon3(i, j, k):
    return {(0, 1, 2): 1, (1, 2, 0): 1, (2, 0, 1): 1,
            (0, 2, 1): -1, (2, 1, 0): -1, (1, 0, 2): -1}.get((i, j, k), 0)


def colour_singlet_qqq(a, b, c):
    """Phi^{abc} = eps_ijk Q^{ia} Q^{jb} Q^{kc}; symmetric in the weak indices."""
    poly = defaultdict(int)
    for i, j, k in permutations(range(3)):
        add_term(poly, (q_mode(i, a), q_mode(j, b), q_mode(k, c)), epsilon3(i, j, k))
    return dict(poly)


def lepton_doublet(d):
    return {(l_mode(d),): 1}


def isovector(b, c):
    """V^{bc} = eps_ad Phi^{abc} L^d with eps_01 = 1 (a symmetric weak 2-tensor)."""
    return plus(multiply(colour_singlet_qqq(0, b, c), lepton_doublet(1)),
                scale(multiply(colour_singlet_qqq(1, b, c), lepton_doublet(0)), -1))


def t_hooft_terms():
    """List of (sign, (b1,c1), (b2,c2), (b3,c3)) with T = tr(V1 eps V2 eps V3 eps)."""
    terms = []
    for b1, b2, b3 in product(range(2), repeat=3):
        sign = (2 * b2 - 1) * (2 * b3 - 1) * (2 * b1 - 1)
        terms.append((sign, (b1, 1 - b2), (b2, 1 - b3), (b3, 1 - b1)))
    return terms


def t_hooft_vertex():
    """Three-family dodecic vertex with the 't Hooft field content (9 Q, 3 L)."""
    total = defaultdict(int)
    for sign, *indices in t_hooft_terms():
        factor = {(): sign}
        for family, (b, c) in enumerate(indices):
            factor = multiply(factor, shift(isovector(b, c), family))
        for k, v in factor.items():
            total[k] += v
    return {k: v for k, v in total.items() if v}


def singlet_sextic():
    """Minimal-degree triality-invariant U(1)_L breaker: eps u u d e nu nu (annihilators).

    Represented through its adjoint, a creation polynomial in families 0 and 1.
    """
    poly = defaultdict(int)
    for i, j, k in permutations(range(3)):
        add_term(poly, (u_mode(i), u_mode(j), d_mode(k), E_MODE, N_MODE, N_MODE + FAMILY_MODES),
                 epsilon3(i, j, k))
    return dict(poly)


def proton_operators():
    """Single-family Delta B = Delta L = 1 creation polynomials (QQQL and u u d e types)."""
    qqql = defaultdict(int)
    for a, b, c, d in product(range(2), repeat=4):
        for key, value in multiply(colour_singlet_qqq(a, b, c), lepton_doublet(d)).items():
            qqql[key] += value
    uude = defaultdict(int)
    for i, j, k in permutations(range(3)):
        add_term(uude, (u_mode(i), u_mode(j), d_mode(k), E_MODE), epsilon3(i, j, k))
    return {"QQQL": {k: v for k, v in qqql.items() if v}, "uude": dict(uude)}


# ------------------------------------------------------------- symmetry tests

def generators(families=FAMILIES):
    """Raising/lowering generators of colour (per family) and diagonal weak SU(2)."""
    gens = {}
    for i, j in permutations(range(3), 2):
        for f in range(families):
            o = FAMILY_MODES * f
            g = defaultdict(list)
            for a in range(2):
                g[o + q_mode(j, a)].append((o + q_mode(i, a), 1))
            for species in (u_mode, d_mode):
                g[o + species(i)].append((o + species(j), -1))
            gens[f"colour_E{i}{j}_family{f}"] = dict(g)
    for up, name in ((True, "weak_raise"), (False, "weak_lower")):
        g = defaultdict(list)
        for f in range(families):
            o = FAMILY_MODES * f
            for doublet in [lambda a, i=i: q_mode(i, a) for i in range(3)] + [l_mode]:
                src, dst = (doublet(1), doublet(0)) if up else (doublet(0), doublet(1))
                g[o + src].append((o + dst, 1))
        gens[name] = dict(g)
    return gens


def charges_of(modes):
    y = b = lep = 0
    colour = [0, 0, 0]
    t3 = 0
    for m in modes:
        local = m % FAMILY_MODES
        cy, cb, cl = local_charges(local)
        y, b, lep = y + cy, b + cb, lep + cl
        colour = [x + w for x, w in zip(colour, colour_weight(local))]
        t3 += weak_t3_doubled(local)
    return {"6Y": y, "3B": b, "L": lep, "colour_weight": tuple(colour), "2T3": t3}


def charge_summary(poly):
    keys = sorted({tuple(sorted(charges_of(m).items())) for m in poly})
    return [dict(k) for k in keys]


def invariance_report(poly, families=FAMILIES):
    commutators = {name: len(derivation(poly, g)) for name, g in generators(families).items()}
    return {"monomials": len(poly), "nonzero_commutator_terms": commutators,
            "charges": charge_summary(poly)}


# --------------------------------------------------------- Fock-space action

def act(state, operators):
    """Apply ordered Fock operators (rightmost first). True denotes creation."""
    sign = 1
    for mode, creation in reversed(operators):
        flag = 1 << mode
        if bool(state & flag) == creation:
            return state, 0
        if (state & (flag - 1)).bit_count() % 2:
            sign = -sign
        state ^= flag
    return state, sign


def creation_ops(modes):
    return tuple((m, True) for m in modes)


def apply_poly(state, poly):
    """Act with a creation polynomial on a basis state; returns {target: amplitude}."""
    out = defaultdict(int)
    for modes, coefficient in poly.items():
        target, sign = act(state, creation_ops(modes))
        if sign:
            out[target] += sign * coefficient
    return {k: v for k, v in out.items() if v}
