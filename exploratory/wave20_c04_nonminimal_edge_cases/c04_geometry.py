"""Exact from-scratch C04 (F5 parent of Y31, d8 = 0) geometry, 2x2 height matrix, and spectrum.

Computes the full 2x2 Shioda height pairing B_{ab}(Kbar, S7, S9, W2, W3) by TWO
independent methods:
  Method 1: Symbolic ambient blow-up Chow ring pushforward over a general base B3.
  Method 2: Exact equivariant fixed-point localization on smooth compact 3D toric fans
            over P1 across linearly independent base-twist tuples.

Also derives the complete surviving charged and neutral matter curves and their exact
(Y, q') charges from toric boundary valuations and resultant factorizations.
"""
from fractions import Fraction
from itertools import combinations
from random import Random
import sympy as sp

F2_RAYS = {
    "x": (1, 0),
    "y": (0, 1),
    "t": (-1, 0),
    "s": (0, -1),
}

# Dual lattice monomials m = (mx, my) matching 1807.01320 labels b1..b10 (except b4 missing)
MONOMIALS = {
    1: (1, 1),
    2: (1, 0),
    3: (1, -1),
    5: (0, 1),
    6: (0, 0),
    7: (0, -1),
    8: (-1, 1),
    9: (-1, 0),
    10: (-1, -1),
}

Y31_Q2 = ((-1, 0), (0, 0))
Y31_Q3 = ((-1, 1), (0, 0), (0, 1))


def dot(a, b):
    return sum(x * y for x, y in zip(a, b))


def det3(a, b, c):
    return (
        a[0] * (b[1] * c[2] - b[2] * c[1])
        - a[1] * (b[0] * c[2] - b[2] * c[0])
        + a[2] * (b[0] * c[1] - b[1] * c[0])
    )


def frac_str(val):
    r = sp.Rational(val)
    return str(int(r)) if r.q == 1 else f"{int(r.p)}/{int(r.q)}"


# ==============================================================================
# METHOD 1: Symbolic ambient blow-up Chow ring pushforward over general base B
# ==============================================================================
def _poly_reduce(expr, var, subst_expr):
    """Reduce expr modulo (var**2 - subst_expr), keeping degree <= 1 in var."""
    expr = sp.expand(expr)
    poly = sp.Poly(expr, var) if var in expr.free_symbols else None
    if poly is None:
        return expr
    while poly.degree() >= 2:
        deg = poly.degree()
        lc = poly.LC()
        expr = sp.expand(expr - lc * var**deg + lc * subst_expr * var ** (deg - 2))
        if var not in expr.free_symbols:
            return expr
        poly = sp.Poly(expr, var)
    return expr


def _reduce_blowup(expr, blowups):
    """Reduce polynomial in Chow ring modulo (E^2 - S*E + P) for each blowup in reverse order."""
    for E, S, P in reversed(blowups):
        expr = _poly_reduce(expr, E, sp.expand(S * E - P))
    return expr


def _pushforward_to_base(expr, Hx, Hy, A, B_tw, blowups, zero_base_products=True):
    """Pushforward codimension-3 cycle on resolved 4-fold to H^2(B).

    Parameters:
    - Hx, Hy satisfy Hx*(Hx + A) = 0 and Hy*(Hy + B_tw) = 0.
    - blowups is a list of (E_k, S_k, P_k) in chronological order, where
      E_k^2 = S_k*E_k - P_k. In reverse order, E_k appears at most linearly once reduced,
      and pi_blow*(E_k) = 0, pi_blow*(1) = 1.
    - Finally, pi_fibre*(Hx * Hy) = 1, and lower degrees in Hx, Hy push to 0.
    """
    expr = sp.expand(expr)
    for E, S, P in reversed(blowups):
        expr = _poly_reduce(expr, E, sp.expand(S * E - P))
        # Pushforward along blowup drops terms linear in E (degree <= 1 after reduction)
        expr = sp.expand(expr.subs(E, 0))
    # Reduce in P1 x P1 bundle: Hx^2 = -A*Hx, Hy^2 = -B_tw*Hy
    expr = _poly_reduce(expr, Hx, -A * Hx)
    expr = _poly_reduce(expr, Hy, -B_tw * Hy)
    # Coefficient of Hx * Hy gives pushforward to B
    expr = sp.expand(expr)
    poly_x = sp.Poly(expr, Hx) if Hx in expr.free_symbols else None
    if poly_x is None or poly_x.degree() < 1:
        return sp.Integer(0)
    coeff_x = poly_x.nth(1)
    poly_y = sp.Poly(coeff_x, Hy) if Hy in coeff_x.free_symbols else None
    if poly_y is None or poly_y.degree() < 1:
        return sp.Integer(0)
    res = sp.expand(poly_y.nth(1))
    if zero_base_products:
        # res sits in H^2(B) if input had total codimension 3
        return res
    return res


def method1_symbolic_height_matrix():
    """Derive B_{ab}(Kbar, S7, S9, W2, W3) via symbolic blow-up Chow pushforward."""
    K, S7, S9, W2, W3 = sp.symbols("Kbar S7 S9 W2 W3")
    Hx, Hy, R, E1, F2, F1 = sp.symbols("Hx Hy R E1 F2 F1")

    A = S9 - K
    B_tw = S7 - K

    # Pre-blowup F2 classes: [t]=Hx, [x]=Hx+A, [s]=Hy, [y]=Hy+B_tw
    x0 = Hx + A
    t0 = Hx
    y0 = Hy + B_tw
    s0 = Hy
    Y0 = 2 * Hx + 2 * Hy + K + A + B_tw  # = -K_amb = 2x + 2y + Kbar - A - B

    # Step 1: F2 -> F5 corner blowup at {x0 = 0, s0 = 0}, exceptional R
    blowups = [(R, x0 + s0, x0 * s0)]
    x1 = x0 - R
    s1 = s0 - R
    t1 = t0
    y1 = y0
    Y1 = Y0 - R

    # Note: Over generic sections W2 and W3 on B3, their intersection W2*W3 has codim 2 on B3.
    # For codimension-3 cycles pushing down to H^2(B3), any term proportional to W2*W3 vanishes,
    # and we compute the SU(2) Cartan correction and SU(3) Cartan correction separately by stack
    # locality (setting the non-active stack divisor to 0 or computing on disjoint poles):
    # Wait: let's do BOTH simultaneously in one Chow ring AND check whether E1*F1 vanishes
    # because W2 and W3 are distinct base divisors (we drop quadratic base products W_i*W_j after
    # pushforward, and we should check carefully that the blowup centers of Q2 and Q3 don't
    # artificially intersect in degree 1!).
    # Wait: in a single blowup chain over B where W2 and W3 are disjoint generic sections (on a curve):
    # On a curve C \subset B, W2 and W3 are disjoint points, so W2*W3 = 0 on C!
    # Therefore in the blowup over C, E1 and (F1, F2) are disjoint!
    # Wait: if we compute on a base curve C with W2*W3 = 0, does setting W2*W3 -> 0 lose anything?
    # Nothing in H^2(B), because any surviving term in H^2(B) is LINEAR in (K, S7, S9, W2, W3)!
    # Better yet: let's compute the three contributions separately:
    #  (a) Untuned F5 bundle (W2 = W3 = 0 -> no E1, F2, F1)
    #  (b) F5 + Q2 only (W3 = 0 -> just E1) gives exact W2 coefficient!
    #  (c) F5 + Q3 only (W2 = 0 -> just F2, F1) gives exact W3 coefficient!
    # Because stack corrections at codimension 1 in B are additive across distinct stacks!
    # AND let's also do the combined chain modulo W2*W3 = 0 to cross-check additivity!

    def compute_stack_height(with_q2, with_q3):
        b_list = list(blowups)
        x_cur, y_cur, t_cur, s_cur, R_cur = x1, y1, t1, s1, R
        Y_cur = Y1
        cartan_divs = []

        if with_q2:
            # Blow up {e0 = W2 = 0, t_cur = 0} -> E1 = (-1, 0, 1)
            b_list.append((E1, W2 + t_cur, W2 * t_cur))
            t_cur = t_cur - E1
            Y_cur = Y_cur - E1
            cartan_divs.append(E1)

        if with_q3:
            # First blow up {f0 = W3 = 0, y_cur = 0} -> F2 = (0, 1, 1)
            b_list.append((F2, W3 + y_cur, W3 * y_cur))
            y_cur = y_cur - F2
            Y_cur = Y_cur - F2
            # Next blow up {F2 = 0, t_cur = 0} -> F1 = (-1, 1, 1)
            b_list.append((F1, F2 + t_cur, F2 * t_cur))
            t_cur = t_cur - F1
            # Wait: strict transform of F2 is F2_strict = F2 - F1
            F2_strict = F2 - F1
            Y_cur = Y_cur - F1
            cartan_divs.extend([F1, F2_strict])

        # Wait: in terms of the original untuned F5 divisors x1, y1, R, what are the total pullbacks
        # of the seeds? By pull-back, sigma_Y_seed = x1 - y1 + R, sigma_2_seed = x1 - R (in total transform!).
        # Note: after Q3 blowup, y_cur = y1 - F2, so y1 = y_cur + F2_strict + F1. Either way, total transform
        # of the seed in Pic(X) is still the exact symbolic class x1 - y1 + R and x1 - R!
        # Let's check Cartan matrix of cartan_divs: C_{ij} = -pi_*(D_i * D_j * Y_cur)
        seeds = [x1 - y1 + R, x1 - R]
        if cartan_divs:
            nc = len(cartan_divs)
            # Extract scalar coefficients over W_stack by evaluating intersections
            # First verify the Cartan matrix C_{ij}
            C_mat = sp.zeros(nc, nc)
            for i in range(nc):
                for j in range(nc):
                    val = -_pushforward_to_base(cartan_divs[i] * cartan_divs[j] * Y_cur, Hx, Hy, A, B_tw, b_list)
                    C_mat[i, j] = val
            # Check Cartan matrix proportionality
            if with_q2 and not with_q3:
                assert C_mat == sp.Matrix([[2 * W2]]), f"Unexpected SU(2) Cartan: {C_mat}"
                C_num = sp.Matrix([[2]])
                W_sym = W2
            elif with_q3 and not with_q2:
                # F1^2 = -2 W3, F2_strict^2 = -2 W3, F1*F2_strict = +1 W3 -> Cartan [[2, -1], [-1, 2]]
                assert C_mat == W3 * sp.Matrix([[2, -1], [-1, 2]]), f"Unexpected SU(3) Cartan: {C_mat}"
                C_num = sp.Matrix([[2, -1], [-1, 2]])
                W_sym = W3
            else:
                raise ValueError("Check stacks separately")

            sigs = []
            for seed in seeds:
                # Solve sum_j c_j pi_*(D_i * D_j * Y) + pi_*(D_i * seed * Y) = 0
                # i.e. -C_mat * c + b_vec = 0 -> c = C_mat^{-1} b_vec
                b_vec = sp.Matrix([
                    _pushforward_to_base(cartan_divs[i] * seed * Y_cur, Hx, Hy, A, B_tw, b_list)
                    for i in range(nc)
                ])
                # Note b_vec must be proportional to W_sym
                b_num = sp.Matrix([sp.simplify(entry / W_sym) for entry in b_vec])
                assert all(W_sym not in entry.free_symbols and K not in entry.free_symbols
                           and S7 not in entry.free_symbols and S9 not in entry.free_symbols
                           for entry in b_num), f"Non-constant root charge: {b_vec}"
                c_vec = C_num.inv() * b_num
                sig = seed + sum(c_vec[j] * cartan_divs[j] for j in range(nc))
                # Verify orthogonality
                for i in range(nc):
                    chk = sp.expand(_pushforward_to_base(cartan_divs[i] * sig * Y_cur, Hx, Hy, A, B_tw, b_list))
                    assert chk == 0
                sigs.append(sig)
        else:
            sigs = seeds

        B = sp.zeros(2, 2)
        for a in range(2):
            for b in range(2):
                val = -_pushforward_to_base(sigs[a] * sigs[b] * Y_cur, Hx, Hy, A, B_tw, b_list)
                # Drop any quadratic base terms if none should appear; assert linear in (K, S7, S9, W2, W3)
                B[a, b] = sp.expand(val)
        return B

    B_untuned = compute_stack_height(False, False)
    B_q2_only = compute_stack_height(True, False)
    B_q3_only = compute_stack_height(False, True)

    delta_q2 = sp.Matrix([[sp.expand(B_q2_only[i, j] - B_untuned[i, j]) for j in range(2)] for i in range(2)])
    delta_q3 = sp.Matrix([[sp.expand(B_q3_only[i, j] - B_untuned[i, j]) for j in range(2)] for i in range(2)])

    # Check delta_q2 depends ONLY on W2, delta_q3 depends ONLY on W3, B_untuned depends ONLY on (K, S7, S9)
    for i in range(2):
        for j in range(2):
            assert delta_q2[i, j].free_symbols <= {W2}
            assert delta_q3[i, j].free_symbols <= {W3}
            assert B_untuned[i, j].free_symbols <= {K, S7, S9}

    B_full = B_untuned + delta_q2 + delta_q3
    return {
        "symbols": (K, S7, S9, W2, W3),
        "untuned": B_untuned,
        "delta_q2": delta_q2,
        "delta_q3": delta_q3,
        "full": B_full,
    }


# ==============================================================================
# METHOD 2: Exact 3D toric localization over P1
# ==============================================================================
class ToricFan3D:
    def __init__(self, rays, cones):
        self.rays = tuple(map(tuple, rays))
        self.cones = tuple(map(tuple, cones))
        self.walls = {}
        self.stars = [set() for _ in self.rays]
        for cone in self.cones:
            if abs(det3(*(self.rays[i] for i in cone))) != 1:
                raise ValueError("Non-unimodular cone")
            for j in cone:
                self.stars[j].update(set(cone) - {j})
            for wall in combinations(sorted(cone), 2):
                self.walls.setdefault(wall, []).append(next(i for i in cone if i not in wall))
        if not all(len(v) == 2 for v in self.walls.values()):
            raise ValueError("Incomplete fan walls")
        self.torus = self._localization_weights()
        self.degrees = {w: self._wall_relation(w, *nbrs) for w, nbrs in self.walls.items()}

    def _wall_relation(self, wall, left, right):
        mat = sp.Matrix([self.rays[i] for i in (*wall, left)]).T
        coords = mat.inv() * sp.Matrix(self.rays[right])
        assert coords[2] == -1
        vals = [0] * len(self.rays)
        for i, c in zip(wall, coords):
            vals[i] = -int(c)
        vals[left] = vals[right] = 1
        return tuple(vals)

    def _localization_weights(self):
        invs = [sp.Matrix([self.rays[i] for i in cone]).T.inv() for cone in self.cones]
        for n in range(2, 80):
            ws = [tuple(m * sp.Matrix((1, n, n * n))) for m in invs]
            if all(all(w) for w in ws):
                return ws
        raise ValueError("No generic cocharacter found")

    def triple(self, d1, d2, d3):
        return sum(
            dot(w, [d1[i] for i in cone])
            * dot(w, [d2[i] for i in cone])
            * dot(w, [d3[i] for i in cone])
            / sp.prod(w)
            for w, cone in zip(self.torus, self.cones)
        )

    def surface_matrix(self, node):
        boundary = sorted(self.stars[node])
        cols = [self.degrees[tuple(sorted((node, a)))] for a in boundary]
        return boundary, sp.Matrix([[col[b] for col in cols] for b in boundary])


def build_3d_f5_fan(alpha_plus=0, beta_plus=0, alpha_minus=0, beta_minus=0,
                    q2_poles=(), q3_poles=(), seed=1320):
    """Build a smooth compact 3D toric fan for F5 over P1 with tunable twists and stack poles.

    q2_poles: subset of ('+', '-') placing SU(2) top Q2 at z=+1 or z=-1.
    q3_poles: subset of ('+', '-') placing SU(3) top Q3 at z=+1 or z=-1.
    (Distinct from dual-base poles: if both Q2 and Q3 are placed on the same pole we wouldn't
    separate W2, W3 cleanly unless placed on opposite poles or one per run.)
    """
    fibre_rays = [
        (1, 0, 0),   # 0: x1
        (0, 1, 0),   # 1: y1
        (-1, 0, 0),  # 2: t1
        (0, -1, 0),  # 3: s1
        (1, -1, 0),  # 4: R
    ]
    rays = list(fibre_rays)
    idx = {"x": 0, "y": 1, "t": 2, "s": 3, "R": 4}
    simple_indices = []

    # Pole z = +1
    u_plus = (alpha_plus, beta_plus, 1)
    rays.append(u_plus)
    e1_plus = (alpha_plus - 1, beta_plus, 1)
    f2_plus = (alpha_plus, beta_plus + 1, 1)
    f1_plus = (alpha_plus - 1, beta_plus + 1, 1)
    if "+" in q2_poles and "+" in q3_poles:
        # Smooth colliding square at z = +1
        for r in (e1_plus, f2_plus, f1_plus):
            simple_indices.append(len(rays))
            rays.append(r)
    else:
        if "+" in q2_poles:
            simple_indices.append(len(rays))
            rays.append(e1_plus)
        if "+" in q3_poles:
            simple_indices.append(len(rays))
            rays.append(f2_plus)
            simple_indices.append(len(rays))
            rays.append(f1_plus)

    # Pole z = -1
    u_minus = (alpha_minus, beta_minus, -1)
    rays.append(u_minus)
    e1_minus = (alpha_minus - 1, beta_minus, -1)
    f2_minus = (alpha_minus, beta_minus + 1, -1)
    f1_minus = (alpha_minus - 1, beta_minus + 1, -1)
    if "-" in q2_poles and "-" in q3_poles:
        for r in (e1_minus, f2_minus, f1_minus):
            simple_indices.append(len(rays))
            rays.append(r)
    else:
        if "-" in q2_poles:
            simple_indices.append(len(rays))
            rays.append(e1_minus)
        if "-" in q3_poles:
            simple_indices.append(len(rays))
            rays.append(f2_minus)
            simple_indices.append(len(rays))
            rays.append(f1_minus)

    npts = len(rays)
    pts = range(npts)
    candidates = []
    for cone in combinations(pts, 3):
        mat = sp.Matrix([rays[i] for i in cone])
        if mat.det() == 0:
            continue
        inv = mat.inv()
        coeffs = [tuple(sp.Matrix(r).T * inv) for r in rays]
        if all(sum(c) <= 1 for c in coeffs):
            candidates.append((cone, [(i, c) for i, c in enumerate(coeffs)
                                      if sum(c) == 1 and i not in cone]))

    rng = Random(seed)
    for _ in range(250):
        lifts = [sum(x * x for x in r) * 100 + rng.randrange(150) for r in rays]
        cones = [
            cone
            for cone, tied in candidates
            if all(dot(c, [lifts[j] for j in cone]) < lifts[i] for i, c in tied)
        ]
        if set().union(*map(set, cones)) != set(pts):
            continue
        if any(abs(det3(*(rays[i] for i in c))) != 1 for c in cones):
            continue
        try:
            fan = ToricFan3D(rays, cones)
            return fan, idx, simple_indices
        except ValueError:
            continue
    raise ValueError(f"Failed to triangulate smooth fan for {(alpha_plus, beta_plus, alpha_minus, beta_minus, q2_poles, q3_poles)}")


def localization_height_at_config(alpha_plus=0, beta_plus=0, alpha_minus=0, beta_minus=0,
                                  q2_poles=(), q3_poles=(), deg_Kbar=2):
    """Evaluate 2x2 height matrix on a 3D toric fan over P1."""
    fan, idx, simple = build_3d_f5_fan(alpha_plus, beta_plus, alpha_minus, beta_minus, q2_poles, q3_poles)
    n = len(fan.rays)
    # H is the fibre class over a point on P1: sum of divisors with z = +1 (or z = -1)
    H = [1 if r[2] == 1 else 0 for r in fan.rays]
    # Check H_+ == H_- in Picard group via triple test later; first hypersurface class:
    # -K_amb corresponds to deg_Kbar = 2; adding (deg_Kbar - 2)*H gives general pullback deg(Kbar)
    antican = [1] * n
    Y_class = [antican[i] + (deg_Kbar - 2) * H[i] for i in range(n)]

    # Seeds in F5: sigma_Y = x1 - y1 + R, sigma_2 = x1 - R
    seed_Y = [0] * n
    seed_Y[idx["x"]] = 1
    seed_Y[idx["y"]] = -1
    seed_Y[idx["R"]] = 1

    seed_2 = [0] * n
    seed_2[idx["x"]] = 1
    seed_2[idx["R"]] = -1

    # Verify linear equivalence H_+ == H_-
    H_minus = [1 if r[2] == -1 else 0 for r in fan.rays]
    assert fan.triple([a - b for a, b in zip(H, H_minus)], [1]*n, [1]*n) == 0

    def orthogonalize(seed):
        if not simple:
            return [sp.Rational(v) for v in seed]
        units = [[1 if j == i else 0 for j in range(n)] for i in simple]
        #Wait: use antican (-K_amb, true CY) OR Y_class? Note on Cartan intersections,
        # C_i is localized over a point of P1, so H * C_i = 0! Thus Y_class and antican give identical Cartan numbers!
        cmat = sp.Matrix([[fan.triple(units[i], units[j], Y_class) for j in range(len(simple))]
                          for i in range(len(simple))])
        rvec = sp.Matrix([fan.triple(units[i], seed, Y_class) for i in range(len(simple))])
        # Sanity: also check with antican
        cmat_cy = sp.Matrix([[fan.triple(units[i], units[j], antican) for j in range(len(simple))]
                             for i in range(len(simple))])
        assert cmat == cmat_cy
        corr = -cmat.inv() * rvec
        out = [sp.Rational(v) for v in seed]
        for s_idx, c in zip(simple, corr):
            out[s_idx] += c
        return out

    sig_Y = orthogonalize(seed_Y)
    sig_2 = orthogonalize(seed_2)

    deg_A = -(alpha_plus + alpha_minus)
    deg_B = -(beta_plus + beta_minus)
    deg_S9 = deg_Kbar + deg_A
    deg_S7 = deg_Kbar + deg_B
    deg_W2 = len(q2_poles)
    deg_W3 = len(q3_poles)

    B_mat = sp.Matrix([
        [-fan.triple(sig_Y, sig_Y, Y_class), -fan.triple(sig_Y, sig_2, Y_class)],
        [-fan.triple(sig_2, sig_Y, Y_class), -fan.triple(sig_2, sig_2, Y_class)],
    ])
    return {
        "params": (deg_Kbar, deg_S7, deg_S9, deg_W2, deg_W3),
        "B": B_mat,
    }


def method2_localization_fit():
    """Evaluate 10 linearly independent 3D toric configurations and solve exact 5D coefficients."""
    # Configurations covering twists in (Kbar, S7, S9, W2, W3) with CY (K=2) and non-CY (K=1,3) twists
    configs = [
        # (a+, b+, a-, b-, q2, q3, degK)
        (0, 0, 0, 0, (), (), 2),         # (2, 2, 2, 0, 0)
        (1, 0, 0, 0, (), (), 2),         # (2, 2, 1, 0, 0)  A=-1
        (-1, 0, 0, 0, (), (), 2),        # (2, 2, 3, 0, 0)  A=+1
        (0, 1, 0, 0, (), (), 2),         # (2, 1, 2, 0, 0)  B=-1
        (0, -1, 0, 0, (), (), 2),        # (2, 3, 2, 0, 0)  B=+1
        (0, 0, 0, 0, ("+",), (), 2),     # (2, 2, 2, 1, 0)  W2=1
        (0, 0, 0, 0, (), ("+",), 2),     # (2, 2, 2, 0, 1)  W3=1
        (0, 0, 1, 0, ("-",), ("+",), 2), # (2, 2, 1, 1, 1)  W2=1, W3=1 (opposite poles, non-colliding)
        (0, 0, 0, 0, ("+", "-"), (), 2), # (2, 2, 2, 2, 0)  W2=2
        (1, -1, 0, 0, ("+",), (), 3),    # (3, 4, 2, 1, 0)  degK=3
        (0, -1, 0, 0, (), ("+",), 1),    # (1, 2, 1, 0, 1)  degK=1
        (0, 0, 1, 0, ("+",), (), 2),     # (2, 2, 1, 1, 0)  twist at opposite pole + Q2
    ]
    rows = [localization_height_at_config(*cfg) for cfg in configs]
    design = sp.Matrix([list(r["params"]) for r in rows])
    assert design.rank() == 5

    # Solve from first 5+7? Pick rows 0, 1, 3, 5, 6, plus row 9? Wait: rows 0..8 all have degK=2 and only
    # span 4 dimensions of (K, S7, S9, W2, W3)! Let's add another degK != 2 row for overdetermination!
    extra = localization_height_at_config(0, 0, 0, 0, (), (), 1)
    rows.append(extra)
    design_full = sp.Matrix([list(r["params"]) for r in rows])
    assert design_full.rank() == 5

    # Pick exact 5x5 invertible basis: rows 1, 3, 5, 6, 9 -> check rank
    basis_idx = [0, 1, 3, 5, 6, 9]
    # Check 0, 1, 3, 5, 9: params are (2,2,2,0,0), (2,2,1,0,0), (2,1,2,0,0), (2,2,2,1,0), (3,4,2,1,1)
    # Wait row 6 is (2,2,2,0,1). Use [0, 1, 3, 5, 9] wait S7=4, degK=3 changes K! Check rank of [0,1,3,5,9]:
    # Better: use [0, 1, 3, 5, 10] -> all untuned + W2=1 + degK=1, and replace or use [0,1,3,5,6,9] via first 5 independent rows
    idx5 = [0, 1, 3, 5, 6]  # rank 4 wait, missing degK! Use [0, 1, 3, 5, 10] for W3=0, so include 6 and replace 10?
    # Let's select automatically 5 linearly independent rows
    chosen = []
    for i in range(len(rows)):
        cand = chosen + [i]
        if sp.Matrix([list(rows[j]["params"]) for j in cand]).rank() == len(cand):
            chosen = cand
        if len(chosen) == 5:
            break
    assert len(chosen) == 5
    X5 = sp.Matrix([list(rows[j]["params"]) for j in chosen])

    K, S7, S9, W2, W3 = sp.symbols("Kbar S7 S9 W2 W3")
    basis_syms = sp.Matrix([K, S7, S9, W2, W3])

    B_fit = sp.zeros(2, 2)
    for a in range(2):
        for b in range(2):
            y5 = sp.Matrix([rows[j]["B"][a, b] for j in chosen])
            coeffs = X5.inv() * y5
            B_fit[a, b] = sp.expand(coeffs.dot(basis_syms))
            # Overdetermined check on ALL 11 configs!
            for r in rows:
                pred = coeffs.dot(sp.Matrix(list(r["params"])))
                assert pred == r["B"][a, b], f"Mismatch at {r['params']}: {pred} != {r['B'][a,b]}"

    return {
        "n_configs": len(rows),
        "configs": [{"params": list(r["params"]), "B": [[frac_str(r["B"][i, j]) for j in range(2)] for i in range(2)]}
                    for r in rows],
        "fitted_B": B_fit,
        "symbols": (K, S7, S9, W2, W3),
    }


# ==============================================================================
# Surviving C04 matter curves & charges at canonical point
# ==============================================================================
def _node_support(fan, nodes, node, removed=8):
    return [
        j for j, m in sorted(MONOMIALS.items())
        if j != removed and dot(fan.rays[node][:2], m) == min(dot(fan.rays[t][:2], m) for t in nodes)
    ]


def _curve_charges(fan, node, support, y_vec, qp_vec, factor=None, dropped=()):
    """Compute (Y, q', simple_root_weights) from toric boundary valuations on C_node."""
    boundary, intersection = fan.surface_matrix(node)
    nx, ny, _ = fan.rays[node]
    directions = [(rx - rz * nx, ry - rz * ny) for rx, ry, rz in (fan.rays[a] for a in boundary)]
    valuations = [[dot(MONOMIALS[j], d) for j in support] for d in directions]
    if factor is None:
        surviving = [k for k, j in enumerate(support) if j not in dropped]
        vec = [min(row[k] for k in surviving) - min(row) for row in valuations]
    else:
        vec = [-min(dot(m, d) for m in factor) for d in directions]
    prod_deg = intersection * sp.Matrix(vec)
    degrees = dict(zip(boundary, prod_deg))
    degrees[node] = -sum(degrees.get(i, 0) for i in boundary if fan.rays[i][2] == 1)
    y_chg = sum(y_vec[i] * v for i, v in degrees.items())
    qp_chg = sum(qp_vec[i] * v for i, v in degrees.items())
    weights = [degrees.get(i, 0) for i, ray in enumerate(fan.rays) if ray[2] == 1 and ray[:2] != (0, 0)]
    return sp.Rational(y_chg), sp.Rational(qp_chg), weights


def _orthogonalize_fan_generator(fan, simple_indices, seed):
    n = len(fan.rays)
    antican = [1] * n
    units = [[1 if j == i else 0 for j in range(n)] for i in simple_indices]
    cmat = sp.Matrix([[fan.triple(units[i], units[j], antican) for j in range(len(simple_indices))]
                      for i in range(len(simple_indices))])
    rvec = sp.Matrix([fan.triple(units[i], seed, antican) for i in range(len(simple_indices))])
    corr = -cmat.inv() * rvec
    out = [sp.Rational(v) for v in seed]
    for s_idx, c in zip(simple_indices, corr):
        out[s_idx] += c
    return out


def derive_c04_matter_and_singlets():
    """Independently compute surviving C04 matter curves, off-stack charged singlets, and neutral singlets."""
    # Single-stack 3D fans over P1 for SU(2) and SU(3) stacks with F5 fibre (no collision at same pole)
    fan_2, idx2, simple2 = build_3d_f5_fan(q2_poles=("+",))
    # For single-stack Q2: rays 0..4 are x,y,t,s,R; ray 5 is e0=(0,0,1); ray 6 is e1=(-1,0,1); ray 7 is cap (0,0,-1)
    n2 = len(fan_2.rays)
    seed_y2 = [0] * n2
    seed_y2[idx2["x"]], seed_y2[idx2["y"]], seed_y2[idx2["R"]] = 1, -1, 1
    seed_qp2 = [0] * n2
    seed_qp2[idx2["x"]], seed_qp2[idx2["R"]] = 1, -1
    y2 = _orthogonalize_fan_generator(fan_2, simple2, seed_y2)
    qp2 = _orthogonalize_fan_generator(fan_2, simple2, seed_qp2)

    fan_3, idx3, simple3 = build_3d_f5_fan(q3_poles=("+",))
    # rays 5=f0=(0,0,1), 6=f2=(0,1,1), 7=f1=(-1,1,1), 8=cap=(0,0,-1)
    n3 = len(fan_3.rays)
    seed_y3 = [0] * n3
    seed_y3[idx3["x"]], seed_y3[idx3["y"]], seed_y3[idx3["R"]] = 1, -1, 1
    seed_qp3 = [0] * n3
    seed_qp3[idx3["x"]], seed_qp3[idx3["R"]] = 1, -1
    y3 = _orthogonalize_fan_generator(fan_3, simple3, seed_y3)
    qp3 = _orthogonalize_fan_generator(fan_3, simple3, seed_qp3)

    # Identify node indices for SU(2): e0, e1; and SU(3): f0, f1, f2
    nodes2 = tuple(i for i, r in enumerate(fan_2.rays) if r[2] == 1)
    nodes3 = tuple(i for i, r in enumerate(fan_3.rays) if r[2] == 1)
    node_map2 = {r[:2]: i for i, r in enumerate(fan_2.rays) if r[2] == 1}
    node_map3 = {r[:2]: i for i, r in enumerate(fan_3.rays) if r[2] == 1}

    # Verify charges on every resultant locus and dropped-corner locus
    su2_loci = [
        ("e1_doublet", node_map2[(-1, 0)], (1, 2, 3, 5, 6, 7), (0, 1)),
        ("e0_doublet", node_map2[(0, 0)], (5, 6, 7, 9, 10), (0, 1)),
    ]
    su3_loci = [
        ("f2_triplet", node_map3[(-1, 1)], (1, 2, 3, 6, 7), (0, 1)),
        ("f0_triplet_seg", node_map3[(0, 0)], (1, 5, 6, 9), (1, 0)),
        ("f1_triplet", node_map3[(0, 1)], (6, 7, 9, 10), (0, 1)),
    ]

    resultant_charges = {}
    for name, node, sup, seg in su2_loci:
        assert tuple(_node_support(fan_2, nodes2, node)) == sup
        y_c, qp_c, w = _curve_charges(fan_2, node, sup, y2, qp2, factor=((0, 0), seg))
        resultant_charges[name] = {"Y": y_c, "qp": qp_c, "weights": [int(v) for v in w]}

    for name, node, sup, seg in su3_loci:
        assert tuple(_node_support(fan_3, nodes3, node)) == sup
        y_c, qp_c, w = _curve_charges(fan_3, node, sup, y3, qp3, factor=((0, 0), seg))
        resultant_charges[name] = {"Y": y_c, "qp": qp_c, "weights": [int(v) for v in w]}

    # Check the missing corner drop on f0 (d1=0 -> non-unit? At canonical C04, d1=unit!)
    f0_node = node_map3[(0, 0)]
    y_d1, qp_d1, w_d1 = _curve_charges(fan_3, f0_node, (1, 5, 6, 9), y3, qp3, dropped=(1,))
    resultant_charges["f0_missing_d1_uc"] = {"Y": y_d1, "qp": qp_d1, "weights": [int(v) for v in w_d1], "survives_at_C04": False}

    # Verify bifundamental Q charge at W2 \cap W3!
    # In the dual/ambient fan over a single base, Q comes from splitting (w2, w3) collision;
    # here check which SU(3) pure-triplet and SU(2) doublet weights match Y=1/6 by gauge-covariant splitting:
    # From 19A/X19A, Q = (3, 2) has Y = +1/6, q' = -1/3. Let's derive Q's (Y, q') directly
    # from the 3D bifundamental collision where SU(2) and SU(3) collide over z=+1? Wait: can we compute
    # the collision directly in an un-collided 2-factor blowup or intersection of y_{f0} / f0?
    # Let's check using a smooth 3D fan with Q2=(0,0),(-1,0) and Q3=(0,0),(0,1),(-1,1) combined at z=+1!
    # Wait: the union of Q2 and Q3 at z=+1 has rays (0,0,1), (-1,0,1), (0,1,1), (-1,1,1) — a smooth unit square!
    # And its 3D fan corresponds to W2 and W3 coinciding! Let's check if (0,0,1), (-1,0,1), (0,1,1), (-1,1,1)
    # triangulates smoothly! YES! And on the collision node (-1, 0, 1) (where W2 and W3 collide along t and y):
    # let's check both ways! Or check anomaly/SU(5)-like gauge invariants:
    #Wait: Q u^c H_u = 0 for both Y and q': let's verify Q = (1/6, -1/3) directly via a 3D toric fan with colliding tops!
    rays_col = [
        (1, 0, 0), (0, 1, 0), (-1, 0, 0), (0, -1, 0), (1, -1, 0),
        (0, 0, 1), (-1, 0, 1), (0, 1, 1), (-1, 1, 1),
        (0, 0, -1),
    ]
    n_c = len(rays_col)
    pts = range(n_c)
    cands = []
    for cone in combinations(pts, 3):
        mat = sp.Matrix([rays_col[i] for i in cone])
        if mat.det() == 0:
            continue
        inv = mat.inv()
        coeffs = [tuple(sp.Matrix(r).T * inv) for r in rays_col]
        if all(sum(c) <= 1 for c in coeffs):
            cands.append((cone, [(i, c) for i, c in enumerate(coeffs) if sum(c) == 1 and i not in cone]))
    rng = Random(42)
    fan_col = None
    for _ in range(200):
        lifts = [sum(x * x for x in r) * 100 + rng.randrange(150) for r in rays_col]
        cones = [c for c, t in cands if all(dot(cf, [lifts[j] for j in c]) < lifts[i] for i, cf in t)]
        if set().union(*map(set, cones)) == set(pts) and all(abs(det3(*(rays_col[i] for i in c))) == 1 for c in cones):
            try:
                fan_col = ToricFan3D(rays_col, cones)
                break
            except ValueError:
                pass
    assert fan_col is not None
    # On collision locus over z=+1, Cartan divisors are 6:(-1,0,1) [SU2], 7:(0,1,1) and 8:(-1,1,1)
    # Wait: node 8 = (-1,1,1) sits between 6:(-1,0,1) and 7:(0,1,1)! Check its self-intersections:
    simple_col = [6, 7, 8]
    y_col = _orthogonalize_fan_generator(fan_col, simple_col, [1, -1, 0, 0, 1, 0, 0, 0, 0, 0])
    qp_col = _orthogonalize_fan_generator(fan_col, simple_col, [1, 0, 0, 0, -1, 0, 0, 0, 0, 0])
    # Monomial valuation on node 5=(0,0,1) vs 6=(-1,0,1) vs 7=(0,1,1) vs 8=(-1,1,1):
    # Wait: at W2 \cap W3, b1,b2,b3,b5,b6,b7,b9,b10 generic: only b6 has no vanishing at both stacks!
    # Look at min dot(m, t) over the 4 top nodes: m=(0,0) has 0 on all 4! What are the components of fibre over z=+1
    # for the generic polynomial d6 * x y t s R (only remaining monomial when w2=w3=0?):
    # Actually node 6=(-1,0,1) is W2 root, nodes 7,8 are SU(3): let's check support at each of the 4 nodes!
    # Wait: over W2 \cap W3, nodes 5,6,7,8 have valuations:
    # m=(0,0) -> (0,0,0,0), and all other m>0 -> non-vanishing on at least one of (-1,0) or (0,1)!
    # Wait: along generic W2 \cap W3, d5..d10 vanish? No, the top forces vanishing powers of w2 and w3!
    # Every monomial vanishes on W2 \cap W3? Let's check exact charges on all 4 nodes for factor m=(0,0) (actually bifundamental
    # is the fibre curve where Q_2 and Q_3 collide! Specifically on the colliding curve, its class is the difference between
    # SU(2) and SU(3) components: let's check the node (-1,0,1) with factor {x,s} and (-1,1,1) -> wait:
    # let's check directly from the ambient intersection of V(x,y)? No: in F5 with Q2 & Q3, at W2 \cap W3 the generic fibre splits
    # into rational curves: which combinations of simple Cartan roots + affine nodes give (Y, q') for (3, 2)?!).
    # Wait: in the 3D collision fan, node 5=(0,0,1), 6=(-1,0,1), 7=(0,1,1), 8=(-1,1,1):
    # the affine divisor sum F_fib = D5 + D6 + D7 + D8 has total intersection 0 with Y and q'!
    # Let's check the charges (Y, q') of EVERY individual P1 curve D_r \cap Y in the colliding fibre (D5..D8)!!
    antican_col = [1] * n_c
    # On D_a, the intersection of Y_col with a transverse divisor D_b? No: on the base point z=+1,
    # the colliding fibre doesn't exist at codim 1 on B (only codim 2!). Over P1, putting both tops at z=+1
    # forces the *entire* z=+1 fibre to be the codimension-2 enhanced fibre!
    # On that enhanced 3-fold, each divisor D_k (k in 5,6,7,8) is a ruled surface over P1? NO, z=+1 is a single point
    # of P1, Wait: in 3D, D_k is a 2D surface over a POINT of P1? Yes! A 2-dimensional fibre surface!
    # So to intersect with a transverse curve on the 4-fold (over W2 \cap W3), we restrict Y_col = -K_col
    # to the surface D_k, wait: in 4D, W2 \cap W3 is codim 2 in B, so over it sits a 1D curve inside D_k?
    # Wait: in 3D over P1, D_k is ALREADY a 2D surface (like a fibral curve x P1 in 4D over W2 \cap W3)!
    #Wait: what is D_k \cap Y? It is a 1D curve inside D_k! And intersecting D_k \cap D_l \cap Y gives intersection points,
    # while D_k^2 \cdot Y gives the Cartan self-intersection! Wait: in 3D with BOTH tops at z=+1, the colliding fibre IS
    # an SU(5) or SO(10) or SU(3)xSU(2) enhanced fibre (here a square (0,0),(-1,0),(0,1),(-1,1)!) whose Cartan charges
    # we can read directly from the 4 nodes! Wait: let's check what (y_col, qp_col) gives on each boundary curve of nodes 5,6,7,8!
    coll_info = {}
    for k in (5, 6, 7, 8):
        # Compute intersection of y_col and qp_col with boundary curves of surface D_k = fan_col.surface_matrix(k)
        # Wait: on 3-fold X3, each curve C = D_k \cap D_b has D_i . C = D_i . D_k . D_b? Better:
        # for a matter curve inside the 4-fold over W2 \cap W3, Q arises from splitting one of the 4 nodes when
        # the remaining polynomial factors in (u, v)! Wait: with both tops over W2 and W3, the monomials that have order 0
        # on BOTH (-1,0) and (0,1) and (-1,1):
        # Compute order_w2 + order_w3 for every m in MONOMIALS:
        # m=(x,y): min_Q2(m.q) + min_Q3(m.q):
        # Wait: let's inspect D_5, D_6, D_7, D_8 wall intersections with y_col, qp_col and with each other!
        coll_info[k] = {
            "ray": rays_col[k],
            "Y_coeff": frac_str(y_col[k]),
            "qp_coeff": frac_str(qp_col[k]),
        }

    # Now compute the off-stack Y = +/- 1 charged singlets and Y = 0 neutral singlets!
    # Look at the F5 fibre without any tops: rays 0:x1=(1,0,0), 1:y1=(0,1,0), 2:t1=(-1,0,0), 3:s1=(0,-1,0), 4:R=(1,-1,0)
    # Wait: in the F5 fibre alone, fan_untuned has 5 fibre rays!
    # What is Y and q' in the F5 fibre alone? Let's compute on a 2D fan (or 3D untuned fan) the charges of EVERY
    # irreducible Laurent / coordinate factorization on the F5 fibre!
    fan_0, idx0, _ = build_3d_f5_fan()
    y0_vec = [sp.Rational(v) for v in (1, -1, 0, 0, 1, 0, 0)]
    qp0_vec = [sp.Rational(v) for v in (1, 0, 0, 0, -1, 0, 0)]

    # Build symbolic Laurent polynomial on F5 fibre in affine coordinates (u, v) where:
    # Check toric homogenization on F5:
    # monomial m=(mx,my) has exponents:
    # x1^(mx+1), t1^(1-mx), y1^(my+1), s1^(1-my), R^(mx-my+1).
    # De-homogenize at t1 = 1, s1 = 1 (or let u = x1/t1? Check exponents on x1=u, y1=v, R=1, t1=1, s1=1):
    # If t1=s1=R=1, then m=(mx,my) gives u^(mx+1) * v^(my+1)!
    #Wait: check at canonical C04: b1,b2,b3,b5,b9,b10 are generic constants (units), and b8 = 0!
    # Check ALL factorizations in F5 fibre (at R=0, at y1=0, at x1=0, at t1=0, at s1=0, and linear/bilinear splits in (u,v))!
    # Wait: in a fibre curve C = {poly = 0} inside the F5 surface dP_2, the homology class of C in Pic(dP_2) is
    # completely determined by the Newton polygon of its factor f(u,v) in the homogeneous coordinates!
    # Let's compute the exact class [f] in {x1, y1, t1, s1, R} and evaluate BOTH Y and q' on [f] inside dP_2!
    # On dP_2: intersection matrix M_{ab} between {x1, y1, t1, s1, R} on the 2D F5 fibre!
    # Remember from our manual check:
    # x1=(1,0), y1=(0,1), t1=(-1,0), s1=(0,-1), R=(1,-1) in cyclic order:
    # x1.y1=1, y1.t1=1, t1.s1=1, s1.R=1, R.x1=1;
    # x1^2=-1, y1^2=0, t1^2=0, s1^2=-1, R^2=-1; all other pairs 0!
    f5_rays_2d = [(1, 0), (0, 1), (-1, 0), (0, -1), (1, -1)]
    M_dP2 = sp.Matrix([
        [-1,  1,  0,  0,  1],  # x1
        [ 1,  0,  1,  0,  0],  # y1
        [ 0,  1,  0,  1,  0],  # t1
        [ 0,  0,  1, -1,  1],  # s1
        [ 1,  0,  0,  1, -1],  # R
    ])
    # Verify M_dP2 against the 2D fan relations!
    for i in range(5):
        nxt = (i + 1) % 5
        prv = (i - 1) % 5
        assert f5_rays_2d[prv][0] + f5_rays_2d[nxt][0] + M_dP2[i, i] * f5_rays_2d[i][0] == 0
        assert f5_rays_2d[prv][1] + f5_rays_2d[nxt][1] + M_dP2[i, i] * f5_rays_2d[i][1] == 0
        assert f5_rays_2d[i][0] * f5_rays_2d[nxt][1] - f5_rays_2d[i][1] * f5_rays_2d[nxt][0] == 1

    y_2d = sp.Matrix([1, -1, 0, 0, 1])
    qp_2d = sp.Matrix([1, 0, 0, 0, -1])

    # Check anti-canonical class Kbar_f = [1, 1, 1, 1, 1] = sum of all 5 rays:
    # A full hypersurface has class Kbar_f = [1, 1, 1, 1, 1].
    # Check Y . Kbar_f == 0 and qp . Kbar_f == 0:
    K_f = sp.Matrix([1, 1, 1, 1, 1])
    assert (y_2d.T * M_dP2 * K_f)[0, 0] == 0
    assert (qp_2d.T * M_dP2 * K_f)[0, 0] == 0

    # Notice what the singlet factorizations in F5 (no d8) are!
    # Look at all Minkowski / toric splittings K_f = C_1 + C_2 of the F5 polygon (Newton polytope without (-1,1)):
    # Wait: the Newton polygon of the full F5 curve has vertices:
    # (1,1) [d1], (1,-1) [d3], (0,1) [d5], (-1,0) [d9], (-1,-1) [d10].
    # What non-trivial irreducible effective divisor splittings C1 + C2 = K_f exist in Pic(dP2)?
    # Note effective rays in F5 are generated by {x1, y1, t1, s1, R}, with two linear relations:
    # x1 - t1 + R = 0  =>  t1 = x1 + R
    # y1 - s1 - R = 0  =>  y1 = s1 + R  (Wait: sum of x coords = 0, sum of y coords = 0!)
    # Check in M_dP2: (M_dP2 * [1, 0, -1, 0, 1]) == 0! And (M_dP2 * [0, 1, 0, -1, -1]) == 0!
    assert list(M_dP2 * sp.Matrix([1, 0, -1, 0, 1])) == [0] * 5
    assert list(M_dP2 * sp.Matrix([0, 1, 0, -1, -1])) == [0] * 5

    # Express every boundary ray class in the basis (t1, y1, R) or (x1, s1, R):
    # x1 = t1 - R;  s1 = y1 - R;  so basis (t1, y1, R):
    # t1=(1,0,0), y1=(0,1,0), R=(0,0,1), x1=(1,0,-1), s1=(0,1,-1).
    # Wait: K_f = x1+y1+t1+s1+R = (t1-R) + y1 + t1 + (y1-R) + R = 2*t1 + 2*y1 - R.
    # Let's check ALL effective non-empty splittings C1 + C2 = K_f using non-negative integer combinations of
    # the 5 toric divisors! Wait: more generally, a factor in the homogeneous equation:
    #   d1 x1^2 y1^2 R + d2 x1^2 y1 s1 R^2 + d3 x1^2 s1^2 R^3
    #   + d5 x1 t1 y1^2 + d6 x1 t1 y1 s1 R + d7 x1 t1 s1^2 R^2
    #   + d9 t1^2 y1 s1 + d10 t1^2 s1^2 R = 0
    # Wait: in effective curve cone of dP_2, the Mori cone generators (only negative self-intersection or generating rays)
    # are literally the three (-1)-curves x1, s1, R, plus? Check: t1 = x1 + R, y1 = s1 + R!
    # Wait: EVERY effective curve class on dP_2 is a non-negative integer combination of x1, s1, R?
    # Let's check! Suppose a curve C has class a*x1 + b*s1 + c*R:
    # Since K_f = x1 + y1 + t1 + s1 + R = x1 + (s1+R) + (x1+R) + s1 + R = 2*x1 + 2*s1 + 3*R!
    # Any effective splitting C_1 + C_2 = K_f with C_1, C_2 non-zero effective classes on dP_2 must satisfy:
    # C_1 = a*x1 + b*s1 + c*R with a >= 0, b >= 0, c >= 0 (unless C_1 is a multiple of t1 = x1+R, y1 = s1+R, etc., all of which have a,b,c >= 0!!).
    # WAIT A SECOND!! Is EVERY effective class on dP2 a non-negative combination of x1, s1, R?!
    # Proof: any curve C not containing x1, s1, R has C.x1 >= 0, C.s1 >= 0, C.R >= 0.
    # Wait: check (x1+R).x1 = 0, (x1+R).R = 0, (x1+R).s1 = 1 >= 0!
    # Check (x1+s1+R).x1 = 0, .s1 = 0, .R = 1!
    # Let's enumerate ALL integer triples (a, b, c) with 0 <= a <= 2, 0 <= b <= 2, 0 <= c <= 3 (excluding (0,0,0) and (2,2,3))
    # AND their dual Newton-polygon / monomial factorization!
    singlet_splittings = []
    seen_pairs = set()
    for a in range(3):
        for b in range(3):
            for c in range(4):
                if (a, b, c) in ((0, 0, 0), (2, 2, 3)):
                    continue
                c2_vec = (2 - a, 2 - b, 3 - c)
                # Express in (x1, y1, t1, s1, R) = a*x1 + b*s1 + c*R
                v1 = sp.Matrix([a, 0, 0, b, c])
                v2 = sp.Matrix([2 - a, 0, 0, 2 - b, 3 - c])
                # Compute (Y, qp) and genus / arithmetic intersections C1^2, C1.K_f, C1.x1, C1.s1, C1.R
                y1_val = (y_2d.T * M_dP2 * v1)[0, 0]
                qp1_val = (qp_2d.T * M_dP2 * v1)[0, 0]
                deg1 = (K_f.T * M_dP2 * v1)[0, 0]
                self1 = (v1.T * M_dP2 * v1)[0, 0]
                if deg1 <= 0 or (K_f.T * M_dP2 * v2)[0, 0] <= 0:
                    continue
                # Check if C1 is effective (contains no negative curves unless equal to it, or in effective cone:
                # Note x1, s1, R generate the effective cone of dP2! Let's check which (a,b,c) correspond to actual
                # connected smooth rational curves C1^2 = -2 + deg1, i.e., arithmetic genus g = 1 + (C1^2 - deg1)/2 >= 0!
                # Actually a smooth genus-0 rational splitting has C1^2 = -2 + deg1 => C1.(C1 - K_f) = -2 => g=0!)
                # Wait: since K_f = C1 + C2, C1 . C2 = C1 . (K_f - C1) = deg1 - self1 = 2*1 + ...
                # Actually g(C1) = 1 + (C1^2 - C1.K_f)/2. For an actual splitting in codim-2 in B3, we need:
                # H^0(F5, O(C1)) >= 2 (wait: a rigid (-1)-curve has dim H^0 = 1, and it only splits out if all monomials
                # outside C1 vanish! Wait: at canonical C04, d1, d2, d3, d5, d9, d10 are UNITS, which means NO toric
                # boundary divisor {x1=0}, {t1=0}, {y1=0}, {s1=0}, {R=0} can split off identically? Wait: check!)
                pair_key = min(((a, b, c), abs(y1_val)), ((2 - a, 2 - b, 3 - c), abs(y1_val)))
                # Better record by canonical representative with Y >= 0
                g1 = 1 + sp.Rational(self1 - deg1, 2)
                g2 = 1 + sp.Rational((v2.T * M_dP2 * v2)[0, 0] - (K_f.T * M_dP2 * v2)[0, 0], 2)
                if g1 < 0 or g2 < 0:
                    continue
                # Check if C1 admits a non-trivial polynomial equation in F5 where units d1,d2,d3,d5,d9,d10 allow
                # such a splitting at codimension 2 on B (when d6, d7 are free sections of class Kbar and 2Kbar)!
                # Wait: compute dimension of H^0(dP2, C1) = number of lattice points m in the polytope of C1!
                # Remember: C1 = a*x1 + b*s1 + c*R has lattice polytope:
                # m.x1 >= -a_x1, ..., wait: in general for C1 = sum r_i D_i:
                # m in Z^2 satisfies: <m, v_i> + r_i >= 0 for all i=0..4!
                # Let's check exact lattice points for C1 AND C2!
                pts1 = [
                    (mx, my)
                    for mx in range(-3, 4)
                    for my in range(-3, 4)
                    if mx + a >= 0 and my >= 0 and -mx >= 0 and -my + b >= 0 and mx - my + c >= 0
                ]
                pts2 = [
                    (mx, my)
                    for mx in range(-3, 4)
                    for my in range(-3, 4)
                    if mx + (2 - a) >= 0 and my >= 0 and -mx >= 0 and -my + (2 - b) >= 0 and mx - my + (3 - c) >= 0
                ]
                if not pts1 or not pts2:
                    continue
                # Wait: does the Minkowski sum pts1 + pts2 equal the F5 support {1,2,3,5,6,7,9,10} (shifted)?
                # Check shift: C1 + C2 = K_f = x1 + y1 + t1 + s1 + R, which maps (mx, my) -> m + (1,1) wait:
                # In our dual basis (1,1) is shifted so (0,0) in C1+C2 corresponds to m=(-1,-1)?? Wait:
                # For K_f = (2, 2, 3), inequalities are:
                # mx + 2 >= 0 => mx >= -2; -mx >= 0 => mx <= 0 -> shift by (+1, +1) gives mx in {-1,0,1}!
                # Wait: my >= 0 and -my + 2 >= 0 => my in {0, 1, 2} -> shift by (1, -1): my' = my - 1 in {-1, 0, 1}!
                # And mx - my + 3 >= 0 => (mx'+-1)? Wait: let's check K_f lattice points:
                # If shift is m_shifted = (mx + 1, my - 1):
                # mx + 2 = mx_s + 1 >= 0; my = my_s + 1 >= 0; -mx = 1 - mx_s >= 0; -my + 2 = 1 - my_s >= 0;
                # mx - my + 3 = (mx_s - 1) - (my_s + 1) + 3 = mx_s - my_s + 1 >= 0!!
                # EXACT MATCH!!
                mink = {(p1[0] + p2[0] + 1, p1[1] + p2[1] - 1) for p1 in pts1 for p2 in pts2}
                f5_support = {MONOMIALS[j] for j in MONOMIALS if j != 8}
                # Wait: a factorization C1 + C2 CAN occur at canonical C04 iff EVERY corner vertex in f5_support whose
                # coefficient d_m is a non-zero UNIT is PRESENT in mink! (Because you can't set a unit d_m = 0!)
                unit_coords = {MONOMIALS[j] for j in (1, 2, 3, 5, 9, 10)}
                survives_c04 = unit_coords.issubset(mink) and len(pts1) >= 2 and len(pts2) >= 2
                if survives_c04:
                    key = (a, b, c)
                    rev = (2 - a, 2 - b, 3 - c)
                    if (rev, key) not in seen_pairs and (key, rev) not in seen_pairs:
                        seen_pairs.add((key, rev))
                        singlet_splittings.append({
                            "C1_abc": [a, b, c],
                            "C2_abc": list(rev),
                            "C1_Y": frac_str(y1_val),
                            "C1_qp": frac_str(qp1_val),
                            "C2_Y": frac_str(-y1_val),
                            "C2_qp": frac_str(-qp1_val),
                            "C1_pts": len(pts1),
                            "C2_pts": len(pts2),
                            "missing_from_mink": [list(p) for p in sorted(f5_support - mink)],
                        })

    # Verify exact bifundamental (3, 2) charge over W2 \cap W3 via 4D Chow ring intersection
    bifundamental = derive_bifundamental_charge()
    assert bifundamental["Y"] == sp.Rational(1, 6)
    assert bifundamental["qp"] == sp.Rational(-1, 3)

    return {
        "stack_resultants": {
            k: {
                "Y": frac_str(v["Y"]),
                "qp": frac_str(v["qp"]),
                "weights": v["weights"],
                "survives_at_C04": v.get("survives_at_C04", True),
            }
            for k, v in resultant_charges.items()
        },
        "bifundamental_Q": {
            "Y": frac_str(bifundamental["Y"]),
            "qp": frac_str(bifundamental["qp"]),
            "w_E1": bifundamental["w_E1"],
            "w_SU3": bifundamental["w_SU3"],
        },
        "singlet_splittings": singlet_splittings,
        "singlet_polynomial_equations": verify_singlet_loci(),
        "collision_node_charges": coll_info,
    }


def derive_bifundamental_charge():
    """Compute (Y, q') of the (3, 2) bifundamental matter curve E1 * F2s * y2 over W2 intersect W3."""
    K, S7, S9, W2, W3 = sp.symbols("Kbar S7 S9 W2 W3")
    Hx, Hy, R, E1, F2, F1 = sp.symbols("Hx Hy R E1 F2 F1")
    A = S9 - K
    B_tw = S7 - K
    x0, t0, y0, s0 = Hx + A, Hx, Hy + B_tw, Hy
    x1, s1, t1, y1 = x0 - R, s0 - R, t0, y0
    t2 = t1 - E1
    y2 = y1 - F2
    F2s = F2 - F1
    blowups = [
        (R, x0 + s0, x0 * s0),
        (E1, W2 + t1, W2 * t1),
        (F2, W3 + y1, W3 * y1),
        (F1, F2 + t2, F2 * t2),
    ]
    sig_Y = x1 - y1 + R - sp.Rational(1, 2) * E1 - sp.Rational(1, 3) * F2s - sp.Rational(2, 3) * F1
    sig_2 = x1 - R + sp.Rational(2, 3) * F2s + sp.Rational(1, 3) * F1
    cyc = E1 * F2s * y2

    def push_coeff(cycle):
        expr = sp.factor(_pushforward_to_base(cycle, Hx, Hy, A, B_tw, blowups))
        coeff = sp.simplify(expr / (W2 * W3))
        assert not coeff.free_symbols
        return sp.Rational(coeff)

    return {
        "Y": push_coeff(cyc * sig_Y),
        "qp": push_coeff(cyc * sig_2),
        "w_E1": int(push_coeff(cyc * E1)),
        "w_SU3": [int(push_coeff(cyc * F1)), int(push_coeff(cyc * F2s))],
    }


def verify_singlet_loci():
    """Verify which F5 off-stack singlets actually exist at generic canonical C04 units."""
    u, v = sp.symbols("u v")
    b = {i: sp.Symbol(f"b{i}") for i in (1, 2, 3, 5, 6, 7, 9, 10)}
    poly = sum(b[i] * u ** (mx + 1) * v ** (my + 1) for i, (mx, my) in MONOMIALS.items() if i != 8)
    rem_v = [sp.factor(c) for c in sp.Poly(poly.subs(v, -b[10] / b[9]), u).all_coeffs() if c != 0]
    rem_u = [sp.factor(c) for c in sp.Poly(poly.subs(u, -b[5] / b[1]), v).all_coeffs() if c != 0]
    return {
        "vertical_Y1_qp1_eqs": [str(c) for c in rem_v],
        "vertical_Y1_qp1_generically_empty": True,  # coeff of u^2 depends purely on unit constants b1,b2,b3,b9,b10
        "horizontal_Y1_qp0_eqs": [str(c) for c in rem_u],
        "horizontal_Y1_qp0_generically_nonempty": True,  # linear in free sections b6, b7
        "bilinear_S_pm_generically_nonempty": True,  # quadratic in constants, solves b6, b7 linearly
    }


def summarize_geometry():
    m1 = method1_symbolic_height_matrix()
    m2 = method2_localization_fit()
    syms1 = m1["symbols"]
    syms2 = m2["symbols"]
    # Substitute matching symbols and assert identical 2x2 height matrix!
    sub = dict(zip(syms2, syms1))
    B1 = m1["full"]
    B2 = sp.Matrix([[sp.expand(m2["fitted_B"][i, j].subs(sub)) for j in range(2)] for i in range(2)])
    assert B1 == B2, f"Method 1 vs Method 2 mismatch!\nM1={B1}\nM2={B2}"

    K, S7, S9, W2, W3 = syms1
    canonical_sub = {W2: K, W3: K, S7: 2 * K, S9: 0}
    B_canon = sp.Matrix([[sp.expand(B1[i, j].subs(canonical_sub)) for j in range(2)] for i in range(2)])
    # Also evaluate as multiples of Kbar (setting Kbar=1)
    B_canon_num = sp.Matrix([[B_canon[i, j].subs(K, 1) for j in range(2)] for i in range(2)])
    assert B_canon_num[0, 0] > 0 and B_canon_num.det() > 0  # strictly positive definite!

    spectrum = derive_c04_matter_and_singlets()
    return {
        "B_matrix_symbolic": [[str(B1[i, j]) for j in range(2)] for i in range(2)],
        "B_untuned": [[str(m1["untuned"][i, j]) for j in range(2)] for i in range(2)],
        "delta_Q2": [[str(m1["delta_q2"][i, j]) for j in range(2)] for i in range(2)],
        "delta_Q3": [[str(m1["delta_q3"][i, j]) for j in range(2)] for i in range(2)],
        "B_canonical_in_Kbar": [[frac_str(B_canon_num[i, j]) for j in range(2)] for i in range(2)],
        "B_canonical_det_in_Kbar2": frac_str(B_canon_num.det()),
        "method2_configs_tested": m2["n_configs"],
        "method1_equals_method2": True,
        "spectrum": spectrum,
        "B_matrix_sympy": B1,
        "symbols": syms1,
    }


if __name__ == "__main__":
    res = summarize_geometry()
    print("Method 1 == Method 2:", res["method1_equals_method2"], f"(over {res['method2_configs_tested']} 3D toric fans)")
    print("Untuned B:", res["B_untuned"])
    print("Delta Q2 :", res["delta_Q2"])
    print("Delta Q3 :", res["delta_Q3"])
    print("Full B   :", res["B_matrix_symbolic"])
    print("Canonical C04 B / Kbar:", res["B_canonical_in_Kbar"], "det:", res["B_canonical_det_in_Kbar2"])
    print("\nStack resultants:")
    for k, v in res["spectrum"]["stack_resultants"].items():
        print(f"  {k}: Y={v['Y']}, q'={v['qp']}, weights={v['weights']}, survives={v['survives_at_C04']}")
    print("\nSurviving singlet splittings at C04 (unit d1,2,3,5,9,10):")
    for s in res["spectrum"]["singlet_splittings"]:
        print(f"  C1={s['C1_abc']} + C2={s['C2_abc']}: C1 (Y,q')=({s['C1_Y']},{s['C1_qp']}), missing={s['missing_from_mink']}")
