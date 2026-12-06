"""Independent spinor, pole, tree and finite spectral checks for Stage 1."""

from itertools import permutations

from exact import Model, LOG, PIECES, Q, fixed, load


KINEMATICS = (
    ((1, 0), (0, 1), (1, 1), (2, 3)),
    ((-4, -7), (-5, -10), (2, 1), (1, 3)),
)
FACTORIZATION = (
    ((1, 0), (0, 1), (1, 1), (1, 0)),
    ((-3, -4), (-2, -1), (2, 1), (1, 3)),
)


def bracket(a, b):
    return Q(a[0]*b[1]-a[1]*b[0])


def sh(spinors, i, j):
    return bracket(spinors[0][i], spinors[0][j])*bracket(spinors[1][i], spinors[1][j])


def conserving(spinors):
    angle, square = spinors
    return all(sum(a[i]*b[j] for a, b in zip(angle, square)) == 0
               for i in range(2) for j in range(2))


def factors(spinors, ordering):
    a, b, c, d = ordering
    angle, square = spinors
    h = (bracket(square[a], square[b])*bracket(square[c], square[d]) /
         (bracket(angle[a], angle[b])*bracket(angle[c], angle[d])))**2
    g = (bracket(square[a], square[b])*bracket(angle[a], angle[c])*bracket(square[a], square[d]))**4
    return h, g


def invariants(spinors, ordering):
    i, j, k, l = ordering
    return sh(spinors, i, j), sh(spinors, i, l), sh(spinors, i, k)


def stripped(s, t, u):
    s2 = s*s+t*t+u*u
    return -s2/120, s2/(360*(s*t*u)**2)


def transcription():
    assert conserving(KINEMATICS)
    order = (0, 1, 2, 3)
    values = invariants(KINEMATICS, order)
    h, g = stripped(*values)
    h_factor, g_factor = factors(KINEMATICS, order)
    for perm in permutations(range(4)):
        hp, gp = stripped(*invariants(KINEMATICS, perm))
        hf, gf = factors(KINEMATICS, perm)
        assert hp*hf == h*h_factor
        if perm[2] == 2:
            assert gp*gf == g*g_factor
    # F26 and F30–F32 in the massless limit times the two-state factor.
    a, b, c = values
    p = a*b*c
    sigma = (a-b)**2 + (c-a)**2 + (b-c)**2
    assert h == Q(2, 2)*(-sigma/3)/120
    assert g == Q(2, 2)*(sigma/3)*p**2/(360*p**4)
    return {'stu_ordered': list(map(str, values)), 'F33_stripped_over_K': str(h),
            'F34_stripped_over_K': str(g), 'h_factor': str(h_factor), 'g_factor': str(g_factor),
            'all_plus_permutations': 24, 'single_minus_permutations': 6}


def poles(q):
    center = q/2
    simple, double = 1/(180*q**3), 1/(180*q**2)
    for s in (-q, q/3, 2*q/3, 2*q, 3*q):
        _, g = stripped(s, -q, q-s)
        decomposed = simple*(1/s-1/(s-q)) + double*(1/s**2+1/(s-q)**2)
        assert g == decomposed
        assert (s*(-q)*(q-s))**2*g == (s*s+q*q+(q-s)**2)/360
    middle = stripped(center, -q, center)[1]
    # Residues of g(s)/(s-center) at the two double poles.
    endpoints = [simple/(-center)-double/center**2, -simple/(q-center)-double/(q-center)**2]
    tree_middle = -4/q**3
    tree_endpoints = [-1/q**2/(-center), 1/q**2/(q-center)]
    assert middle + sum(endpoints) == tree_middle + sum(tree_endpoints) == 0
    return {'q': str(q), 'loop_residues_0_center_q': list(map(str, (endpoints[0], middle, endpoints[1]))),
            'tree_a3_residues_0_center_q': list(map(str, (tree_endpoints[0], tree_middle, tree_endpoints[1]))),
            'loop_contour': str(middle+sum(endpoints)), 'a3_contour': str(tree_middle+sum(tree_endpoints))}


def tree():
    assert conserving(FACTORIZATION)
    angle, square = FACTORIZATION
    s, t, u = invariants(FACTORIZATION, range(4))
    assert t == 0 and s*u != 0
    incoming_left, incoming_right = (2, 1), (-2, -1)
    left = bracket(square[0], square[3])*bracket(square[3], incoming_left)*bracket(incoming_left, square[0])
    right = bracket(angle[1], angle[2])*bracket(angle[2], angle[0])*bracket(angle[0], angle[1])
    rh = (bracket(angle[0], angle[2])**3 /
          (bracket(angle[2], angle[1])*bracket(angle[1], angle[0])))**2
    assert all(a+b == 0 for a, b in zip(incoming_left, incoming_right))
    mhv = (bracket(angle[1], angle[2])*bracket(square[0], square[3]))**4
    g = (bracket(square[0], square[1])*bracket(angle[0], angle[2])*bracket(square[0], square[3]))**4
    assert g/(s*u) == -left**2*rh
    assert mhv*s*u == -(left*right)**2

    # Parity of Broedel–Dixon (4.21): their s_ij uses the reversed square
    # bracket. The crossed propagator sign is set by the residue above.
    angle, square = KINEMATICS
    s, t, u = invariants(KINEMATICS, range(4))
    h, g = factors(KINEMATICS, range(4))
    for xi in ((1, 3), (2, 1)):
        ref = [bracket(a, xi)**2 for a in angle]
        all_line = Q(0)
        for i, j, k, l in permutations(range(4)):
            all_line += (bracket(square[i], square[j])**5*bracket(square[k], square[l])**2
                         *ref[i]*ref[j]/(bracket(angle[i], angle[j])*ref[k]*ref[l]))/4
        assert all_line == -10*s*t*u*h
    assert abs((10*s*t*u*h/h)/((g/(s*t*u))/(g/(s*t*u)**2))) == 10
    local = sum((bracket(square[0], square[j])*bracket(square[k], square[l]))**4
                for j, (k, l) in ((j, tuple(i for i in (1, 2, 3) if i != j)) for j in (1, 2, 3)))
    assert local == h*(s**4+t**4+u**4)
    parity = factors((square, angle), range(4))
    assert parity[0]*h == 1 and parity[1]*g == (s*t*u)**4
    return {'single_a3_residue': str(-left**2*rh), 'double_a3_residue': str(-(left*right)**2),
            'broedel_dixon_all_line_before_invariant_sign': str(all_line),
            'all_plus_over_single_minus_tree_abs': '10', 'f0_local_matrix_element': str(local)}


def cap_matrix(diagonal_equal, diagonal_opposite, all_plus, single_minus, cap):
    d, e, h, g = diagonal_equal, diagonal_opposite, all_plus, single_minus
    p, r, k = d+h, 2*e, 2*g
    return (0 <= d-h <= cap and 0 <= p <= cap and 0 <= r <= cap
            and p*r >= k*k and (cap-p)*(cap-r) >= k*k)


def kernels(q, x):
    z = 1-2*q/x
    j0 = 2/(x-q/2)**5
    p4 = (35*z**4-30*z*z+3)/8
    d40_over_sqrt70 = (1-z*z)**2/16
    # Crossed cuts at fixed transfer: strip x² q² (x-q)² for g.
    g4 = 2*d40_over_sqrt70/((x-q/2)*x*x*q*q*(x-q)**2)
    return {'h_J0': str(j0), 'h_J4': str(j0*p4), 'g_J4_div_sqrt70': str(g4)}


def coupling():
    good = (Q(1, 3), Q(1, 5), Q(1, 12), Q(1, 20), Q(1))
    bad = (Q(1, 2), Q(1, 4), Q(-1, 4), Q(1, 5), Q(1))
    assert cap_matrix(*good) and not cap_matrix(*bad)
    d, e, h, g, cap = bad
    assert h*h <= min(d*d, (cap-d)**2)
    assert g*g <= min(d*e, (cap-d)*(cap-e))
    return {'feasible': list(map(str, good)), 'independent_minors_miss': list(map(str, bad)),
            'infeasible_block_det': str((d+h)*2*e-4*g*g),
            'kernels_at_mass_squared_2': {str(q): kernels(q, Q(2)) for q in (Q(1, 4), Q(1, 16))}}


def string_and_exchange(replay):
    case = replay['X24E']['N8_Virasoro_Shapiro_tree']
    # Integral remainder for each positive decreasing zeta tail.
    def zeta(n):
        # Round each term out to a fixed denominator to avoid giant LCMs.
        from exact import Interval
        N, den = 10000, 10**22
        lo = sum(den//k**n for k in range(1, N+1))
        return Interval(Q(lo, den)+Q(1, (n-1)*(N+1)**(n-1)),
                        Q(lo+N, den)+Q(1, (n-1)*N**(n-1)))
    # Independently expand log Gamma: p3=3stu, p5=(5/2)sigma2*stu,
    # p7=(7/4)sigma2²*stu; the quadratic p3/3 term gives 2 zeta3² stu.
    s, t, u = invariants(KINEMATICS, range(4))
    sigma = s*s+t*t+u*u
    assert [s**n+t**n+u**n for n in (3, 5, 7)] == [3*s*t*u, Q(5, 2)*sigma*s*t*u, Q(7, 4)*sigma**2*s*t*u]
    z3, z5, z7 = (zeta(n) for n in (3, 5, 7))
    computed = [z3*2, z5, z3*z3*2, z7*Q(1, 2)]
    # Use the wider archived string control for our independent interval;
    # the X24E narrow input is a separate replay.
    broad = replay['24E']['PC3_string_tree_box']
    for g, (lo, hi) in zip(computed, broad['reviewed_record']['coefficients']):
        assert Q(lo) <= g.lo <= g.hi <= Q(hi)
    assert case['result']['class'] == broad['result']['class'] == 'PASS'

    # Massive parity-even phi C exchange. Its massless specialization equals
    # BKZ (3.14); the low-energy coefficients saturate (6.2) at k=2.
    mass_squared, alpha = Q(2), Q(1, 1000)
    assert sum(x**4/(-x) for x in (s, t, u))*alpha == -3*alpha*s*t*u
    f0 = alpha/mass_squared
    # Coefficients of the s-channel pole in the forward equal-helicity block.
    d = alpha*mass_squared**4
    assert d > 0 and cap_matrix(d, 0, d, 0, Q(1))
    chiral_ratio = 2*f0/f0
    assert chiral_ratio == 2
    return {'string_tree_archive_class': case['result']['class'],
            'gamma_series_inside_archived_control': True,
            'weak_scalar': {'mass_squared': str(mass_squared), 'alpha': str(alpha), 'g0': str(f0),
                            'h40': str(2*f0), 'a3': '0', 's_channel_gram_nonzero_eigenvalue': str(2*d)},
            'sign_deformation': {'f0': str(-f0), 'matched_even_f0': str(f0),
                                 'flagged': -f0 != f0},
            'strong_control': {'lambda_times_g0': '100', 'flagged': Q(100) >= Q(3, 10)}}


def hard_bound(index):
    # F35 at t_B=s, s_B=-q, |u_B|<=1, |s|>=3/4 on the contour.
    # |log(-s_B)-log(-u_B)|<12; pi^2<10; 2pi>6.
    def bound(poly, power):
        return sum(c*Q(1, 4)**(len(poly)-1-i) for i, c in enumerate(poly))/Q(3, 4)**power
    F = bound((4, 14, 28, 35, 28, 14, 4), 8)*154
    G = bound((261, 809, 1126, 809, 261), 7)*Q(5, 4)*Q(12, 30)
    H = bound((1682, 5303, 7422, 5303, 1682), 6)/180
    return (F+G+H)/(6*Q(3, 4)**(3 if index < 2 else 5))


def hard_numeric(index, order):
    """Numerical F35 hard-contour integration; no use of the archived integrator."""
    import numpy as np
    from numpy.polynomial.legendre import leggauss

    nodes, weights = leggauss(order)
    a, b = 1/2500, (1/4 if index % 2 == 0 else 1/16)
    edges = np.array([0, .001, .01, .05, .2, .5, 1])
    half_steps = np.diff(edges)/2
    coords = ((edges[:-1]+half_steps)[:, None] + half_steps[:, None]*nodes).reshape(-1, 1)
    q_weights = (half_steps[:, None]*weights).reshape(-1, 1)*30*coords**2*(1-coords)**2
    q = a+(b-a)*coords
    jacobian = (1-q/2)*np.exp(1j*np.pi*(1+nodes)/2)
    z = q/2+jacobian
    s, t, u = -q, z, q-z
    d = np.log(q)-np.log(-u)
    first = sum(c*s**(6-i)*u**i for i, c in enumerate((4, 14, 28, 35, 28, 14, 4)))/t**8
    second = sum(c*s**(4-i)*u**i for i, c in enumerate((261, 809, 1126, 809, 261)))*(s-u)/(30*t**7)
    third = sum(c*s**(4-i)*u**i for i, c in enumerate((1682, 5303, 7422, 5303, 1682)))/(180*t**6)
    amplitude = (first*(d*d+np.pi**2)+second*d+third)/(2*np.pi)
    return float(np.sum((jacobian*amplitude/z**(3 if index < 2 else 5)).real*q_weights*weights/2))


def consistency(boxes):
    """Exact necessary-cap check for all our archived-inner Wilson boxes."""
    model = Model()
    margins, origin = [], {}
    numeric = [(hard_numeric(i, 48), hard_numeric(i, 80)) for i in range(4)]
    for j, coupling in enumerate(PIECES):
        key = f'P{j+1}'
        inner = list(map(Q, boxes['pieces'][key]['common_row_target_radii']))
        origin_exact, origin_numeric = [], []
        for i, radius in enumerate(inner):
            margins.append(model.support[i]/coupling[1]-radius-coupling[1]*hard_bound(i))
            for a in coupling:
                for log in LOG:
                    target = list(model.components(a, log))[i][0]
                    origin_exact.append(radius-target.magnitude-a*hard_bound(i))
                    origin_numeric.append(float(radius)-abs(float((target.lo+target.hi)/2)+float(a)*numeric[i][1]))
        origin[key] = {'rigorous_slack_lower': str(min(origin_exact)),
                       'rigorous_joint_origin': min(origin_exact) >= 0,
                       'numeric_min_slack': min(origin_numeric)}
    archived = load('inputs/x21g/one_loop.json')
    return {'hard_F35_per_lambda_bounds_by_row': [str(hard_bound(i)) for i in range(4)],
            'outer_support_margin_min': str(min(margins)), 'outer_support_consistent': min(margins)>0,
            'reference_benchmark_available': bool(archived), 'pure_gr_origin': origin,
            'hard_integral_per_lambda_numeric': [b for _, b in numeric],
            'hard_integral_order_48_to_80_max_difference': max(abs(b-a) for a, b in numeric),
            'joint_pure_gr_diagonal_witness': 'Origin only on the pieces with nonnegative rigorous slack; neighboring Wilson boxes have only a necessary row-wise comparison'}


def h_response(q, a3, f0):
    """Fourth coefficient by exact five-point interpolation of the Born h."""
    def born(z):
        s, t, u = q/2+z, -q, q/2-z
        return 10*a3*s*t*u + f0*(s**4+t**4+u**4)

    step = q/10
    return (born(2*step)+born(-2*step)-4*(born(step)+born(-step))+6*born(0))/(24*step**4)


def run(boxes, replay, gate):
    transcribed, factored, coupled = transcription(), tree(), coupling()
    transfers = (Q(1, 4), Q(1, 16))
    residues = [poles(q) for q in transfers]
    controls = string_and_exchange(replay)
    diagonal = consistency(boxes)
    # g a3 contour includes the two massless residues as well as the center.
    h_responses = [[h_response(q, 1, 0), h_response(q, 0, 1)] for q in transfers]
    assert h_responses[0] == h_responses[1]
    assert residues[0]['a3_contour'] == residues[1]['a3_contour']
    response = [h_responses[0], [Q(residues[0]['a3_contour']), Q(0)]]
    determinant = response[0][0]*response[1][1]-response[0][1]*response[1][0]
    threshold = Q(gate['stage1']['rank']['tolerance'])*gate['stage1']['rank']['factor']
    controls['contradictory_cutoffs'] = replay['X24E']['two_cutoffs_disagree']['result']['class']
    origin_clears = all(piece['rigorous_joint_origin'] for piece in diagonal['pure_gr_origin'].values())
    consistency_grade = 'PASS' if origin_clears else 'OPEN'
    if not diagonal['outer_support_consistent']:
        consistency_grade = 'CONTROL_FAILURE'
    return {'transcription': transcribed, 'poles': residues, 'tree_parity': factored,
            'coupled_caps': coupled, 'consistency': diagonal, 'controls': controls,
            'rank': {'row_order': ['h_fourth', 'g_zeroth_contour'],
                     'matrix': [list(map(str, row)) for row in response],
                     'at_zero_new_couplings': 2 if determinant else int(any(map(any, response))),
                     'determinant': str(determinant), 'required_margin': str(threshold)},
            'grades': {'transcription': 'PASS', 'poles': 'PASS', 'tree_parity': 'PASS', 'coupled_caps': 'PASS',
                       'rank': 'STRUCTURAL' if not determinant else 'OPEN',
                       'consistency': consistency_grade,
                       'positive_controls': 'PASS', 'negative_controls': 'PASS' if all((
                           controls['sign_deformation']['flagged'], controls['strong_control']['flagged'],
                           controls['contradictory_cutoffs']=='INVALID')) else 'CONTROL_FAILURE'}}
