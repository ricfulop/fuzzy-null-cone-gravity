"""Independent trace contraction, divided differences and decay/scale checks."""
import ast
from fractions import Fraction
from itertools import combinations, combinations_with_replacement
from math import factorial, isclose
from pathlib import Path

import numpy as np
from mpmath import mp


def audit_imports():
    code = ast.parse(Path(__file__).read_text())
    allowed = {"ast", "fractions", "itertools", "math", "pathlib", "numpy", "mpmath"}
    imports = set()
    for node in ast.walk(code):
        if isinstance(node, ast.ImportFrom):
            if node.level or node.module not in allowed:
                raise ValueError("Unexpected import")
            imports.add(node.module)
        elif isinstance(node, ast.Import):
            for name in node.names:
                if name.name not in allowed:
                    raise ValueError("Unexpected import")
                imports.add(name.name)
        elif isinstance(node, ast.Call) and isinstance(node.func, ast.Name):
            if node.func.id in {"__import__", "eval", "exec"}:
                raise ValueError("Dynamic code load")
    return sorted(imports)


def brute_trace(is_bulk):
    """Sum contractions over basis bivectors using the defining trace formula."""
    edges = list(combinations(range(7), 2))
    matrices = []
    curvatures = []
    for i, j in edges:
        generator = np.zeros((7, 7), dtype=np.int64)
        generator[i, j], generator[j, i] = 1, -1
        matrices.append(generator)
        k = -1 if is_bulk else 9 if (i, j) == (0, 6) else -3 if i == 0 or j == 6 else 0
        curvatures.append(k)
    indices = [i for i, k in enumerate(curvatures) if k]
    pair_products = [[a @ b for b in matrices] for a in matrices]
    total = 0
    for a, b, c, d in combinations_with_replacement(indices, 4):
        def trace4(i, j, k, l):
            return int(np.sum(pair_products[i][j] * pair_products[k][l].T))

        def trace2(i, j):
            return int(np.trace(pair_products[i][j]))

        value = 8 * (trace4(a, b, c, d) + trace4(a, c, b, d) + trace4(a, c, d, b))
        value -= 2 * (trace2(a, b)*trace2(c, d) + trace2(a, c)*trace2(b, d)
                      + trace2(a, d)*trace2(b, c))
        multiset = (a, b, c, d)
        permutations = 24
        term = 1
        for i in set(multiset):
            permutations //= factorial(multiset.count(i))
            term *= curvatures[i]**multiset.count(i)
        total += permutations * value**2 * term
    return total


def racetrack_energy(x, a2, amplitude):
    """The uncorrected K sector, using holomorphic directional derivatives."""
    s, t, r, theta, tau, psi = x
    z = s + mp.j*theta
    y = t + mp.j*tau
    phi = r * mp.exp(mp.j*psi)
    a4 = -mp.mpf("0.445")
    b = [mp.pi * 2 / i for i in (8, 10, 11, 13, 15)]
    ratio = (b[4] - b[2]) / (a4 * (b[3] - b[4]))
    heavy = mp.log(ratio) / (b[2] - b[3])
    a5 = -(mp.exp(-b[2]*heavy) + a4*mp.exp(-b[3]*heavy)) * mp.exp(b[4]*heavy)

    def superpotential(z1, z2, meson):
        return (-mp.exp(-b[0]*(2*z1 + z2))*meson**(-mp.one/4)
                - a2*mp.exp(-b[1]*(2*z1 + z2))
                + sum(a*mp.exp(-rate*(z1 + z2))
                      for rate, a in zip(b[2:], [1, a4, a5]))
                + amplitude * mp.exp(-2*mp.pi*z1))

    coords = [z, y, phi]
    w = superpotential(*coords)
    kw = [-1/(2*s), -3/t, mp.conj(phi)]
    eps = mp.mpf("1e-24")
    derivatives = []
    for i, point in enumerate(coords):
        plus, minus = coords[:], coords[:]
        plus[i], minus[i] = point+eps, point-eps
        derivatives.append((superpotential(*plus) - superpotential(*minus)) / (2*eps) + kw[i]*w)
    ek = mp.exp(r*r) / (2*s * (2*t)**6)
    inv = (4*s*s, 2*t*t/3, 1)
    return ek * (sum(g*abs(d)**2 for g, d in zip(inv, derivatives)) - 3*abs(w)**2)


def light_mass(sample, benchmark, w37):
    with mp.workdps(65):
        x = list(map(mp.mpf, sample["shifted_fields_decimal"]))
        a2 = mp.mpf(w37["independent_inputs_decimal"][-1])
        norm = (mp.mpf(str(benchmark["m32_TeV"])) / mp.mpf("2.435e15"))**2
        amplitude = mp.mpf(str(sample["A_real"]))
        h = mp.mpf("1e-12")

        def f(offsets):
            point = [value + h*offsets.get(i, 0) for i, value in enumerate(x)]
            return racetrack_energy(point, a2, amplitude) / norm

        origin = f({})
        diag_h = [(f({i: 1}) + f({i: -1}) - 2*origin) / h**2 for i in range(6)]
        s, t, r = x[:3]
        metric = [1/(2*s*s), 3/(t*t), 2, 1/(2*s*s), 3/(t*t), 2*r*r]
        hessian = mp.diag([value / factor for value, factor in zip(diag_h, metric)])
        for i, j in combinations(range(6), 2):
            mixed = (f({i: 1, j: 1}) + f({i: -1, j: -1})
                     - f({i: -1, j: 1}) - f({i: 1, j: -1})) / (4*h*h)
            hessian[i, j] = hessian[j, i] = mixed / mp.sqrt(metric[i]*metric[j])
        return float(mp.eigsy(hessian, eigvals_only=True)[0])


def check(stability, reheating, hyper, w37):
    imports = audit_imports()
    bulk, cap = brute_trace(True), brute_trace(False)
    assert (cap, bulk) == (hyper["fiducial_tip_r4_ell8"], hyper["fiducial_bulk_r4_ell8"])
    assert Fraction(bulk, 42) == 6048
    rates = []
    with mp.workdps(60):
        m = mp.mpf(str(stability["m32_TeV"])) * mp.sqrt(
            mp.mpf(str(stability["m2_norm_threshold_over_m32_squared"]))) * 1000
        # Equivalent non-reduced Planck formula H=1.66 sqrt(g*) T²/M_pl,
        # retaining the exact radiation coefficient.
        gravitational_constant = 1 / (8 * mp.pi * mp.mpf("2.435e18")**2)
        gamma = gravitational_constant * m**3
        temp = (gamma**2 * 90 / (8*mp.pi**3*gravitational_constant*mp.mpf("10.75")))**mp.mpf(".25")
        assert isclose(float(temp*1000), reheating["axion_gravity_MeV_diagnostic"], rel_tol=1e-13)
        for row in hyper["rows"]:
            ratio = mp.mpf(str(row["radius_over_ell_D"])) / mp.mpf(str(hyper["reference_radius"]))
            assert isclose(float(ratio**33 * hyper["reference_N7_over_v7"]),
                           row["N7_per_v7_fixed_dimensionless_volume"], rel_tol=5e-14)
            assert isclose(float(ratio**(-mp.mpf("24.75"))),
                           row["mkk_GeV_at_unit_warped_v7"] /
                           hyper["rows"][1]["mkk_GeV_at_unit_warped_v7"], rel_tol=5e-14)
        for sample in stability["finite_cp_samples"]:
            if sample["c"] == 0:
                mass = light_mass(sample, stability, w37)
                assert abs(mass - sample["light_m2_over_fixed_m32_squared"]) < 1e-10
                rates.append({"A_real": sample["A_real"], "light_m2_over_fixed_m32_squared": mass})
    return {"zero_local_imports": True, "imports": imports, "tip": cap, "bulk": bulk,
            "reheat_MeV": float(temp * 1000), "cp_samples": rates, "trajectory_rows": len(hyper["rows"])}
