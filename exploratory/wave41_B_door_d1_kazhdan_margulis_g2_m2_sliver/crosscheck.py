"""Independent quadrature, exact rational characters and direct spin enumeration."""
import ast
from fractions import Fraction
from itertools import product
from math import lcm
from pathlib import Path

import mpmath as mp


def inspect_imports():
    tree = ast.parse(Path(__file__).read_text())
    allow = {"ast", "fractions", "itertools", "math", "pathlib", "mpmath"}
    for node in ast.walk(tree):
        if isinstance(node, ast.Import):
            assert all(alias.name in allow for alias in node.names)
        if isinstance(node, ast.ImportFrom):
            assert node.level == 0 and node.module in allow
        if isinstance(node, ast.Call) and isinstance(node.func, ast.Name):
            assert node.func.id not in {"eval", "exec", "__import__"}
    return 0


def replay():
    mp.mp.dps = 75
    rho = 1 / (432 * mp.pi**2)
    # sinh(t)^6 = [cosh(6t) - 6cosh(4t) + 15cosh(2t) - 10]/32.
    integral = (mp.sinh(6*rho)/6 - 6*mp.sinh(4*rho)/4 +
                15*mp.sinh(2*rho)/2 - 10*rho) / 32
    ball = mp.pi**(mp.mpf(7)/2) / mp.gamma(mp.mpf(7)/2) * 2 * integral
    core = mp.pi**3 / (6 * 384 * 2)
    ell = 221 * mp.sqrt((mp.mpf(5) / mp.mpf("1.3632491951"))**11)
    m4 = mp.mpf("2.435e18")
    optical_coefficient = mp.pi**(mp.mpf(7)/2) / mp.gamma(mp.mpf(9)/2) / (2*mp.pi)**7

    def equal_warp_ceiling(volume):
        warp = mp.mpf("1e-31")
        planck_integral = volume * warp
        optical_integral = volume / warp**mp.mpf("3.5")
        inv_ell_gev = m4 / mp.sqrt(2 * planck_integral * ell**9)
        return (m4**2 * inv_ell_gev**7 / (optical_coefficient * optical_integral))**(mp.mpf(1)/9)

    # The gcd relation fixes the heavy denominator before solving the light one.
    heavy = lcm(143, 195, 165)
    phases = [set(), set()]
    for j, k in product(range(2), repeat=2):
        y = Fraction(heavy*j, 2)
        x = 10*k + 5*j
        common = y / 11 % 1
        assert all(y/n % 1 == common for n in (13, 15))
        assert Fraction(x, 10) % 1 == common
        shifts = (x-y, 2*y-x)
        for index, shift in enumerate(shifts):
            phases[index].add((shift-common) % 1)

    def finite_orders(yukawa):
        phases = (set(), set())
        for i, j in product(range(2), repeat=2):
            shift = (Fraction(i, 2), Fraction(j, 2))
            if sum(a*b for a,b in zip(yukawa, shift)) % 1 == 0:
                for axis, value in enumerate(shift):
                    phases[axis].add(value)
        return [len(values) for values in phases]

    spin_cases = {
        "independent": [(1, 1), (2, 1), (4, 1), (8, 1)],
        "linked_consistent": [(1, 1), (2, 0), (3, 1)],
        "linked_conflict": [(1, 1), (2, 0), (3, 0)],
        "null_conflict": [(0, 1)],
    }
    witnesses = {name: [i for i in range(16) if all((i & mask).bit_count() % 2 == bit
                 for mask, bit in rows)] for name, rows in spin_cases.items()}
    target = mp.mpf("0.0041")
    mass0 = mp.mpf("3066.942")
    def decay_log_error(mass):
        width = mass**3 / (8*mp.pi*m4*m4)
        t_vis = (90/(mp.pi**2 * mp.mpf("10.75")))**mp.mpf("0.25") * mp.sqrt(width*m4)
        return mp.log(t_vis / target)
    mass = mp.exp(mp.findroot(lambda log_mass: decay_log_error(mp.exp(log_mass)), (11, 12)))
    return {
        "local_import_count": inspect_imports(),
        "ball": ball,
        "core": core,
        "ball_weyl": equal_warp_ceiling(ball/2),
        "core_weyl": equal_warp_ceiling(core),
        "w40_orders": [len(values) for values in phases],
        "ordinary_neutral_yukawa_orders": finite_orders((0, 0)),
        "ordinary_unit_yukawa_orders": finite_orders((1, 0)),
        "spin_witnesses": witnesses,
        "gravity_only_gravitino_mass_gev": mass / mass0 * mp.mpf("81746.92"),
    }
