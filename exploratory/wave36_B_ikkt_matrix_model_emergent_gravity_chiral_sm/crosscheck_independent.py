"""Re-derive selected results independently from the serialized result document."""
import ast
import json
import sys
from fractions import Fraction as Q
from pathlib import Path

import sympy as S


def orbital_sum(n, cap):
    # Closed power sums for compressed Fock dimensions and end-shell flux.
    states = (cap + 1) * (cap + 2) * (2 * cap + 3 + 3 * n) // 6
    a, b = cap + n + 1, cap + 1
    return states, a * b, a * b, a * (a + 1) * b * (b + 1) // 4


def cp2_point_nullities():
    # Apply Clifford generators to bit labels directly, in a different basis order.
    # Each point-to-brane entry is determined by a single undirected root.
    roots = [(0, 1), (1, 2), (0, 2)]
    operator = S.zeros(24)
    for bit in range(8):
        for j, (a, b) in enumerate(roots):
            mask = 1 << j
            phase = (-1) ** (bit & (mask - 1)).bit_count()
            y_phase = S.I * (-1 if bit & mask else 1)
            for row, col, sign in ((a, b, -1), (b, a, 1)):
                operator[3 * (bit ^ mask) + row, 3 * bit + col] += (
                    phase * (1 + sign * S.I * y_phase) / 2)
    counts = []
    for parity in (0, 1):
        cols = [3 * bit + k for bit in range(8) for k in range(3)
                if bit.bit_count() % 2 == parity]
        counts.append(12 - operator[:, cols].to_DM().rank())
    return counts


def compact_shell(l):
    # Construct angular momentum operators instead of using angular addition.
    d = 2 * l + 1
    plus = S.zeros(d)
    for j, m in enumerate(range(-l, l)):
        plus[j + 1, j] = S.sqrt((l - m) * (l + m + 1))
    generators = [(plus + plus.T) / 2, (plus - plus.T) / (2 * S.I),
                  S.diag(*range(-l, l + 1))]
    x, y, z = generators
    pauli = S.BlockMatrix([[z, x - S.I * y], [x + S.I * y, -z]]).as_explicit()
    fermion = {int(e**2): 8 * mult for e, mult in pauli.eigenvals().items()}
    sd = l * (l + 1)
    vec = S.BlockMatrix([[sd * S.eye(d), 2 * S.I * z, -2 * S.I * y],
                         [-2 * S.I * z, sd * S.eye(d), 2 * S.I * x],
                         [2 * S.I * y, -2 * S.I * x, sd * S.eye(d)]]).as_explicit()
    vector = {int(e): mult for e, mult in vec.eigenvals().items()}
    vector[sd] = 7 * d
    return vector, fermion


def verify(result):
    checks = {}

    def check(name, condition):
        if not condition:
            raise AssertionError(name)
        checks[name] = True

    syntax = ast.parse(Path(__file__).read_text())
    imports = {alias.name for node in ast.walk(syntax) if isinstance(node, ast.Import)
               for alias in node.names}
    imports |= {node.module for node in ast.walk(syntax) if isinstance(node, ast.ImportFrom)}
    check("AST import allowlist and no dynamic import",
          imports == {"ast", "json", "sys", "fractions", "pathlib", "sympy"}
          and not any(isinstance(node, ast.Name) and node.id in {"eval", "exec", "__import__"}
                      for node in ast.walk(syntax)))
    for row in result["covariance"]["compressed_doubleton"]:
        n, cap = row["charge_n"], row["radial_cutoff"]
        check(f"compressed doubleton n={n} cap={cap}",
              orbital_sum(n, cap) == tuple(row[key] for key in
                                          ("matrix_dimension", "defect_rank",
                                           "defect_operator_norm", "defect_trace")))
    for row, squared, nullity, gauge in zip(result["covariance"]["diagonal_saddles"],
                                             (-4, 9, 0, 0), (1, 1, 9, 10), (1, 1, 1, 0), strict=True):
        p = row["pair"]
        check(f"{p} commuting Hessian", row["p2"] == squared
              and row["linearized_eom_nullity"] == nullity
              and row["gauge_orbit_dimension"] == gauge
              and row["gauge_fixed_hessian_eigenvalues"] ==
              ({str(-squared): 1, str(squared): 9} if squared else {"0": 10}))
    for row in result["one_loop"]["character"]:
        f = row["cartan_flux"]
        cross = sum(f[i]**2 * f[j]**2 for i in range(5) for j in range(i + 1, 5))
        expected = [0, 0, 0, 0, Q(3, 2) * sum(x**4 for x in f) - 3 * cross,
                    -30 * f[0] * f[1] * f[2] * f[3] * f[4]]
        check(f"character {f}", list(map(Q, row["weighted_moments_F0_to_F5"])) == expected)
    compact = result["one_loop"]["off_shell_compact_sphere"]
    for shell in compact[3]["shells"]:
        vector, fermion = compact_shell(shell["l"])
        check(f"compact shell l={shell['l']}",
              {int(k): v for k, v in shell["vector"].items()} == vector
              and {int(k): v for k, v in shell["fermion_squared"].items()} == fermion)
    for row in compact:
        n = row["matrix_dimension"]
        check(f"compact trace n={n}", Q(row["newton_trace_over_top_laplacian"]) == 2 + Q(2, n))
    point = next(row for row in result["chirality"] if row["geometry"] == "squashed_cp2_to_point")
    check("independent Clifford squashed-block nullities",
          cp2_point_nullities() == [point["nullity_plus"], point["nullity_minus"]])
    for row in result["chirality"]:
        half = row["dimension"] // 2
        check("balanced grade " + row["geometry"],
              row["nullity_plus"] + row["off_diagonal_rank"] == half
              == row["nullity_minus"] + row["off_diagonal_rank"])
    for scheme, row in result["link1"]["schemes"].items():
        b = Q(row["A5_Mb"])
        check("rational pin cross-order " + scheme,
              0 < b < min(row["A2d_Mb"], row["A3g_Mb"],
                          Q(row["A1c_b_GeV_inv_lower"]) * Q(result["link1"]["M_GeV"])))
    for row in result["observables"]["linear_tensor_response"]:
        z = row["box_over_m2"]
        check(f"IR equation at {z}", Q(row["einstein_tensor_response"]) * (z - 1) == z
              and Q(row["mirage_source_response"]) * (z - 1) == 1)
    return {"count": len(checks), "checks": checks, "local_imports": 0}


if __name__ == "__main__":
    data = json.loads(Path(sys.argv[1]).read_bytes())
    print(json.dumps(verify(data), indent=2, sort_keys=True, allow_nan=False))
