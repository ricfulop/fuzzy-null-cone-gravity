"""Small exact-coefficient SDP builder on top of Clarabel (no cvxpy).

Unknowns y are moments.  Constraints are stored exactly (Fractions) and converted to floats only
for the numerical solve, so that dual certificates can later be verified in exact arithmetic.
PSD blocks are affine matrix maps M(y) = M0 + sum_j y_j Mj.
"""
from __future__ import annotations

import math
import time
from fractions import Fraction

import numpy as np
import scipy.sparse as sp

import clarabel

SQ2 = math.sqrt(2.0)


class LinearProgramBuilder:
    def __init__(self):
        self.var_index = {}
        self.var_names = []
        self.eqs = []          # list of (dict var->Fraction, Fraction const) meaning sum c_j y_j + const = 0
        self.psd = []          # list of (name, n, entries) entries: dict (r,c) -> (dict var->Fraction, Fraction const)

    def var(self, key):
        if key not in self.var_index:
            self.var_index[key] = len(self.var_names)
            self.var_names.append(key)
        return self.var_index[key]

    def add_eq(self, coeffs: dict, const=Fraction(0)):
        c = {k: Fraction(v) for k, v in coeffs.items() if v != 0}
        if not c and const == 0:
            return
        self.eqs.append((c, Fraction(const)))

    def add_psd(self, name, n, entry_fn):
        """entry_fn(r, c) -> (dict var->coef, const) for r <= c."""
        entries = {}
        for c in range(n):
            for r in range(c + 1):
                entries[(r, c)] = entry_fn(r, c)
        self.psd.append((name, n, entries))

    # ---------------------------------------------------------------- numerics
    def _assemble(self):
        nv = len(self.var_names)
        rows, cols, vals, b = [], [], [], []
        row = 0
        for coeffs, const in self.eqs:
            for j, v in coeffs.items():
                rows.append(row)
                cols.append(j)
                vals.append(float(v))          # A y + s = b with s = 0:  sum c_j y_j = -const
            b.append(-float(const))
            row += 1
        n_eq = row
        cones = [clarabel.ZeroConeT(n_eq)] if n_eq else []
        for name, n, entries in self.psd:
            for c in range(n):
                for r in range(c + 1):
                    coeffs, const = entries[(r, c)]
                    scale = 1.0 if r == c else SQ2
                    for j, v in coeffs.items():
                        rows.append(row)
                        cols.append(j)
                        vals.append(-scale * float(v))
                    b.append(scale * float(const))
                    row += 1
            cones.append(clarabel.PSDTriangleConeT(n))
        A = sp.csc_matrix((vals, (rows, cols)), shape=(row, nv))
        return A, np.array(b), cones

    def solve(self, objective: dict, sense="min", settings=None):
        nv = len(self.var_names)
        A, b, cones = self._assemble()
        q = np.zeros(nv)
        for j, v in objective.items():
            q[j] = float(v) * (1.0 if sense == "min" else -1.0)
        P = sp.csc_matrix((nv, nv))
        s = clarabel.DefaultSettings()
        s.verbose = False
        s.max_iter = 400
        s.tol_gap_abs = 1e-10
        s.tol_gap_rel = 1e-10
        s.tol_feas = 1e-10
        s.tol_ktratio = 1e-8
        if settings:
            for k, v in settings.items():
                setattr(s, k, v)
        t0 = time.process_time()
        sol = clarabel.DefaultSolver(P, q, A, b, cones, s).solve()
        cpu = time.process_time() - t0
        val = float(np.dot(q, sol.x))
        if sense == "max":
            val = -val
        return {"status": str(sol.status), "value": val, "x": np.array(sol.x), "z": np.array(sol.z),
                "cpu": cpu, "obj_primal": sol.obj_val, "obj_dual": sol.obj_val_dual, "A": A, "b": b,
                "sense": sense, "n_eq": len(self.eqs)}


def frac(x):
    return Fraction(x)
