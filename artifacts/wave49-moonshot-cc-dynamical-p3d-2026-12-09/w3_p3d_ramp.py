#!/usr/bin/env python3
"""W49 mechanism W3: C^infinity-ramped Principal3D compression and dynamical INV-1 back-reaction.

Raw numbers only, on exactly the frozen grids of design_gate.json sections "w3" and "result_schemas.w3":

  exchange   eps = ||R^dagger R - 1||_2, R = R_A (R_B)_21^(-1) (the W45 s2_hopf.r_unitarity_diagnostic
             convention, re-implemented here), on g (x) f ("gf") and g (x) g ("gg"), for hard edges N = 2..5
             and ramped edges N = 4, 5 with Delta = 1, 2, 3; eps_ir on the first two K-types of each factor
  single     IR Hermiticity of the ramped q-deformed single-particle generators of g, f, fbar at N(A) shells
  alpha      alpha(A) = log2(S(A)/S(A/2)) of the coarse-grained horizon entropy (verdict.entropy_cg formula)
  dynamical  BR_MIN, BR_STRESS, BR_DRESS back-reaction of the 16-state INV-1 Weyl Fock block on the q-deformed
             graviton: IR commutator defect, IR Hermiticity, ghosts and the first-order cocycle residual

No pass/fail flag and no timing is written; the frozen reducer verdict.py decides.  The Spark driver calls
run_part(part) in separate worker processes; every part is independent and deterministic.

API:
    MECHANISM = "w3"; RESULTS_NAME = "w3_p3d_ramp_dynamical.json"
    header() -> dict                      mechanism, schema_version and the SHA-256 of the pinned inputs read
    parts(mode) -> list                   ["exchange:gf", "exchange:gg", "single", "alpha", "dynamical"]
    run_part(part, mode, progress) -> dict  {part: rows} (part from parts(mode), or "exchange" for both products)
    assemble(part_results, mode) -> dict  the complete results object, rows in a fixed order, plus "controls"
    controls(exchange_rows, alpha_rows) -> dict   raw W48 replay numbers (no flags)
    run(mode, progress) -> dict           assemble({p: run_part(p, mode) for p in parts(mode)}, mode)
mode "full" runs the frozen grids; mode "smoke" runs the same code on areas <= 2^12 only (incomplete on purpose).
"""
from __future__ import annotations

import argparse
import hashlib
import importlib.util
import itertools
import json
import math
import os
import sys
import time
from fractions import Fraction
from pathlib import Path

sys.dont_write_bytecode = True

# NumPy first: its BLAS pools initialise with the caller's thread settings (4 on the production box) before the
# W45 helper module overwrites the thread variables with "1" at import.
import numpy as np  # noqa: E402

HERE = Path(__file__).resolve().parent
REPO = HERE.parents[1]
GATE = json.loads((HERE / "design_gate.json").read_text(encoding="utf-8"))
MECHANISM = "w3"
RESULTS_NAME = Path(GATE["results_files"][MECHANISM]).name      # w3_p3d_ramp_dynamical.json
W3 = GATE[MECHANISM]
PINS = GATE["pinned_inputs"]
INPUT_KEYS = ("w45_common_py", "w45_design_gate", "w48_horizon")
SMOKE_MAX_AREA = 2 ** 12
_THREAD_KEYS = ("OMP_NUM_THREADS", "OPENBLAS_NUM_THREADS", "MKL_NUM_THREADS", "VECLIB_MAXIMUM_THREADS",
                "NUMEXPR_NUM_THREADS")


def _sha256(path: Path) -> str:
    return hashlib.sha256(Path(path).read_bytes()).hexdigest()


def _pinned_path(key: str) -> Path:
    path = REPO / PINS[key]["path"]
    if _sha256(path) != PINS[key]["sha256"]:
        raise RuntimeError(f"pinned input {key} sha256 mismatch")
    return path


def _load_w45_common():
    """Import the pinned W45 common.py by path, then restore the five BLAS thread variables it overwrites."""
    _pinned_path("w45_design_gate")
    path = _pinned_path("w45_common_py")
    saved = {k: os.environ.get(k) for k in _THREAD_KEYS}
    spec = importlib.util.spec_from_file_location("w45_common_for_w49_w3", path)
    module = importlib.util.module_from_spec(spec)
    try:
        spec.loader.exec_module(module)
    finally:
        for k, v in saved.items():
            if v is None:
                os.environ.pop(k, None)
            else:
                os.environ[k] = v
    return module


C = _load_w45_common()


# ---------------------------------------------------------------------------------------------------------
# frozen ramp (identical to verdict.psi / chi / n_eff)
# ---------------------------------------------------------------------------------------------------------
def psi(t: float) -> float:
    if t <= 0.0:
        return 0.0
    if t >= 1.0:
        return 1.0
    a, b = math.exp(-1.0 / t), math.exp(-1.0 / (1.0 - t))
    return a / (a + b)


def chi(x: float, n: int, delta: int) -> float:
    if delta == 0:
        return 1.0 if x <= n else 0.0
    if x <= n - delta:
        return 1.0
    if x >= n:
        return 0.0
    return psi((n - x) / delta)


def n_eff(n: int, delta: int) -> float:
    return sum(chi(s - 0.5, n, delta) for s in range(1, n + 1))


# ---------------------------------------------------------------------------------------------------------
# ramped classical compression (copy of W45 common.gn_classical with a weight on every C_j)
# ---------------------------------------------------------------------------------------------------------
def gn_classical_ramped(k02: int, rho: float, nsh: int, delta: int) -> dict:
    """W45 gn_classical with every use of c_coef(j) multiplied by chi(s - 1/2, nsh, delta), s = j - |k0|.

    s runs over 1..nsh at every use (c_coef(j) only for j >= |k0| + 1, c_coef(j + 1) only for j + 1 <= |k0| + nsh).
    With delta = 0 every weight is exactly 1.0 and the output is bit-identical to common.gn_classical.
    """
    k0 = k02 / 2.0
    j2min = abs(k02)
    j2max = j2min + 2 * nsh
    basis = [(j2, m2) for j2 in range(j2min, j2max + 1, 2) for m2 in range(-j2, j2 + 1, 2)]
    idx = {b: i for i, b in enumerate(basis)}
    n = len(basis)
    a_coef, c_abs2, _ = C.gn_coeffs(k0, rho)
    kabs = abs(k0)

    def c_coef(j):
        w = chi((j - kabs) - 0.5, nsh, delta)
        return complex(0.0, math.sqrt(max(c_abs2(j), 0.0)) * w)    # = (W45 c_coef(j)) * chi(s - 1/2)

    lp = np.zeros((n, n))
    lz = np.zeros(n)
    kz_diag = np.zeros(n)
    kz_up = np.zeros((n, n), dtype=complex)
    kz_low_formula = np.zeros((n, n), dtype=complex)
    kp = np.zeros((n, n), dtype=complex)
    km_formula = np.zeros((n, n), dtype=complex)
    for (j2, m2), col in idx.items():
        j, m = j2 / 2.0, m2 / 2.0
        lz[col] = m
        if m2 + 2 <= j2:
            lp[idx[(j2, m2 + 2)], col] = math.sqrt((j - m) * (j + m + 1))
        kz_diag[col] = -a_coef(j) * m
        if j2 - 2 >= j2min and abs(m2) <= j2 - 2:
            kz_up[idx[(j2 - 2, m2)], col] = c_coef(j) * math.sqrt(j * j - m * m)
        if j2 + 2 <= j2max:
            kz_low_formula[idx[(j2 + 2, m2)], col] = -c_coef(j + 1) * math.sqrt((j + 1) ** 2 - m * m)
        if j2 - 2 >= j2min and abs(m2 + 2) <= j2 - 2:
            kp[idx[(j2 - 2, m2 + 2)], col] += c_coef(j) * math.sqrt((j - m) * (j - m - 1))
        if m2 + 2 <= j2:
            kp[idx[(j2, m2 + 2)], col] += -a_coef(j) * math.sqrt((j - m) * (j + m + 1))
        if j2 + 2 <= j2max:
            kp[idx[(j2 + 2, m2 + 2)], col] += c_coef(j + 1) * math.sqrt((j + m + 1) * (j + m + 2))
        if j2 - 2 >= j2min and abs(m2 - 2) <= j2 - 2:
            km_formula[idx[(j2 - 2, m2 - 2)], col] += -c_coef(j) * math.sqrt((j + m) * (j + m - 1))
        if m2 - 2 >= -j2:
            km_formula[idx[(j2, m2 - 2)], col] += -a_coef(j) * math.sqrt((j + m) * (j - m + 1))
        if j2 + 2 <= j2max:
            km_formula[idx[(j2 + 2, m2 - 2)], col] += -c_coef(j + 1) * math.sqrt((j - m + 1) * (j - m + 2))
    lp_c = lp.astype(complex)
    lm_c = lp_c.conj().T
    kz = np.diag(kz_diag).astype(complex) + kz_up + kz_up.conj().T
    km = kp.conj().T
    lx = 0.5 * (lp_c + lm_c)
    ly = -0.5j * (lp_c - lm_c)
    lzm = np.diag(lz).astype(complex)
    kx = 0.5 * (kp + km)
    ky = -0.5j * (kp - km)
    shell2 = np.array([b[0] for b in basis])
    return {"k02": k02, "k0": k0, "rho": rho, "nsh": nsh, "basis": basis, "dim": n, "shell2": shell2,
            "m2": np.array([b[1] for b in basis]), "L": [lx, ly, lzm], "K": [kx, ky, kz], "Lp": lp_c, "Kp": kp,
            "lz_diag": lz, "formula_residual": max(float(np.max(np.abs(km_formula - km))),
                                                   float(np.max(np.abs(kz_low_formula - np.tril(kz, -1)))))}


def ramped_particle(name: str, nsh: int, p: int, delta: int) -> tuple:
    """(classical ramped compression, design-A Curtright-Zachos data) of a W45 particle."""
    k02, rho = C.PARTICLES[name]
    cl = gn_classical_ramped(k02, rho, nsh, delta)
    return cl, C.cz_deform(cl, p, "A")


# ---------------------------------------------------------------------------------------------------------
# exchange: R = R_A (R_B)_21^(-1)  (W45 s2_hopf.r_unitarity_diagnostic convention)
# ---------------------------------------------------------------------------------------------------------
def r_dense(r: dict) -> np.ndarray:
    """Dense R factor = common.r_dense(r) (r_apply on the identity), equal to it up to rounding.

    The sum part sum_k c_k a_k (x) b_k is one GEMM over the term index (as in common.KOp.cols); the
    q^(2 X_z (x) X_z) prefactor is applied exactly as in common.r_apply.  Two n x n temporaries at a time.
    """
    n1, n2 = r["n1"], r["n2"]
    n = n1 * n2
    terms = r["S"].terms
    nk = len(terms)
    aa = np.empty((nk, n1, n1), dtype=complex)
    bb = np.empty((nk, n2, n2), dtype=complex)
    for t, (c, a, b) in enumerate(terms):
        aa[t] = c * a
        bb[t] = b
    y = aa.reshape(nk, n1 * n1).T @ bb.reshape(nk, n2 * n2)          # [(i1, k1), (i2, k2)]
    y = np.ascontiguousarray(y.reshape(n1, n1, n2, n2).transpose(0, 2, 1, 3)).reshape(n, n)
    u1, u2 = r["U1"], r["U2"]
    t = (u1.conj().T @ y.reshape(n1, n2 * n)).reshape(n1, n2, n)
    del y
    t = np.matmul(u2.conj().T, t)
    t *= r["phase"][:, :, None]
    t = (u1 @ t.reshape(n1, n2 * n)).reshape(n1, n2, n)
    return np.matmul(u2, t).reshape(n, n)


def flip_index(d1: int, d2: int) -> np.ndarray:
    """sigma with (common.flip(d1, d2).T @ M @ common.flip(d1, d2)) = M[sigma][:, sigma]: sigma[i d2 + j] = j d1 + i."""
    return (np.arange(d1)[:, None] + d1 * np.arange(d2)[None, :]).reshape(-1)


def ir_two_index(cl1: dict, cl2: dict) -> np.ndarray:
    """Columns a d2 + b with a, b in the IR_TWO lowest K-types of each factor."""
    i1 = np.where(C.ir_mask(cl1, C.IR_TWO))[0]
    i2 = np.where(C.ir_mask(cl2, C.IR_TWO))[0]
    return (i1[:, None] * cl2["dim"] + i2[None, :]).reshape(-1)


PRODUCTS = {"gf": ("g", "f"), "gg": ("g", "g")}


def hermitian_opnorm(m: np.ndarray) -> float:
    """||M||_2 of the Hermitian M = R^dagger R - 1 as max |eigenvalue| (LAPACK heevd, lower triangle).

    Equal to common.opnorm (SVD) up to rounding (tests/test_w3_module.py checks it); about half the SVD cost.
    """
    w = np.linalg.eigvalsh(m)
    return float(max(abs(w[0]), abs(w[-1])))


def exchange_unit(area: int, nsh: int, delta: int, product: str) -> tuple:
    """(R^dagger R - 1 as a dense array, its IR column indices) for one exchange configuration."""
    p = C.p_of(area)
    n1, n2 = PRODUCTS[product]
    cl1, h1 = ramped_particle(n1, nsh, p, delta)
    cl2, h2 = (cl1, h1) if n2 == n1 else ramped_particle(n2, nsh, p, delta)
    d1, d2 = h1["dim"], h2["dim"]
    n = d1 * d2
    ra = r_dense(C.r_factor(h1, h2, "A"))
    rb_on_21 = r_dense(C.r_factor(h2, h1, "B"))
    sigma = flip_index(d1, d2)
    rb21 = rb_on_21[np.ix_(sigma, sigma)]
    del rb_on_21
    # R = R_A inv(R_B21)  <=>  R^T = solve(R_B21^T, R_A^T)
    r_t = np.linalg.solve(rb21.T, ra.T)
    del ra, rb21
    r_c = r_t.conj()                     # = R^dagger
    unit = r_c @ r_t.T                   # = R^dagger R
    del r_c, r_t
    unit[np.diag_indices(n)] -= 1.0
    return unit, ir_two_index(cl1, cl2)


def exchange_row(area: int, nsh: int, delta: int, product: str) -> dict:
    unit, ir = exchange_unit(area, nsh, delta, product)
    eps_full = hermitian_opnorm(unit)
    eps_ir = C.opnorm(unit[:, ir])
    n = unit.shape[0]
    del unit
    return {"area": int(area), "p": int(C.p_of(area)), "shells": int(nsh), "delta": int(delta), "product": product,
            "eps_full": float(eps_full), "eps_ir": float(eps_ir), "n_eff": float(n_eff(nsh, delta)), "dim": int(n)}


def exchange_configs() -> list:
    ramp = W3["ramp"]
    return [(n, 0) for n in ramp["hard_shells"]] + [(n, d) for n in ramp["ramp_shells"] for d in ramp["deltas"]]


# ---------------------------------------------------------------------------------------------------------
# single particle IR Hermiticity
# ---------------------------------------------------------------------------------------------------------
SINGLE_PARTICLES = ("g", "f", "fbar")


def single_row(area: int, delta: int) -> dict:
    nsh, p = C.shells(area), C.p_of(area)
    worst = 0.0
    for name in SINGLE_PARTICLES:
        cl, hop = ramped_particle(name, nsh, p, delta)
        lops, kops = C.cartesian(hop)
        ir = C.ir_mask(cl, C.IR_SINGLE)
        for x in list(lops) + list(kops):
            worst = max(worst, C.opnorm((x - x.conj().T)[:, ir]))
    return {"area": int(area), "shells": int(nsh), "delta": int(delta), "ir_hermiticity": float(worst)}


# ---------------------------------------------------------------------------------------------------------
# alpha_cg (identical to verdict.ramp_count / entropy_cg / alpha_cg)
# ---------------------------------------------------------------------------------------------------------
def ramp_count(y: float, d: int) -> float:
    """R_D(y) = sum_{i>=1} psi((y - i)/D + 1); R_0 = floor."""
    if d == 0:
        return float(math.floor(y))
    base = math.floor(y)
    total = float(max(base, 0))
    i = max(base + 1, 1)
    while i < y + d:
        total += psi((y - i) / d + 1.0)
        i += 1
    return total


def entropy_cg(area: int, cell: float, d: int) -> tuple:
    y = math.sqrt(area / cell)
    n = 2.0 * ramp_count((ramp_count(y, d) + 1.0) ** 2 / 2.0, d)
    k = n / 2.0
    ln_cat = math.lgamma(2.0 * k + 1.0) - 2.0 * math.lgamma(k + 1.0) - math.log(k + 1.0)
    dim = (int(area).bit_length() - 1 + 1) ** 2 - 4
    return n, 2.0 * ln_cat + (48.0 * n - 1.0) * math.log(2.0) + 2.0 * math.log(dim)


def alpha_cg(area: int, cell: float, d: int) -> float:
    return math.log2(entropy_cg(area, cell, d)[1] / entropy_cg(area // 2, cell, d)[1])


def cell_areas() -> dict:
    horizon = json.loads(_pinned_path("w48_horizon").read_text(encoding="utf-8"))
    out = {"species": float(horizon["cell_area"]), "bh_min": 4.0 * (48 + 2) * math.log(2.0), "planck": 1.0}
    if set(out) != set(W3["alpha_cg"]["cells"]):
        raise RuntimeError("alpha cells differ from the frozen gate")
    return out


def alpha_row(cell: str, cell_area: float, d: int, area: int) -> dict:
    n, s = entropy_cg(area, cell_area, d)
    return {"cell": cell, "cell_area": float(cell_area), "delta_cell": int(d), "area": int(area),
            "alpha": float(alpha_cg(area, cell_area, d)), "n_cont": float(n), "S": float(s)}


# ---------------------------------------------------------------------------------------------------------
# dynamical INV-1 back-reaction on the q-deformed graviton
# ---------------------------------------------------------------------------------------------------------
# gate w3.dynamical.matter_block: 4 Weyl modes (u_L, d_L, nu_L, e_L), B-L charges (1/3, 1/3, -1, -1), eps = (1..4)
FOCK_CHARGES = (Fraction(1, 3), Fraction(1, 3), Fraction(-1), Fraction(-1))
FOCK_ENERGIES = (1, 2, 3, 4)
FOCK_STATES = tuple(itertools.product((0, 1), repeat=len(FOCK_CHARGES)))
FOCK_J = tuple(sum((q * k for q, k in zip(FOCK_CHARGES, s)), Fraction(0)) for s in FOCK_STATES)
FOCK_T = tuple(sum(e * k for e, k in zip(FOCK_ENERGIES, s)) for s in FOCK_STATES)
N_FOCK = len(FOCK_STATES)
J0_DIAG = np.array([float(x) for x in FOCK_J])
T00_DIAG = np.array([float(x) for x in FOCK_T])
MODELS = tuple(W3["dynamical"]["models"])
DYN_SHELL_CAP = 6
GHOST_LINES = (2, 3, 4)


def dyn_lambda(area: int) -> float:
    return 4.0 * math.pi / area


def dyn_shells(area: int) -> int:
    return min(C.shells(area), DYN_SHELL_CAP)


def _x1(x: np.ndarray) -> np.ndarray:
    """X (x) 1 on geometry (x) Fock (row index a * 16 + f)."""
    return np.kron(x, np.eye(N_FOCK))


def _diag_fock(d: int, values: np.ndarray) -> np.ndarray:
    """1 (x) diag(values)."""
    return np.kron(np.eye(d), np.diag(values).astype(complex))


def _hermitian_part(x: np.ndarray) -> np.ndarray:
    return 0.5 * (x + x.conj().T)


def _block_conjugate(gens: list, kz: np.ndarray, lam: float) -> list:
    """U (X (x) 1) U^dagger with U = exp(i lam K_z (x) J_0): block f is exp(i lam J_f K_z) X exp(-i lam J_f K_z)."""
    w, v = np.linalg.eigh(_hermitian_part(kz))
    d = kz.shape[0]
    units = {}
    for jf in sorted(set(FOCK_J)):
        units[jf] = (v * np.exp(1j * lam * float(jf) * w)[None, :]) @ v.conj().T
    out = []
    for x in gens:
        big = np.zeros((d, N_FOCK, d, N_FOCK), dtype=complex)
        for f, jf in enumerate(FOCK_J):
            u = units[jf]
            big[:, f, :, f] = u @ x @ u.conj().T
        out.append(big.reshape(d * N_FOCK, d * N_FOCK))
    return out


def deformed_generators(model: str, lops: list, kops: list, lam: float) -> list:
    """[Lx', Ly', Lz', Kx', Ky', Kz'] of a back-reaction model (W45 PAIRS ordering)."""
    d = lops[0].shape[0]
    if model == "BR_MIN":
        j0 = np.diag(J0_DIAG).astype(complex)
        return [_x1(x) for x in lops] + [_x1(k) + lam * np.kron(l, j0) for k, l in zip(kops, lops)]
    if model == "BR_STRESS":
        gens = [_x1(x) for x in list(lops) + list(kops)]
        gens[5] = gens[5] + lam * _diag_fock(d, T00_DIAG)
        return gens
    if model == "BR_DRESS":
        return _block_conjugate(list(lops) + list(kops), kops[2], lam)
    raise ValueError(model)


def first_order(model: str, lops: list, kops: list) -> list:
    """delta(X) = d/d lambda of the deformed generator at lambda = 0 (exact), for rho = (lops, kops) (x) 1."""
    d = lops[0].shape[0]
    zero = np.zeros((d * N_FOCK, d * N_FOCK), dtype=complex)
    if model == "BR_MIN":
        j0 = np.diag(J0_DIAG).astype(complex)
        return [zero.copy() for _ in range(3)] + [np.kron(l, j0) for l in lops]
    if model == "BR_STRESS":
        out = [zero.copy() for _ in range(6)]
        out[5] = _diag_fock(d, T00_DIAG)
        return out
    if model == "BR_DRESS":
        a = np.kron(kops[2], np.diag(J0_DIAG).astype(complex))
        out = []
        for x in list(lops) + list(kops):
            xx = _x1(x)
            out.append(1j * (a @ xx - xx @ a))
        return out
    raise ValueError(model)


def ir_fock_index(cl: dict) -> np.ndarray:
    """Columns a * 16 + f with a in the IR_SINGLE lowest K-types of g and all 16 Fock states."""
    ia = np.where(C.ir_mask(cl, C.IR_SINGLE))[0]
    return (ia[:, None] * N_FOCK + np.arange(N_FOCK)[None, :]).reshape(-1)


def ir_commutator_defect(gens: list, ir: np.ndarray) -> float:
    """max over the 15 W45 PAIRS of ||([X, Y] - sum_k c_k Z_k)[:, IR]||_2."""
    cols = [g[:, ir] for g in gens]
    worst = 0.0
    for s, t in C.PAIRS:
        dd = gens[s] @ cols[t] - gens[t] @ cols[s]
        for c, k in C.target_terms(s, t):
            dd = dd - c * cols[k]
        worst = max(worst, C.opnorm(dd))
    return worst


def ir_hermiticity(gens: list, ir: np.ndarray) -> float:
    return max(C.opnorm((g - g.conj().T)[:, ir]) for g in gens)


def cocycle_rel_residual(model: str, cl_classical: dict, ir: np.ndarray) -> float:
    """max_pairs ||(delta([X,Y]) - [rho X, delta Y] - [delta X, rho Y])[:, IR]|| / max_X ||delta(X)[:, IR]||."""
    lops, kops = cl_classical["L"], cl_classical["K"]
    rho = [_x1(x) for x in list(lops) + list(kops)]
    dlt = first_order(model, lops, kops)
    rho_ir = [x[:, ir] for x in rho]
    dlt_ir = [x[:, ir] for x in dlt]
    num = 0.0
    for s, t in C.PAIRS:
        res = -(rho[s] @ dlt_ir[t] - dlt[t] @ rho_ir[s]) - (dlt[s] @ rho_ir[t] - rho[t] @ dlt_ir[s])
        for c, k in C.target_terms(s, t):
            res = res + c * dlt_ir[k]
        num = max(num, C.opnorm(res))
    den = max(C.opnorm(x) for x in dlt_ir)
    return num / den


def ghost_count(p: int, lam: float) -> int:
    """sum over n in {2,3,4}, t = n, n-2, .. >= 0 and distinct Fock charges J of the W45 outgoing-sign negatives."""
    total = 0
    for jf in sorted(set(FOCK_J)):
        pj = p * (1.0 + lam * float(jf))
        dj = 2.0 * math.cosh(math.pi / pj)
        for n in GHOST_LINES:
            for t in range(n, -1, -2):
                total += C.inertia(C.outgoing_sign(n, t) * C.loop_gram(n, -dj, t))[0]
    return int(total)


def dynamical_rows_at(area: int, nc: int | None = None) -> list:
    """One row per model at this area (the geometry is shared); nc overrides N_c only in unit tests."""
    p, lam = C.p_of(area), dyn_lambda(area)
    nc = dyn_shells(area) if nc is None else nc
    part = C.particle("g", nc, p, "A")
    cl_q = part["cl"]
    ir = ir_fock_index(cl_q)
    cl_classical = C.gn_classical(*C.PARTICLES["g"], nc)
    if not np.array_equal(ir, ir_fock_index(cl_classical)):
        raise RuntimeError("IR columns of the classical and q-deformed graviton differ")
    ghosts = ghost_count(p, lam)
    rows = []
    for model in MODELS:
        gens = deformed_generators(model, part["L"], part["K"], lam)
        rows.append({"model": model, "area": int(area), "lambda": float(lam), "n_shells": int(nc),
                     "ir_defect": float(ir_commutator_defect(gens, ir)), "ir_hermiticity": float(ir_hermiticity(gens, ir)),
                     "ghosts": ghosts, "cocycle_rel_residual": float(cocycle_rel_residual(model, cl_classical, ir))})
        del gens
    return rows


# ---------------------------------------------------------------------------------------------------------
# grids, parts, header, controls
# ---------------------------------------------------------------------------------------------------------
def _areas(log2s, mode: str) -> list:
    if mode not in ("full", "smoke"):
        raise ValueError(mode)
    areas = [2 ** int(k) for k in log2s]
    return [a for a in areas if mode == "full" or a <= SMOKE_MAX_AREA]


def _timed(progress, label: str, fn, *args):
    t0 = time.perf_counter()
    out = fn(*args)
    if progress is not None:
        progress(f"w3 {label} ({time.perf_counter() - t0:.2f} s)")
    return out


def _check_finite(obj, what: str):
    """Raise unless obj is strict JSON (finite floats, builtin types only)."""
    if isinstance(obj, float):
        if not math.isfinite(obj):
            raise ValueError(f"non-finite float in {what}")
    elif isinstance(obj, dict):
        for k, v in obj.items():
            _check_finite(v, f"{what}.{k}")
    elif isinstance(obj, (list, tuple)):
        for v in obj:
            _check_finite(v, what)
    elif not (obj is None or isinstance(obj, (str, int, bool))):
        raise TypeError(f"{what} holds a {type(obj).__name__}")
    return obj


EXCHANGE_PARTS = {"exchange": tuple(PRODUCTS), "exchange:gf": ("gf",), "exchange:gg": ("gg",)}


def _sort_exchange(rows: list) -> list:
    configs = exchange_configs()
    return sorted(rows, key=lambda r: (r["area"], list(PRODUCTS).index(r["product"]),
                                       configs.index((r["shells"], r["delta"]))))


def _sort_single(rows: list) -> list:
    return sorted(rows, key=lambda r: (r["area"], r["delta"]))


def _sort_alpha(rows: list) -> list:
    ac = W3["alpha_cg"]
    return sorted(rows, key=lambda r: (list(ac["cells"]).index(r["cell"]), ac["delta_cells"].index(r["delta_cell"]),
                                       r["area"]))


def _sort_dynamical(rows: list) -> list:
    return sorted(rows, key=lambda r: (MODELS.index(r["model"]), r["area"]))


def parts(mode: str = "full") -> list:
    """Independent work units for run_part; the two exchange sub-parts each peak near 1.1 GB RSS."""
    _areas(W3["areas_log2"], mode)
    return ["exchange:gf", "exchange:gg", "single", "alpha", "dynamical"]


def run_part(part: str, mode: str = "full", progress=print) -> dict:
    """{part: rows} for part in parts(mode) (or "exchange" for both products at once)."""
    if part in EXCHANGE_PARTS:
        rows = []
        for area in _areas(W3["areas_log2"], mode):
            for product in EXCHANGE_PARTS[part]:
                for nsh, delta in exchange_configs():
                    row = _timed(progress, f"exchange A=2^{area.bit_length() - 1} {product} N={nsh} D={delta}",
                                 exchange_row, area, nsh, delta, product)
                    if progress is not None:
                        progress(f"    eps_full {row['eps_full']:.6e} eps_ir {row['eps_ir']:.3e} dim {row['dim']}")
                    rows.append(row)
        return _check_finite({part: _sort_exchange(rows)}, part)
    if part == "single":
        deltas = [0] + list(W3["ramp"]["deltas"])
        rows = [_timed(progress, f"single A=2^{a.bit_length() - 1} D={d}", single_row, a, d)
                for a in _areas(W3["areas_log2"], mode) for d in deltas]
        return _check_finite({"single": _sort_single(rows)}, part)
    if part == "alpha":
        ac = W3["alpha_cg"]
        cells = cell_areas()
        rows = [alpha_row(c, cells[c], d, a) for c in ac["cells"] for d in ac["delta_cells"]
                for a in _areas(ac["areas_log2"], mode)]
        if progress is not None:
            progress(f"w3 alpha rows {len(rows)}")
        return _check_finite({"alpha": _sort_alpha(rows)}, part)
    if part == "dynamical":
        rows = []
        for area in _areas(W3["dynamical"]["areas_log2"], mode):
            rows.extend(_timed(progress, f"dynamical A=2^{area.bit_length() - 1}", dynamical_rows_at, area))
        return _check_finite({"dynamical": _sort_dynamical(rows)}, part)
    raise ValueError(f"unknown part {part}")


def header() -> dict:
    return {"mechanism": MECHANISM, "schema_version": 1,
            "inputs": {k: _sha256(REPO / PINS[k]["path"]) for k in INPUT_KEYS}}


def assemble(part_results: dict, mode: str = "full") -> dict:
    """Merge run_part outputs (keyed by part name) into the complete results object.

    Accepts either the split exchange parts or a single "exchange" part; every other part in parts(mode) is
    required.  Rows are ordered deterministically; raw W48 replay numbers are added under "controls".
    """
    names = set(part_results)
    want = set(parts(mode))
    if "exchange" in names:
        want = (want - {"exchange:gf", "exchange:gg"}) | {"exchange"}
    if names != want:
        raise ValueError(f"assemble needs parts {sorted(want)}, got {sorted(names)}")
    exchange = []
    for name in sorted(n for n in names if n in EXCHANGE_PARTS):
        exchange.extend(part_results[name][name])
    out = header()
    out["exchange"] = _sort_exchange(exchange)
    out["single"] = _sort_single(part_results["single"]["single"])
    out["alpha"] = _sort_alpha(part_results["alpha"]["alpha"])
    out["dynamical"] = _sort_dynamical(part_results["dynamical"]["dynamical"])
    keys = [(r["area"], r["shells"], r["delta"], r["product"]) for r in out["exchange"]]
    if len(set(keys)) != len(keys):
        raise ValueError("duplicate exchange rows")
    out["controls"] = controls(out["exchange"], out["alpha"])
    return _check_finite(out, "w3")


W48_REPLAY_AREAS = (128, 512, 4096, 65536, 2 ** 20, 2 ** 21)


def controls(exchange_rows: list, alpha_rows: list) -> dict:
    """Raw replay numbers: hard 4-shell g (x) f eps against the pinned W48 horizon.json and the alpha control."""
    horizon = json.loads(_pinned_path("w48_horizon").read_text(encoding="utf-8"))
    w48 = {int(c["area"]): float(c["exchange"]["r_dagger_r_minus_1"]) for c in horizon["compression"]}
    w48[2 ** 21] = float(W3["controls_integrity"]["w48_exchange_gf_hard_4shell_2p21"]["value"])
    mine = {r["area"]: r["eps_full"] for r in exchange_rows if (r["shells"], r["delta"], r["product"]) == (4, 0, "gf")}
    replay = [{"area": a, "eps_full": mine[a], "w48": w48[a], "rel_diff": abs(mine[a] - w48[a]) / abs(w48[a])}
              for a in W48_REPLAY_AREAS if a in mine and a in w48]
    alpha = [{"area": r["area"], "alpha": r["alpha"],
              "w48": float(W3["controls_integrity"]["w48_alpha_species_hard_2p21"]["value"])}
             for r in alpha_rows if (r["cell"], r["delta_cell"], r["area"]) == ("species", 0, 2 ** 21)]
    return {"w48_exchange_gf_hard_4shell": replay,
            "w48_exchange_max_rel_diff": max((x["rel_diff"] for x in replay), default=0.0),
            "w48_alpha_species_hard_2p21": alpha}


def run(mode: str = "full", progress=print) -> dict:
    """The complete results object = assemble({p: run_part(p, mode) for p in parts(mode)}, mode)."""
    return assemble({p: run_part(p, mode, progress) for p in parts(mode)}, mode)


def dumps_strict(obj) -> str:
    return json.dumps(obj, indent=1, sort_keys=True, allow_nan=False) + "\n"


def main(argv=None) -> int:
    ap = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    ap.add_argument("--mode", choices=("full", "smoke"), default="smoke")
    ap.add_argument("--part", choices=parts("full") + ["exchange", "all"], default="all")
    ap.add_argument("--out", required=True, help="output JSON path (outside the repository)")
    args = ap.parse_args(argv)
    out_path = Path(args.out).resolve()
    if REPO.resolve() in out_path.parents:
        raise SystemExit("write local outputs outside the repository")
    res = run(args.mode) if args.part == "all" else run_part(args.part, args.mode)
    out_path.parent.mkdir(parents=True, exist_ok=True)
    out_path.write_text(dumps_strict(res), encoding="utf-8")
    return 0


if __name__ == "__main__":
    sys.exit(main())
