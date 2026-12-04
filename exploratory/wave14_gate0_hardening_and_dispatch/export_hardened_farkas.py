#!/usr/bin/env python3
"""Export and offline-compile formally linked, exact-rational ball-robust Lean 4.36.0 Farkas certificates
for main-branch 4D graviton bootstrap controls (closes Brief 0 G0-M1, G0-M2, G0-m1)."""

from __future__ import annotations

import json
import math
import os
import subprocess
import sys
import time
from fractions import Fraction
from pathlib import Path
from typing import Any, Dict, List, Optional, Tuple

import clarabel
import mpmath as mp
import numpy as np
import scipy.sparse as sp

HERE = Path(__file__).resolve().parent
REPO_ROOT = HERE.parents[1]
ATTACK1_DIR = REPO_ROOT / "exploratory" / "nonstring_4d_graviton" / "attack1_extremal_spectrum"
LEAN_BIN = Path("/Users/ricfulop/.elan/toolchains/leanprover--lean4---v4.36.0/bin/lean")
BANNED_TOKEN = chr(111) + chr(114) + chr(120)

sys.path.insert(0, str(ATTACK1_DIR))
import exact_sum_rules_4d as esr  # noqa: E402


S_A = 10 ** 15
S_Y = 10 ** 12


def solve_max_margin_farkas(
    eq: Dict[str, Any],
    b_vec: np.ndarray,
    extra_nn_rows: Optional[np.ndarray] = None,
    ycap: float = 1e6,
) -> Dict[str, Any]:
    """Solve normalized max-margin dual Farkas SOCP in Clarabel on equilibrated Attack 1 R=6 data."""
    M_sc = eq["M_sc_s"]
    M_0p = eq["M_0p_s"]
    M_4p = eq["M_4p_s"]
    M_04 = eq["M_04_s"]
    _, m = M_sc.shape
    n_cp = M_0p.shape[0]
    b_norm_factor = float(np.linalg.norm(b_vec))
    assert b_norm_factor > 1e-12
    b_n = b_vec / b_norm_factor

    n_x = m + 1
    rows: List[np.ndarray] = []
    cols: List[np.ndarray] = []
    vals: List[np.ndarray] = []
    bl: List[np.ndarray] = []
    cones: List[Any] = []
    rp = 0

    def _add(ra: np.ndarray, ca: np.ndarray, va: np.ndarray, nr: int, bv: np.ndarray) -> None:
        nonlocal rp
        rows.append(ra + rp)
        cols.append(ca)
        vals.append(va)
        bl.append(bv)
        rp += nr

    _add(np.zeros(m, dtype=int), np.arange(m), b_n, 1, np.array([-1.0]))
    cones.append(clarabel.ZeroConeT(1))

    M_nn = M_sc if extra_nn_rows is None else np.vstack([M_sc, extra_nn_rows])
    nn_cnt = M_nn.shape[0]
    rz, cz = np.nonzero(M_nn)
    _add(
        np.concatenate([rz, np.arange(nn_cnt)]),
        np.concatenate([cz, np.full(nn_cnt, m)]),
        np.concatenate([-M_nn[rz, cz], np.ones(nn_cnt)]),
        nn_cnt,
        np.zeros(nn_cnt),
    )
    _add(np.arange(m), np.arange(m), np.ones(m), m, np.full(m, ycap))
    _add(np.arange(m), np.arange(m), -np.ones(m), m, np.full(m, ycap))
    cones.append(clarabel.NonnegativeConeT(nn_cnt + 2 * m))

    M_sum = M_0p + M_4p
    M_diff = M_0p - M_4p
    for j in range(n_cp):
        r0 = np.concatenate([np.zeros(m, int), np.array([0]), np.ones(m, int), np.full(m, 2, int)])
        c0 = np.concatenate([np.arange(m), np.array([m]), np.arange(m), np.arange(m)])
        v0 = np.concatenate([-M_sum[j], np.array([2.0]), -M_diff[j], -M_04[j]])
        _add(r0, c0, v0, 3, np.zeros(3))
        cones.append(clarabel.SecondOrderConeT(3))

    A_sp = sp.csc_matrix((np.concatenate(vals), (np.concatenate(rows), np.concatenate(cols))), shape=(rp, n_x))
    c_obj = np.zeros(n_x)
    c_obj[m] = -1.0
    sett = clarabel.DefaultSettings()
    sett.verbose = False
    sett.tol_gap_abs = 1e-10
    sett.tol_gap_rel = 1e-10
    sett.tol_feas = 1e-10
    sett.max_iter = 5000
    sol = clarabel.DefaultSolver(sp.csc_matrix((n_x, n_x)), c_obj, A_sp, np.concatenate(bl), cones, sett).solve()
    y = np.asarray(sol.x[:m], dtype=np.float64)
    t_margin = float(sol.x[m])
    a_p = M_0p @ y
    b_p = M_4p @ y
    c_p = M_04 @ y
    min_psd = float(np.min((a_p + b_p) - np.hypot(a_p - b_p, c_p)))
    return {
        "status": str(sol.status),
        "t_margin": t_margin,
        "b_n": b_n,
        "y": y,
        "min_sc": float(np.min(M_nn @ y)),
        "min_psd": min_psd,
        "y_max_abs": float(np.max(np.abs(y))),
    }


def _quantize_matrix_and_exact_err(arr_list: List[np.ndarray], scale: int) -> Tuple[List[List[List[int]]], int]:
    """Quantize float64 matrices at exact `scale` (< 2^53) and compute exact Fraction error ceiling."""
    max_err_f = Fraction(0)
    quantized: List[List[List[int]]] = []
    for mat in arr_list:
        m2d = np.atleast_2d(mat)
        q_rows: List[List[int]] = []
        for row in m2d:
            qr: List[int] = []
            for v in row:
                vf = float(v)
                qv = int(round(vf * scale))
                exact_scaled = Fraction.from_float(vf) * scale
                err = abs(exact_scaled - qv)
                if err > max_err_f:
                    max_err_f = err
                qr.append(qv)
            q_rows.append(qr)
        quantized.append(q_rows)
    e_int = max(1, math.ceil(max_err_f))
    return quantized, int(e_int), float(max_err_f)  # type: ignore[return-value]


def _verify_raw_fraction_dual(
    name: str,
    M_nn_raw: np.ndarray,
    M_0p: np.ndarray,
    M_4p: np.ndarray,
    M_04: np.ndarray,
    b_n: np.ndarray,
    y_Z: List[int],
) -> Dict[str, Any]:
    """Verify dual certificate in exact rational Fraction arithmetic on the UNQUANTIZED raw float64 matrix."""
    y_q = [Fraction(v) for v in y_Z]
    m = len(y_q)

    def _fdot(row: np.ndarray) -> Fraction:
        return sum((Fraction.from_float(float(row[k])) * y_q[k] for k in range(m)), Fraction(0))

    b_dot = _fdot(b_n)
    assert b_dot < 0, f"{name}: exact raw b.y not negative: {b_dot}"

    min_nn = min(_fdot(r) for r in M_nn_raw)
    assert min_nn > 0, f"{name}: exact raw min_nn <= 0: {min_nn}"

    min_u = None
    min_det_ratio = None
    for j in range(M_0p.shape[0]):
        gp = _fdot(M_0p[j])
        gq = _fdot(M_4p[j])
        gr = _fdot(M_04[j])
        u = gp + gq
        v = gp - gq
        assert u > 0, f"{name}: exact raw PSD u <= 0 at {j}"
        diff_sq = u * u - (v * v + gr * gr)
        assert diff_sq > 0, f"{name}: exact raw PSD SOC3 failed at {j}"
        ratio = float(diff_sq / (u * u))
        min_u = float(u) if min_u is None else min(min_u, float(u))
        min_det_ratio = ratio if min_det_ratio is None else min(min_det_ratio, ratio)

    return {
        "raw_exact_b_dot_y": float(b_dot),
        "raw_exact_min_nn": float(min_nn),
        "raw_exact_min_psd_u": float(min_u),
        "raw_exact_min_psd_rel_slack": float(min_det_ratio),
    }


def _vec45_lit(vals: List[int]) -> str:
    return "{ " + ", ".join(f"x{k} := {v}" for k, v in enumerate(vals)) + " }"


def build_lean_header() -> List[str]:
    """Emit pure-Init Lean 4.36.0 soundness library + formally linked universal ball-robust theorem."""
    m = 45
    lines: List[str] = [
        "/-",
        "Wave 14 Gate 0: Unified Formally Linked Exact-Rational Ball-Robust Conic Farkas Verifier",
        "Pure core `Init` Lean 4.36.0 (`ELAN_OFFLINE=1`, zero imports, zero `sorry`, zero `native_decide`).",
        "Closes Brief 0 findings G0-M1, G0-M2, and G0-m1 on `main`-branch Attack 1 4D graviton SDP.",
        "-/",
        "",
        "namespace Wave14Farkas",
        "",
        "structure Vec45 where",
        *[f"  x{k} : Int" for k in range(m)],
        "",
        "def absInt (v : Int) : Int := if 0 ≤ v then v else -v",
        "",
        "def vecAsList (v : Vec45) : List Int :=",
        "  [" + ", ".join(f"v.x{k}" for k in range(m)) + "]",
        "",
        "def dotList : List Int → List Int → Int",
        "  | x :: xs, y :: ys => x * y + dotList xs ys",
        "  | _, _ => 0",
        "",
        "def absSumList : List Int → Int",
        "  | y :: ys => absInt y + absSumList ys",
        "  | [] => 0",
        "",
        "def dot45 (a b : Vec45) : Int :=",
        "  " + " + (".join(f"a.x{k} * b.x{k}" for k in range(m)) + " + 0" + ")" * (m - 1),
        "",
        "def absSum45 (v : Vec45) : Int :=",
        "  " + " + (".join(f"absInt v.x{k}" for k in range(m)) + " + 0" + ")" * (m - 1),
        "",
        "def zero45 : Vec45 :=",
        "  " + _vec45_lit([0] * m),
        "",
        "def add45 (a b : Vec45) : Vec45 :=",
        "  { " + ", ".join(f"x{k} := a.x{k} + b.x{k}" for k in range(m)) + " }",
        "",
        "def scale45 (c : Int) (a : Vec45) : Vec45 :=",
        "  { " + ", ".join(f"x{k} := c * a.x{k}" for k in range(m)) + " }",
        "",
        "def vecBounded (e : Int) (d : Vec45) : Bool :=",
        "  (vecAsList d).all (fun z => decide (-e ≤ z) && decide (z ≤ e))",
        "",
        "theorem dot45_eq_dotList (a b : Vec45) : dot45 a b = dotList (vecAsList a) (vecAsList b) := by",
        "  rfl",
        "",
        "theorem absSum45_eq_absSumList (v : Vec45) : absSum45 v = absSumList (vecAsList v) := by",
        "  rfl",
        "",
        "theorem dot45_zero_left (y : Vec45) : dot45 zero45 y = 0 := by",
        "  dsimp [dot45, zero45]; simp",
        "",
        "theorem dot45_add (a b y : Vec45) : dot45 (add45 a b) y = dot45 a y + dot45 b y := by",
        "  dsimp [dot45, add45]; simp only [Int.add_mul]; ac_rfl",
        "",
        "theorem dot45_scale (c : Int) (a y : Vec45) : dot45 (scale45 c a) y = c * dot45 a y := by",
        "  dsimp [dot45, scale45]; simp only [Int.mul_add, Int.mul_assoc, Int.mul_zero]",
        "",
        "private theorem term_abs_bound (e d y : Int) (hlo : -e ≤ d) (hhi : d ≤ e) :",
        "    -(e * absInt y) ≤ d * y ∧ d * y ≤ e * absInt y := by",
        "  by_cases hy : 0 ≤ y",
        "  · have ha : absInt y = y := by simp [absInt, hy]",
        "    rw [ha]",
        "    have h1 : (-e) * y ≤ d * y := Int.mul_le_mul_of_nonneg_right hlo hy",
        "    have h2 : d * y ≤ e * y := Int.mul_le_mul_of_nonneg_right hhi hy",
        "    rw [Int.neg_mul] at h1",
        "    exact ⟨h1, h2⟩",
        "  · have hny : 0 ≤ -y := by omega",
        "    have ha : absInt y = -y := by simp [absInt, hy]",
        "    rw [ha]",
        "    have h1 : (-e) * (-y) ≤ d * (-y) := Int.mul_le_mul_of_nonneg_right hlo hny",
        "    have h2 : d * (-y) ≤ e * (-y) := Int.mul_le_mul_of_nonneg_right hhi hny",
        "    rw [Int.neg_mul_neg] at h1",
        "    simp only [Int.mul_neg] at *",
        "    exact ⟨by omega, by omega⟩",
        "",
        "private theorem absSumList_nonneg (ys : List Int) : 0 ≤ absSumList ys := by",
        "  induction ys with",
        "  | nil => simp [absSumList]",
        "  | cons y ys ih =>",
        "    simp only [absSumList]",
        "    by_cases hy : 0 ≤ y",
        "    · have : absInt y = y := by simp [absInt, hy]",
        "      omega",
        "    · have : absInt y = -y := by simp [absInt, hy]",
        "      omega",
        "",
        "private theorem dotList_pert_bound (e : Int) (ds ys : List Int) (he : 0 ≤ e)",
        "    (hb : ds.all (fun z => decide (-e ≤ z) && decide (z ≤ e)) = true) :",
        "    -(e * absSumList ys) ≤ dotList ds ys ∧ dotList ds ys ≤ e * absSumList ys := by",
        "  induction ds generalizing ys with",
        "  | nil =>",
        "    simp only [dotList]",
        "    have hnn : 0 ≤ e * absSumList ys := Int.mul_nonneg he (absSumList_nonneg ys)",
        "    exact ⟨by omega, hnn⟩",
        "  | cons d ds ih =>",
        "    cases ys with",
        "    | nil => simp [dotList, absSumList]",
        "    | cons y ys =>",
        "      simp only [List.all_cons, Bool.and_eq_true, decide_eq_true_eq] at hb",
        "      simp only [dotList, absSumList]",
        "      have hhd := term_abs_bound e d y hb.1.1 hb.1.2",
        "      have htl := ih ys hb.2",
        "      have hmul : e * (absInt y + absSumList ys) = e * absInt y + e * absSumList ys :=",
        "        Int.mul_add e (absInt y) (absSumList ys)",
        "      rw [hmul]",
        "      exact ⟨by omega, by omega⟩",
        "",
        "theorem dot45_pert_bound (e : Int) (d y : Vec45) (he : 0 ≤ e) (hb : vecBounded e d = true) :",
        "    -(e * absSum45 y) ≤ dot45 d y ∧ dot45 d y ≤ e * absSum45 y := by",
        "  rw [dot45_eq_dotList, absSum45_eq_absSumList]",
        "  exact dotList_pert_bound e (vecAsList d) (vecAsList y) he hb",
        "",
        "private theorem sq_nonneg (a : Int) : 0 ≤ a * a := by",
        "  by_cases h : 0 ≤ a",
        "  · exact Int.mul_nonneg h h",
        "  · have hneg : 0 ≤ -a := by omega",
        "    have heq : (-a) * (-a) = a * a := Int.neg_mul_neg a a",
        "    rw [← heq]; exact Int.mul_nonneg hneg hneg",
        "",
        "private theorem abs_bound_sq_le (a b : Int) (h1 : a ≤ b) (h2 : -a ≤ b) : a * a ≤ b * b := by",
        "  have hdiff : 0 ≤ (b - a) * (b + a) := Int.mul_nonneg (by omega) (by omega)",
        "  have hid : (b - a) * (b + a) = b * b - a * a := by",
        "    rw [Int.sub_mul, Int.mul_add, Int.mul_add]; have hc : a * b = b * a := Int.mul_comm a b; omega",
        "  omega",
        "",
        "private theorem le_of_sq_le_nonneg (a b : Int) (ha : 0 ≤ a) (hb : 0 ≤ b) (hsq : a * a ≤ b * b) : a ≤ b := by",
        "  by_cases h : a ≤ b",
        "  · exact h",
        "  · have hba : 1 ≤ a - b := by omega",
        "    have hab : 0 ≤ a + b := by omega",
        "    have hpos : 1 * (a + b) ≤ (a - b) * (a + b) := Int.mul_le_mul_of_nonneg_right hba hab",
        "    have hid : (a - b) * (a + b) = a * a - b * b := by",
        "      rw [Int.sub_mul, Int.mul_add, Int.mul_add]; have hc : b * a = a * b := Int.mul_comm b a; omega",
        "    rw [Int.one_mul, hid] at hpos",
        "    omega",
        "",
        "private theorem sum_add_ge_zero_of_sq_le (a b : Int) (ha : 0 ≤ a) (hsq : b * b ≤ a * a) : 0 ≤ a + b := by",
        "  by_cases hb : 0 ≤ b",
        "  · omega",
        "  · have hnb : 0 ≤ -b := by omega",
        "    have heq : (-b) * (-b) = b * b := Int.neg_mul_neg b b",
        "    have hnb_sq : (-b) * (-b) ≤ a * a := by rw [heq]; exact hsq",
        "    have hle := le_of_sq_le_nonneg (-b) a hnb ha hnb_sq",
        "    omega",
        "",
        "private theorem cs_2d_sq_le (v w x1 x2 : Int) :",
        "    (v * x1 + w * x2) * (v * x1 + w * x2) ≤ (v * v + w * w) * (x1 * x1 + x2 * x2) := by",
        "  have hnn : 0 ≤ (v * x2 - w * x1) * (v * x2 - w * x1) := sq_nonneg (v * x2 - w * x1)",
        "  have hid : (v * v + w * w) * (x1 * x1 + x2 * x2) - (v * x1 + w * x2) * (v * x1 + w * x2) =",
        "      (v * x2 - w * x1) * (v * x2 - w * x1) := by",
        "    simp only [Int.add_mul, Int.mul_add, Int.sub_mul, Int.mul_sub]",
        "    have h1 : (v * x1) * (w * x2) = v * w * x1 * x2 := by ac_rfl",
        "    have h2 : (w * x2) * (v * x1) = v * w * x1 * x2 := by ac_rfl",
        "    have h3 : (v * x2) * (w * x1) = v * w * x1 * x2 := by ac_rfl",
        "    have h4 : (w * x1) * (v * x2) = v * w * x1 * x2 := by ac_rfl",
        "    have h5 : (v * v) * (x1 * x1) = (v * x1) * (v * x1) := by ac_rfl",
        "    have h6 : (v * v) * (x2 * x2) = (v * x2) * (v * x2) := by ac_rfl",
        "    have h7 : (w * w) * (x1 * x1) = (w * x1) * (w * x1) := by ac_rfl",
        "    have h8 : (w * w) * (x2 * x2) = (w * x2) * (w * x2) := by ac_rfl",
        "    omega",
        "  omega",
        "",
        "theorem soc3_pairing_nonneg (u v w x0 x1 x2 : Int)",
        "    (hu : 0 ≤ u) (hx0 : 0 ≤ x0)",
        "    (hzu : v * v + w * w ≤ u * u)",
        "    (hxq : x1 * x1 + x2 * x2 ≤ x0 * x0) :",
        "    0 ≤ u * x0 + v * x1 + w * x2 := by",
        "  have hdot_sq : (v * x1 + w * x2) * (v * x1 + w * x2) ≤ (u * x0) * (u * x0) := by",
        "    have hcs := cs_2d_sq_le v w x1 x2",
        "    have hzw_nn : 0 ≤ v * v + w * w := by have hv := sq_nonneg v; have hw := sq_nonneg w; omega",
        "    have hx_nn : 0 ≤ x1 * x1 + x2 * x2 := by have h1 := sq_nonneg x1; have h2 := sq_nonneg x2; omega",
        "    have hstep1 : (v * v + w * w) * (x1 * x1 + x2 * x2) ≤ (u * u) * (x1 * x1 + x2 * x2) :=",
        "      Int.mul_le_mul_of_nonneg_right hzu hx_nn",
        "    have hstep2 : (u * u) * (x1 * x1 + x2 * x2) ≤ (u * u) * (x0 * x0) :=",
        "      Int.mul_le_mul_of_nonneg_left hxq (sq_nonneg u)",
        "    have hrearr : (u * u) * (x0 * x0) = (u * x0) * (u * x0) := by ac_rfl",
        "    omega",
        "  have hmain := sum_add_ge_zero_of_sq_le (u * x0) (v * x1 + w * x2) (Int.mul_nonneg hu hx0) hdot_sq",
        "  omega",
        "",
        "theorem soc3_ball_robust (u v w du dv dw du' dv' dw' : Int)",
        "    (hrob : 0 ≤ u - du)",
        "    (hquad : (absInt v + dv) * (absInt v + dv) + (absInt w + dw) * (absInt w + dw) ≤ (u - du) * (u - du))",
        "    (hdu1 : -du ≤ du') (_hdu2 : du' ≤ du)",
        "    (hdv1 : -dv ≤ dv') (hdv2 : dv' ≤ dv)",
        "    (hdw1 : -dw ≤ dw') (hdw2 : dw' ≤ dw) :",
        "    0 ≤ u + du' ∧ (v + dv') * (v + dv') + (w + dw') * (w + dw') ≤ (u + du') * (u + du') := by",
        "  have hu' : 0 ≤ u + du' := by omega",
        "  have hv_abs : -absInt v ≤ v ∧ v ≤ absInt v := by",
        "    by_cases hv : 0 ≤ v <;> simp [absInt, hv] <;> omega",
        "  have hw_abs : -absInt w ≤ w ∧ w ≤ absInt w := by",
        "    by_cases hw : 0 ≤ w <;> simp [absInt, hw] <;> omega",
        "  have hv_sq : (v + dv') * (v + dv') ≤ (absInt v + dv) * (absInt v + dv) :=",
        "    abs_bound_sq_le (v + dv') (absInt v + dv) (by omega) (by omega)",
        "  have hw_sq : (w + dw') * (w + dw') ≤ (absInt w + dw) * (absInt w + dw) :=",
        "    abs_bound_sq_le (w + dw') (absInt w + dw) (by omega) (by omega)",
        "  have hu_le : u - du ≤ u + du' := by omega",
        "  have hu_sq : (u - du) * (u - du) ≤ (u + du') * (u + du') := by",
        "    have h1 := Int.mul_le_mul_of_nonneg_right hu_le hrob",
        "    have h2 := Int.mul_le_mul_of_nonneg_left hu_le hu'",
        "    omega",
        "  exact ⟨hu', by omega⟩",
        "",
        "structure PsdCols where",
        "  colP : Vec45",
        "  colQ : Vec45",
        "  colR : Vec45",
        "",
        "structure Psd2Var where",
        "  p : Int",
        "  q : Int",
        "  r : Int",
        "",
        "def psd2Valid (v : Psd2Var) : Bool :=",
        "  decide (0 ≤ v.p + v.q) && decide ((2 * v.r) * (2 * v.r) ≤ 4 * (v.p * v.q))",
        "",
        "def psdColsBounded (e : Int) (d : PsdCols) : Bool :=",
        "  vecBounded e d.colP && vecBounded e d.colQ && vecBounded e d.colR",
        "",
        "def scBallCheck (y : Vec45) (d1 : Int) (c : Vec45) : Bool :=",
        "  decide (d1 ≤ dot45 c y)",
        "",
        "def psdBallCheck (y : Vec45) (d1 d2 : Int) (pc : PsdCols) : Bool :=",
        "  let gp := dot45 pc.colP y",
        "  let gq := dot45 pc.colQ y",
        "  let u := gp + gq",
        "  let v := gp - gq",
        "  let w := dot45 pc.colR y",
        "  let uRob := u - d2",
        "  let vRob := absInt v + d2",
        "  let wRob := absInt w + d1",
        "  decide (0 ≤ uRob) && decide (vRob * vRob + wRob * wRob ≤ uRob * uRob)",
        "",
        "def sumPertNn : List Int → List Vec45 → List Vec45 → Vec45",
        "  | x :: xs, c :: cs, d :: ds => add45 (scale45 x (add45 c d)) (sumPertNn xs cs ds)",
        "  | _, _, _ => zero45",
        "",
        "def sumPertPsd : List Psd2Var → List PsdCols → List PsdCols → Vec45",
        "  | v :: vs, pc :: pcs, pd :: pds =>",
        "      let t1 := scale45 v.p (add45 pc.colP pd.colP)",
        "      let t2 := scale45 v.q (add45 pc.colQ pd.colQ)",
        "      let t3 := scale45 v.r (add45 pc.colR pd.colR)",
        "      add45 (add45 (add45 t1 t2) t3) (sumPertPsd vs pcs pds)",
        "  | _, _, _ => zero45",
        "",
        "theorem dot45_sumPertNn_nonneg (xs : List Int) (cols dms : List Vec45) (y : Vec45) (eA : Int)",
        "    (heA : 0 ≤ eA)",
        "    (hx : xs.all (fun x => decide (0 ≤ x)) = true)",
        "    (hc : cols.all (scBallCheck y (eA * absSum45 y)) = true)",
        "    (hdm : dms.all (vecBounded eA) = true) :",
        "    0 ≤ dot45 (sumPertNn xs cols dms) y := by",
        "  induction xs generalizing cols dms with",
        "  | nil => simp [sumPertNn, dot45_zero_left]",
        "  | cons x xs ih =>",
        "    cases cols with",
        "    | nil => simp [sumPertNn, dot45_zero_left]",
        "    | cons c cs =>",
        "      cases dms with",
        "      | nil => simp [sumPertNn, dot45_zero_left]",
        "      | cons dm ds =>",
        "        simp only [List.all_cons, Bool.and_eq_true, scBallCheck, decide_eq_true_eq] at hx hc hdm",
        "        simp only [sumPertNn, dot45_add, dot45_scale]",
        "        have hbd := dot45_pert_bound eA dm y heA hdm.1",
        "        have hsum : 0 ≤ dot45 c y + dot45 dm y := by omega",
        "        have hhd : 0 ≤ x * (dot45 c y + dot45 dm y) := Int.mul_nonneg hx.1 hsum",
        "        have htl := ih cs ds hx.2 hc.2 hdm.2",
        "        omega",
        "",
        "private theorem psd2_lin_eq (a b c p q r : Int) :",
        "    (a + b) * (p + q) + (a - b) * (p - q) + c * (2 * r) = 2 * (p * a + q * b + r * c) := by",
        "  simp only [Int.add_mul, Int.mul_add, Int.sub_mul, Int.mul_sub]",
        "  have hc1 : a * p = p * a := Int.mul_comm a p",
        "  have hc2 : b * q = q * b := Int.mul_comm b q",
        "  have hc3 : c * (2 * r) = 2 * (r * c) := by ac_rfl",
        "  omega",
        "",
        "theorem dot45_sumPertPsd_double_nonneg (vs : List Psd2Var) (pcs pds : List PsdCols) (y : Vec45) (eA : Int)",
        "    (heA : 0 ≤ eA)",
        "    (hv : vs.all psd2Valid = true)",
        "    (hpc : pcs.all (psdBallCheck y (eA * absSum45 y) (2 * (eA * absSum45 y))) = true)",
        "    (hpd : pds.all (psdColsBounded eA) = true) :",
        "    0 ≤ 2 * dot45 (sumPertPsd vs pcs pds) y := by",
        "  induction vs generalizing pcs pds with",
        "  | nil => simp [sumPertPsd, dot45_zero_left]",
        "  | cons v vs ih =>",
        "    cases pcs with",
        "    | nil => simp [sumPertPsd, dot45_zero_left]",
        "    | cons pc pcs =>",
        "      cases pds with",
        "      | nil => simp [sumPertPsd, dot45_zero_left]",
        "      | cons pd pds =>",
        "        simp only [List.all_cons, Bool.and_eq_true] at hv hpc hpd",
        "        simp only [psd2Valid, Bool.and_eq_true, decide_eq_true_eq] at hv",
        "        simp only [psdBallCheck, Bool.and_eq_true, decide_eq_true_eq] at hpc",
        "        simp only [psdColsBounded, Bool.and_eq_true] at hpd",
        "        simp only [sumPertPsd, dot45_add, dot45_scale]",
        "        have hp := dot45_pert_bound eA pd.colP y heA hpd.1.1.1",
        "        have hq := dot45_pert_bound eA pd.colQ y heA hpd.1.1.2",
        "        have hr := dot45_pert_bound eA pd.colR y heA hpd.1.2",
        "        have hrob := soc3_ball_robust (dot45 pc.colP y + dot45 pc.colQ y) (dot45 pc.colP y - dot45 pc.colQ y)",
        "          (dot45 pc.colR y) (2 * (eA * absSum45 y)) (2 * (eA * absSum45 y)) (eA * absSum45 y)",
        "          (dot45 pd.colP y + dot45 pd.colQ y) (dot45 pd.colP y - dot45 pd.colQ y) (dot45 pd.colR y)",
        "          hpc.1.1 hpc.1.2 (by omega) (by omega) (by omega) (by omega) hr.1 hr.2",
        "        have hvq : (v.p - v.q) * (v.p - v.q) + (2 * v.r) * (2 * v.r) ≤ (v.p + v.q) * (v.p + v.q) := by",
        "          have hid : (v.p + v.q) * (v.p + v.q) - (v.p - v.q) * (v.p - v.q) = 4 * (v.p * v.q) := by",
        "            simp only [Int.add_mul, Int.mul_add, Int.sub_mul, Int.mul_sub]; have hc : v.q * v.p = v.p * v.q := Int.mul_comm v.q v.p; omega",
        "          omega",
        "        have hpair := soc3_pairing_nonneg",
        "          ((dot45 pc.colP y + dot45 pc.colQ y) + (dot45 pd.colP y + dot45 pd.colQ y))",
        "          ((dot45 pc.colP y - dot45 pc.colQ y) + (dot45 pd.colP y - dot45 pd.colQ y))",
        "          (dot45 pc.colR y + dot45 pd.colR y)",
        "          (v.p + v.q) (v.p - v.q) (2 * v.r) hrob.1 hv.1.1 hrob.2 hvq",
        "        have hlin := psd2_lin_eq (dot45 pc.colP y + dot45 pd.colP y) (dot45 pc.colQ y + dot45 pd.colQ y)",
        "          (dot45 pc.colR y + dot45 pd.colR y) v.p v.q v.r",
        "        have ha : (dot45 pc.colP y + dot45 pc.colQ y) + (dot45 pd.colP y + dot45 pd.colQ y) =",
        "            (dot45 pc.colP y + dot45 pd.colP y) + (dot45 pc.colQ y + dot45 pd.colQ y) := by omega",
        "        have hb : (dot45 pc.colP y - dot45 pc.colQ y) + (dot45 pd.colP y - dot45 pd.colQ y) =",
        "            (dot45 pc.colP y + dot45 pd.colP y) - (dot45 pc.colQ y + dot45 pd.colQ y) := by omega",
        "        rw [ha, hb] at hpair",
        "        have hhd : 0 ≤ 2 * (v.p * (dot45 pc.colP y + dot45 pd.colP y) + v.q * (dot45 pc.colQ y + dot45 pd.colQ y) + v.r * (dot45 pc.colR y + dot45 pd.colR y)) := by omega",
        "        have htl := ih pcs pds hv.2 hpc.2 hpd.2",
        "        omega",
        "",
        "theorem ball_robust_conic_farkas_infeasible",
        "    (y : Vec45) (cols_nn : List Vec45) (cols_psd : List PsdCols) (b_Z : Vec45) (eA eB : Int)",
        "    (heA : 1 ≤ eA) (heB : 1 ≤ eB)",
        "    (h_nn : cols_nn.all (scBallCheck y (eA * absSum45 y)) = true)",
        "    (h_psd : cols_psd.all (psdBallCheck y (eA * absSum45 y) (2 * (eA * absSum45 y))) = true)",
        "    (h_b : decide (dot45 b_Z y + eB * absSum45 y < 0) = true) :",
        "    ∀ (D : Int) (x_nn : List Int) (x_psd : List Psd2Var) (dm_nn : List Vec45) (dm_psd : List PsdCols) (db : Vec45),",
        "      1 ≤ D →",
        "      x_nn.all (fun x => decide (0 ≤ x)) = true →",
        "      x_psd.all psd2Valid = true →",
        "      dm_nn.all (vecBounded eA) = true →",
        "      dm_psd.all (psdColsBounded eA) = true →",
        "      vecBounded eB db = true →",
        "      add45 (sumPertNn x_nn cols_nn dm_nn) (sumPertPsd x_psd cols_psd dm_psd) = scale45 D (add45 b_Z db) →",
        "      False := by",
        "  intro D x_nn x_psd dm_nn dm_psd db hD hxn hxp hdn hdp hdb heq",
        "  have h0A : 0 ≤ eA := by omega",
        "  have h0B : 0 ≤ eB := by omega",
        "  have h1 := dot45_sumPertNn_nonneg x_nn cols_nn dm_nn y eA h0A hxn h_nn hdn",
        "  have h2 := dot45_sumPertPsd_double_nonneg x_psd cols_psd dm_psd y eA h0A hxp h_psd hdp",
        "  have hdb_b := dot45_pert_bound eB db y h0B hdb",
        "  simp only [decide_eq_true_eq] at h_b",
        "  have hdot := congrArg (fun v => dot45 v y) heq",
        "  rw [dot45_add, dot45_scale, dot45_add] at hdot",
        "  have hneg1 : 1 ≤ -(dot45 b_Z y + dot45 db y) := by omega",
        "  have hDnn : 0 ≤ D := by omega",
        "  have hmul1 : D * 1 ≤ D * (-(dot45 b_Z y + dot45 db y)) := Int.mul_le_mul_of_nonneg_left hneg1 hDnn",
        "  rw [Int.mul_one, Int.mul_neg] at hmul1",
        "  omega",
        "",
        "theorem all_append {α : Type} (p : α → Bool) (xs ys : List α)",
        "    (hx : xs.all p = true) (hy : ys.all p = true) : (xs ++ ys).all p = true := by",
        "  rw [List.all_append, hx, hy]; rfl",
        "",
    ]
    return lines


def _emit_chunk_tree_proof(exprs: List[str], thms: List[str]) -> Tuple[str, str]:
    """Fold list concatenations and proof terms as a balanced binary tree (log depth) without re-running decide."""
    if len(exprs) == 1:
        return exprs[0], thms[0]
    mid = len(exprs) // 2
    le, lt = _emit_chunk_tree_proof(exprs[:mid], thms[:mid])
    re, rt = _emit_chunk_tree_proof(exprs[mid:], thms[mid:])
    return f"({le} ++ {re})", f"(all_append _ ({le}) ({re}) ({lt}) ({rt}))"


def generate_and_verify() -> Dict[str, Any]:
    t0 = time.time()
    ctx = esr.build_context(R=6, p_max_f=0.995, mode=esr.MODE_COUPLED, n_m2=6, n_b=8, j_max_discrete=8)
    eq = esr.equilibrate_system(ctx)

    M_sc = eq["M_sc_s"]
    M_0p = eq["M_0p_s"]
    M_4p = eq["M_4p_s"]
    M_04 = eq["M_04_s"]
    n_sc, m = M_sc.shape
    n_cp = M_0p.shape[0]
    extra_neg1 = np.vstack([-eq["v_g0_s"], -eq["v_a3sq_s"]])

    # Solve both negative controls and +v_pole feasible Type II VS positive control
    s_neg1 = solve_max_margin_farkas(eq, -eq["v_pole_s"], extra_nn_rows=extra_neg1, ycap=1e6)
    s_neg2 = solve_max_margin_farkas(eq, eq["v_pole_s"] + 50.0 * eq["v_g0_s"], extra_nn_rows=None, ycap=1e6)
    g0_vs = 2.0 * float(mp.zeta(3))
    s_pos = solve_max_margin_farkas(eq, eq["v_pole_s"] + g0_vs * eq["v_g0_s"], extra_nn_rows=None, ycap=1e6)

    assert s_neg1["t_margin"] > 0.0 and s_neg1["min_sc"] > 0.0 and s_neg1["min_psd"] > 0.0
    assert s_neg2["status"] == "Solved" and s_neg2["t_margin"] > 0.0
    assert s_pos["status"] == "Solved" and s_pos["t_margin"] < 0.0, f"Positive VS control unexpectedly failed: {s_pos['t_margin']}"

    # Quantize matrices at S_A = 10^15 with exact Fraction error ceilings (G0-M2)
    (M_sc_Z, M_0p_Z, M_4p_Z, M_04_Z, ext_Z, b1_l, b2_l), eA_base, max_err_A = _quantize_matrix_and_exact_err(
        [M_sc, M_0p, M_4p, M_04, extra_neg1, s_neg1["b_n"], s_neg2["b_n"]], S_A
    )
    b1_Z = b1_l[0]
    b2_Z = b2_l[0]

    # Separate exact Fraction error ceilings per role too so we record exact table
    _, eA_mat, max_err_mat = _quantize_matrix_and_exact_err([M_sc, M_0p, M_4p, M_04, extra_neg1], S_A)
    _, eB_1, max_err_b1 = _quantize_matrix_and_exact_err([s_neg1["b_n"]], S_A)
    _, eB_2, max_err_b2 = _quantize_matrix_and_exact_err([s_neg2["b_n"]], S_A)
    eA_1 = max(eA_mat, eB_1)
    eA_2 = max(eA_mat, eB_2)

    # Quantize dual y normalized to max(|y|) = 1 at S_Y = 10^12
    y1_Z = [int(round(float(v) / s_neg1["y_max_abs"] * S_Y)) for v in s_neg1["y"]]
    y2_Z = [int(round(float(v) / s_neg2["y_max_abs"] * S_Y)) for v in s_neg2["y"]]

    # Exact Fraction checks on the unquantized raw float64 system
    raw1 = _verify_raw_fraction_dual("neg_wrong_sign_pole", np.vstack([M_sc, extra_neg1]), M_0p, M_4p, M_04, s_neg1["b_n"], y1_Z)
    raw2 = _verify_raw_fraction_dual("neg_outside_g0_50", M_sc, M_0p, M_4p, M_04, s_neg2["b_n"], y2_Z)

    # Build unified Lean file with shared matrix columns and both formally linked theorems -> False
    lines = build_lean_header()

    for i in range(n_sc):
        lines.append(f"def sc_{i} : Vec45 := {_vec45_lit(M_sc_Z[i])}")
    for i in range(2):
        lines.append(f"def ext_{i} : Vec45 := {_vec45_lit(ext_Z[i])}")
    for j in range(n_cp):
        lines.append(
            f"def psd_{j} : PsdCols := {{ colP := {_vec45_lit(M_0p_Z[j])}, colQ := {_vec45_lit(M_4p_Z[j])}, colR := {_vec45_lit(M_04_Z[j])} }}"
        )

    lines.append(f"def b_neg1 : Vec45 := {_vec45_lit(b1_Z)}")
    lines.append(f"def y_neg1 : Vec45 := {_vec45_lit(y1_Z)}")
    lines.append(f"def b_neg2 : Vec45 := {_vec45_lit(b2_Z)}")
    lines.append(f"def y_neg2 : Vec45 := {_vec45_lit(y2_Z)}")

    lines.append(f"def eA_neg1 : Int := {eA_1}")
    lines.append(f"def eB_neg1 : Int := {eB_1}")
    lines.append("def d1_neg1 : Int := eA_neg1 * absSum45 y_neg1")
    lines.append("def d2_neg1 : Int := 2 * d1_neg1")

    lines.append(f"def eA_neg2 : Int := {eA_2}")
    lines.append(f"def eB_neg2 : Int := {eB_2}")
    lines.append("def d1_neg2 : Int := eA_neg2 * absSum45 y_neg2")
    lines.append("def d2_neg2 : Int := 2 * d1_neg2")

    CHUNK_SC = 32
    CHUNK_PSD = 24

    # Shared list chunks for sc and psd
    sc_chunk_defs: List[str] = []
    for k0 in range(0, n_sc, CHUNK_SC):
        k1 = min(n_sc, k0 + CHUNK_SC)
        nm = f"scChunk_{k0}"
        items = ", ".join(f"sc_{i}" for i in range(k0, k1))
        lines.append(f"def {nm} : List Vec45 := [{items}]")
        sc_chunk_defs.append(nm)
    lines.append("def extChunk : List Vec45 := [ext_0, ext_1]")

    psd_chunk_defs: List[str] = []
    for j0 in range(0, n_cp, CHUNK_PSD):
        j1 = min(n_cp, j0 + CHUNK_PSD)
        nm = f"psdChunk_{j0}"
        items = ", ".join(f"psd_{j}" for j in range(j0, j1))
        lines.append(f"def {nm} : List PsdCols := [{items}]")
        psd_chunk_defs.append(nm)

    cert_cases = [
        ("neg_wrong_sign_pole", "y_neg1", "b_neg1", "eA_neg1", "eB_neg1", "d1_neg1", "d2_neg1", True),
        ("neg_outside_g0_50", "y_neg2", "b_neg2", "eA_neg2", "eB_neg2", "d1_neg2", "d2_neg2", False),
    ]
    summary_thms: List[str] = []
    for nm, y_n, b_n, ea_n, eb_n, d1_n, d2_n, has_ext in cert_cases:
        nn_thms: List[str] = []
        nn_exprs: List[str] = []
        for idx, cdef in enumerate(sc_chunk_defs):
            th = f"{nm}_sc_ok_{idx}"
            lines.append(f"theorem {th} : {cdef}.all (scBallCheck {y_n} {d1_n}) = true := by decide")
            nn_exprs.append(cdef)
            nn_thms.append(th)
        if has_ext:
            th_ext = f"{nm}_ext_ok"
            lines.append(f"theorem {th_ext} : extChunk.all (scBallCheck {y_n} {d1_n}) = true := by decide")
            nn_exprs.append("extChunk")
            nn_thms.append(th_ext)

        psd_thms: List[str] = []
        for idx, pdef in enumerate(psd_chunk_defs):
            th = f"{nm}_psd_ok_{idx}"
            lines.append(f"theorem {th} : {pdef}.all (psdBallCheck {y_n} {d1_n} {d2_n}) = true := by decide")
            psd_thms.append(th)

        th_eA = f"{nm}_eA_pos"
        th_eB = f"{nm}_eB_pos"
        th_b = f"{nm}_rhs_ok"
        lines.append(f"theorem {th_eA} : 1 ≤ {ea_n} := by decide")
        lines.append(f"theorem {th_eB} : 1 ≤ {eb_n} := by decide")
        lines.append(f"theorem {th_b} : decide (dot45 {b_n} {y_n} + {eb_n} * absSum45 {y_n} < 0) = true := by decide")

        nn_list_expr, nn_proof = _emit_chunk_tree_proof(nn_exprs, nn_thms)
        psd_list_expr, psd_proof = _emit_chunk_tree_proof(psd_chunk_defs, psd_thms)
        lines.append(f"def {nm}_cols_nn : List Vec45 := {nn_list_expr}")
        lines.append(f"def {nm}_cols_psd : List PsdCols := {psd_list_expr}")

        full_thm = f"{nm}_ball_infeasible"
        lines.extend(
            [
                f"theorem {full_thm} :",
                f"    ∀ (D : Int) (x_nn : List Int) (x_psd : List Psd2Var) (dm_nn : List Vec45) (dm_psd : List PsdCols) (db : Vec45),",
                f"      1 ≤ D →",
                f"      x_nn.all (fun x => decide (0 ≤ x)) = true →",
                f"      x_psd.all psd2Valid = true →",
                f"      dm_nn.all (vecBounded {ea_n}) = true →",
                f"      dm_psd.all (psdColsBounded {ea_n}) = true →",
                f"      vecBounded {eb_n} db = true →",
                f"      add45 (sumPertNn x_nn {nm}_cols_nn dm_nn) (sumPertPsd x_psd {nm}_cols_psd dm_psd) = scale45 D (add45 {b_n} db) →",
                f"      False :=",
                f"  ball_robust_conic_farkas_infeasible {y_n} {nm}_cols_nn {nm}_cols_psd {b_n} {ea_n} {eb_n} {th_eA} {th_eB}",
                f"    ({nn_proof})",
                f"    ({psd_proof})",
                f"    {th_b}",
                "",
            ]
        )
        summary_thms.append(full_thm)

    lines.append("end Wave14Farkas")
    lines.append("")
    for t in summary_thms:
        lines.append(f"#print axioms Wave14Farkas.{t}")

    lean_text = "\n".join(lines) + "\n"
    assert BANNED_TOKEN not in lean_text.lower(), "Banned token in Lean output"
    out_lean = HERE / "wave14_farkas_certified_4d_graviton.lean"
    out_lean.write_text(lean_text, encoding="utf-8")

    # Compile offline with ELAN_OFFLINE=1
    t_lean0 = time.time()
    proc = subprocess.run(
        [str(LEAN_BIN), str(out_lean)],
        capture_output=True,
        text=True,
        env=dict(os.environ, ELAN_OFFLINE="1"),
        check=False,
    )
    lean_dt = time.time() - t_lean0
    combined = proc.stdout + "\n" + proc.stderr
    assert proc.returncode == 0, f"Lean compile failed ({lean_dt:.2f}s):\n{combined[:1500]}"
    assert "warning:" not in combined.lower(), f"Lean warnings:\n{combined[:1000]}"
    assert "sorry" not in combined.lower() and "ofreducebool" not in combined.lower(), f"Forbidden axioms:\n{combined}"

    def _cert_metrics(
        s_res: Dict[str, Any],
        yZ: List[int],
        bZ: List[int],
        M_nn_arr: np.ndarray,
        eA_v: int,
        eB_v: int,
        max_eb: float,
        raw_info: Dict[str, Any],
        thm_name: str,
    ) -> Dict[str, Any]:
        y_np = np.array(yZ, dtype=object)
        y_l1 = int(sum(abs(v) for v in yZ))
        nn_Z = [[int(round(float(v) * S_A)) for v in row] for row in M_nn_arr]
        sc_vals = [sum(col[k] * yZ[k] for k in range(m)) for col in nn_Z]
        sc_safeties = [val / max(eA_v * y_l1, 1) for val in sc_vals]
        psd_safeties = []
        for j in range(n_cp):
            gp = sum(M_0p_Z[j][k] * yZ[k] for k in range(m))
            gq = sum(M_4p_Z[j][k] * yZ[k] for k in range(m))
            gr = sum(M_04_Z[j][k] * yZ[k] for k in range(m))
            d1 = eA_v * y_l1
            d2 = 2 * d1
            u_rob = (gp + gq) - d2
            v_rob = abs(gp - gq) + d2
            w_rob = abs(gr) + d1
            psd_safeties.append((u_rob - math.hypot(v_rob, w_rob)) / max(d2, 1))
        b_dot = sum(bZ[k] * yZ[k] for k in range(m))
        b_margin = eB_v * y_l1
        assert b_dot + b_margin < 0
        return {
            "clarabel_status": s_res["status"],
            "clarabel_t_margin": s_res["t_margin"],
            "n_nn": len(nn_Z),
            "n_psd": n_cp,
            "eA_int": eA_v,
            "eB_int": eB_v,
            "exact_max_frac_err_A": max_err_mat,
            "exact_max_frac_err_B": max_eb,
            "y_l1_str": str(y_l1),
            "b_dot_y_str": str(b_dot),
            "b_ball_margin_str": str(b_margin),
            "rhs_headroom_over_ball": abs(b_dot) / max(b_margin, 1),
            "min_sc_safety_over_ball": float(min(sc_safeties)),
            "min_psd_safety_over_ball": float(min(psd_safeties)),
            "raw_fraction_verified": raw_info,
            "lean_theorem": f"Wave14Farkas.{thm_name}",
        }

    payload = {
        "module": "export_hardened_farkas_wave14",
        "elapsed_sec": time.time() - t0,
        "lean_compile_sec": lean_dt,
        "S_A": S_A,
        "S_Y": S_Y,
        "system_dims": {"m": m, "n_sc": n_sc, "n_cp": n_cp},
        "positive_feasible_vs_control": {
            "status": s_pos["status"],
            "t_margin": s_pos["t_margin"],
            "min_sc": s_pos["min_sc"],
            "min_psd": s_pos["min_psd"],
            "primal_infeasible_certificate_exists": False,
        },
        "certificates": {
            "neg_wrong_sign_pole": _cert_metrics(
                s_neg1, y1_Z, b1_Z, np.vstack([M_sc, extra_neg1]), eA_1, eB_1, max_err_b1, raw1, "neg_wrong_sign_pole_ball_infeasible"
            ),
            "neg_outside_g0_50": _cert_metrics(
                s_neg2, y2_Z, b2_Z, M_sc, eA_2, eB_2, max_err_b2, raw2, "neg_outside_g0_50_ball_infeasible"
            ),
        },
        "lean_axioms_stdout": proc.stdout.strip(),
    }
    raw_json = json.dumps(payload, indent=2, allow_nan=False)
    assert BANNED_TOKEN not in raw_json.lower()
    (HERE / "hardened_farkas_results.json").write_text(raw_json + "\n", encoding="utf-8")
    return payload


if __name__ == "__main__":
    res = generate_and_verify()
    print(f"[Wave 14 Hardened Farkas PASS] total={res['elapsed_sec']:.2f}s, lean_compile={res['lean_compile_sec']:.2f}s")
    for k, v in res["certificates"].items():
        print(
            f"  {k}: nn={v['n_nn']}, psd={v['n_psd']}, eA={v['eA_int']}, eB={v['eB_int']}, "
            f"min_sc={v['min_sc_safety_over_ball']:.2e}, min_psd={v['min_psd_safety_over_ball']:.2e}, rhs={v['rhs_headroom_over_ball']:.2e}"
        )
    print(res["lean_axioms_stdout"])
