"""H1-R3 horizon evidence: area-scaled cavity rows plus the checks retained from R2.

Retained from R2 unchanged: zero-skip sparse-versus-dense comparisons at A = 2^21 and
2^22, Verlinde plus Gamma-clock log coefficient above the canonical A_min, Theorem A
UV-edge and staircase diagnostics, and the cavity entropy controls. The paired Page
ablation (cell cross terms on/off) now runs twice per species sector: with R2's fixed
level k = 4 (a control that must reproduce R2) and with the area-scaled level
k = p_cell - 2 of the same Principal3D horizon cell. R2's Page construction takes the
Principal3D cell eigenbasis from LAPACK although the cell spectrum is exactly twofold
degenerate, so its trajectories depend on the LAPACK build; page_canonical_basis repeats
every branch with the degeneracy resolved by L_z and fixed phases (platform independent).
"""
import math

import cavity_principal as cavity
import h1_cavity
from trace_counting import c_log_rows, entropy_controls
from verdict import DESIGN

H1 = DESIGN["h1"]


def area_scaled_level(w):
    return max(H1["page_p_floor"], int(H1["cell_area"][str(w)] // 4) + 2) - 2


def page_branch(w, area_cell, variant, canonical=False):
    level = 4 if variant == "fixed_k4" else area_scaled_level(w)
    full, _ = cavity._run_coupled_page_curve_for_species(w, area_cell, cell_cross_terms=True, level_k=level,
                                                         canonical_basis=canonical)
    control, _ = cavity._run_coupled_page_curve_for_species(w, area_cell, cell_cross_terms=False, level_k=level,
                                                            canonical_basis=canonical)
    ts = [[row["S_rad"] for row in r["trajectory"]] for r in (full, control)]
    norm = max(row["global_norm_err"] for r in (full, control) for row in r["trajectory"])
    return {"W": w, "variant": variant, "level_k": level, "full": ts[0], "control": ts[1], "norm_error": norm,
            "hamiltonian_delta": full["cross_term_norm"], "full_model": full, "control_model": control,
            "ablation_max": max(abs(x - y) for x, y in zip(ts[0][1:-1], ts[1][1:-1])),
            "late_delta_step7": ts[0][7] - ts[1][7], "initial_energy_delta": full["E_cav_0"] - control["E_cav_0"]}


def run(scale):
    areas = H1["areas"]
    dense, edge = [], {}
    for a in areas:
        compare = a in H1["dense_areas"]
        row = cavity._eval_p3d_area_worker((a, compare))
        edge[a] = row
        if compare:
            errors = row["dense_errors"]
            dense.append({"A": a, "errors": errors, "matrix_dims": row["matrix_dims"],
                          "max_error": max(errors), "compared": len(errors), "skipped": 0})

    trace = c_log_rows(areas)
    counting, page, canonical = [], [], []
    for w in (292, 411):
        area_cell = scale["cell_area"][str(w)]
        counts = [cavity.n_cell_of_area(a / area_cell) for a in (areas[0] // 2, *areas)]
        staircase = [abs(math.log2(y / x) - 1) for x, y in zip(counts, counts[1:])]
        counting.append({"W": w, "c_log": trace["gc_mc_slopes"][0], "fixed_N": trace["gc_mc_slopes"][1],
                         "clock_offset": trace["clock_offset"], "rows": [
            {"A": a, "actual": r[0], "gc_minus_BH": r[1], "mc_minus_BH": r[2],
             "staircase_abs": abs(n * area_cell / a - 1), "staircase_log_slope_abs": step,
             "cells": n, "uv_edge": edge[a]["uv_edge_full_comm_norm"]}
            for a, r, step, n in zip(areas, trace["rows"], staircase, counts[1:])]})
        for variant in ("area_scaled", "fixed_k4"):
            page.append(page_branch(w, area_cell, variant))
            branch = page_branch(w, area_cell, variant, canonical=True)
            canonical.append({k: branch[k] for k in ("W", "variant", "level_k", "full", "control", "norm_error",
                                                     "hamiltonian_delta", "ablation_max")})
    e = entropy_controls()
    return {
        "rotation": h1_cavity.rows(H1["rotation_exponents"]),
        "dense": dense, "counting": counting, "page": page, "page_canonical_basis": canonical,
        "area_diagnostics": list(edge.values()),
        "theorem_a": cavity._compute_theorem_a_boundary(),
        "cavity": {"gsl": e["gsl"], "relative_entropy": e["kl"], "kms_error": e["kms_abs_residual"], "ssa": e["ssa"],
                   "continuous_k4": cavity._run_continuous_ii1_gsl(4),
                   "continuous_area_scaled_411": cavity._run_continuous_ii1_gsl(area_scaled_level(411)),
                   "entropy_controls": e},
    }
