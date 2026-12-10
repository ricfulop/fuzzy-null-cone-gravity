"""Finite horizon matrices, root-of-unity boundary module, and cavity ablation."""
import math

import numpy as np

import cavity_principal as cavity
from trace_counting import c_log_rows, entropy_controls
from verdict import DESIGN


def root_module():
    q2 = 2*math.cos(math.pi/6)
    e = np.zeros((4,4), complex)
    e[1,2] = e[2,3] = math.sqrt(q2)
    return e, e.T, np.diag([0,1,0,-1])


def rotation(area):
    n = 2
    cell = cavity._dense_particle_a("f", n, cavity.p_of(area))
    d = cell["cl"]["dim"]
    # Wave 50 couples the two chiral coproducts into native Lorentz generators.
    terms = cavity._two_coproduct_terms(cell["hop"], cell["hop"])[:3]
    cols = [sum(c*np.kron(x[:, :2].toarray(), y[:, :2].toarray()) for c,x,y in g)[:, ::-1] for g in terms]
    sub = np.array([d+1,d,1,0])
    l, r, z = cols
    native = [l+1j*r, l-1j*r, z]

    # Source spin-0 and spin-1 coordinates in ordered product basis (++,+-,-+,--).
    e0,e1,e2,e3 = np.eye(4)
    cg = np.column_stack([(e1-e2)/math.sqrt(2),e0,(e1+e2)/math.sqrt(2),e3])
    boundary = cavity._build_uq_half_cell(4)
    t = boundary["basis"]
    ti = np.linalg.inv(t)
    isomorphism = t @ cg.T
    e,f,jz = root_module()
    er,fr,zr = (t @ g @ ti for g in (e,f,jz))
    q2 = 2*math.cos(math.pi/6)
    q_z = t @ np.diag([0,q2,0,-q2]) @ ti
    # Add [Jz]_q[Jz+1]_q to FE with [0]_q=0 and [1]_q=1.
    c_target = t @ np.diag([0,q2,q2,q2]) @ ti
    c_actual = fr @ er + t @ np.diag([0,q2,0,0]) @ ti

    # The transferred root module is a legitimate compact representation.
    # Compare independently with the actual native two-cell coproduct.
    root_on_product = [cg @ g @ cg.T for g in (e,f,jz)]
    norm = cavity._opnorm
    defect = [norm(isomorphism @ g[sub] - h @ isomorphism)
              for g,h in zip(native,(er,fr,zr))]
    mask = np.ones(d*d,dtype=bool)
    mask[sub] = False
    native_e,native_f,_ = [g[sub] for g in native]
    q_native_z = cg @ np.diag([0,q2,0,-q2]) @ cg.T
    return {
        "A":area, "root_comm_defect":norm(er@fr-fr@er-q_z),
        "casimir_defect":norm(c_actual-c_target),
        "intertwiner_defect":max(norm(isomorphism @ g - h @ isomorphism)
                                 for g,h in zip(root_on_product,(er,fr,zr))),
        "metric_pullback_defect":norm(isomorphism.conj().T @ boundary["G_q"] @ isomorphism-np.eye(4)),
        "native_comm_defect":norm(native_e@native_f-native_f@native_e-q_native_z),
        "native_intertwiner_defect":max(defect),
        "native_rotation_leakage":max(norm(g[mask]) for g in native),
        "native_q_angle": math.pi/cavity.p_of(area),
        "boundary_q_angle": math.pi/6,
    }


def run(scale):
    areas = DESIGN["areas"]
    dense, edge = [], {}
    for a in areas:
        comp = a in areas[:2]
        row = cavity._eval_p3d_area_worker((a,comp))
        edge[a] = row
        if comp:
            errors = row["dense_errors"]
            dense.append({"A":a, "errors":errors, "matrix_dims":row["matrix_dims"],
                          "max_error":max(errors), "compared":len(errors), "skipped":0})

    # Both sectors use one area grid. The clock term is area independent.
    trace = c_log_rows(areas)
    counting, page = [], []
    for w in (292,411):
        area_cell = scale["cell_area"][str(w)]
        counts = [cavity.n_cell_of_area(a/area_cell) for a in (areas[0]//2,*areas)]
        staircase = [abs(math.log2(y/x)-1) for x,y in zip(counts,counts[1:])]
        counting.append({"W":w,"c_log":trace["gc_mc_slopes"][0],"fixed_N":trace["gc_mc_slopes"][1],
                         "clock_offset":trace["clock_offset"],"rows":[
            {"A":a,"actual":r[0],"gc_minus_BH":r[1],"mc_minus_BH":r[2],"staircase_abs":abs(n*area_cell/a-1),
             "staircase_log_slope_abs":step,
             "cells":n,"uv_edge":edge[a]["uv_edge_full_comm_norm"]}
            for a,r,step,n in zip(areas,trace["rows"],staircase,counts[1:])]})
        full, _ = cavity._run_coupled_page_curve_for_species(w,area_cell,cell_cross_terms=True)
        control, _ = cavity._run_coupled_page_curve_for_species(w,area_cell,cell_cross_terms=False)
        ts = [[row["S_rad"] for row in r["trajectory"]] for r in (full,control)]
        norm = max(row["global_norm_err"] for r in (full,control) for row in r["trajectory"])
        page.append({"W":w,"full":ts[0],"control":ts[1],"norm_error":norm,
                     "hamiltonian_delta":full["cross_term_norm"],"full_model":full,"control_model":control,
                     "late_delta_step7":ts[0][7]-ts[1][7],"initial_energy_delta":full["E_cav_0"]-control["E_cav_0"]})
    e = entropy_controls()
    return {"dense":dense,"rotation":[rotation(a) for a in areas],"counting":counting,"page":page,
            "area_diagnostics":list(edge.values()), "theorem_a":cavity._compute_theorem_a_boundary(),
            "cavity":{"gsl":e["gsl"],"relative_entropy":e["kl"],"kms_error":e["kms_abs_residual"],"ssa":e["ssa"],
                      "continuous":cavity._run_continuous_ii1_gsl(),"entropy_controls":e}}
