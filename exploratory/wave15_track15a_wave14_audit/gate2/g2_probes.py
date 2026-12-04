"""Wave 15 Track 15A: independent adversarial probes of Wave 14 Gate 2 (commit 285d3e7).

Nothing is imported from the audited folder.  The only audited inputs read
are the published separator y and integer certificate data in
certificate_results.json and the generated Lean file, both read as data from a
`git archive` extraction (path given on the command line or via G2_SRC).

Writes gate2_probe_results.json next to this file.
"""

import json
import os
import re
import sys
import time
from fractions import Fraction as F
from pathlib import Path

import numpy as np
from scipy.optimize import linprog
from scipy.sparse import csc_matrix, eye, hstack

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE))
import g2_arcs as A            # noqa: E402
import g2_exact_feasible as X  # noqa: E402
import g2_joint as G           # noqa: E402
import g2_kernels as K         # noqa: E402

SRC = Path(sys.argv[1] if len(sys.argv) > 1 else os.environ["G2_SRC"])
cert = json.loads((SRC / "certificate_results.json").read_text())
S = cert["scale"]
Y = {k: np.array([float(F(v)) for v in c["y"]]) for k, c in cert["bounds"].items()}
y4 = Y["refine4"]
out = {"audited_commit": "285d3e7a674d27415b352fa88989df91f90cade2", "timings_sec": {},
       "published_y_refine4": cert["bounds"]["refine4"]["y"]}
T = time.time()

# ---------------------------------------------------------------- reproduction
p, w = K.p_quadrature()
phi = K.smearing_matrix(p, w)
src = A.b3_reference_moments(phi, p, K.LAM)
b11 = sum(src.values())
V11 = K.contact_rows(phi, p)
repro = {"y_identical_across_grids": all(np.array_equal(Y["refine4"], v) for v in Y.values()),
         "y_L1": float(np.abs(y4).sum()),
         "y_dot_contacts_dense_quadrature": [float(v) for v in y4 @ V11],
         "y_dot_contacts_exact_on_published_floats": "checked by the audited exporter only; contacts are polynomial moments, so any Gauss rule of sufficient order gives the same values",
         "y_dot_b_pieces": {k: float(y4 @ v) for k, v in src.items()},
         "y_dot_b_total": float(y4 @ b11), "published_b_over_S": cert["bounds"]["refine4"]["b"] / S,
         "published_shifts": cert["bounds"]["refine4"]["shifts"]}
lean = (SRC / "wave14_gate2_no_go.lean").read_text()
for fac in (1, 4, 8):
    c = cert["bounds"][f"refine{fac}"]
    x, dx = K.mass_grid(fac)
    spins = K.spin_set(fac)
    jm = max(spins)
    L = K.same_helicity_rows(x, jm, phi, p) @ y4
    O = K.opposite_helicity_rows(x, jm, phi, p) @ y4
    sc, scc, b0, b1, bc = [], [], [], [], []
    for j in spins:
        cj = K.cap(j, dx, x)
        if j < 4:
            if j % 2 == 0:
                sc.append(L[j]); scc.append(cj)
        elif j % 2:
            sc.append(O[j]); scc.append(cj)
        else:
            b0.append(L[j]); b1.append(O[j]); bc.append(cj)
    a_m = np.concatenate(sc + b0 + b1)
    c_m = np.concatenate(scc + bc + bc)
    a_p = np.array(c["a"], float) / S
    c_p = np.array(c["c"], float) / S
    kept = re.findall(r"def refine%d_chunk_\d+ : List \(Int × Int\) := \[(.*?)\]" % fac, lean)
    lean_pairs = [tuple(map(int, m)) for chunk in kept for m in re.findall(r"\((-?\d+),(-?\d+)\)", chunk)]
    pub_kept = [(a, cc) for a, cc in zip(c["a"], c["c"]) if a < c["eA"]]
    budget_m = float(np.sum(np.maximum(0, -a_m) * c_m))
    repro[f"refine{fac}"] = {
        "rows": int(len(a_m)), "published_rows": len(c["a"]),
        "max_abs_a_independent_minus_published": float(np.max(np.abs(a_m - a_p))),
        "max_rel_cap_difference": float(np.max(np.abs(c_m - c_p) / c_p)),
        "caps_rounded_outward": bool(np.all(c_p >= c_m * (1 - 1e-15))),
        "independent_cap_budget": budget_m,
        "published_lower_over_S2": c["lower"] / S ** 2,
        "independent_margin_no_ball": float(-(y4 @ b11) - budget_m),
        "published_margin_with_ball": c["margin"],
        "lean_kept_rows_equal_published_kept_rows": lean_pairs == pub_kept,
        "lean_kept_rows": len(lean_pairs),
        "negative_rows": int(np.sum(a_m < 0)),
        "min_a": float(a_m.min()),
    }
out["reproduction"] = repro
out["timings_sec"]["reproduction"] = time.time() - T

# ------------------------------------------------ published separator, complete spin sum
T = time.time()
spin_probe = {}
for fac, jmax in ((4, 600), (8, 300)):
    x, dx = K.mass_grid(fac)
    aL = np.zeros((jmax + 1, len(x)))
    aO = np.zeros((jmax + 1, len(x)))
    for i0 in range(0, len(x), 8):
        sl = slice(i0, i0 + 8)
        aL[:, sl] = K.same_helicity_rows(x[sl], jmax, phi, p) @ y4
        aO[:, sl] = K.opposite_helicity_rows(x[sl], jmax, phi, p) @ y4
    J = np.arange(jmax + 1)
    caps = K.cap(J[:, None], dx[None, :], x[None, :])
    perJ = (np.where((J % 2 == 0)[:, None], np.maximum(0, -aL) * caps, 0).sum(1)
            + np.where((J >= 4)[:, None], np.maximum(0, -aO) * caps, 0).sum(1))
    cum = np.cumsum(perJ)
    margin0 = float(-(y4 @ b11))
    first_fail = int(np.argmax(cum > margin0)) if np.any(cum > margin0) else None
    spin_probe[f"refine{fac}"] = {
        "jmax_probed": jmax, "max_spin_in_published_grid": max(K.spin_set(fac)),
        "deficit_minus_budget_needed": margin0,
        "cumulative_budget": {str(j): float(cum[j]) for j in (48, 81, 96, 110, 115, 120, 125, 130, 140, 150, 200, 300, 500, 600) if j <= jmax},
        "first_cutoff_where_published_separator_fails": first_fail,
        "worst_single_spin": int(np.argmax(perJ)), "worst_single_spin_budget": float(perJ.max()),
        "x1_same_helicity_a_at_J": {str(j): float(aL[j, 0]) for j in (80, 96, 110, 120, 130, 150, 200) if j <= jmax},
    }
    if fac == 4:
        np.savetxt(HERE / "gate2_spin_budget_4x.csv", np.c_[J, perJ, cum], delimiter=",",
                   header="J,adverse_cap_budget_at_J,cumulative_budget", comments="", fmt="%.10g")
out["published_separator_complete_spin_sum"] = spin_probe
# cf3 point-evaluation dominance at the failing spins (x = 1)
xr = np.array([1.0])
rows = K.same_helicity_rows(xr, 200, phi, p)[:, 0, :]
out["published_separator_complete_spin_sum"]["x1_decomposition"] = {
    str(j): {"smeared_B3_part": float(rows[j, :9] @ y4[:9]), "cf3_part": float(rows[j, 9] * y4[9]),
             "cf5_part": float(rows[j, 10] * y4[10]), "P_J_reference": float(K.legendre_stack(1 - 2 * K.Q0, j)[j])}
    for j in (96, 120, 130, 150, 200)}
out["timings_sec"]["spin_probe"] = time.time() - T

# ------------------------------------------------ best 11-row separator after spin completion (LP)
T = time.time()


def cols11(fac, jcut):
    x, dx = K.mass_grid(fac)
    spins = K.spin_set(fac) if jcut is None else list(range(jcut + 1))
    jm = max(spins)
    L = K.same_helicity_rows(x, jm, phi, p)
    O = K.opposite_helicity_rows(x, jm, phi, p)
    cs, cc = [], []
    for j in spins:
        cj = K.cap(j, dx, x)
        if j % 2 == 0:
            cs.append(L[j]); cc.append(cj)
        if j >= 4:
            cs.append(O[j]); cc.append(cj)
    return np.vstack(cs), np.concatenate(cc)


def refit(Acols, caps):
    n, m = Acols.shape[1], len(caps)
    sc = 1 / np.abs(b11).max()
    res = linprog(np.r_[b11 * sc, caps * sc], A_ub=hstack([csc_matrix(-Acols), -eye(m)], format="csc"),
                  b_ub=np.zeros(m), A_eq=np.c_[V11.T, np.zeros((V11.shape[1], m))], b_eq=np.zeros(V11.shape[1]),
                  bounds=[(-1, 1)] * n + [(0, None)] * m, method="highs")
    yy = res.x[:n]
    l1 = np.abs(yy).sum()
    if l1 < 1e-12:
        return 0.0, True
    yy = yy / l1
    return float(-(yy @ b11) - np.sum(np.maximum(0, -(Acols @ yy)) * caps)), False


lp = {}
for jcut in (None, 96, 110, 120, 125, 130, 140, 150, 200):
    Ac, cc = cols11(4, jcut)
    m, zero = refit(Ac, cc)
    lp["published_spins" if jcut is None else f"all_J_le_{jcut}"] = {"best_margin": m, "optimum_is_y_equal_0": zero,
                                                                    "columns": int(len(cc))}
out["best_capped_B3_separator_4x"] = lp
out["timings_sec"]["lp_refit"] = time.time() - T

# ------------------------------------------------ full joint phase-I vs spin cutoff (independent SDP)
T = time.time()
joint = {}
for fac, jcut, extra in ((1, None, ()), (1, 110, ()), (1, 120, ()), (1, 130, ()), (1, 140, ()), (1, 150, ()),
                         (4, None, ()), (4, None, tuple(range(97, 151)))):
    s = G.build(fac, jcut, n_lin=200, prule="gate2", extra_spins=extra)
    res, *_ = G.phase1(s, sum(s["src"].values()))
    key = f"{fac}x_" + ("published_spins" if jcut is None else f"all_J_le_{jcut}") + ("_plus_97_150" if extra else "")
    joint[key] = dict(res, max_spin=s["max_spin"], n_spins=s["n_spins"])
out["joint_phase1_vs_spin_cutoff"] = joint
out["timings_sec"]["joint"] = time.time() - T

# ------------------------------------------------ exact rational feasible points
T = time.time()
exact = {}
for label, kw in (
        ("1x_all_J_le_150_gate2_rule", dict(fac=1, jcut=150, prule="gate2")),
        ("1x_all_J_le_150_dense_rule", dict(fac=1, jcut=150, prule="dense")),
        ("4x_published_spins_plus_97_150", dict(fac=4, jcut=None, prule="gate2", extra_spins=range(97, 151))),
        ("8x_published_spins_plus_97_150", dict(fac=8, jcut=None, prule="gate2", extra_spins=range(97, 151))),
        ("H2_4x_q0_4e-4_published_spins", dict(fac=4, jcut=None, prule="gate2", q0=4e-4)),
        ("H2_8x_q0_4e-4_published_spins", dict(fac=8, jcut=None, prule="gate2", q0=4e-4)),
        ("H1_4x_soft_dressed_g0_g4_published_spins", dict(fac=4, jcut=None, prule="gate2", dressed=True,
                                                          free=("g0", "g2", "g3", "g4"))),
        ("H1_8x_soft_dressed_g0_g4_published_spins", dict(fac=8, jcut=None, prule="gate2", dressed=True,
                                                          free=("g0", "g2", "g3", "g4"))),
        ("control_4x_published_spins_matched", dict(fac=4, jcut=None, prule="gate2"))):
    t0 = time.time()
    try:
        r = X.certify(verbose=False, **kw)
    except ZeroDivisionError as exc:
        r = dict(ok=False, reason=str(exc))
    r["seconds"] = time.time() - t0
    exact[label] = r
    print(label, r.get("ok"), r.get("phase1", {}).get("phase1") if isinstance(r.get("phase1"), dict) else None, flush=True)
out["exact_feasible_points"] = exact
out["timings_sec"]["exact"] = time.time() - T

(HERE / "gate2_probe_results.json").write_text(json.dumps(out, indent=2, allow_nan=False, default=float) + "\n")
print("done", out["timings_sec"])
