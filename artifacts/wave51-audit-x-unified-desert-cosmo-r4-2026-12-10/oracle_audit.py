"""Probe B oracle part (Wave 51 Track 10 audit): pure-gauge coefficients and dense two-loop oracle.

Independent side (this lane): dense_oracle.py (exact rational b_i, b_ij from own group theory;
colour-explicit LWX two-loop betas; own field layout, generators and coupling tensors).
Object under test (audited lane, called only, never used inside the recomputation):
tensor_rge.PhaseEngine.eval_betas (both include_relevant variants), flow.run_flow_at_md and
flow._lower_base_flow (central trajectory knots), and the audited RNG draw order of
tensor_rge.verify_engine_against_mv_oracle (regenerated from the engine's own index lists).

Writes results/parts/b_oracle.json. Run from the repository root:
    python3 exploratory/wave51_audit_x_unified_desert_cosmo_r4/oracle_audit.py
"""
from __future__ import annotations

from fractions import Fraction
import importlib.util
import json
import math
from pathlib import Path
import sys

import numpy as np

LANE = Path(__file__).resolve().parent
REPO = LANE.parents[1]
R4 = REPO / "exploratory" / "wave51_unified_desert_cosmo_r4"
OUT = LANE / "results" / "parts" / "b_oracle.json"
BASELINE = "13da79c2f7c572b31acecbc4225a4e1188e9d71d"

LANE_SEED = 51_10_2026          # this lane's own random points
N_LANE_POINTS = 3
KNOT_FRACTIONS = (0.1, 0.5, 0.9)
GAUGE_POINTS = (                # (g1^2, g2^2, g3^2) probes for coefficient extraction
    (1.0, 0.25, 0.36), (0.49, 1.0, 0.64), (0.81, 0.16, 1.0), (0.25, 0.49, 0.81), (0.64, 0.81, 0.25),
)
SHARED_MODULE_NAMES = ("verdict", "assemble", "lean_check")
SIG = 3                          # significant digits kept for noise-level error metrics


def _load_dense_oracle():
    spec = importlib.util.spec_from_file_location("lane_dense_oracle", LANE / "dense_oracle.py")
    mod = importlib.util.module_from_spec(spec)
    sys.modules["lane_dense_oracle"] = mod
    spec.loader.exec_module(mod)
    return mod


do = _load_dense_oracle()


def _import_audited(name: str):
    """Import one audited module (object under test) without leaving the audited directory on sys.path
    or replacing a different module that already owns a shared name (the lane's own verdict.py,
    assemble.py and lean_check.py share file names with audited modules)."""
    saved_path = list(sys.path)
    saved = {n: sys.modules.pop(n, None) for n in SHARED_MODULE_NAMES}
    try:
        sys.path.insert(0, str(R4))
        mod = importlib.import_module(name)
    finally:
        sys.path[:] = saved_path
        for n, m in saved.items():       # audited modules keep their own references to what they imported
            if m is None:
                sys.modules.pop(n, None)
            else:
                sys.modules[n] = m
    assert Path(mod.__file__).resolve().parent == R4, name
    return mod


def load_tr():
    return _import_audited("tensor_rge")


def load_r4():
    tr = load_tr()
    fw = _import_audited("flow")
    return tr, fw


def rnd(v: float) -> float:
    return float(f"{float(v):.{SIG}e}")


def rel_err(eng: np.ndarray, orc: np.ndarray) -> float:
    """max_i |eng_i - orc_i| / max(1e-3, max_i |orc_i|)  (measurement definition)."""
    if eng.size == 0:
        return 0.0
    return float(np.max(np.abs(eng - orc)) / max(1e-3, float(np.max(np.abs(orc)))))


# ---------------------------------------------------------------------------
# 1. Pure-gauge coefficients
# ---------------------------------------------------------------------------
def extract_engine_gauge(tr, key: tuple, include_relevant: bool) -> tuple[np.ndarray, np.ndarray, float]:
    eng = tr.get_engine(key, include_relevant=include_relevant)
    rows1, rows2, rhs1, rhs2 = [], [], [], []
    for sq in GAUGE_POINTS:
        g = np.sqrt(np.array(sq))
        x = np.zeros(tr.NSTATE)
        x[0:3] = g
        b1, b2 = eng.eval_betas(x)
        rows1.append(b1[:3] / g ** 3)
        rhs2.append(b2[:3] / g ** 3)
        rows2.append(np.array(sq))
    b1_vals = np.array(rows1)                               # each row should equal (b_1, b_2, b_3)
    A = np.array(rows2)
    B2 = np.zeros((3, 3))
    fit_res = float(np.max(np.abs(b1_vals - b1_vals.mean(axis=0))))
    for k in range(3):
        y = np.array([r[k] for r in rhs2])
        coef, *_ = np.linalg.lstsq(A, y, rcond=None)
        B2[k] = coef
        fit_res = max(fit_res, float(np.max(np.abs(A @ coef - y))))
    return b1_vals.mean(axis=0), B2, fit_res


def gauge_audit(tr) -> tuple[float, float, dict]:
    err1 = err2 = 0.0
    diag = {}
    for ph, key in do.PHASES.items():
        b1x, b2x = do.exact_gauge_coefficients(key)
        e1 = np.array([float(v) for v in b1x])
        e2 = np.array([[float(v) for v in row] for row in b2x])
        rec = {"exact_b1": [str(v) for v in b1x], "exact_b2": [[str(v) for v in row] for row in b2x]}
        for variant in (True, False):
            b1e, b2e, fres = extract_engine_gauge(tr, key, variant)
            d1 = float(np.max(np.abs(b1e - e1)))
            d2 = float(np.max(np.abs(b2e - e2)))
            err1, err2 = max(err1, d1), max(err2, d2)
            rec[f"engine_include_relevant_{variant}"] = {
                "b1_max_abs_err": rnd(d1), "b2_max_abs_err": rnd(d2), "polynomial_fit_residual": rnd(fres),
            }
        # report-only: the engine's stored group-theory attributes and this lane's dense numeric values
        eng = tr.get_engine(key, include_relevant=True)
        rec["engine_attr_b1_max_abs_err"] = rnd(np.max(np.abs(np.array(eng.b1) - e1)))
        rec["engine_attr_b2_max_abs_err"] = rnd(np.max(np.abs(np.array(eng.b2) - e2)))
        m = do.DenseModel(key)
        dn1, dn2 = [], []
        for sq in GAUGE_POINTS:
            g = np.sqrt(np.array(sq))
            raw = do.lwx_betas(m, g, np.zeros((m.ns, m.nf, m.nf), complex), np.zeros((m.ne,) * 4))
            dn1.append(raw["g1"] / g ** 3)
            dn2.append(raw["g2"] / g ** 3 - e2 @ np.array(sq))
        rec["dense_oracle_vs_exact_max_abs"] = rnd(max(np.max(np.abs(np.array(dn1) - e1)), np.max(np.abs(dn2))))
        diag[ph] = rec
    return err1, err2, diag


# ---------------------------------------------------------------------------
# 2. Points
# ---------------------------------------------------------------------------
def r4_seed_point(tr, key: tuple, seed: int) -> np.ndarray:
    """Regenerate the audited oracle-check point: same generator, same draw order, engine's own index lists."""
    eng = tr.get_engine(key, include_relevant=True)
    rng = np.random.default_rng(seed)
    x = np.zeros(tr.NSTATE)
    x[0], x[1], x[2] = rng.uniform(0.35, 0.9, size=3)
    for ix in eng.active_yuk_ix:
        x[ix] = float(rng.uniform(-0.35, 0.35))
    for ix in eng.sc_op_ix:
        x[ix] = float(rng.uniform(-0.25, 0.25))
    return x


def lane_points(tr, key: tuple, phase_index: int) -> list[np.ndarray]:
    """This lane's own random points in physical ranges (dimensionful couplings in arbitrary units)."""
    m = do.DenseModel(key)
    rng = np.random.default_rng([LANE_SEED, phase_index])
    pts = []
    for _ in range(N_LANE_POINTS):
        x = np.zeros(tr.NSTATE)
        x[0] = rng.uniform(0.45, 0.62)
        x[1] = rng.uniform(0.48, 0.66)
        x[2] = rng.uniform(0.50, 1.22)
        for n in m.yuk_names:
            x[tr.IX[n]] = rng.uniform(0.40, 1.00) if n == "yt" else rng.uniform(-0.35, 0.35)
        for n in m.sc_names:
            if n in ("lH", "lS", "lPQ", "lP1", "lP2"):
                x[tr.IX[n]] = rng.uniform(0.0, 0.30)
            elif n in do.STATE_QUART:
                x[tr.IX[n]] = rng.uniform(-0.20, 0.20)
            else:
                x[tr.IX[n]] = rng.uniform(-1.0, 1.0)
        pts.append(x)
    return pts


def central_knots(tr, fw, evidence: dict) -> dict[str, list[tuple[str, np.ndarray]]]:
    """Knots on the audited central trajectory (include_relevant=True flow at the archived central M_D)."""
    phase_of = {v: k for k, v in do.PHASES.items()}
    cp = evidence["rge"]["central_point"]
    params = evidence["parameters"]
    m_d = float(cp["M_D"])
    t_vl = math.log(min(m_d, float(cp["M_Q"]), float(params["M_Phi1"]),
                        math.sqrt(2.0 * float(params["lambda_PQ"])) * float(params["f_a"])))
    base = fw._lower_base_flow(0, 0, 0, True, 1e-10)
    # same call as the audited central solve at its root (dense output, 1e17 GeV checkpoint)
    upper = fw.run_flow_at_md((0, 0, 0), m_d, include_relevant=True, checkpoint_t=math.log(1.0e17))
    out: dict[str, list[tuple[str, np.ndarray]]] = {}
    segs = [(sol, ph, float(sol.t[0]), min(float(sol.t[-1]), t_vl)) for sol, ph in base.segments
            if float(sol.t[0]) < t_vl]
    segs += [(sol, ph, float(sol.t[0]), float(sol.t[-1])) for sol, ph in upper.segments]
    for sol, ph, t0, t1 in segs:
        label = phase_of[tuple(ph)]
        for f in KNOT_FRACTIONS:
            t = t0 + f * (t1 - t0)
            out.setdefault(label, []).append((f"central_knot_mu_{math.exp(t):.4e}_GeV", np.asarray(sol.sol(t), float)))
    return out


# ---------------------------------------------------------------------------
# 3. Comparison
# ---------------------------------------------------------------------------
def compare_point(tr, model, key: tuple, x: np.ndarray, *, drop: frozenset = frozenset()) -> dict:
    state = dict(zip(tr.NAMES, map(float, x)))
    orc = do.oracle_state_betas(model, state, drop=drop)
    rel_names = [n for n in do.STATE_RELEVANT if n in model.sc_names]
    rec = {"closure": {k: rnd(v) for k, v in orc["closure"].items()}}
    worst = {}
    for variant in (True, False):
        eng = tr.get_engine(key, include_relevant=variant)
        b1, b2 = eng.eval_betas(x)
        for loop, b in ((1, b1), (2, b2)):
            o_vec = np.array([orc[f"beta{loop}"].get(n, 0.0) for n in do.DIMLESS])
            e_vec = np.array([b[tr.IX[n]] for n in do.DIMLESS])
            err = rel_err(e_vec, o_vec)
            i = int(np.argmax(np.abs(e_vec - o_vec)))
            rec[f"err{loop}_include_relevant_{variant}"] = err
            worst[f"{loop}_{variant}"] = do.DIMLESS[i]
            if variant and rel_names:
                o_r = np.array([orc[f"beta{loop}"][n] for n in rel_names])
                e_r = np.array([b[tr.IX[n]] for n in rel_names])
                rec[f"relevant_err{loop}"] = rel_err(e_r, o_r)
    rec["err1"] = max(rec["err1_include_relevant_True"], rec["err1_include_relevant_False"])
    rec["err2"] = max(rec["err2_include_relevant_True"], rec["err2_include_relevant_False"])
    rec["worst_component"] = worst
    rec["_orc"] = orc
    return rec


def stored_vector_check(tr, key: tuple, x: np.ndarray, stored: dict, orc: dict) -> dict:
    eng = tr.get_engine(key, include_relevant=True)
    b1, b2 = eng.eval_betas(x)
    names = stored["active_coupling_names"]
    regen = max(
        max(abs(b1[tr.IX[n]] - v) for n, v in zip(names, stored["engine_beta_1loop"])),
        max(abs(b2[tr.IX[n]] - v) for n, v in zip(names, stored["engine_beta_2loop"])),
    )
    out = {"regenerated_engine_vs_stored_engine_max_abs": rnd(regen)}
    for loop in (1, 2):
        dim = [i for i, n in enumerate(names) if n in do.DIMLESS]
        rel = [i for i, n in enumerate(names) if n in do.STATE_RELEVANT]
        s_orc = np.array(stored[f"oracle_beta_{loop}loop"])
        mine = np.array([orc[f"beta{loop}"].get(n, 0.0) for n in names])
        out[f"lane_oracle_vs_stored_oracle_{loop}loop_dimless_rel"] = rnd(rel_err(s_orc[dim], mine[dim]))
        if rel:
            out[f"lane_oracle_vs_stored_oracle_{loop}loop_relevant_rel"] = rnd(rel_err(s_orc[rel], mine[rel]))
    return out


def sm_textbook_validation(n_points: int = 4) -> dict:
    m = do.DenseModel(do.PHASES["SM"])
    rng = np.random.default_rng([LANE_SEED, 99])
    worst = 0.0
    for _ in range(n_points):
        st = {
            "g1": rng.uniform(0.4, 0.7), "g2": rng.uniform(0.5, 0.7), "g3": rng.uniform(0.6, 1.2),
            "yt": rng.uniform(0.5, 1.0), "d11": rng.uniform(-0.3, 0.3), "ytau": rng.uniform(-0.3, 0.3),
            "lH": rng.uniform(0.05, 0.3),
        }
        o = do.oracle_state_betas(m, st)
        ref = do.sm_reference(st["g1"], st["g2"], st["g3"], st["yt"], st["d11"], st["ytau"], st["lH"])
        for loop in (1, 2):
            for n, v in ref[f"beta{loop}"].items():
                worst = max(worst, abs(o[f"beta{loop}"][n] - v) / abs(v))
    return {
        "reference": "Buttazzo et al. arXiv:1307.3536 appendix B eqs. (96)-(103), two-loop parts",
        "couplings": ["g1", "g2", "g3", "yt", "yb(d11)", "ytau", "lambda_H"],
        "points": n_points,
        "max_rel_err": rnd(worst),
        "passes_1e-12": bool(worst <= 1e-12),
    }


def mutation_controls(tr, key: tuple, x: np.ndarray, base_err2: float) -> dict:
    """Drop one two-loop term class from the lane oracle: the engine-vs-oracle error must jump above 1e-10."""
    model = do.DenseModel(key)
    per = {}
    for term in do.Y2_TERMS + do.Q2_TERMS + do.G2_TERMS:
        rec = compare_point(tr, model, key, x, drop=frozenset({term}))
        per[term] = rnd(rec["err2"])
    vals = list(per.values())
    return {
        "point": "lane_random_0",
        "unmutated_err2": rnd(base_err2),
        "per_term_err2_when_dropped": per,
        "min_err2_when_dropped": rnd(min(vals)),
        "terms_not_detected_above_1e-10": sorted(k for k, v in per.items() if v <= 1e-10),
    }


def portal_check(tr) -> dict:
    """Fermion-determinant portal identity beta1(lHPQ) = -12 yPQ^2 yD1^2 (report-only)."""
    key = do.PHASES["FULL_UV"]
    m = do.DenseModel(key)
    st = {"yPQ": 0.15, "d12": 0.25}
    o = do.oracle_state_betas(m, st)
    x = np.zeros(tr.NSTATE)
    x[tr.IX["yPQ"]], x[tr.IX["d12"]] = 0.15, 0.25
    b1, _ = tr.get_engine(key, include_relevant=True).eval_betas(x)
    expected = -12.0 * 0.15 ** 2 * 0.25 ** 2
    return {
        "state": "FULL_UV, yPQ = 0.15, d12 = yD1 = 0.25, all other couplings zero",
        "minus_12_yPQ2_yD12": float(f"{expected:.12e}"),
        "lane_oracle_rel_dev": rnd(abs(o["beta1"]["lHPQ"] - expected) / abs(expected)),
        "engine_rel_dev": rnd(abs(b1[tr.IX["lHPQ"]] - expected) / abs(expected)),
    }


def run() -> dict:
    tr, fw = load_r4()
    evidence = json.loads((R4 / "results" / "evidence.json").read_text())
    stored = evidence["rge"]["two_loop_coverage_manifest"]["oracle_phase_vectors"]

    gb1, gb2, gauge_diag = gauge_audit(tr)
    knots = central_knots(tr, fw, evidence)

    per_phase = {}
    max1 = max2 = 0.0
    counts = {}
    closure_max: dict[str, float] = {}
    relevant_max = {"1": 0.0, "2": 0.0}
    mut = None
    for idx, (ph, key) in enumerate(do.PHASES.items()):
        model = do.DenseModel(key)
        pts: list[tuple[str, np.ndarray]] = [(f"r4_seed_{100 + idx}", r4_seed_point(tr, key, 100 + idx))]
        if ph == "FULL_UV":
            pts.append(("r4_seed_77", r4_seed_point(tr, key, 77)))
        pts += [(f"lane_random_{i}", x) for i, x in enumerate(lane_points(tr, key, idx))]
        pts += knots.get(ph, [])
        recs = {}
        for label, x in pts:
            rec = compare_point(tr, model, key, x)
            orc = rec.pop("_orc")
            if label == f"r4_seed_{100 + idx}":
                rec["stored_vectors"] = stored_vector_check(tr, key, x, stored[ph], orc)
            if ph == "FULL_UV" and label == "lane_random_0":
                mut = mutation_controls(tr, key, x, rec["err2"])
            max1, max2 = max(max1, rec["err1"]), max(max2, rec["err2"])
            for ck, cv in rec["closure"].items():
                closure_max[ck] = max(closure_max.get(ck, 0.0), cv)
            for loop in ("1", "2"):
                relevant_max[loop] = max(relevant_max[loop], rec.get(f"relevant_err{loop}", 0.0))
            recs[label] = {k: (rnd(v) if isinstance(v, float) else v) for k, v in rec.items()}
        counts[ph] = len(recs)
        per_phase[ph] = {
            "key_hasS_nD_nQ_hasPQ_hasPhi1_hasPhi2": list(key),
            "n_scalars_real": model.ns, "n_weyl_components": model.nf,
            "n_yukawa_couplings": len(model.yuk_names), "n_scalar_operators": len(model.sc_names),
            "points": recs,
        }

    measurements = {
        "B_gauge_b1_max_abs_err": rnd(gb1),
        "B_gauge_b2_max_abs_err": rnd(gb2),
        "B_oracle_1loop_max_rel_err": rnd(max1),
        "B_oracle_2loop_max_rel_err": rnd(max2),
        "I_oracle_phases_covered": int(sum(1 for c in counts.values() if c >= 1)),
        "I_oracle_points_per_phase_min": int(min(counts.values())),
    }
    diagnostics = {
        "independence": (
            "Independent: dense_oracle.py (own group theory, exact Fractions for b_i/b_ij, own field layout, "
            "own real-scalar generators, Yukawa tensors from the written operators, quartic tensors by exact "
            "polarisation of the written potential, LWX hep-ph/0211440v3 eqs. 30-61 with Sec. VI rules). "
            "Audited (called only): tensor_rge.PhaseEngine.eval_betas (include_relevant True and False), "
            "flow._lower_base_flow and flow.run_flow_at_md for trajectory knots, and the audited RNG draw order "
            "for its seed points."
        ),
        "measurement_reading": (
            "err = max_i |b_eng_i - b_orc_i| / max(1e-3, max_i |b_orc_i|) over all 52 dimensionless state "
            "components (oracle value 0 for couplings absent in the phase), separately for one and two loops; "
            "per point the larger of the two engine variants (include_relevant True/False) enters the max. "
            "Gauge coefficients are extracted from the engine at zero Yukawa and quartic couplings: b_i as the "
            "mean of beta1_i/g_i^3 and b_ij by a float64 least-squares fit of beta2_i/g_i^3 against g_j^2 over "
            "five gauge points (both variants; fit residual reported), so B_gauge_b2_max_abs_err carries "
            "extraction rounding of order 1e-13; error metrics are kept to 3 significant digits."
        ),
        "sm_textbook_validation": sm_textbook_validation(),
        "gauge": gauge_diag,
        "points_per_phase": counts,
        "per_phase": per_phase,
        "lane_oracle_closure_max_rel_residual": {
            "values": {k: rnd(v) for k, v in sorted(closure_max.items())},
            "note": "part of each LWX beta tensor outside the audited coupling basis, relative to the tensor's "
                    "largest entry in the same class (Yukawa; quartic entries; entries with dummy legs)",
        },
        "relevant_couplings_report_only_max_rel_err": {k: rnd(v) for k, v in relevant_max.items()},
        "mutation_controls_FULL_UV": mut,
        "fermion_determinant_portal": portal_check(tr),
        "central_trajectory": {
            "M_D_GeV": float(evidence["rge"]["central_point"]["M_D"]),
            "knot_fractions_per_segment": list(KNOT_FRACTIONS),
            "phases_on_trajectory": sorted(knots.keys()),
            "note": "SM_S_2D is not on the central trajectory (M_Phi1 < M_D); covered by seed and lane points.",
        },
        "lane_seed": LANE_SEED,
    }
    return {
        "schema": 1,
        "baseline": BASELINE,
        "producer": "oracle_audit.py",
        "measurements": measurements,
        "diagnostics": diagnostics,
    }


def main() -> None:
    res = run()
    OUT.parent.mkdir(parents=True, exist_ok=True)
    OUT.write_text(json.dumps(res, indent=2, sort_keys=True, allow_nan=False) + "\n")
    print(json.dumps(res["measurements"], indent=2, sort_keys=True))


if __name__ == "__main__":
    main()
