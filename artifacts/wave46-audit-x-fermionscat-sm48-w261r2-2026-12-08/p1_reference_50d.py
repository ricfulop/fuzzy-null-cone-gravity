"""Probe 1 high-precision references (W46-XFERMIONSCAT).

1. Virasoro-Shapiro residues: exact rational closed forms against 80-digit limits (60 digits required).
2. Box Stieltjes kernel at the W45 points: W45 i_thr_complex / s_box_kernel (child-process replay)
   against 50-digit closed forms.
3. Smeared-UV principal values: W45 smeared_uv_reg_eval and heterotic deltas (child-process replay)
   on the W45 edge set and the extended edge set, against 50-digit references (W45 metric, threshold 1e-10).
4. alpha = 5.5 partial waves (hh_pp, hpsi_32, gpsi_12; both weights) at 50-digit working precision,
   compared with the committed W45 sample curves, with this lane's float evaluator, and with the float
   evaluator after substituting the W45 kernel formula (attribution).

The audited lane is never imported: W45 functions run only inside w45_child_replay.py as a child process.
Writes results/p1_reference_50d.json (no timings, no host paths).
"""
from __future__ import annotations

import argparse
import json
import math
import subprocess
import sys
import tempfile
from fractions import Fraction
from pathlib import Path

import mpmath as mp
import numpy as np

import w46_amp as A
import w46_mp as R
import w46_pw as PW

LANE = Path(__file__).resolve().parent
ROOT = LANE.parents[1]
GATE = json.loads((LANE / "design_gate.json").read_text(encoding="utf-8"))
W45 = ROOT / GATE["audited"]["lane_relpath"]
KIND45 = {"b": "mech_b_smooth", "c": "mech_c_hybrid"}
MECHS = {"mech_b_sm48_pole_free": "b", "mech_c_sm48_hybrid": "c"}
W45_ALPHAS = GATE["w45_declared_domain"]["p1_alphas"]
PV_THRESHOLD = 1e-10


def run_child(ops: list) -> list:
    with tempfile.TemporaryDirectory() as td:
        req = Path(td) / "req.json"
        out = Path(td) / "out.json"
        req.write_text(json.dumps(ops, allow_nan=False), encoding="utf-8")
        res = subprocess.run([sys.executable, "-I", "-B", str(LANE / "w45_child_replay.py"), str(W45), str(req), str(out)],
                             capture_output=True, text=True, check=False)
        if res.returncode != 0:
            raise RuntimeError("child replay failed: " + res.stderr[-400:])
        return json.loads(out.read_text(encoding="utf-8"))


def cplx(pair) -> complex:
    return complex(pair[0], pair[1])


def w45_metric(code: complex, exact) -> tuple[float, float]:
    """W45 metric (p1_chiral_5channel_smatrix.py:759-761): relative real part, and relative imaginary part
    when |Im exact| > 1e-20, else absolute imaginary error."""
    er, ei = float(exact.real), float(exact.imag)
    rel_re = abs(code.real - er) / max(abs(er), 1e-30)
    rel_im = abs(code.imag - ei) / max(abs(ei), 1e-30) if abs(ei) > 1e-20 else abs(code.imag - ei)
    return rel_re, rel_im


# ---------------------------------------------------------------------------
# 1. Residues to 60 digits
# ---------------------------------------------------------------------------
def residue_checks() -> dict:
    rows = []
    worst_rel = 0.0
    worst_zero_abs = 0.0
    thetas = GATE["probes"]["P1_rebuild"]["residues"]["theta_values"]
    levels = GATE["probes"]["P1_rebuild"]["residues"]["levels_n"]
    n_nodes = 256
    with mp.workdps(GATE["probes"]["P1_rebuild"]["residues"]["working_dps"]):
        # lim_{x->n} (n - x) V = -Res_{x=n} V, by the trapezoidal rule on |x - n| = 1/2 (nearest other
        # singularities at distance 1, so the contour error is about 2^-256; no cancellation near the pole)
        r0 = mp.mpf(1) / 2
        roots = [mp.expjpi(2 * mp.mpf(k) / n_nodes) for k in range(n_nodes)]
        for th_s in thetas:
            thq = Fraction(th_s)
            th = R.mpf_q(thq)
            for n in levels:
                prod = Fraction(1)
                for k in range(1, n):
                    prod *= (k - n * thq) ** 2
                ex_v = n * n * thq * (1 - thq) * prod / (math.factorial(n - 1) * math.factorial(n))
                ex_vxyz = prod / (math.factorial(n) ** 2)
                acc_v = mp.mpc(0)
                acc_vxyz = mp.mpc(0)
                for e in roots:
                    x = n + r0 * e
                    vv = R.V(x, -x * th, -x * (1 - th))
                    acc_v += vv * r0 * e
                    acc_vxyz += vv / (x * (-x * th) * (-x * (1 - th))) * r0 * e
                lim_v = -(acc_v / n_nodes)
                lim_vxyz = -(acc_vxyz / n_nodes)
                imag_part = max(abs(lim_v.imag), abs(lim_vxyz.imag))
                lim_v, lim_vxyz = lim_v.real, lim_vxyz.real
                row = {"theta": th_s, "n": n, "V_residue_exact": str(ex_v), "V_over_xyz_residue_exact": str(ex_vxyz),
                       "contour_imag_residual": float(imag_part)}
                for key, ex, lim in (("V", ex_v, lim_v), ("V_over_xyz", ex_vxyz, lim_vxyz)):
                    if ex == 0:
                        a = float(abs(lim))
                        worst_zero_abs = max(worst_zero_abs, a)
                        row[key + "_abs_err_at_zero"] = a
                    else:
                        rel = abs(lim - R.mpf_q(ex)) / abs(R.mpf_q(ex))
                        d = float(-mp.log10(rel)) if rel > 0 else 80.0
                        row[key + "_agreement_digits"] = round(min(d, 80.0), 2)
                        worst_rel = max(worst_rel, float(rel))
                rows.append(row)
    # W45 float implementations of the same residues (child replay), at float theta
    ops = [{"op": "residue", "n": n, "theta": [float(Fraction(t)) for t in thetas]} for n in levels]
    resp = run_child(ops)
    w45_worst = 0.0
    with mp.workdps(40):
        for n, r in zip(levels, resp):
            exs = []
            for j, th_s in enumerate(thetas):
                th = mp.mpf(float(Fraction(th_s)))  # the float theta W45 receives
                prod = mp.mpf(1)
                for k in range(1, n):
                    prod *= (k - n * th) ** 2
                exs.append((n * n * th * (1 - th) * prod / (mp.factorial(n - 1) * mp.factorial(n)),
                            prod / mp.factorial(n) ** 2, r["V"][j][0], r["V_over_stu"][j][0]))
            # errors relative to the largest residue of that level (zeros of the residue are float-shifted)
            sc_v = max(abs(e[0]) for e in exs)
            sc_x = max(abs(e[1]) for e in exs)
            for ev, ex_, gv, gx in exs:
                w45_worst = max(w45_worst, float(abs(mp.mpf(gv) - ev) / sc_v), float(abs(mp.mpf(gx) - ex_) / sc_x))
    min_digits = min(min(v for k, v in r.items() if k.endswith("_agreement_digits")) for r in rows
                     if any(k.endswith("_agreement_digits") for k in r))
    return {
        "rows": rows,
        "min_agreement_digits_nonzero": min_digits,
        "max_abs_at_exact_zero": worst_zero_abs,
        "required_digits": GATE["probes"]["P1_rebuild"]["residues"]["agreement_digits_required"],
        "closed_forms_certified_60_digits": bool(min_digits >= 60 and worst_zero_abs < 1e-60),
        "w45_float_residue_max_err_rel_to_level_max": w45_worst,
        "method": "trapezoidal contour |x - n| = 1/2 with 256 nodes at 80 digits; exact rational closed forms",
    }


# ---------------------------------------------------------------------------
# 2. Box kernel accuracy at the W45 points
# ---------------------------------------------------------------------------
def kernel_checks() -> dict:
    m_lam = float(Fraction(R.LAMBDA_SMG_GEV, R.M_P_GEV))
    m2 = m_lam * m_lam
    mu2 = (1e-6 * m_lam) ** 2
    a = 4.0 * mu2
    s_vals = [al * m2 for al in W45_ALPHAS]
    resp = run_child([{"op": "i_thr", "w": s_vals, "a": a}, {"op": "s_box", "w": s_vals, "a": a, "mb2": m2}])
    rows = []
    worst_w45 = 0.0
    worst_mine = 0.0
    with mp.workdps(50):
        for al, sv, ri, rs in zip(W45_ALPHAS, s_vals, resp[0]["values"], resp[1]["values"]):
            ex_i = R.I_thr(mp.mpf(sv), mp.mpf(a))
            ex_s = R.S_box(mp.mpf(sv), mp.mpf(a), mp.mpf(m2))
            mine = complex(A.I_thr(np.array([sv]), a)[0])
            e_i = float(abs(mp.mpc(*ri) - ex_i) / abs(ex_i))
            e_re = float(abs(ri[0] - ex_i.real) / abs(ex_i.real)) if ex_i.real != 0 else 0.0
            e_s = float(abs(mp.mpc(*rs) - ex_s) / abs(ex_s))
            e_m = float(abs(mp.mpc(mine.real, mine.imag) - ex_i) / abs(ex_i))
            worst_w45 = max(worst_w45, e_i, e_s)
            worst_mine = max(worst_mine, e_m)
            rows.append({"alpha": al, "s_over_a": float(mp.mpf(sv) / mp.mpf(a)),
                         "w45_I_thr_rel_err": e_i, "w45_I_thr_real_part_rel_err": e_re,
                         "w45_S_box_rel_err": e_s, "audit_float_I_thr_rel_err": e_m})
    return {"rows": rows, "w45_max_rel_err": worst_w45, "audit_float_max_rel_err": worst_mine,
            "w45_source": "p1_chiral_5channel_smatrix.py:186-189 (log((1+v)/(1-v)) with 1-v formed in float64)",
            "w45_claim": "p1_chiral_5channel_smatrix.py:148 docstring 'Exact Stieltjes transform'"}


# ---------------------------------------------------------------------------
# 3. PV edges
# ---------------------------------------------------------------------------
W45_EDGE_CASES = [  # p1_chiral_5channel_smatrix.py:731-742
    ("b", "1.0000001", 0.5), ("b", "0.9999999", 0.5), ("b", "2.0000001", 0.5), ("b", "1.9999999", 0.5),
    ("b", "4.0000001", 0.5), ("b", "3.0", 0.0), ("c", "0.8500001", 0.5), ("c", "2.5000001", 0.5),
    ("c", "1.7000001", 0.5), ("c", "3.0", 0.5),
]
W45_HET_CASES = [("1.7000001", 0.5), ("3.0", 0.5)]  # p1_chiral_5channel_smatrix.py:776-778 (theta = 0.25)


def extended_edges() -> list[tuple[str, float]]:
    out = []
    for kind in ("b", "c"):
        a, b = (1.0, 2.0) if kind == "b" else (0.85, 2.5)
        for n in (1, 2, 3, 7):
            for k in (3, 6, 9):
                out.append((kind, n * a * (1.0 + 10.0 ** -k)))
                out.append((kind, n * b * (1.0 - 10.0 ** -k)))
    return out


def pv_checks() -> dict:
    zs_ext = [-0.9, 0.0, 0.7]
    groups = []  # (label, kind, alpha, zs, het)
    for kind, al_s, z in W45_EDGE_CASES:
        groups.append(("w45_edge", kind, float(al_s), [z], False))
    for al_s, z in W45_HET_CASES:
        groups.append(("w45_het", "c", float(al_s), [z], True))
    for kind, al in extended_edges():
        groups.append(("extended", kind, al, zs_ext, kind == "c"))
    ops = []
    for _, kind, al, zs, het in groups:
        ops.append({"op": "smeared_uv", "alpha": al, "z": zs, "kind": KIND45[kind]})
        if het:
            ops.append({"op": "het_delta", "alpha": al, "z": zs, "kind": KIND45[kind], "beta0": 0.4})
    resp = iter(run_child(ops))
    rows = []
    with mp.workdps(50):
        for label, kind, al, zs, het in groups:
            r_uv = next(resp)
            r_het = next(resp) if het else None
            for j, z in enumerate(zs):
                th_f = 0.5 * (1.0 - z)
                ref, qerr = R.smeared(mp.mpf(al), mp.mpf(th_f), kind, mp.mpf(0.4) if het else 0)
                items = [("f_uv", cplx(r_uv["f_uv"][j]), ref["uv"])]
                if het:
                    items += [("d_pp", cplx(r_het["d_pp"][j]), ref["pp"]), ("d_pm", cplx(r_het["d_pm"][j]), ref["pm"])]
                for name, code, ex in items:
                    if label == "w45_het" and name == "f_uv":
                        continue
                    if label == "w45_edge" and name != "f_uv":
                        continue
                    rel_re, rel_im = w45_metric(code, ex)
                    mag = abs(code - complex(ex)) / max(float(abs(ex)), 1e-300)
                    rows.append({"set": label, "kind": kind, "alpha": al, "z": z, "quantity": name,
                                 "w45_metric": max(rel_re, rel_im), "w45_rel_re": rel_re, "w45_im_err": rel_im,
                                 "magnitude_rel_err": mag, "ref_quad_err": float(max(qerr.values()))})
    def mx(sel, key):
        vals = [r[key] for r in rows if sel(r)]
        return max(vals) if vals else 0.0
    ext_worst = mx(lambda r: r["set"] == "extended", "w45_metric")
    worst_row = max((r for r in rows if r["set"] == "extended"), key=lambda r: r["w45_metric"])
    return {
        "rows": rows,
        "w45_edge_set_max_w45_metric": mx(lambda r: r["set"] in ("w45_edge", "w45_het"), "w45_metric"),
        "extended_set_max_w45_metric": ext_worst,
        "extended_set_max_magnitude_rel_err": mx(lambda r: r["set"] == "extended", "magnitude_rel_err"),
        "extended_worst_row": worst_row,
        "max_reference_quad_err": mx(lambda r: True, "ref_quad_err"),
        "w45_pv_threshold": PV_THRESHOLD,
        "extended_exceeds_w45_threshold": bool(ext_worst > PV_THRESHOLD),
    }


# ---------------------------------------------------------------------------
# 4. alpha = 5.5 partial-wave reference
# ---------------------------------------------------------------------------
def q_nodes(q0, levels: tuple[int, int, int]) -> list:
    nb, nl, nk = levels
    nodes = []
    y1 = mp.log1p(mp.mpf("1e-6") / q0)
    npan = int(mp.ceil(y1 / mp.mpf("1.5")))
    xs, ws = R.gl_nodes(nb)
    for i in range(npan):
        lo, hi = y1 * i / npan, y1 * (i + 1) / npan
        h, c = (hi - lo) / 2, (hi + lo) / 2
        for x, w in zip(xs, ws):
            y = c + h * x
            nodes.append((q0 * mp.expm1(y), q0 * mp.exp(y) * h * w))
    l0, l1 = mp.log(mp.mpf("1e-6")), mp.log(mp.mpf("0.05"))
    npan = int(mp.ceil((l1 - l0) / mp.mpf("0.5")))
    xs, ws = R.gl_nodes(nl)
    for i in range(npan):
        lo, hi = l0 + (l1 - l0) * i / npan, l0 + (l1 - l0) * (i + 1) / npan
        h, c = (hi - lo) / 2, (hi + lo) / 2
        for x, w in zip(xs, ws):
            q = mp.exp(c + h * x)
            nodes.append((q, q * h * w))
    xs, ws = R.gl_nodes(nk)
    for i in range(18):
        lo, hi = mp.mpf("0.05") + mp.mpf("0.025") * i, mp.mpf("0.05") + mp.mpf("0.025") * (i + 1)
        h, c = (hi - lo) / 2, (hi + lo) / 2
        for x, w in zip(xs, ws):
            nodes.append((c + h * x, h * w))
    return nodes


def pw_reference(kind: str, c_box: float, cheb_ns=(112, 136), levels=((24, 24, 32), (32, 32, 48))) -> dict:
    """Complex T_J for hh_pp (J = 0..40 even), hpsi_32 (2J = 3..59), gpsi_12 lane prefactor (2J = 1..59)."""
    with mp.workdps(50):
        m2 = R.mpf_q(R.m2_exact())
        mu2 = mp.mpf("1e-12") * m2
        alpha = mp.mpf(11) / 2
        s = alpha * m2
        a_box = 4 * mu2
        cb = mp.mpf(c_box)

        def fuv(th):
            with mp.workdps(60):
                out, _ = R.smeared(alpha, th, kind, 0)
            return out["uv"]

        cheb = [R.Cheb(fuv, n) for n in cheb_ns]
        i_mb = R.I_thr(-m2, a_box).real

        def sbox_neg(w):
            return (m2 / (w + m2)) * (R.I_thr(w, a_box).real - i_mb)

        s_s = R.S_box(s, a_box, m2)
        q0 = mu2 / s
        results = []
        for lev, cidx in ((0, 1), (1, 1), (1, 0)):
            acc_hh = [mp.mpc(0)] * 21
            acc_hp = [mp.mpc(0)] * 29
            acc_gp = [mp.mpc(0)] * 30
            for side in (0, 1):
                for q, wq in q_nodes(q0, levels[lev]):
                    th, omt = (q, 1 - q) if side == 0 else (1 - q, q)
                    fd = cheb[cidx](th)
                    v = 1 + alpha ** 3 * th * omt * fd
                    t, u = -s * th, -s * omt
                    f_pole = 1 / ((s - mu2) * (t - mu2) * (u - mu2))
                    st, su = sbox_neg(t), sbox_neg(u)
                    f_box = cb * (s_s * (st + su) + st * su)
                    f = f_pole + fd / m2 ** 3 + f_box * v
                    z = omt - th
                    base = wq * s ** 4 * f
                    p_prev, p_cur = mp.mpf(1), z
                    leg = [p_prev, p_cur]
                    for n in range(2, 41):
                        p_prev, p_cur = p_cur, ((2 * n - 1) * z * p_cur - (n - 1) * p_prev) / n
                        leg.append(p_cur)
                    for i in range(21):
                        acc_hh[i] += base * leg[2 * i]
                    fb = base * omt ** 3
                    j3 = R.jacobi_0b_table(28, 3, z)
                    j1 = R.jacobi_0b_table(29, 1, z)
                    for i in range(29):
                        acc_hp[i] += fb * j3[i]
                    for i in range(30):
                        acc_gp[i] += fb * j1[i]
            n_id = 1 / (32 * mp.pi)
            n_di = 1 / (16 * mp.pi)
            results.append({"hh": [n_id * x for x in acc_hh], "hpsi": [n_di * x for x in acc_hp],
                            "gpsi12": [n_di * x for x in acc_gp]})
        ref = results[1]
        err = {}
        for key in ref:
            scale = max(abs(x) for x in ref[key])
            quad = max(abs(a - b) for a, b in zip(results[0][key], ref[key])) / scale
            interp = max(abs(a - b) for a, b in zip(results[2][key], ref[key])) / scale
            err[key] = {"quadrature_rel": float(quad), "interpolation_rel": float(interp)}
        return {"T": ref, "err": err, "S_box_s": s_s}


def float_partial_waves(mech: str, sbox_s=None) -> dict:
    cfg = A.MECH[mech]
    m2 = A.m2_of(A.LAMBDA_SMG_GEV)
    th, omt, wz = PW.make_grid(5.5, 1)
    amps = PW.channel_amplitudes(5.5, th, omt, m2, cfg, "lane", n_node=32, sbox_s=sbox_s)
    tabs = PW.d_tables(th, omt)
    lin = PW.block_matrices(amps, wz, tabs, "lin")
    box = PW.block_matrices(amps, wz, tabs, "box")

    def get(blk, tjs):
        return [complex(lin[blk][tj][0, 0] + box[blk][tj][0, 0]) for tj in tjs]
    return {"hh": get("hh_pp", [2 * J for J in range(0, 41, 2)]), "hpsi": get("hpsi_32", list(range(3, 60, 2))),
            "gpsi12": get("gpsi_12", list(range(1, 60, 2)))}


def w45_formula_sbox_s(alpha: float) -> complex:
    """S_box(s) with the W45 kernel formula transcribed from p1_chiral_5channel_smatrix.py:186-189 and
    :194-201 (float64, for attribution only)."""
    m_lam = float(Fraction(R.LAMBDA_SMG_GEV, R.M_P_GEV))
    m2 = m_lam * m_lam
    mu2 = (1e-6 * m_lam) ** 2
    a = 4.0 * mu2
    s = alpha * m2
    v = math.sqrt(1.0 - a / s)
    i_s = complex((2.0 - v * math.log((1.0 + v) / max(1.0 - v, 1e-300))) / s, math.pi * v / s)
    i_mb = complex(A.I_thr(np.array([-m2]), a)[0]).real
    return (m2 / (s + m2)) * (i_s - i_mb)


def pw_checks(fast: bool) -> dict:
    w45 = json.loads((W45 / "results" / "p1_chiral_5channel_smatrix.json").read_text(encoding="utf-8"))
    qd_claim = {m: w45["mechanisms"][m]["quadrature_doubling_128_vs_256"] for m in MECHS}
    out = {}
    for mech, kind in MECHS.items():
        cheb_ns, levels = ((64, 80), ((16, 16, 24), (20, 20, 32))) if fast else ((112, 136), ((24, 24, 32), (32, 32, 48)))
        ref = pw_reference(kind, A.MECH[mech]["c_box"], cheb_ns, levels)
        T = ref["T"]
        samp = w45["mechanisms"][mech]["sample_alpha55_curves"]
        mine = float_partial_waves(mech)
        attrib = float_partial_waves(mech, sbox_s=w45_formula_sbox_s(5.5))
        rec = {"reference_error_estimate": ref["err"]}
        comps = [("hh_pp_im_T_J0_40", "hh", "im", 21), ("hh_pp_nl_eig_J0_40", "hh", "nl", 21),
                 ("hpsi_beta3_im_T", "hpsi", "im", 29), ("hpsi_beta3_nl_eig", "hpsi", "nl", 29),
                 ("gpsi_12_im_T", "gpsi12", "im", 30)]
        for skey, tkey, part, cnt in comps:
            refv = [(x.imag if part == "im" else x.imag - abs(x) ** 2) for x in T[tkey][:cnt]]
            w45v = samp[skey][:cnt]
            minev = [(x.imag if part == "im" else x.imag - abs(x) ** 2) for x in mine[tkey][:cnt]]
            attv = [(x.imag if part == "im" else x.imag - abs(x) ** 2) for x in attrib[tkey][:cnt]]
            maxabs_T = max(abs(x) for x in T[tkey][:min(cnt, 16) if tkey == "hh" else cnt])
            rel = [float(abs(mp.mpf(a) - b) / abs(b)) for a, b in zip(w45v, refv)]
            rec[skey] = {
                "w45_vs_ref_max_rel": max(rel),
                "w45_vs_ref_max_abs_over_max_abs_T": float(max(abs(mp.mpf(a) - b) for a, b in zip(w45v[:16] if tkey == "hh" else w45v, refv)) / maxabs_T),
                "audit_float_vs_ref_max_rel": max(float(abs(mp.mpf(a) - b) / abs(b)) for a, b in zip(minev, refv)),
                "attribution_float_with_w45_kernel_vs_w45_max_rel": max(abs(a - b) / abs(b) for a, b in zip(attv, w45v)),
                "ref_first_values": [mp.nstr(x, 30) for x in refv[:3]],
            }
        claim = {"hh_pp_im_T_J0_40": qd_claim[mech]["hh_pp_max_rel_diff"], "hpsi_beta3_im_T": qd_claim[mech]["hpsi_beta3_max_rel_diff"]}
        rec["w45_claimed_doubling_error"] = claim
        rec["exceeds_10x_claim"] = {k: bool(rec[k]["w45_vs_ref_max_abs_over_max_abs_T"] > 10.0 * v) for k, v in claim.items()}
        rec["S_box_s_ref"] = [mp.nstr(ref["S_box_s"].real, 25), mp.nstr(ref["S_box_s"].imag, 25)]
        out[mech] = rec
    return out


def main() -> int:
    ap = argparse.ArgumentParser()
    ap.add_argument("--fast", action="store_true", help="lower reference resolution (smoke test only)")
    ap.add_argument("--out", default=str(LANE / "results" / "p1_reference_50d.json"))
    args = ap.parse_args()
    doc = {
        "schema_version": "w46_xfermionscat_p1_reference_50d_v1",
        "audited_commit": GATE["audited"]["final_commit"],
        "residues": residue_checks(),
        "box_kernel": kernel_checks(),
        "pv_edges": pv_checks(),
        "alpha55_partial_waves": pw_checks(args.fast),
    }
    Path(args.out).write_text(json.dumps(doc, indent=1, sort_keys=True, allow_nan=False) + "\n", encoding="utf-8")
    print(json.dumps({"residue_min_digits": doc["residues"]["min_agreement_digits_nonzero"],
                      "kernel_w45_max": doc["box_kernel"]["w45_max_rel_err"],
                      "pv_ext_max": doc["pv_edges"]["extended_set_max_w45_metric"],
                      "pw": {m: {k: v for k, v in r.items() if k in ("exceeds_10x_claim", "reference_error_estimate")}
                             for m, r in doc["alpha55_partial_waves"].items()}}, indent=1))
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
