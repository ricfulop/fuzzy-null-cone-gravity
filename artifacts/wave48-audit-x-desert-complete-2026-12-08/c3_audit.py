"""W48-XDESERT Probe 3: audit of W47 Pillar C3 (one-loop EFT threshold matching scored on W26-1R2).

Deterministic.  Usage (from anywhere inside the repository):

    python3 -B c3_audit.py            # recompute and write results/c3_audit.json
    python3 -B c3_audit.py --check    # recompute and compare with the committed JSON

Independence: nothing is imported from the W47 or W43 lanes into this process, and neither lane
is placed on sys.path here.  W47 code (pillar_c3.py, verdict.py) and the read-only W43 gate
(uv_eft_gate.py) run only in isolated child processes started as
[sys.executable, '-I', '-B', '-c', driver] with cwd set to the lane; each child adds only its own
lane to sys.path and exchanges JSON over stdin/stdout.  W47 data files are read as text.

Scope: a limited one-loop EFT threshold check scored through a dispersive gate with a finite-IR
corridor.  It says nothing about full nonperturbative 4D quantum-gravity consistency.
"""
from __future__ import annotations

import argparse
import hashlib
import json
import math
import os
import re
import subprocess
import sys
from decimal import Decimal, localcontext
from fractions import Fraction as Fr
from pathlib import Path
from typing import Any

sys.dont_write_bytecode = True

HERE = Path(__file__).resolve().parent
REPO = next(p for p in HERE.parents if (p / ".git").exists())
W47 = REPO / "exploratory" / "wave47_desert_complete_stability_unification_neutrinos"
W43 = REPO / "exploratory" / "wave43_w26_1r2_uv_gate_patch"
W45_SCORING = REPO / "exploratory" / "wave45_fermionscat_sm48_chiral_w261r2" / "results" / "p3_live_w261r2_scoring.json"
HANDOFF_V2 = REPO / "exploratory" / "wave25_a_hgamma_dispersive" / "results" / "beta_g2_handoff_v2.json"
PH18_TEXT = REPO / "exploratory" / "wave25_A_sm_loop_inputs" / "sources" / "arxiv_1707_08106" / "fulltext.txt"
OUT_JSON = HERE / "results" / "c3_audit.json"

PI = math.pi
LOOP = 16.0 * PI * PI
MP = 2.43536e18          # W47 pillar_c3.py:27 and the gate default M_P_GeV
SMG = 3.29e15            # W47 pillar_c3.py:28
EPS_STR = "1/1000000"    # W47 pillar_c3.py:29
YT_DEFAULT = 0.50        # W47 pillar_c3.py:94
KEYS9 = ("g_2", "f_2", "g_3", "beta", "c_R2", "c_hpsi", "c_R2F2", "c_hh", "c_4psi")
A5_KEYS = ("g_2", "f_2", "c_4psi", "c_hpsi", "beta")
ARCHS = ("C1a_N1", "C1a_N2")
BASELINES = ("mech_b_sm48_pole_free", "mech_c_sm48_hybrid")
EXPECTED_BOUNDS_SHA256 = "eef277c3d55623d3aa6ae8c5be7b859f43c15f14afe800641720a100adaf2eb1"
FROZEN_W47_LABEL = "DESERT_COMPLETE_JOINT_SOLUTION_FOUND"
REPRO_REL_TOL = 1e-8     # W47 results.json floats carry 11 significant digits
CHECK_REL_TOL = 1e-9


def _design_gate() -> dict[str, Any]:
    return json.loads((HERE / "design_gate.json").read_text(encoding="utf-8"))


# ---------------------------------------------------------------------------
# Isolated child processes
# ---------------------------------------------------------------------------

def run_child(lane: Path, driver: str, payload: Any) -> Any:
    env = {"PATH": os.environ.get("PATH", "/usr/bin:/bin"), "PYTHONDONTWRITEBYTECODE": "1",
           "OMP_NUM_THREADS": "1", "OPENBLAS_NUM_THREADS": "1", "MKL_NUM_THREADS": "1"}
    proc = subprocess.run(
        [sys.executable, "-I", "-B", "-c", driver],
        cwd=str(lane), input=json.dumps(payload, allow_nan=False), capture_output=True,
        text=True, env=env, check=False, timeout=1800,
    )
    if proc.returncode != 0:
        raise RuntimeError(f"child in {lane.name} failed rc={proc.returncode}: {proc.stderr[-2000:]}")
    return json.loads(proc.stdout)


GATE_DRIVER = r"""
import json, sys
sys.path.insert(0, '.')
import uv_eft_gate as g
bounds = g.load_certified_bounds()
payloads = json.loads(sys.stdin.read())
keep = ("status", "admissible", "validation_errors", "failed_bounds", "excluded_only_by_coupled_sdp",
        "single_channel_margins", "coupled_multichannel_margins", "min_single_channel_margin",
        "min_coupled_margin")
out = []
for p in payloads:
    r = g.evaluate_uv_vacuum(p, bounds=bounds)
    out.append({k: r.get(k) for k in keep})
print(json.dumps({"bounds_sha256": bounds["sha256"], "results": out}, allow_nan=False))
"""

W47_C3_DRIVER = r"""
import json, sys
sys.path.insert(0, '.')
import pillar_c3 as p
d = json.loads(sys.stdin.read())
out = {"SMG": p.SMG, "MP": p.MP, "LOOP": p.LOOP, "KEYS9": list(p.KEYS9)}
for arch, fn in (("C1a_N1", p._desert_spectrum_n1), ("C1a_N2", p._desert_spectrum_n2)):
    a = d[arch]
    spec = fn(a["M_VL_GeV"])
    alphas = (a["alpha_U"], a["alpha_U"], a["alpha_U"])
    res = {"spectrum": [{k: (list(v) if isinstance(v, tuple) else v) for k, v in f.items()} for f in spec]}
    for rung, M in (("M_U", a["M_U_GeV"]), ("Lambda_SMG", p.SMG)):
        tot = dict.fromkeys(p.KEYS9, 0.0)
        tot_act = dict.fromkeys(p.KEYS9, 0.0)
        for f in spec:
            sh = p.one_loop_field_threshold_phys(f, M, alphas)
            sa = p.one_loop_field_threshold_phys(f, f["mass_GeV"], alphas)
            for k in p.KEYS9:
                tot[k] += sh[k]
                tot_act[k] += sa[k]
        res[rung] = {"M_eff_GeV": M, "hat_mass_set_to_M_eff": p.phys_to_hat(tot, M),
                     "hat_actual_masses": p.phys_to_hat(tot_act, M)}
    out[arch] = res
print(json.dumps(out, allow_nan=False))
"""

VERDICT_DRIVER = r"""
import json, sys
sys.path.insert(0, '.')
import verdict
d = json.loads(sys.stdin.read())
try:
    lab = verdict.verdict(d["candidates"], d["global_checks"], d["exact_nogo_proven"], d["controls_resolved"])
except Exception as exc:
    lab = "RAISED:" + type(exc).__name__
print(json.dumps({"label": lab}))
"""


# ---------------------------------------------------------------------------
# Literature coefficients, derived independently with exact fractions
# ---------------------------------------------------------------------------

def _fact(n: int) -> int:
    return math.factorial(n)


def _ser_div(a: list[Fr], b: list[Fr], n: int) -> list[Fr]:
    out: list[Fr] = []
    for k in range(n):
        s = a[k] - sum((out[j] * b[k - j] for j in range(k)), Fr(0))
        out.append(s / b[0])
    return out


def euler_heisenberg_lagrangian_coefficients() -> dict[str, dict[str, Fr]]:
    """(F^2)^2 and (F Ftilde)^2 coefficients a1, a2 in units alpha^2/m^4, per unit N_c Q^4.

    Schwinger (1951) proper-time weak-field expansion.  Series in z = x^2 (x = e s a, y = e s b,
    a^2 - b^2 = B^2 - E^2 = F^2/2, a b = E.B = -F Ftilde/4):
      spinor: L = -(1/8 pi^2) int ds s^-3 e^{-m^2 s} [x coth x * y cot y - ...]
      scalar: L = +(1/16 pi^2) int ds s^-3 e^{-m^2 s} [(x / sinh x)(y / sin y) - ...]
    The quartic term is K' alpha^2/m^4 (C_u u^2 + C_v v^2) with K' = -2 (spinor), +1 (scalar),
    after e^4 = 16 pi^2 alpha^2 and int ds s e^{-m^2 s} = 1/m^4.
    """
    n = 3
    sinh_over_x = [Fr(1, _fact(2 * k + 1)) for k in range(n)]
    cosh = [Fr(1, _fact(2 * k)) for k in range(n)]
    sin_over_y = [Fr((-1) ** k, _fact(2 * k + 1)) for k in range(n)]
    cos = [Fr((-1) ** k, _fact(2 * k)) for k in range(n)]
    one = [Fr(1)] + [Fr(0)] * (n - 1)
    series = {
        "dirac": (_ser_div(cosh, sinh_over_x, n), _ser_div(cos, sin_over_y, n), Fr(-2)),
        "complex_scalar": (_ser_div(one, sinh_over_x, n), _ser_div(one, sin_over_y, n), Fr(1)),
    }
    out: dict[str, dict[str, Fr]] = {}
    for name, (p, q, kprime) in series.items():
        assert p[0] == q[0] == 1 and p[2] == q[2]
        c_u = p[2]
        c_v = 2 * p[2] + p[1] * q[1]
        out[name] = {"a1": kprime * c_u / 4, "a2": kprime * c_v / 16,
                     "series_p": [str(x) for x in p], "series_q": [str(x) for x in q]}
    return out


def literature_coefficients() -> dict[str, dict[str, Fr]]:
    """HMRV-convention g2, f2 (alpha^2/m^4 per N_c Q^4) and beta (alpha/(pi m^2) per N_c Q^2).

    g2 = 8 (a1 + a2), f2 = 8 (a1 - a2): the repository's audited HMRV map (wave25 A1b-1 eh_map,
    recorded in wave25_a_hgamma_dispersive/results/beta_g2_handoff_v2.json; equivalently
    alpha1 = (g2 + f2)/16, alpha2 = (g2 - f2)/16).
    beta: coefficient of R_mnrs F^mn F^rs in HMRV 2203.08164 Eq. (1.1), Lorentzian (-,+,+,+) MTW:
      Dirac  BDS08 0812.4849 Eq. (1.6): 2 e^2 / (180 (4 pi)^2 m^2) = + alpha/(360 pi m^2)
      scalar BDS08 Eq. (5.5):          -(1/180) e^2/(16 pi^2 m^2)   = - alpha/(720 pi m^2)
    with the sign fixed by the X-A1b audit (MAJOR-SIGN-01) and Erratum E1 (handoff v2).
    """
    eh = euler_heisenberg_lagrangian_coefficients()
    beta = {"dirac": Fr(2, 180) * Fr(4, 16), "complex_scalar": Fr(-1, 180) * Fr(4, 16)}
    out: dict[str, dict[str, Fr]] = {}
    for sp in ("dirac", "complex_scalar"):
        a1, a2 = eh[sp]["a1"], eh[sp]["a2"]
        out[sp] = {"a1": a1, "a2": a2, "g2": 8 * (a1 + a2), "f2": 8 * (a1 - a2), "beta": beta[sp]}
    for sp in ("real_scalar", "weyl_fermion"):  # electrically neutral in both W47 spectra
        out[sp] = {"a1": Fr(0), "a2": Fr(0), "g2": Fr(0), "f2": Fr(0), "beta": Fr(0)}
    return out


# W47 pillar_c3.py:136-159 in the same units (alpha^2/m^4 per N_c Q^4; alpha/(pi m^2) per N_c Q^2)
W47_COEFFS = {
    "complex_scalar": {"g2": Fr(11, 45), "f2": Fr(3, 45), "beta": Fr(1, 720), "lines": "137-139"},
    "real_scalar": {"g2": Fr(0), "f2": Fr(0), "beta": Fr(0), "lines": "143-145"},
    "dirac_fermion": {"g2": Fr(44, 45), "f2": Fr(-12, 45), "beta": Fr(-1, 360), "lines": "149-151"},
    "weyl_fermion": {"g2": Fr(0), "f2": Fr(0), "beta": Fr(0), "lines": "155-157"},
}
SPIN_TO_LIT = {"complex_scalar": "complex_scalar", "real_scalar": "real_scalar",
               "dirac_fermion": "dirac", "weyl_fermion": "weyl_fermion"}


def coefficient_comparison(lit: dict[str, dict[str, Fr]]) -> list[dict[str, Any]]:
    rows = []
    for spin, w in W47_COEFFS.items():
        lsp = lit[SPIN_TO_LIT[spin]]
        for key in ("g2", "f2", "beta"):
            wv, lv = w[key], lsp[key]
            ratio = None if lv == 0 else str(wv / lv)
            rows.append({
                "spin": spin, "coefficient": key, "w47": str(wv), "literature": str(lv),
                "w47_over_literature": ratio, "agree": wv == lv,
                "w47_ref": f"pillar_c3.py:{w['lines']}",
            })
    return rows


# ---------------------------------------------------------------------------
# One-loop threshold shifts (W47 functional form, pillar_c3.py:90-178, transcribed)
# ---------------------------------------------------------------------------

def field_shift_phys(field: dict[str, Any], mass: float, alphas: tuple[float, float, float],
                     coeffs: str) -> dict[str, float]:
    """coeffs = 'w47' (pillar_c3.py:136-159 verbatim) or 'literature' (g2, f2, beta replaced)."""
    a1, a2, a3 = alphas
    alpha_em = 1.0 / ((5.0 / 3.0) / a1 + 1.0 / a2)
    m2 = mass * mass
    m4 = m2 * m2
    m6 = m4 * m2
    mp2 = MP * MP
    spin = field["spin"]
    sq2 = float(field["sum_Nc_Q2"])
    sq4 = float(field["sum_Nc_Q4"])
    n_dof = int(field["n_real_dof"])
    db1, db2, db3 = field["db1_1L"]
    yh = float(field.get("y_heavy", 0.0))
    lp = float(field.get("lambda_portal", 0.0))
    if spin in ("complex_scalar", "real_scalar"):
        dg3 = +(n_dof / 3780.0) / (LOOP * m2 * mp2)
    elif spin in ("dirac_fermion", "weyl_fermion"):
        dg3 = -(n_dof / 1890.0) / (LOOP * m2 * mp2)
    else:
        raise ValueError(spin)
    dc_r2f2 = {"complex_scalar": 1.0 / 180.0, "dirac_fermion": 1.0 / 45.0}.get(spin, 0.0) * sq2 * alpha_em / (LOOP * m6 * mp2)
    if coeffs == "w47":
        c = W47_COEFFS[spin]
        cg2, cf2, cb = float(c["g2"]), float(c["f2"]), float(c["beta"])
    elif coeffs == "literature":
        c = LIT[SPIN_TO_LIT[spin]]
        cg2, cf2, cb = float(c["g2"]), float(c["f2"]), float(c["beta"])
    else:
        raise ValueError(coeffs)
    dg2 = cg2 * sq4 * alpha_em ** 2 / m4
    df2 = cf2 * sq4 * alpha_em ** 2 / m4
    dbeta = cb / PI * sq2 * alpha_em / m2
    gauge_vac = db1 * a1 * a1 + db2 * a2 * a2 + db3 * a3 * a3
    yt = YT_DEFAULT
    dc_hpsi = (gauge_vac / 60.0 + (yh * yh) / 30.0 + (lp * lp * yt * yt) / 120.0) / (LOOP * m6 * mp2)
    dc_4psi = (gauge_vac / 15.0 + (yh ** 4) / 12.0 + (lp * lp * yt * yt) / 48.0) / (LOOP * m4)
    return {"g_2": dg2, "f_2": df2, "g_3": dg3, "beta": dbeta, "c_R2": 0.0, "c_hpsi": dc_hpsi,
            "c_R2F2": dc_r2f2, "c_hh": 0.0, "c_4psi": dc_4psi}


def phys_to_hat(phys: dict[str, float], M: float) -> dict[str, float]:
    """Gate convention, W43 uv_eft_gate.py:487-492."""
    M2 = M * M
    M4 = M2 * M2
    M6 = M4 * M2
    MP2 = MP * MP
    return {"g_2": phys["g_2"] * M2 * MP2, "f_2": phys["f_2"] * M2 * MP2, "g_3": phys["g_3"] * M4,
            "beta": phys["beta"] * M2, "c_R2": phys["c_R2"], "c_hpsi": phys["c_hpsi"] * M6 * MP2,
            "c_R2F2": phys["c_R2F2"] * M6 * MP2, "c_hh": phys["c_hh"] * M2 * MP2,
            "c_4psi": phys["c_4psi"] * M2 * MP2}


def hat_to_phys(hat: dict[str, float], M: float) -> dict[str, float]:
    M2 = M * M
    M4 = M2 * M2
    M6 = M4 * M2
    MP2 = MP * MP
    return {"g_2": hat["g_2"] / (M2 * MP2), "f_2": hat["f_2"] / (M2 * MP2), "g_3": hat["g_3"] / M4,
            "beta": hat["beta"] / M2, "c_R2": hat["c_R2"], "c_hpsi": hat["c_hpsi"] / (M6 * MP2),
            "c_R2F2": hat["c_R2F2"] / (M6 * MP2), "c_hh": hat["c_hh"] / (M2 * MP2),
            "c_4psi": hat["c_4psi"] / (M2 * MP2)}


LIT = literature_coefficients()


# ---------------------------------------------------------------------------
# Spectra (W47 pillar_c3.py:290-399, transcribed; cross-checked live in a child process)
# ---------------------------------------------------------------------------

def spectrum(arch: str, m_vl: float) -> list[dict[str, Any]]:
    s_portal = {"name": "S_portal", "mass_GeV": 1.0e7, "spin": "real_scalar", "n_real_dof": 1,
                "sum_Nc_Q2": 0.0, "sum_Nc_Q4": 0.0, "db1_1L": [0.0, 0.0, 0.0], "lambda_portal": 0.0894427191}
    vl = {"name": "VL_2Q_2D", "mass_GeV": m_vl, "spin": "dirac_fermion", "n_real_dof": 36,
          "sum_Nc_Q2": 4.0, "sum_Nc_Q4": 4.0 / 3.0, "db1_1L": [4.0 / 5.0, 4.0, 4.0]}
    if arch == "C1a_N1":  # pillar_c3.py:312-313 writes the sums as float expressions
        vl = {**vl, "sum_Nc_Q2": 2.0 * (5.0 / 3.0) + 2.0 * (1.0 / 3.0),
              "sum_Nc_Q4": 2.0 * (17.0 / 27.0) + 2.0 * (1.0 / 27.0)}
    axion = {"name": "axion_PQ", "mass_GeV": 1.0e12, "spin": "real_scalar", "n_real_dof": 1,
             "sum_Nc_Q2": 0.0, "sum_Nc_Q4": 0.0, "db1_1L": [0.0, 0.0, 0.0]}
    if arch == "C1a_N1":
        return [
            s_portal, vl, axion,
            {"name": "Phi1_dirac_mediator", "mass_GeV": 1.0e12, "spin": "complex_scalar", "n_real_dof": 4,
             "sum_Nc_Q2": 1.0, "sum_Nc_Q4": 1.0, "db1_1L": [1.0 / 10.0, 1.0 / 6.0, 0.0],
             "y_heavy": math.sqrt(0.005 ** 2 + 3.0 * 0.040 ** 2)},
            {"name": "Phi2_dirac_mediator", "mass_GeV": 3.0e12, "spin": "complex_scalar", "n_real_dof": 4,
             "sum_Nc_Q2": 1.0, "sum_Nc_Q4": 1.0, "db1_1L": [1.0 / 10.0, 1.0 / 6.0, 0.0],
             "y_heavy": math.sqrt(0.080 ** 2 + 3.0 * 0.080 ** 2)},
        ]
    return [
        s_portal, vl,
        {"name": "N1_N2_N3_majorana", "mass_GeV": 2.0e11, "spin": "weyl_fermion", "n_real_dof": 3,
         "sum_Nc_Q2": 0.0, "sum_Nc_Q4": 0.0, "db1_1L": [0.0, 0.0, 0.0], "y_heavy": math.sqrt(0.0042416)},
        {"name": "sigma_flavon", "mass_GeV": 3.0e11, "spin": "real_scalar", "n_real_dof": 2,
         "sum_Nc_Q2": 0.0, "sum_Nc_Q4": 0.0, "db1_1L": [0.0, 0.0, 0.0], "lambda_portal": 0.02},
        axion,
    ]


def charge_and_beta_sums() -> dict[str, Any]:
    """Independent exact charge sums and one-loop beta shifts for the W47 multiplets."""
    q_up, q_dn = Fr(2, 3), Fr(-1, 3)
    q_d = {"sum_Nc_Q2": 3 * (q_up ** 2 + q_dn ** 2), "sum_Nc_Q4": 3 * (q_up ** 4 + q_dn ** 4)}
    d_d = {"sum_Nc_Q2": 3 * q_dn ** 2, "sum_Nc_Q4": 3 * q_dn ** 4}
    vl = {k: 2 * q_d[k] + 2 * d_d[k] for k in q_d}
    # Dirac fermion: Delta b = (4/3) T(R) per Dirac multiplet; GUT U(1): (3/5)(4/3) sum Y^2 dim
    db_q = (Fr(3, 5) * Fr(4, 3) * 6 * Fr(1, 36), Fr(4, 3) * Fr(1, 2) * 3, Fr(4, 3) * Fr(1, 2) * 2)
    db_d = (Fr(3, 5) * Fr(4, 3) * 3 * Fr(1, 9), Fr(0), Fr(4, 3) * Fr(1, 2))
    db_vl = tuple(2 * a + 2 * b for a, b in zip(db_q, db_d))
    # complex scalar doublet (1,2,1/2): Delta b = (1/3) T(R); U(1): (3/5)(1/3) sum Y^2 dim
    db_phi = (Fr(3, 5) * Fr(1, 3) * 2 * Fr(1, 4), Fr(1, 3) * Fr(1, 2), Fr(0))
    phi = {"sum_Nc_Q2": Fr(1) ** 2 + Fr(0), "sum_Nc_Q4": Fr(1) ** 4 + Fr(0)}
    return {
        "VL_2Q_2D": {"sum_Nc_Q2": str(vl["sum_Nc_Q2"]), "sum_Nc_Q4": str(vl["sum_Nc_Q4"]),
                     "db_1L": [str(x) for x in db_vl], "weyl_count": 2 * 12 + 2 * 6},
        "Phi_doublet": {"sum_Nc_Q2": str(phi["sum_Nc_Q2"]), "sum_Nc_Q4": str(phi["sum_Nc_Q4"]),
                        "db_1L": [str(x) for x in db_phi], "real_dof": 4},
        "agree_with_w47": bool(
            vl["sum_Nc_Q2"] == 4 and vl["sum_Nc_Q4"] == Fr(4, 3) and db_vl == (Fr(4, 5), Fr(4), Fr(4))
            and phi["sum_Nc_Q2"] == 1 and phi["sum_Nc_Q4"] == 1 and db_phi == (Fr(1, 10), Fr(1, 6), Fr(0))
        ),
        "w47_refs": ["pillar_c3.py:292-295", "pillar_c3.py:311-314", "pillar_c3.py:329-332", "pillar_c3.py:365-368"],
    }


# ---------------------------------------------------------------------------
# Gate payloads (format as W47 pillar_c3.py:41-46, 231-247)
# ---------------------------------------------------------------------------

def fmt_dec(x: float, sig: int = 16) -> str:
    if x == 0.0:
        return "0"
    with localcontext() as c:
        c.prec = 30
        return f"{Decimal(repr(float(x))):.{sig}e}"


def payloads_dual(M: float, phys: dict[str, float]) -> tuple[dict[str, Any], dict[str, Any]]:
    phys = dict(phys)
    phys["c_hh"] = 0.0
    phys["c_R2"] = 0.0
    hat = phys_to_hat(phys, M)
    m_str = fmt_dec(M, 14)
    common = {"M_s": m_str, "M_KK": m_str, "M_P_GeV": str(int(MP)), "m_IR_over_M": EPS_STR}
    p_dim = {**common, "units": "dimensionless_M", **{k: ("0" if hat[k] == 0.0 else fmt_dec(hat[k])) for k in KEYS9}}
    p_phy = {**common, "units": "physical_GeV", **{k: ("0" if phys[k] == 0.0 else fmt_dec(phys[k])) for k in KEYS9}}
    return p_dim, p_phy


def dual_record(M: float, phys: dict[str, float], r_dim: dict[str, Any], r_phy: dict[str, Any]) -> dict[str, Any]:
    """W47's dual-unit consistency rule, pillar_c3.py:251-286."""
    mx = 0.0
    if r_dim["admissible"] and r_phy["admissible"]:
        for key in ("single_channel_margins", "coupled_multichannel_margins"):
            for b, v1 in r_dim[key].items():
                v2 = r_phy[key][b]
                mx = max(mx, abs(v1 - v2) / max(abs(v1), 1.0))
    hat = phys_to_hat({**phys, "c_hh": 0.0, "c_R2": 0.0}, M)
    return {
        "M_eff_GeV": M,
        "hat_couplings": {k: hat[k] for k in KEYS9},
        "status_dimensionless_M": r_dim["status"],
        "status_physical_GeV": r_phy["status"],
        "validation_errors": sorted(set(r_dim["validation_errors"]) | set(r_phy["validation_errors"])),
        "min_coupled_margin": r_dim.get("min_coupled_margin"),
        "min_single_channel_margin": r_dim.get("min_single_channel_margin"),
        "dual_unit_max_rel_diff": mx,
        "dual_unit_consistent": bool(
            r_dim["status"] == r_phy["status"] == "ADMISSIBLE" and not r_dim["validation_errors"]
            and not r_phy["validation_errors"] and mx < 1e-11
        ),
    }


# ---------------------------------------------------------------------------
# Inputs read as text
# ---------------------------------------------------------------------------

def load_inputs() -> dict[str, Any]:
    res = json.loads((W47 / "results.json").read_text(encoding="utf-8"))
    lean = json.loads((W47 / "lean_status.json").read_text(encoding="utf-8"))
    w45 = json.loads(W45_SCORING.read_text(encoding="utf-8"))
    base: dict[str, dict[str, float]] = {}
    for mech in BASELINES:
        ext = w45["extractions"][mech]["extracted_exact_decimal_20d"]
        base[mech] = {"g_2": float(ext["g_2"]), "f_2": float(ext["f_2"]), "g_3": float(ext["g_3"]),
                      "beta": float(ext["beta"]), "c_R2": 0.0, "c_hpsi": float(ext["c_hpsi"]),
                      "c_R2F2": float(ext["c_R2F2"]), "c_hh": 0.0, "c_4psi": float(ext["c_4psi"])}
    arch_inputs = {}
    for arch, key in (("C1a_N1", "C1a_N1_benchmark"), ("C1a_N2", "C1a_N2_benchmark")):
        u = res["C1"][key]["unification"]
        arch_inputs[arch] = {"M_U_GeV": float(u["M_U_GeV"]), "alpha_U": float(u["alpha_U"]),
                             "M_VL_GeV": float(u["M_VL_GeV"])}
    return {"results": res, "lean": lean, "baselines": base, "arch_inputs": arch_inputs}


def report_md_totals() -> dict[str, Any]:
    """Parse the printed C3 totals table, W47 report.md lines 99-102."""
    lines = (W47 / "report.md").read_text(encoding="utf-8").splitlines()
    out: dict[str, Any] = {}
    pat = re.compile(r"\*\*`(C1a-N[12])` @ \$(M_U|\\Lambda_\{\\rm SMG\})[^|]*\|\s*`\(([^)]*)\)`")
    for i, line in enumerate(lines, start=1):
        m = pat.search(line)
        if m:
            arch = m.group(1).replace("-", "_")
            rung = "M_U" if m.group(2) == "M_U" else "Lambda_SMG"
            vals = [float(v) for v in m.group(3).split(",")]
            out[f"{arch}@{rung}"] = {"report_line": i, **dict(zip(A5_KEYS, vals))}
    return out


# ---------------------------------------------------------------------------
# F0 reducer inputs exactly as W47 reproduce.py:59-154 derive them
# ---------------------------------------------------------------------------

def derive_f0(res: dict[str, Any], lean: dict[str, Any], c3: dict[str, Any]) -> dict[str, Any]:
    c1, c2 = res["C1"], res["C2"]
    lean_ok = bool(
        lean["version"] == "4.36.0" and lean["theorems"] == 22 and lean["import_statements"] == 0
        and lean["sorry"] == 0 and lean["warnings"] == 0 and lean["all_mutations_rejected"] is True
        and lean["mutations_killed"] == lean["mutations_total"] == 22
    )
    n1_c1, n2_c1, ps_c1 = c1["C1a_N1_benchmark"], c1["C1a_N2_benchmark"], c1["C1b_pati_salam"]
    n1_c2 = c2["option_N1_unbroken_Z3lep_dirac"]["benchmark"]
    n2_c2 = c2["option_N2_broken_Z3lep_flavon_seesaw"]
    neg_ok = c3["negative_controls"]["all_negative_controls_rejected"]

    def unif(b: dict[str, Any]) -> bool:
        u = b["unification"]
        return bool(u["found"] and u["above_superk_floor"] and u["below_ceiling_20p5"] and u["below_ceiling_100p5"])

    def stab(b: dict[str, Any]) -> bool:
        return bool(b["unification"]["stable_and_perturbative_central"]
                    and b["stress_tests"]["all_top_2sigma_stable_perturbative"]
                    and b["stress_tests"]["all_higgs_1sigma_stable_perturbative"])

    candidates = {
        "C1a_N1_unbroken_Z3lep": {
            "full_2loop_consistent_rges": True,
            "joint_gauge_unification_proton_and_species_safe": unif(n1_c1),
            "global_2loop_higgs_stability_2sigma_and_perturbative": stab(n1_c1),
            "neutrino_fork_resolved_masses_baryogenesis_proton_safe": bool(
                n1_c2["passes_N1_criteria"] and n1_c2["dim6_proton_decay_exact_zero"]),
            "live_w261r2_1loop_threshold_matched_admissible": bool(c3["C1a_N1"]["passes_C3_criteria"] and neg_ok),
        },
        "C1a_N2_broken_Z3lep_flavon": {
            "full_2loop_consistent_rges": True,
            "joint_gauge_unification_proton_and_species_safe": unif(n2_c1),
            "global_2loop_higgs_stability_2sigma_and_perturbative": stab(n2_c1),
            "neutrino_fork_resolved_masses_baryogenesis_proton_safe": bool(n2_c2["passes_N2_all_criteria"]),
            "live_w261r2_1loop_threshold_matched_admissible": bool(c3["C1a_N2"]["passes_C3_criteria"] and neg_ok),
        },
        "C1b_PatiSalam": {
            "full_2loop_consistent_rges": True,
            "joint_gauge_unification_proton_and_species_safe": bool(any(
                r["passes_M_PS_ge_1e10"] and r["passes_superk_floor"] and r["passes_ceiling_20p5"]
                and r["passes_ceiling_100p5"] and r["splits_mt_mb"] for r in ps_c1["spectra"].values())),
            "global_2loop_higgs_stability_2sigma_and_perturbative": bool(any(
                r["passes_lH_below_MPS_2sigma"] and r["any_scalar_grid_ok_to_MU"] and r["splits_mt_mb"]
                for r in ps_c1["spectra"].values())),
            "neutrino_fork_resolved_masses_baryogenesis_proton_safe": False,
            "live_w261r2_1loop_threshold_matched_admissible": False,
        },
    }
    global_checks = {
        "pati_salam_2loop_audit_resolved": bool(len(ps_c1["spectra"]) == 7),
        "both_neutrino_fork_options_analyzed": bool(c2["both_options_resolved"]),
        "lean_certificate_and_reproducibility_verified": lean_ok,
    }
    controls_resolved = bool(
        len(c1["sm_baseline"]) == 5 and len(c1["C1a_vl_scan"]) == 11 and len(c1["C1a_split_QD_scan"]) == 6
        and len(ps_c1["spectra"]) == 7 and neg_ok and lean_ok
    )
    return {"candidates": candidates, "global_checks": global_checks, "exact_nogo_proven": False,
            "controls_resolved": controls_resolved}


# ---------------------------------------------------------------------------
# Main computation
# ---------------------------------------------------------------------------

def _rel(a: float, b: float) -> float:
    if a == b:
        return 0.0
    return abs(a - b) / max(abs(a), abs(b))


def _sign(x: float) -> int:
    return (x > 0) - (x < 0)


def compute() -> dict[str, Any]:
    gate_design = _design_gate()
    tol = gate_design["tolerances"]
    c3_rel, light_ratio = float(tol["c3_rel"]), float(tol["c3_light_field_ratio"])
    inp = load_inputs()
    res, base = inp["results"], inp["baselines"]
    c3 = res["C3"]

    # --- provenance --------------------------------------------------------
    bounds_bytes = (W43 / "results" / "gate_bounds.json").read_bytes()
    bounds_sha = hashlib.sha256(bounds_bytes).hexdigest()
    gate_src_sha = hashlib.sha256((W43 / "uv_eft_gate.py").read_bytes()).hexdigest()
    acceptance = json.loads((REPO / "artifacts" / "wave43-w26-1r2-amd01-acceptance-2026-12-08.json").read_text(encoding="utf-8"))
    baselines_match_w47 = all(
        _rel(base[m][k], float(c3["clean_uv_baselines_strict_chh0_cR20"][m][k])) < REPRO_REL_TOL
        for m in BASELINES for k in KEYS9
    )

    # --- coefficients ------------------------------------------------------
    eh = euler_heisenberg_lagrangian_coefficients()
    coeff_rows = coefficient_comparison(LIT)
    handoff = json.loads(HANDOFF_V2.read_text(encoding="utf-8"))["species"]
    handoff_agree = bool(
        Fr(handoff["dirac"]["g2_alpha2_over_m4"]) == LIT["dirac"]["g2"]
        and Fr(handoff["dirac"]["f2_alpha2_over_m4"]) == LIT["dirac"]["f2"]
        and Fr(handoff["dirac"]["beta_alpha_over_pi_m2"]) == LIT["dirac"]["beta"]
        and Fr(handoff["complex_scalar"]["g2_alpha2_over_m4"]) == LIT["complex_scalar"]["g2"]
        and Fr(handoff["complex_scalar"]["f2_alpha2_over_m4"]) == LIT["complex_scalar"]["f2"]
        and Fr(handoff["complex_scalar"]["beta_alpha_over_pi_m2"]) == LIT["complex_scalar"]["beta"]
    )
    ph18 = PH18_TEXT.read_text(encoding="utf-8")
    ph18_agree = bool(
        re.search(r"spinor\s+1/90 7/360", ph18) and re.search(r"scalar\s+7/1440 1/1440", ph18)
        and eh["dirac"]["a1"] == Fr(1, 90) and eh["dirac"]["a2"] == Fr(7, 360)
        and eh["complex_scalar"]["a1"] == Fr(7, 1440) and eh["complex_scalar"]["a2"] == Fr(1, 1440)
    )
    sums = charge_and_beta_sums()

    # --- W47 C3 in a child (live W47 code) ----------------------------------
    child_c3 = run_child(W47, W47_C3_DRIVER, inp["arch_inputs"])
    spectra_match = all(
        child_c3[a]["spectrum"] == spectrum(a, inp["arch_inputs"][a]["M_VL_GeV"]) for a in ARCHS
    )
    assert child_c3["SMG"] == SMG and child_c3["MP"] == MP

    # --- per-field tables, printed, reproduced and repaired totals ------------
    per_field: dict[str, Any] = {}
    printed: dict[str, Any] = {}
    reproduced: dict[str, Any] = {}
    w47_child: dict[str, Any] = {}
    actual_mass_diag: dict[str, Any] = {}
    repaired: dict[str, Any] = {}
    repro_checks: list[bool] = []
    actual_mass_not_matching: list[bool] = []
    cond_i_rows: list[dict[str, Any]] = []
    for arch in ARCHS:
        ai = inp["arch_inputs"][arch]
        alphas = (ai["alpha_U"],) * 3
        spec = spectrum(arch, ai["M_VL_GeV"])
        for rung, M in (("M_U", ai["M_U_GeV"]), ("Lambda_SMG", SMG)):
            tag = f"{arch}@{rung}"
            pr = c3[arch]["uv_scale_matching"][rung]["total_1loop_shift_hat"]
            printed[tag] = {k: float(pr[k]) for k in KEYS9}
            tot_w47 = dict.fromkeys(KEYS9, 0.0)
            tot_rep = dict.fromkeys(KEYS9, 0.0)
            rows = []
            for f in spec:
                m = float(f["mass_GeV"])
                sh_meff = field_shift_phys(f, M, alphas, "w47")   # W47 pillar_c3.py:421
                for k in KEYS9:
                    tot_w47[k] += sh_meff[k]
                contributes = m >= M
                if contributes:
                    sh_rep = field_shift_phys(f, m, alphas, "literature")
                    for k in KEYS9:
                        tot_rep[k] += sh_rep[k]
                light = m < M * light_ratio
                rows.append({
                    "field": f["name"], "spin": f["spin"], "actual_mass_GeV": m, "M_eff_GeV": M,
                    "mass_over_M_eff": m / M, "light_m_lt_ratio_M_eff": light,
                    "w47_evaluated_mass_GeV": M, "f3_contributes": contributes,
                    "w47_hat_shift": {k: v for k, v in phys_to_hat(sh_meff, M).items() if k in A5_KEYS},
                })
                cond_i_rows.append({"tag": tag, "field": f["name"], "light": light})
            per_field[tag] = rows
            reproduced[tag] = phys_to_hat(tot_w47, M)
            repaired[tag] = phys_to_hat(tot_rep, M)
            w47_child[tag] = child_c3[arch][rung]["hat_mass_set_to_M_eff"]
            actual_mass_diag[tag] = child_c3[arch][rung]["hat_actual_masses"]
            for k in KEYS9:
                repro_checks.append(_rel(reproduced[tag][k], printed[tag][k]) < REPRO_REL_TOL)
                repro_checks.append(_rel(w47_child[tag][k], printed[tag][k]) < REPRO_REL_TOL)
            actual_mass_not_matching.append(
                any(_rel(actual_mass_diag[tag][k], printed[tag][k]) > c3_rel for k in A5_KEYS))

    # --- A5 condition (ii) -------------------------------------------------
    cmp_rows = []
    for tag in printed:
        for k in A5_KEYS:
            p, r = printed[tag][k], repaired[tag][k]
            rel = _rel(r, p) if p != 0.0 or r != 0.0 else 0.0
            cmp_rows.append({"tag": tag, "key": k, "w47_printed": p, "repaired": r, "rel_diff": rel,
                             "sign_printed": _sign(p), "sign_repaired": _sign(r),
                             "exceeds_c3_rel": rel > c3_rel, "sign_differs": _sign(p) != _sign(r)})

    # --- live scoring through the read-only gate -----------------------------
    jobs: list[tuple[str, float, dict[str, float]]] = []
    for arch in ARCHS:
        ai = inp["arch_inputs"][arch]
        for rung, M in (("M_U", ai["M_U_GeV"]), ("Lambda_SMG", SMG)):
            tot_phys = hat_to_phys(repaired[f"{arch}@{rung}"], M)
            for mech in BASELINES:
                bp = hat_to_phys(base[mech], M)
                jobs.append((f"uv|{arch}|{rung}|{mech}", M, {k: bp[k] + tot_phys[k] for k in KEYS9}))
        # sequential rungs: W47 pillar_c3.py:457-485 with literature g2, f2, beta
        alphas = (ai["alpha_U"],) * 3
        spec = spectrum(arch, ai["M_VL_GeV"])
        for mech in BASELINES:
            running = hat_to_phys(base[mech], ai["M_U_GeV"])
            for m_th in sorted({f["mass_GeV"] for f in spec}, reverse=True):
                names = []
                for f in spec:
                    if f["mass_GeV"] == m_th:
                        sh = field_shift_phys(f, m_th, alphas, "literature")
                        for k in KEYS9:
                            running[k] += sh[k]
                        names.append(f["name"])
                running["c_hh"] = 0.0
                running["c_R2"] = 0.0
                jobs.append((f"seq|{arch}|{m_th!r}|{mech}|{','.join(names)}", m_th, dict(running)))
    payloads: list[dict[str, Any]] = []
    for _, M, phys in jobs:
        payloads.extend(payloads_dual(M, phys))

    # A12: W47's four negative controls, pillar_c3.py:508-526
    mb = base["mech_b_sm48_pole_free"]
    common = {"M_s": str(SMG), "M_KK": str(SMG), "M_P_GeV": str(int(MP)), "units": "dimensionless_M",
              "m_IR_over_M": EPS_STR}
    good = {**common, **{k: ("0" if mb[k] == 0.0 else fmt_dec(mb[k])) for k in KEYS9}}
    controls_payloads = [
        ("scale_only_missing_keys", common),
        ("wrong_sign_g2_minus500", {**good, "g_2": "-500"}),
        ("coupled_5x5_chpsi_wall", {**good, "c_hpsi": "2.5e7"}),
        ("weak_coupling_wall_half_MP", {**good, "M_s": str(MP / 2.0), "M_KK": str(MP / 2.0)}),
    ]
    payloads.extend(p for _, p in controls_payloads)
    gate_out = run_child(W43, GATE_DRIVER, payloads)
    gres = gate_out["results"]

    scored: dict[str, Any] = {}
    for i, (name, M, phys) in enumerate(jobs):
        scored[name] = dual_record(M, phys, gres[2 * i], gres[2 * i + 1])
    ctrl_res = gres[2 * len(jobs):]

    stated = c3["negative_controls"]["controls"]
    a12_controls = []
    for (cname, _), r in zip(controls_payloads, ctrl_res):
        s = stated[cname]
        replay_status_ok = r["status"] == s["status"] == s["expected"]
        row = {"control": cname, "stated_status": s["status"], "expected": s["expected"],
               "replayed_status": r["status"], "status_reproduced": replay_status_ok,
               "w47_ref": "pillar_c3.py:519-526"}
        if cname == "coupled_5x5_chpsi_wall":
            row["stated_excluded_only_by_coupled_sdp"] = s["excluded_only_by_coupled_sdp"]
            row["replayed_excluded_only_by_coupled_sdp"] = r["excluded_only_by_coupled_sdp"]
            row["status_reproduced"] = bool(replay_status_ok and r["excluded_only_by_coupled_sdp"] is True
                                            and s["excluded_only_by_coupled_sdp"] is True)
        if "failed_bounds" in s:
            row["stated_failed_bounds"] = s["failed_bounds"]
            row["replayed_failed_bounds"] = r["failed_bounds"]
            row["status_reproduced"] = bool(row["status_reproduced"] and sorted(s["failed_bounds"]) == sorted(r["failed_bounds"]))
        if "validation_errors" in s:
            row["stated_validation_errors"] = s["validation_errors"]
            row["replayed_validation_errors"] = r["validation_errors"]
            row["status_reproduced"] = bool(row["status_reproduced"] and s["validation_errors"] == r["validation_errors"])
        a12_controls.append(row)
    all_controls_pass = all(c["replayed_status"] == c["expected"] for c in a12_controls) and bool(
        ctrl_res[2]["excluded_only_by_coupled_sdp"])
    a12_fired = not all(c["status_reproduced"] for c in a12_controls)

    # --- F3 flags -----------------------------------------------------------
    f3_detail: dict[str, Any] = {}
    f3_flags: dict[str, bool] = {}
    for arch in ARCHS:
        uv = {k: v for k, v in scored.items() if k.startswith(f"uv|{arch}|")}
        seq_both = {k: v for k, v in scored.items() if k.startswith(f"seq|{arch}|")}
        seq_mb = {k: v for k, v in seq_both.items() if "|mech_b_sm48_pole_free|" in k}
        uv_ok = all(v["dual_unit_consistent"] for v in uv.values())
        seq_ok_both = all(v["dual_unit_consistent"] for v in seq_both.values())
        seq_ok_mb = all(v["dual_unit_consistent"] for v in seq_mb.values())
        f3_flags[arch] = bool(uv_ok and seq_ok_both and all_controls_pass)
        f3_detail[arch] = {
            "uv_rungs_all_admissible_dual_units": uv_ok,
            "sequential_rungs_all_admissible_dual_units_both_baselines": seq_ok_both,
            "sequential_rungs_all_admissible_dual_units_mech_b_only_as_w47": seq_ok_mb,
            "negative_controls_all_pass": all_controls_pass,
            "flag_mech_b_only_sequential_variant": bool(uv_ok and seq_ok_mb and all_controls_pass),
            "n_uv_scored": len(uv), "n_sequential_scored": len(seq_both),
        }

    # --- W47 verdict on F0 and F3 ----------------------------------------------
    f0 = derive_f0(res, inp["lean"], c3)
    f0_matches_stored = bool(
        f0["candidates"] == res["candidates"] and f0["global_checks"] == res["global_checks"]
        and f0["exact_nogo_proven"] == res["exact_nogo_proven"] and f0["controls_resolved"] == res["controls_resolved"]
    )
    f3 = json.loads(json.dumps(f0))
    f3["candidates"]["C1a_N1_unbroken_Z3lep"]["live_w261r2_1loop_threshold_matched_admissible"] = f3_flags["C1a_N1"]
    f3["candidates"]["C1a_N2_broken_Z3lep_flavon"]["live_w261r2_1loop_threshold_matched_admissible"] = f3_flags["C1a_N2"]
    label_f0 = run_child(W47, VERDICT_DRIVER, f0)["label"]
    label_f3 = run_child(W47, VERDICT_DRIVER, f3)["label"]

    # --- A5 ---------------------------------------------------------------------
    any_light = any(r["light"] for r in cond_i_rows)
    reproduced_by_mass_eq_meff = all(repro_checks)
    cond_i = bool(any_light and reproduced_by_mass_eq_meff)
    cond_ii = any(r["exceeds_c3_rel"] or r["sign_differs"] for r in cmp_rows)
    mismatches = [r for r in coeff_rows if not r["agree"]]
    cond_iii = bool(mismatches)
    a5 = {
        "cond_i": cond_i, "cond_ii": bool(cond_ii), "cond_iii": cond_iii,
        "fired": bool(cond_i or cond_ii or cond_iii),
        "details": {
            "cond_i": {
                "w47_ref": "pillar_c3.py:417-421 passes m_rung (M_eff) as every field's mass",
                "light_fields": sorted({f"{r['tag']}:{r['field']}" for r in cond_i_rows if r["light"]}),
                "n_light_field_evaluations": sum(1 for r in cond_i_rows if r["light"]),
                "n_field_evaluations": len(cond_i_rows),
                "printed_totals_reproduced_with_mass_set_to_M_eff": reproduced_by_mass_eq_meff,
                "actual_mass_evaluation_fails_to_reproduce_printed_totals": all(actual_mass_not_matching),
            },
            "cond_ii": {
                "rows_exceeding": sum(1 for r in cmp_rows if r["exceeds_c3_rel"]),
                "rows_sign_differs": sum(1 for r in cmp_rows if r["sign_differs"]),
                "n_rows": len(cmp_rows),
                "max_rel_diff": max(r["rel_diff"] for r in cmp_rows),
                "comparison": cmp_rows,
            },
            "cond_iii": {
                "mismatches": [{k: r[k] for k in ("spin", "coefficient", "w47", "literature", "w47_over_literature", "w47_ref")}
                               for r in mismatches],
            },
        },
    }

    # c_hh quantification: W45's own strict extraction and its weight in the margins that carry c_hh
    w45 = json.loads(W45_SCORING.read_text(encoding="utf-8"))["extractions"]
    bounds_doc = json.loads(bounds_bytes.decode("utf-8"))
    chh_weights = {k: str(v["margin"]["terms"]["c_hh"]) for k, v in bounds_doc["coupled_multichannel"].items()
                   if "c_hh" in v["margin"]["terms"]}
    cr2_in_any_margin = any("c_R2" in v["margin"]["terms"] for v in bounds_doc["coupled_multichannel"].values()) or any(
        "c_R2" in v["terms"] for v in bounds_doc["single_channel"].values())
    chh_quant = {
        mech: {"w45_c_hh_strict": float(w45[mech]["extracted_exact_decimal_20d"]["c_hh_strict"]),
               "max_margin_effect": max(float(Fr(w)) for w in chh_weights.values())
               * abs(float(w45[mech]["extracted_exact_decimal_20d"]["c_hh_strict"]))}
        for mech in BASELINES
    }

    return {
        "probe": "W48-XDESERT Probe 3 (C3 EFT threshold matching audit)",
        "design_gate_tolerances": {"c3_rel": c3_rel, "c3_light_field_ratio": light_ratio},
        "gate_bounds_sha256": bounds_sha,
        "gate_bounds_sha256_reported_by_child": gate_out["bounds_sha256"],
        "gate_bounds_sha256_expected": EXPECTED_BOUNDS_SHA256,
        "gate_source_sha256": gate_src_sha,
        "gate_source_sha256_recorded_by_w47": c3["gate_provenance"]["gate_source_sha256"],
        "amd01_acceptance": {"status": acceptance.get("status"), "accepted_verdict": acceptance.get("accepted_verdict"),
                             "bounds_sha256": acceptance.get("bounds_sha256")},
        "clean_uv_baselines_match_w47_record": baselines_match_w47,
        "arch_inputs_from_w47_results": inp["arch_inputs"],
        "gate_parameters": {
            "g_2": "s^2 coefficient of the gamma-gamma MHV amplitude, HMRV 2203.08164 convention; GeV^-4; hat = g_2 M^2 M_P^2 (W43 uv_eft_gate.py:488); enters margins as +g2",
            "f_2": "all-plus gamma-gamma (s^2+t^2+u^2) coefficient; GeV^-4; hat = f_2 M^2 M_P^2; enters as -|f2|",
            "beta": "coefficient of R_mnrs F^mn F^rs (HMRV Eq. 1.1, mostly-plus MTW); GeV^-2; hat = beta M^2; enters only as -|beta|, -beta^2, -|beta g3|",
            "c_4psi": "psi-psi s^2 coefficient; GeV^-4; hat = c_4psi M^2 M_P^2; enters rn_wgc_5x5 as +c_4psi/25",
            "c_hpsi": "graviton-fermion Compton coefficient; GeV^-8; hat = c_hpsi M^6 M_P^2; enters rn_wgc_5x5 as -|c_hpsi|/19500",
            "c_hh": "s^2 coefficient of the subtracted forward hh amplitude; GeV^-4; hat = c_hh M^2 M_P^2; enters 4x4 and 5x5 as +3 c_hh/25; exactly 0 in 4D (W46-XFERMIONSCAT)",
            "c_R2": "parsed and required by the gate but enters no margin term (W43 uv_eft_gate.py:499-503); its value has no effect",
            "source": "W43 uv_eft_gate.py:1-12, 403-503 and results/gate_bounds.json margin terms; W46 audit report sec. 1.1",
        },
        "c_hh_c_R2_zero": {
            "classification": "gate convention, not an omission",
            "c_R2_effect_on_margins": 0.0,
            "c_R2_enters_any_margin_term": cr2_in_any_margin,
            "c_hh_margin_weights": chh_weights,
            "c_hh_quantified_from_w45_strict_extraction": chh_quant,
            "c_hh_reason": "the slot is the s^2 coefficient of the hh forward amplitude; four-derivative pure-graviton operators vanish on shell in 4D (Gauss-Bonnet topological, Ricci terms removable), so the faithful one-loop matter contribution is exactly 0",
            "w47_refs": ["pillar_c3.py:81", "pillar_c3.py:84", "pillar_c3.py:173", "pillar_c3.py:176", "pillar_c3.py:227-229", "pillar_c3.py:431-432", "pillar_c3.py:469-470"],
        },
        "literature_coefficients": {
            sp: {k: str(v) for k, v in d.items()} for sp, d in LIT.items()
        },
        "euler_heisenberg_series": {sp: {k: (str(v) if isinstance(v, Fr) else v) for k, v in d.items()} for sp, d in eh.items()},
        "literature_matches_handoff_v2": handoff_agree,
        "literature_matches_ph18_table1": ph18_agree,
        "coefficient_comparison": coeff_rows,
        "charge_and_beta_sums": sums,
        "uncited_or_internal_findings": [
            {"w47_ref": "pillar_c3.py:163-166", "item": "c_hpsi and c_4psi shifts",
             "finding": "no literature source is cited; the gauge term uses alpha_i^2 = g_i^4/(16 pi^2), which already carries one loop factor, and divides by 16 pi^2 again (two-loop order), while the Yukawa and portal terms carry a single 1/(16 pi^2); the rational prefactors 1/60, 1/30, 1/120, 1/15, 1/12, 1/48 have no stated derivation",
             "counted_in_a5_cond_iii": False},
            {"w47_ref": "pillar_c3.py:140,146,152,158", "item": "g_3 (R^3) shifts n/3780 per real scalar, -n/1890 per Weyl",
             "finding": "cites 1609.00723 and 2201.06602 without an equation; not re-derived here; enters the gate only via |g3| and |beta g3| with weights 3/26000 and 9/260000",
             "counted_in_a5_cond_iii": False},
            {"w47_ref": "pillar_c3.py:141,153", "item": "c_R2F2 shifts", "finding": "no source cited (comment '1-loop R^2 F^2 graviton-photon box'); gate weight 3/26000",
             "counted_in_a5_cond_iii": False},
            {"w47_ref": "pillar_c3.py:412,465", "item": "couplings", "finding": "alpha_i = alpha_U at every rung, including sequential rungs at 1e7 to 3e12 GeV; alpha_em = 3 alpha_U / 8 there (line 116); kept in the F3 repair, which changes only the matching scale rule and the literature g2, f2, beta",
             "counted_in_a5_cond_iii": False},
            {"w47_ref": "pillar_c3.py:94", "item": "top Yukawa", "finding": "y_t fixed at 0.50 at every scale", "counted_in_a5_cond_iii": False},
            {"w47_ref": "pillar_c3.py:457", "item": "sequential baseline", "finding": "only mech_b is used for sequential rungs, pinned in physical units at M_U; the audit scores both baselines (identical outcome)",
             "counted_in_a5_cond_iii": False},
            {"w47_ref": "pillar_c3.py:508-558 with reproduce.py:103-104,151", "item": "negative controls",
             "finding": "the four controls test the gate on fixed payloads, not W47's matching; all_negative_controls_rejected feeds both live_w261r2 flags and controls_resolved",
             "counted_in_a5_cond_iii": False},
            {"w47_ref": "report.md:103", "item": "sequential-rung claim", "finding": "report states 7 C1a-N2 rungs and min_coupled >= 285.9; results.json has 5 C1a-N2 rungs and min_coupled 277.97212987 at the 1e12, 3e11 and 2e11 GeV rungs",
             "counted_in_a5_cond_iii": False},
        ],
        "w47_spectra_transcription_matches_child": spectra_match,
        "per_field": per_field,
        "w47_printed_totals": printed,
        "w47_report_md_totals": report_md_totals(),
        "w47_reproduced_totals": reproduced,
        "w47_child_totals_mass_set_to_M_eff": w47_child,
        "diagnostic_w47_coefficients_actual_masses_hat_at_M_eff": actual_mass_diag,
        "repaired_totals": repaired,
        "live_scores": scored,
        "f3_detail": f3_detail,
        "f3_flags": f3_flags,
        "a5": a5,
        "a12": {"fired": a12_fired, "controls": a12_controls, "all_controls_pass": all_controls_pass},
        "f0_inputs": f0,
        "f0_matches_results_json": f0_matches_stored,
        "f3_inputs": f3,
        "w47_verdict_F0": label_f0,
        "w47_verdict_F3": label_f3,
        "w47_frozen_label": FROZEN_W47_LABEL,
    }


def dumps(obj: Any) -> str:
    return json.dumps(obj, sort_keys=True, indent=1, allow_nan=False) + "\n"


def compare(a: Any, b: Any, path: str = "$") -> list[str]:
    errs: list[str] = []
    if isinstance(a, bool) or isinstance(b, bool) or a is None or b is None or isinstance(a, str) or isinstance(b, str):
        if type(a) is not type(b) or a != b:
            errs.append(f"{path}: {a!r} != {b!r}")
    elif isinstance(a, (int, float)) and isinstance(b, (int, float)):
        if isinstance(a, int) and isinstance(b, int):
            if a != b:
                errs.append(f"{path}: {a} != {b}")
        elif not (a == b or abs(a - b) <= CHECK_REL_TOL * max(abs(a), abs(b))):
            errs.append(f"{path}: {a!r} != {b!r}")
    elif isinstance(a, dict) and isinstance(b, dict):
        if set(a) != set(b):
            errs.append(f"{path}: keys differ {sorted(set(a) ^ set(b))}")
        for k in sorted(set(a) & set(b)):
            errs.extend(compare(a[k], b[k], f"{path}.{k}"))
    elif isinstance(a, list) and isinstance(b, list):
        if len(a) != len(b):
            errs.append(f"{path}: length {len(a)} != {len(b)}")
        for i, (x, y) in enumerate(zip(a, b)):
            errs.extend(compare(x, y, f"{path}[{i}]"))
    else:
        errs.append(f"{path}: type {type(a).__name__} != {type(b).__name__}")
    return errs


def main(argv: list[str] | None = None) -> int:
    ap = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    ap.add_argument("--check", action="store_true", help="recompute and compare with the committed JSON")
    ap.add_argument("--record", default=str(OUT_JSON), help="record compared by --check (default: results/c3_audit.json)")
    args = ap.parse_args(argv)
    fresh = json.loads(dumps(compute()))
    if args.check:
        committed = json.loads(Path(args.record).read_text(encoding="utf-8"))
        errs = compare(fresh, committed)
        if errs:
            print("CHECK FAILED:", len(errs), "differences")
            for e in errs[:40]:
                print(" ", e)
            return 1
        print("CHECK OK: recomputed c3_audit.json agrees with the committed record")
        return 0
    OUT_JSON.parent.mkdir(parents=True, exist_ok=True)
    OUT_JSON.write_text(dumps(fresh), encoding="utf-8")
    print(json.dumps({"f3_flags": fresh["f3_flags"], "a5": {k: fresh["a5"][k] for k in ("cond_i", "cond_ii", "cond_iii", "fired")},
                      "a12_fired": fresh["a12"]["fired"], "F0": fresh["w47_verdict_F0"], "F3": fresh["w47_verdict_F3"]},
                     sort_keys=True))
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
