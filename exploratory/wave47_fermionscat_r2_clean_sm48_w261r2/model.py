"""Regulated partial-wave model in M units. Physical T = x A + x² B, x=(M/M_P)²."""
from pathlib import Path
import sys
import os

import numpy as np

REPOSITORY = Path(os.environ.get("W47_REPOSITORY_ROOT", str(Path(__file__).resolve().parents[2])))
AUDIT = REPOSITORY / "exploratory/wave46_audit_x_fermionscat_sm48_w261r2"
sys.path.append(str(AUDIT))
# Shared special-function and quadrature primitives, used read-only.
from w46_amp import gl, smeared_uv, wigner_d_table, z_grid
from kernels import S_box, S_uv

MP_GEV = 2435360000000000000
M_SMG = 3290000000000000
MU2 = 1e-12
B = "mech_b_r2"
C = "mech_c_r2"

# The last three entries are doubled powers of s, -t, -u.
CHANNELS = {
    "hh_pp": (0, 0, 8, 0, 0),
    "hh_pm": (8, 8, 0, 0, 8),
    "gg_pp": (0, 0, 8, 0, 0),
    "gg_pm": (4, 4, 0, 0, 8),
    "psipsi_pp": (0, 0, 8, 0, 0),
    "psipsi_pm": (2, 2, 0, 0, 8),
    "hg_pp": (2, 2, 6, 0, 2),
    "hg_pm": (6, 6, 2, 0, 6),
    "hpsi_32": (3, 3, 5, 0, 3),
    "hpsi_52": (5, 5, 3, 0, 5),
    "gpsi_12": (1, 1, 5, 0, 3),
    "gpsi_32": (3, 3, 3, 0, 5),
    "hh_to_gg_pm": (8, 4, 0, 2, 6),
    "hh_to_psi_pm": (8, 2, 0, 3, 5),
    "gg_to_psi_pm": (4, 2, 0, 3, 5),
}

EXTRA_PAIRS = {"gg_flip": (0, 0), "r2f2": (0, 0), "g3": (0, 8), "scalar": (0, 0)}
EVEN = {"hh_pp", "gg_pp", "psipsi_pp", "gg_flip", "r2f2", "g3", "scalar"}


def phase(channel):
    return -1 if channel == "gg_to_psi_pm" else 1


def polynomial(channel, s, at, au):
    _, _, es, et, eu = CHANNELS[channel]
    value = phase(channel) * s**(es / 2) * at**(et / 2) * au**(eu / 2)
    if channel == "psipsi_pp":
        value = s**2 * (s**2 - 1.5 * at * au)
    if channel == "psipsi_pm":
        value = au**2 * (au**2 + 1.5 * s * at)
    return value


def kernel_parts(s, t, u, uv, mechanism):
    pole = 1 / ((s - MU2) * (t - MU2) * (u - MU2))
    a = 4 * MU2
    bs = S_box(s, a, 1.0)[0]
    bt, bu = (S_box(w, a, 1.0) for w in (t, u))
    box = 0.5 * (bs * (bt + bu) + bt * bu) * uv["v_smear"]
    us = S_uv(s, 1.0)[0]
    ut, uu = (S_uv(w, 1.0) for w in (t, u))
    contact = us * (ut + uu) + ut * uu
    return pole, box, contact, us


def angle_rule(alpha, level):
    if alpha < 1e-10:
        gx, gw = gl(100 * (level + 1))
        q = (1 + gx) / 4
        return np.r_[q, 1-q], np.r_[1-q, q], np.r_[gw, gw] / 2
    return z_grid(0.25 * MU2 / alpha, 0.05, 48 * (level + 1), 80 * (level + 1))


def waves(alpha, mechanism, level=1, limit=120, include_scalar=False):
    """Project reduced partial waves of all helicity-allowed benchmark channels."""
    th, omt, w = angle_rule(alpha, level)
    s, t, u = alpha, -alpha * th, -alpha * omt
    kind = "b" if mechanism == B else "c"
    hybrid = kind == "c"
    uv = smeared_uv(s, th, omt, kind, beta0=0.4 if hybrid else 0, n_node=12 * (level + 1))
    pole, box, contact, us = kernel_parts(s, t, u, uv, mechanism)
    common = pole + uv["f_uv"]
    cols = {}
    for name in CHANNELS:
        p = polynomial(name, s, -t, -u)
        base = common
        if name.startswith("hg") and hybrid:
            base = common + uv["d_" + name[-2:]]
        linear = p * base
        if name in ("gg_pp", "gg_pm", "psipsi_pp", "psipsi_pm"):
            coupling = 75 / (8 if name.startswith("gg") else 16)
            invariant = s if name.endswith("pp") else u
            linear = linear + invariant**2 * coupling * contact
        cols[name] = (linear, p * box)
    zero = np.zeros_like(t)
    r2 = np.full_like(t, 0.015 * s**4 * (us * 15 / 4)**3, dtype=complex)
    cols["gg_flip"] = ((-s*t-t*u-u*s) * (0.2 * 75/8) * contact if hybrid else zero, zero)
    cols["r2f2"] = (r2 if hybrid else zero, zero)
    if hybrid:
        a, b, c = (S_uv(wi, 4.0) for wi in (s, t, u))
        cols["g3"] = (0.05 * t*t*u*u/s * (a*b+a*c+b*c) / (3/225), zero)
    else:
        cols["g3"] = (zero, zero)
    if include_scalar:
        # Identical real scalar crossing numerator from minimal Einstein exchange:
        # (tu)^2+(su)^2+(st)^2 over stu, with normalized two-particle states.
        p = (s*t)**2 + (s*u)**2 + (t*u)**2
        cols["scalar"] = (p * common, p * box)

    tables = {}
    for name, (a, b) in cols.items():
        lam, mu = (CHANNELS[name][:2] if name in CHANNELS else EXTRA_PAIRS[name])
        pair = lam, mu
        if pair not in tables:
            top = min(limit, 79) if lam % 2 else limit
            tables[pair] = wigner_d_table(lam, mu, top, th, omt) if max(abs(lam), abs(mu)) <= top else {}
        norm = 1 / (16 * np.pi)
        if lam == mu == 0:
            norm /= 2
        elif name == "g3":
            norm /= np.sqrt(2)
        da, db = norm * w * a / 2, norm * w * b / 2
        cols[name] = {
            j: np.array([d @ da, d @ db])
            for j, d in tables[pair].items() if name not in EVEN or j % 4 == 0
        }
    return cols


def blocks(cols):
    for name in ("hh_pp", "psipsi_pp", "hg_pp", "hg_pm", "hpsi_32", "hpsi_52", "gpsi_12", "gpsi_32"):
        for spin, pair in cols[name].items():
            yield name, spin, pair[:, None, None]
    for spin, g in cols["gg_pp"].items():
        h = cols["hh_pp"][spin]
        flip, r2 = (cols[name][spin] for name in ("gg_flip", "r2f2"))
        yield "gg_parity", spin, np.array([[g, flip], [flip, g]]).transpose(2, 0, 1)
        yield "r2f2", spin, np.array([[h, r2], [r2, g]]).transpose(2, 0, 1)
    for spin, g3 in cols["g3"].items():
        h, hp = (cols[name][spin] for name in ("hh_pp", "hh_pm"))
        yield "g3", spin, np.array([[h, g3], [g3, hp]]).transpose(2, 0, 1)
    for spin, g in cols["gg_pm"].items():
        f, gf = (cols[name][spin] for name in ("psipsi_pm", "gg_to_psi_pm"))
        rows = [[g, gf], [gf, f]]
        if spin >= 8:
            h, hg, hf = (cols[name][spin] for name in ("hh_pm", "hh_to_gg_pm", "hh_to_psi_pm"))
            rows = [[h, hg, hf], [hg, g, gf], [hf, gf, f]]
        yield "coupled", spin, np.array(rows).transpose(2, 0, 1)


def unitarity(T):
    return ((T - T.conj().T) / (2j)) - T.conj().T @ T


def scores(T):
    im = (T - T.conj().T) / (2j)
    return np.array([np.linalg.eigvalsh(im)[0], np.linalg.eigvalsh(unitarity(T))[0]])


def ir_residue_hh():
    """Positive J=0 residue: s⁴ integrates against 1/[(t-μ²)(u-μ²)]."""
    return MU2**2 * (2 / 3) * np.log(2) / (32 * np.pi)
